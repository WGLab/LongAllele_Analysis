"""S4 — the math core: truth manifests per run (ROADMAP S4; design v2.2 §2).

Per run:
  (a) cell registry (D12): one `cell_manifest.csv` per run — D9-partitioned barcodes
      + ℓ_c empirical draws — shared by BOTH phasability arms (arms split by gene
      panel, never by cell).
  (b) depth scaling BEFORE allocation (Codex-R B1): n_g_sim = round(s · n_g_real),
      one GLOBAL s calibrated so mean reads/cell ≈ config target. A post-conditioning
      common factor would cancel — s acts on gene totals only.
  (c) conditional Poisson-Gamma/NB allocation (eq 2): weights w_c ∝ ℓ_c·γ_c with
      γ_c ~ Gamma(1/φ, scale=φ)  →  (n_{g,1..N}) ~ Multinomial(n_g_sim, w/Σw).
      φ→0 degenerates to pure size weighting.
  (d) ASE cell layer (eq 4-5): α_{g,c} ~ Beta(α_r·ν_g, (1-α_r)·ν_g), ν=(1-ρ)/ρ;
      ρ_g = 0 ⇒ α_{g,c} ≡ α_r exactly. Hap split Binomial.
  (e) ASTU cell layer (eq 9): π ~ Dirichlet(c₀·p^h), y ~ Multinomial.
  (f) EFFECTIVE hap vectors (Codex-R2 B2): a10/a30/a50 consume the gene map's
      assigned-effect p^A/p^B; dnull consumes p^A = p^B = p_g, δ = 0 — the assigned
      vectors are provenance only for dnull.

Outputs: cell_manifest.csv, molecule_manifest.parquet (platform-independent, D13),
truth_gene_run_parameter.csv (Codex-R3 #2 — S7 expands by platform later).

The logit effect-injection solver (design v2.2 eq 6-8) lives here too (used by S3
when building the gene map; kept in the math core so its unit tests cover it).
"""

import argparse
import hashlib
import json
import math
import os
import sys

import numpy as np
import pandas as pd

from simulation.common.config import (ACTV_ARM_RUNS, load_config, config_hash,
                                      resolve_path)
from simulation.common.io import write_table
from simulation.common.provenance import write_provenance, file_fingerprint
from simulation.common.rng import child_rng
from simulation.common.schemas import assert_arm_shape, validate_columns
from simulation.common.version_stamp import assert_version_ring

_BASES = "ACGT"


# ---------------------------------------------------------------------------
# Logit effect injection (v2.2 eq 6-8) — exact, no truncation
# ---------------------------------------------------------------------------

def _logit(x):
    return math.log(x / (1.0 - x))


def _expit(x):
    """Numerically stable logistic (Codex-CR SF10): never exponentiates a large
    positive argument, so extreme brackets cannot overflow."""
    if x >= 0:
        return 1.0 / (1.0 + math.exp(-x))
    z = math.exp(x)
    return z / (1.0 + z)


def inject_effect_direction(p, e, v=None, k_star=None, tol=1e-12, max_iter=200):
    """Return (p_A, p_B, delta) with log2(p_A[k*]/p_B[k*]) == e exactly, applying
    the effect along a DIRECTION vector v (design 2.4, direction form):

        p^h_i  ∝  p_i · exp(± (delta/2) · v_i)

    v = indicator(k*) reproduces the earlier k*-only rule exactly, and that is
    the default. It is not the design's choice any more: under the indicator,
    every non-k* isoform is multiplied by the SAME factor, so after
    normalization the two haplotypes have identical composition within any
    subset that excludes k*. When k* sits on an isoform no read can phase --
    which the assigned unphasable fraction makes the norm at high t -- the
    phasable subset then carries literally no signal, for any effect size.
    A direction with a distinct coefficient per isoform removes that.

    v enters only up to an affine map: softmax is invariant to v -> v + c, and
    v -> c*v is absorbed by delta. Scale is therefore fixed by convention
    (v[k*] = max(v) = 1), which also makes es(delta) monotone: its derivative is
    v[k*] - (E_A[v] + E_B[v])/2 >= 0 when v[k*] is the largest component. A v
    whose largest component is elsewhere is rejected rather than solved, because
    the root can then be non-unique or absent and bisection would return an
    arbitrary one of them.
    """
    p = np.asarray(p, dtype=float)
    if not np.isfinite(p).all() or not np.isclose(p.sum(), 1.0) or (p <= 0).any():
        raise ValueError("baseline p must be finite, positive, and sum to 1")
    if not (isinstance(e, (int, float)) and math.isfinite(e)):
        raise ValueError(f"effect e must be finite, got {e!r}")
    if len(p) == 1:
        raise ValueError("single-isoform gene cannot carry an ASTU effect")
    if k_star is None:
        k_star = int(np.argmax(p))
    if not 0 <= k_star < len(p):
        raise ValueError(f"k_star {k_star} out of range for K={len(p)}")
    if v is None:
        v = np.zeros(len(p))
        v[k_star] = 1.0
    v = np.asarray(v, dtype=float)
    if v.shape != p.shape or not np.isfinite(v).all():
        raise ValueError("direction v must be finite and shaped like p")
    if v[k_star] < v.max() - 1e-12:
        raise ValueError(
            f"direction v must attain its maximum at k*={k_star} "
            f"(v[k*]={v[k_star]}, max={v.max()}) — otherwise es(delta) need not "
            f"be monotone and the effect may be unreachable")

    def hap(delta_signed):
        # shift before exponentiating. exp overflows above ~709.8, so with a
        # direction of scale 1 the raw form breaks down around |delta| ~ 1420 --
        # well inside the range the bracketing loop can reach, since it doubles
        # through 1024 and 2048. Subtracting the max is exact here (softmax is
        # invariant to v -> v + c), and it removes the failure entirely rather
        # than moving the threshold.
        z = delta_signed / 2.0 * v
        w = p * np.exp(z - z.max())
        return w / w.sum()

    def es(delta):
        a, b = hap(+delta)[k_star], hap(-delta)[k_star]
        out = math.log2(a / b)
        if not math.isfinite(out):
            raise RuntimeError(
                f"effect curve is not finite at delta={delta} (a={a}, b={b}); "
                f"refusing to bisect on it")
        return out

    if e == 0 or np.ptp(v) == 0:
        # a constant direction moves nothing after normalization; only e == 0 is
        # consistent with that, and it is the dnull run's exact null
        if e != 0:
            raise ValueError("constant direction cannot realize a nonzero effect")
        delta = 0.0
    else:
        lo, hi = (0.0, 1.0) if e > 0 else (-1.0, 0.0)
        while (es(hi) < e) if e > 0 else (es(lo) > e):
            lo, hi = (lo, hi * 2.0) if e > 0 else (lo * 2.0, hi)
            if abs(hi) > 1e6 or abs(lo) > 1e6:
                raise RuntimeError("effect injection failed to bracket")
        for _ in range(max_iter):
            mid = (lo + hi) / 2.0
            if es(mid) < e:
                lo = mid
            else:
                hi = mid
            if hi - lo < tol:
                break
        delta = (lo + hi) / 2.0

    p_A, p_B = hap(+delta), hap(-delta)
    # Check finiteness explicitly rather than leaning on the tolerance test
    # below: `abs(nan) > 1e-6` is False, so a non-finite result would pass it
    # and be returned as ground truth. Downstream accuracy is scored against
    # these numbers, so a wrong-but-plausible value is worse than a crash.
    if not (np.isfinite(p_A).all() and np.isfinite(p_B).all()):
        raise RuntimeError(f"injection produced non-finite proportions at "
                           f"delta={delta}")
    if (p_A <= 0).any() or (p_B <= 0).any():
        raise RuntimeError(f"injection left the open simplex at delta={delta}")
    achieved = math.log2(p_A[k_star] / p_B[k_star])
    if not math.isfinite(achieved) or abs(achieved - e) > 1e-6:
        raise RuntimeError(f"injection inexact: wanted {e}, got {achieved}")
    return p_A, p_B, delta


def inject_effect_logit(p, e, k_star=None, tol=1e-12, max_iter=200):
    """The k*-only rule, kept as the indicator special case of the direction
    form. Retained so the pre-direction regression tests keep exercising the
    exact arithmetic they were written against."""
    return inject_effect_direction(p, e, v=None, k_star=k_star, tol=tol,
                                   max_iter=max_iter)

# ---------------------------------------------------------------------------
# ASTU arm (2026-09-02) — a SECOND arm beside the ASE arm.
#
# 老板 (verbatim): 「不是改代码。是新加 astu arm，之前的 sim 是 ase arm。别弄丢了。」
# 老板 (verbatim): 「astu arm。定了 ase 是 0.5。然后模拟现在的 ase arm。给一个 astu
#                   null。给 astu median 给 astu high。」
#
# ⛔ There is NO second injection formula. The arm reuses inject_effect_direction
# exactly as the ASE arm does; what differs is only WHICH effect size each run
# asks for. An earlier draft (commit f4e80694, contract v2) added an additive
# top-category injection with a per-gene design table and structural capping --
# ⛔ all of that is retired: it was derived from a power formula rather than from
# the generator, so the two arms would not have shared a mechanism, and the SPEC
# was rewritten around the existing recipe instead (yuyu/snow 2026-09-02,
# ASTU_ARM_SPEC.md v8 §6).
#
#   ASE arm   e = the gene's assigned tier, stored per gene in the manifest
#   ASTU arm  e = s_g x <this run's tier>, the tier shared by every gene
#
# 「每一个基因都是三个 effect size」 = one gene, three RUNS -- ⛔ not three
# different genes-worth of effect inside one run.
# ---------------------------------------------------------------------------

# Tiers. ⛔ The only place in the code these numbers live; the config carries
# them and I14 checks config against the SPEC.
#
# 老板 2026-09-02 (verbatim): 「记住，以后任何数字，都需要有出处。」 Provenance:
# revision/results/sim_eval/code/astu_level_solve.py (1.2364 -> 1.24,
# 4.4335 -> 4.43). The earlier 1.23 / 4.56 were NOT unsourced -- they were solved
# under a merge on the PRE-perturbation baseline, which the SPEC itself rules out
# (§7-5), and 4.56 was 4.46 mistyped. ⇒ Replacing them fixed a real error; it was
# not merely documentation.
ASTU_TIER_RUNS = ("astu_null", "astu_mid", "astu_high")

# The ASTU arm draws its OWN effect directions, exactly half each way.
#
# 老板 2026-09-02 (verbatim): 「不是呀。设计改了。现在 astu。为啥不能 50/50 分」
#
# ⛔ NOT inherited from the manifest's s_g, and ⛔ not a random 50/50 either.
#
# Why not inherited: in the ASE arm the sign was drawn only for genes with a
# nonzero tier (s03_sample_genes.py:285); the 267 genes on the zero tier were
# never drawn for and took +1 as a placeholder, which is the whole of the
# manifest's 605/395 split (6.6 sigma from even -- yuyu 2026-09-02). This arm has
# no zero-effect genes: all 1000 carry the same nonzero e, so that bookkeeping
# convention's premise is gone. Inheriting it would turn a placeholder into a
# real direction.
#
#   ⭐ A value that was MEANINGLESS in its old use, and therefore filled in
#     arbitrarily, acquires meaning when the use changes -- and nothing knows it
#     was arbitrary (snow 2026-09-02).
#
# Why not a random draw: the direction is a design knob, ⛔ not a quantity being
# estimated, so there is no reason to let it carry noise. A random 50/50 has
# expectation 500 and a spread of ±16; an exact split has neither.
ASTU_SIGN_POSITIVE = 500      # ⛔ literal, per SPEC v10 §1c — not read from config
ASTU_SIGN_NEGATIVE = 500


def draw_astu_signs(gene_ids, seed):
    """{gene_id: ±1}, exactly half each way, shuffled deterministically.

    ⛔ One draw for the whole arm, so the three runs share it: mid and high must
    be two strengths of ONE experiment, not two experiments (snow 2026-09-02).
    Keyed on the sorted gene list so the assignment does not depend on the order
    rows happen to arrive in.
    """
    ids = sorted(gene_ids)
    n = len(ids)
    if n % 2:
        raise ValueError(
            f"an exactly balanced sign split needs an even gene count, got {n} "
            f"— ⛔ refusing rather than rounding, because 'almost balanced' is "
            f"the thing this replaces")
    signs = np.array([1] * (n // 2) + [-1] * (n // 2), dtype=int)
    child_rng(seed, "s4", "astu", "signs").shuffle(signs)
    return dict(zip(ids, (int(x) for x in signs)))


def _signed_e(gene_row, tier):
    """astu sign × a tier. Shared by the ASTU arm (astu_run_effect) and the
    ACTV arm's per-cell-type recipes: both key the direction on s_g_astu."""
    s = gene_row.get("s_g_astu")
    if s is None:
        raise ValueError(
            f"gene {gene_row['gene_id']}: no s_g_astu — the ASTU arm draws its "
            f"own directions and ⛔ must not fall back on the manifest's s_g, "
            f"which carries a placeholder for 267 genes (SPEC v10 §1c)")
    s = float(s)
    if s not in (-1.0, 1.0):
        raise ValueError(f"gene {gene_row['gene_id']}: s_g_astu={s!r}, expected ±1")
    return s * float(tier)


def astu_run_effect(gene_row, run_cfg):
    """The signed effect size this run asks of this gene: astu sign x the tier."""
    return _signed_e(gene_row, run_cfg["astu_e"])


def solve_delta_independently(p, e, v, k_star, hi_cap=4096.0, iters=400):
    """Re-derive the tilt magnitude from (p, v, k*, e) — ⛔ a SECOND solver.

    Deliberately NOT a call to inject_effect_direction. Checking the production
    output against the production formula is an algebraic identity: it is true
    whatever the numbers are, so it can never go red (snow 2026-09-02, on the
    first version of invariant I4). What can go red is an independently derived
    delta disagreeing with the stored one — that catches a mis-solve, a
    mis-stored delta, and rows getting crossed between genes.

    Plain bisection on a bracket wide enough for every gene, and ⛔ it says so
    when it cannot reach the target instead of handing back the bound: a bare
    bisection that runs out of range returns its endpoint silently, which reads
    exactly like an answer (yuyu 2026-09-02, who noticed only because 40.0000
    looked like a limit).
    """
    p = np.asarray(p, dtype=float)
    v = np.asarray(v, dtype=float)
    log_p = np.log(p)

    def _lse(x):
        m = x.max()
        return m + math.log(float(np.exp(x - m).sum()))

    def es(d):
        # In logs throughout. Forming the two probability vectors and dividing
        # them underflows to 0/0 well before the bracket runs out (the k*
        # component of the losing side hits exactly 0 around |d| ~ 1500), and a
        # domain error there would look like "the solver crashed" rather than
        # "that effect is out of reach".
        z = d / 2.0 * v
        return ((z[k_star] - _lse(log_p + z))
                - (-z[k_star] - _lse(log_p - z))) / math.log(2.0)

    if e == 0.0:
        return 0.0
    # Expand outward from a small bracket rather than starting wide: es is
    # monotone in d, so doubling reaches the target in a few steps and never
    # visits the extreme values where the curve is numerically flat.
    lo, hi = -1.0, 1.0
    for _ in range(64):
        if es(lo) <= e <= es(hi):
            break
        lo, hi = lo * 2.0, hi * 2.0
        if abs(hi) > abs(hi_cap):
            # ⛔ out of reach: say so. Returning the bound here would be a
            # number that looks exactly like a solution.
            return float("nan")
    else:
        return float("nan")
    for _ in range(iters):
        mid = (lo + hi) / 2.0
        if es(mid) < e:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2.0


def draw_direction_vector(rng, covers, k_star, blocks=True):
    """The per-isoform perturbation direction (design 2.4 / F2).

    Every component distinct, so no two isoforms share a coefficient: if a whole
    block moved by one common factor, the two haplotypes would have identical
    composition inside it. For the uncovered block that is the difference
    between hiding a SHAPE that varies by haplotype -- what Panel-P exists to
    test -- and hiding a single scalar mass, which any nuisance parameter can
    absorb. Both blocks therefore need >= 2 members (F1) and a nonzero range.

    Drawn per VERSION, not once per gene. The two versions of a gene hold
    different isoform sets and different dominant isoforms, and v is indexed by
    isoform with its scale anchored on k* (v[k*] = max, which is what makes
    es(delta) monotone). Sharing one direction across versions would leave the
    anchor off k* in one of them -- measured at 32.4% of genes, and there the
    requested effect is unreachable in 76.2% with es(delta) non-monotone in
    81.0%. The two versions are paired on gene identity and gene expression;
    isoform-indexed quantities are not required to match, and cannot be.

    `blocks=False` drops the per-block requirements, and only the per-block ones.
    They exist because Panel-P HIDES the uncovered block, so that block needs an
    internal shape a nuisance parameter cannot absorb. In the natural arm nothing
    is hidden: `covers` is an observation about which isoforms happen to carry a
    marker, not a partition the design imposes, so requiring two members on each
    side would reject genes for failing a condition that arm never asserts.
    Distinctness and the k* anchor still hold -- those come from identifiability,
    not from the panel structure.
    """
    covers = np.asarray(covers, dtype=bool).ravel()
    if not 0 <= k_star < covers.size:
        raise ValueError(f"k_star {k_star} out of range for K={covers.size}")
    if not blocks:
        if covers.size < 2:
            raise ValueError("a single isoform has no composition to perturb")
        for _ in range(64):
            v = rng.uniform(-1.0, 1.0, size=covers.size)
            v[k_star] = 1.0
            if len(np.unique(v)) == v.size and np.ptp(v) > 0:
                return v
        raise RuntimeError("could not draw a non-degenerate direction vector")
    # A one-member block can never have a positive range, so no number of
    # redraws will satisfy the condition. Say that, instead of retrying 64 times
    # and reporting bad luck. Production cannot reach it -- eligibility requires
    # two members in each block -- but this is also called directly.
    n_cov, n_unc = int(covers.sum()), int((~covers).sum())
    if n_cov < 2 or (n_unc == 1):
        raise ValueError(
            f"a block with one member has no internal composition to perturb "
            f"(n_covering={n_cov}, n_uncovered={n_unc}); both blocks need >= 2")
    for _ in range(64):
        v = rng.uniform(-1.0, 1.0, size=covers.size)
        v[k_star] = 1.0
        if (np.ptp(v[covers]) > 0 and (n_unc == 0 or np.ptp(v[~covers]) > 0)
                and len(np.unique(v)) == v.size):
            return v
    raise RuntimeError("could not draw a non-degenerate direction vector")


def structural_unphasable_frac(p_h, covers_mask):
    """Σ p over isoforms NOT covering any exonic het SNV (D11 truth quantity)."""
    p_h = np.asarray(p_h, dtype=float)
    covers = np.asarray(covers_mask, dtype=bool)
    return float(p_h[~covers].sum())


# ---------------------------------------------------------------------------
# Cell registry (D12) + barcodes (D9)
# ---------------------------------------------------------------------------

def make_barcodes(run_index, n_cells, length):
    """Deterministic disjoint-across-runs barcodes (D9): base-4 encoding of the
    global ordinal (run_index * 10^6 + i) — collision-free by construction.
    Capacity asserted (snow #4): a shortened config barcode_length must fail
    loudly, never silently break D9 disjointness."""
    if 4 ** length <= (run_index + 1) * 1_000_000:
        raise ValueError(f"barcode_length={length} cannot encode run_index="
                         f"{run_index} disjointly (need 4^len > "
                         f"{(run_index + 1) * 1_000_000})")
    if n_cells > 1_000_000:
        raise ValueError("n_cells exceeds the per-run barcode block (10^6)")
    codes = []
    for i in range(n_cells):
        v = run_index * 1_000_000 + i
        chars = []
        for _ in range(length):
            chars.append(_BASES[v % 4])
            v //= 4
        codes.append("".join(reversed(chars)))
    return codes


def draw_ell_c(cfg, cfg_root, n_cells, rng):
    """Empirical ℓ_c draws pooled across the calibration files (design §2.2)."""
    pools = []
    for rel in cfg["cell_noise"]["lc_empirical_files"]:
        path = rel if os.path.isabs(rel) else os.path.join(cfg_root, rel)
        pools.append(pd.read_csv(path)[cfg["cell_noise"]["lc_column"]].to_numpy(float))
    pool = np.concatenate(pools)
    pool = pool[pool > 0]
    return pool[rng.integers(0, pool.size, n_cells)]


def run_index_of(cfg, run):
    """The run's barcode block. Pinned in the config when it says so.

    `sorted(runs).index(run)` renumbers every later run as soon as one is
    inserted, and the barcodes move with it (make_barcodes encodes
    run_index * 10^6 + i). Configs that pin `run_index` are immune; the ones
    that do not keep the historical sorted order, so nothing already built
    changes. config._validate_run_indices refuses a half-pinned config.
    """
    entry = cfg["runs"][run]
    if "run_index" in entry:
        return int(entry["run_index"])
    return sorted(cfg["runs"]).index(run)


def make_cell_manifest(cfg, cfg_root, run, rng):
    n = int(cfg["cells"]["n_per_run"])
    df = pd.DataFrame({
        "run": run,
        "cell_barcode": make_barcodes(run_index_of(cfg, run), n,
                                      int(cfg["cells"]["barcode_length"])),
        "ell_c": draw_ell_c(cfg, cfg_root, n, rng),
    })
    validate_columns(df, "cell_manifest")
    return df


# ---------------------------------------------------------------------------
# Depth scaling (Codex-R B1) + conditional Poisson-Gamma allocation (eq 2)
# ---------------------------------------------------------------------------

def calibrate_scaling_factor(n_g_real, n_cells, target_reads_per_cell):
    """One GLOBAL s (Codex-R2 SF5) so mean reads/cell ≈ target."""
    total = float(np.asarray(n_g_real, dtype=float).sum())
    if total <= 0:
        raise ValueError("empty depth vector")
    return target_reads_per_cell * n_cells / total


def scale_gene_totals(n_g_real, s):
    """n_g_sim = round(s · n_g_real), acting BEFORE allocation (Codex-R B1)."""
    return np.maximum(0, np.rint(np.asarray(n_g_real, dtype=float) * s)).astype(np.int64)


def apply_depth_scaling(cfg, gene_map):
    """Perform S4(b) scaling IN the production path (Codex-CR B1): fill each
    gene's n_g_sim from n_g_real using one global s — calibrated from the config
    target, or validated if `depth.scaling_factor` is pinned in config. Returns
    (s, summary) for provenance (pre/post totals + rounding discrepancy)."""
    n_hg = np.array([g["n_g_real"] for g in gene_map], dtype=float)
    if (n_hg < 0).any() or not np.isfinite(n_hg).all():
        raise ValueError("n_g_real must be finite and non-negative")
    # No winsorize here any more. The top-expression tail is excluded at
    # SAMPLING time (s03, genes.exclude_above_quantile) rather than capped after
    # the fact, so every n_g_real that reaches this function is a real count and
    # the scaling factor multiplies exactly that. Capping used to make the name
    # `total_n_g_real` a lie and forced two different "net effect" numbers to be
    # reported side by side; neither is needed once nothing is fabricated.
    n_cells = int(cfg["cells"]["n_per_run"])
    target = cfg["depth"]["scaling_target_reads_per_cell"]
    if target is None:
        raise ValueError(
            "depth.scaling_target_reads_per_cell is null: the depth scale is "
            "being re-measured (PBMC reads per cell on the CURRENT 996 genes) "
            "and calibrating against a stale target produces a run whose "
            "numbers look fine and are not. Set it when the measurement lands; "
            "do not substitute one of the retired values (4000 / 1000 / 450) — "
            "each was computed over a different denominator.")
    target = float(target)
    s_cfg = cfg["depth"].get("scaling_factor")
    # Calibrate on ONE library, not on the concatenation of both. The paired
    # design (§4 F1/F6) puts every gene in the map twice -- once per version --
    # and the two versions are separate simulations that each go to their own
    # BAM. Summing over the whole map doubles the apparent library and halves s,
    # so every gene would silently get half its intended depth: no error, and
    # totals that still look plausible.
    seen, per_library = set(), []
    for g, n in zip(gene_map, n_hg):
        if g["gene_id"] not in seen:
            seen.add(g["gene_id"])
            per_library.append(n)
    per_library = np.asarray(per_library, dtype=float)
    s = float(s_cfg) if s_cfg is not None else \
        calibrate_scaling_factor(per_library, n_cells, target)
    if s <= 0 or not math.isfinite(s):
        raise ValueError(f"invalid scaling factor {s}")
    scaled = scale_gene_totals(n_hg, s)
    for g, n_sim in zip(gene_map, scaled):
        # only null/absent counts as unset — an explicit 0 that disagrees is stale
        # like any other value (Codex-CR2 SF3)
        prior = g.get("n_g_sim")
        if prior is not None and prior == prior and int(prior) != int(n_sim):
            raise ValueError(
                f"gene {g['gene_id']}: manifest n_g_sim={prior} != recomputed "
                f"{int(n_sim)} — stale scaled totals are not accepted (Codex-CR B1)")
        g["n_g_sim"] = int(n_sim)
    # Still record WHAT the factor multiplies, even though there is only one
    # candidate now: the reason that key exists is that a bare factor is not
    # interpretable, and that stays true (design §2.2).
    summary = {"scaling_factor": s, "scaling_source": "config" if s_cfg else "calibrated",
               "target_reads_per_cell": target,
               "scaling_factor_multiplies": "n_g_real",
               "total_n_g_real": float(n_hg.sum()),
               "total_n_g_sim": int(scaled.sum()),
               "rounding_discrepancy": int(scaled.sum()) - float(s * n_hg.sum()),
               "n_genes_in_map": len(gene_map), "n_genes_per_library": len(per_library),
               # per library (one version), which is what one BAM actually holds
               "mean_reads_per_cell":
                   float(scale_gene_totals(per_library, s).sum()) / n_cells,
}
    return s, summary


def allocate_reads_to_cells(n_g, ell_c, phi, rng):
    """(n_{g,1..N}) ~ Multinomial(n_g, w/Σw), w_c ∝ ℓ_c·γ_c, γ ~ Gamma(1/φ, φ).
    φ→0: γ ≡ 1 (pure size weighting)."""
    ell_c = np.asarray(ell_c, dtype=float)
    if ell_c.size == 0 or not np.isfinite(ell_c).all() or (ell_c <= 0).any():
        raise ValueError("ell_c must be a nonempty, finite, positive vector (SF9)")
    if phi < 0:
        raise ValueError(f"phi must be >= 0, got {phi}")
    gamma = np.ones_like(ell_c) if phi <= 0 else rng.gamma(1.0 / phi, phi, ell_c.size)
    w = ell_c * gamma
    return rng.multinomial(int(n_g), w / w.sum())


# ---------------------------------------------------------------------------
# ASE hap split (eq 4-5) + ASTU isoform assignment (eq 9)
# ---------------------------------------------------------------------------

def split_haps(n_gc, alpha_run, rho_g, rng):
    """Per-cell hap-A counts. ρ=0 ⇒ α_{g,c} ≡ α_r (degenerate Beta).
    ρ≥1 is rejected (SF9): the half-normal at σ=0.035 makes it astronomically
    unlikely, and S3's draw policy is resample-with-counter, never clip."""
    if not 0 < alpha_run < 1:
        raise ValueError(f"alpha_run must be in (0,1), got {alpha_run}")
    if not 0 <= rho_g < 1:
        raise ValueError(f"rho_g must be in [0,1), got {rho_g}")
    n_gc = np.asarray(n_gc, dtype=np.int64)
    if rho_g <= 0:
        alpha = np.full(n_gc.size, alpha_run)
    else:
        nu = (1.0 - rho_g) / rho_g
        alpha = rng.beta(alpha_run * nu, (1.0 - alpha_run) * nu, n_gc.size)
    return rng.binomial(n_gc, alpha)


def assign_isoforms(n_h_gc, p_h, c0, rng):
    """Per-cell isoform counts for one hap: π ~ Dirichlet(c₀·p^h), y ~ Multinomial.
    Returns int array (n_cells, K).

    ZERO-probability categories are LEGAL TRUTH (8-27, ENSG00000144426: a
    strong injection can drive a minor isoform's hap probability to exactly 0
    after S3's 8-decimal serialization — the isoform is simply unexpressed on
    that hap). They deterministically receive 0 counts: the Dirichlet is drawn
    over the POSITIVE support only and zeros are pasted back — no epsilon, no
    renormalization, truth untouched."""
    n_h_gc = np.asarray(n_h_gc, dtype=np.int64)
    p_h = np.asarray(p_h, dtype=float)
    if c0 <= 0:
        raise ValueError(f"c0 must be > 0, got {c0}")
    if not np.isfinite(p_h).all() or (p_h < 0).any() or not np.isclose(p_h.sum(), 1.0):
        raise ValueError("p_h must be finite, non-negative, and sum to 1 (SF9)")
    pos = np.nonzero(p_h > 0)[0]
    if pos.size == 0:
        raise ValueError("p_h has no positive category (SF9)")
    out = np.zeros((n_h_gc.size, p_h.size), dtype=np.int64)
    nz = np.nonzero(n_h_gc)[0]
    if nz.size:
        if pos.size == 1:                       # degenerate: single isoform
            out[nz, pos[0]] = n_h_gc[nz]
        else:
            pis = rng.dirichlet(c0 * p_h[pos], nz.size)
            for row, c in enumerate(nz):
                out[c, pos] = rng.multinomial(int(n_h_gc[c]), pis[row])
    return out


# ---------------------------------------------------------------------------
# Effective hap vectors per run (Codex-R2 B2/B3)
# ---------------------------------------------------------------------------
def effective_vectors(gene_row, run_cfg):
    """(p_A, p_B, effective_e) for one gene under one run's astu_effects mode.

    Three modes; the first two are the ASE arm's and are untouched:
      zero        the null run substitutes the baseline for the injected vectors
                  (dnull, and the ASTU arm's own null)
      assigned    the vectors S3 injected, one tier per gene (ASE arm)
      tier_e      the ASTU arm: this run's tier, signed by the gene's own s_g,
                  injected through the SAME formula the ASE arm uses
    """
    p_g = np.asarray(gene_row["p_g"], dtype=float)
    mode = run_cfg["astu_effects"]
    if mode == "zero":                             # dnull: assigned vectors NEVER used
        return p_g, p_g, 0.0
    if mode == "tier_e":
        e = astu_run_effect(gene_row, run_cfg)
        if e == 0.0:
            # ⛔ Bit-identical to the baseline, not merely close: the null-run
            # check compares with array_equal, and an exact null is the
            # denominator of every false-positive rate this arm reports.
            return p_g, p_g, 0.0
        v_g = np.asarray(gene_row["v_g"], dtype=float)
        k_star = int(gene_row["k_star_index"])
        p_A, p_B, _delta = inject_effect_direction(p_g, e, v=v_g, k_star=k_star)
        return p_A, p_B, e
    return (np.asarray(gene_row["p_hapA"], dtype=float),
            np.asarray(gene_row["p_hapB"], dtype=float),
            float(gene_row["assigned_e"]))


def delta_recovered_from_vectors(p_A, p_B, v_g, e):
    """δ recovered FROM THE VECTORS ACTUALLY BUILT, not re-solved by the
    production function: log(p_A/p_B) = delta*v + const, so any two components
    with distinct v give delta exactly (see astu_arm_columns on why this, and
    on the delta_g fixture-witness failure that shaped it)."""
    if e == 0.0:
        return 0.0
    v_g = np.asarray(v_g, dtype=float)
    i, j = int(np.argmax(v_g)), int(np.argmin(v_g))
    return float((math.log(p_A[i] / p_B[i]) - math.log(p_A[j] / p_B[j]))
                 / (v_g[i] - v_g[j]))


# ---------------------------------------------------------------------------
# ACTV arm: per-cell-type recipes over dnull's frozen cell set
# (contract v1-draft5 §1/§2; design ACTV_SIM_DESIGN.md §三)
# ---------------------------------------------------------------------------

def resolve_celltype_mode(cfg, cfg_root, run_cfg):
    """None unless this run declares per-CT recipes (`astu_effects: ct_e`).

    Loads the frozen roster and dnull's cell manifest, and enforces I-A1: the
    roster's barcodes and the reused cell set must be EXACTLY the same set —
    the roster is built over dnull's real cells (老板's two rulings joined:
    「纯null…就变成一组」= dnull reused, and one roster shared by all runs),
    so any mismatch means the wrong file on one side.
    """
    if run_cfg.get("astu_effects") != "ct_e":
        return None
    ct_cfg = cfg.get("celltype") or {}
    for key in ("roster_path", "roster_md5", "cells_manifest_path",
                "cells_manifest_md5"):
        if not ct_cfg.get(key):
            raise ValueError(f"celltype.{key} is required for a ct_e run; "
                             f"⛔ there is no default and no 'skip if absent'")
    roster_path = resolve_path(cfg_root, ct_cfg["roster_path"])
    # the roster is frozen in git, but s04 reads whatever file the path names —
    # a locally tampered copy (labels reshuffled, split unbalanced) would pass
    # a barcode-set check untouched (Codex 2026-09-06). The fingerprint pins
    # the CONTENT, assignments included, to the ratified file.
    got_r = hashlib.md5(open(roster_path, "rb").read()).hexdigest()
    if got_r != ct_cfg["roster_md5"]:
        raise ValueError(
            f"celltype roster fingerprint mismatch\n  file: {roster_path}\n  "
            f"want: {ct_cfg['roster_md5']}\n  got : {got_r}\n⛔ Not the frozen "
            f"roster. A roster change is a design change (老板 + a new "
            f"versioned file), never a local edit.")
    roster = pd.read_csv(roster_path)
    if not {"Cell", "CellType"} <= set(roster.columns):
        raise ValueError(
            f"roster {roster_path} lacks Cell/CellType columns (got "
            f"{list(roster.columns)}) — the roster IS the pipeline's "
            f"--cell_type_df_path, so it carries the pipeline's own column "
            f"names (契约 §4); a cell_barcode/cell_type file is the stale "
            f"pre-2026-09-07 spelling")
    cells_path = resolve_path(cfg_root, ct_cfg["cells_manifest_path"])
    # I1's shape for the reused cell set: I-A1 below proves the BARCODES match
    # the roster, but a tampered ell_c column would sail through a set check —
    # the fingerprint is what pins the whole file to the one dnull was built
    # with. ⛔ Mismatch = report, never substitute a copy.
    got = hashlib.md5(open(cells_path, "rb").read()).hexdigest()
    if got != ct_cfg["cells_manifest_md5"]:
        raise ValueError(
            f"celltype cells manifest fingerprint mismatch\n  file: "
            f"{cells_path}\n  want: {ct_cfg['cells_manifest_md5']}\n  got : "
            f"{got}\n⛔ Not the cell manifest dnull was built with.")
    cells = pd.read_csv(cells_path)
    validate_columns(cells, "cell_manifest")
    if not (cells["run"] == "dnull").all():
        # the md5 pins A file; this pins the RIGHT KIND of file — a manifest
        # from some other run with a correctly configured md5 would otherwise
        # pass as the claimed dnull source (Codex 2026-09-06)
        raise ValueError(
            f"celltype cells manifest carries run(s) "
            f"{sorted(cells['run'].unique())}, expected only 'dnull' — the "
            f"reused cell set IS dnull's (「纯null…就变成一组」)")
    if not roster["Cell"].is_unique:
        raise ValueError("I-A1: roster barcodes are not unique")
    r_set, c_set = set(roster["Cell"]), set(cells["cell_barcode"])
    if r_set != c_set:
        raise ValueError(
            f"I-A1: roster covers {len(r_set)} barcodes, cell manifest has "
            f"{len(c_set)}, symmetric difference {len(r_set ^ c_set)} — the "
            f"roster is defined OVER dnull's cell set; a difference means a "
            f"wrong file, ⛔ not something to intersect away")
    labels = sorted(roster["CellType"].unique())
    alpha_by_ct = {str(k): float(v)
                   for k, v in run_cfg["alpha_A_by_ct"].items()}
    e_by_ct = {str(k): float(v) for k, v in run_cfg["astu_e_by_ct"].items()}
    for name, d in (("alpha_A_by_ct", alpha_by_ct), ("astu_e_by_ct", e_by_ct)):
        if sorted(d) != labels:
            raise ValueError(f"I-A1: {name} keys {sorted(d)} != roster labels "
                             f"{labels} (键=花名册 CT 标签逐字)")
    print(f"[I-A1] roster barcodes == reused cell set: {len(r_set)} cells, "
          f"labels {labels}")
    return {"roster": roster, "cells": cells, "labels": labels,
            "alpha_by_ct": alpha_by_ct, "e_by_ct": e_by_ct}


def split_haps_by_ct(n_gc, alpha_per_cell, rho_g, rng):
    """split_haps with a PER-CELL alpha vector (each cell's CT recipe).
    Same Beta-jitter semantics: ρ=0 ⇒ α_{g,c} ≡ its CT's α exactly."""
    alpha_per_cell = np.asarray(alpha_per_cell, dtype=float)
    if not ((alpha_per_cell > 0) & (alpha_per_cell < 1)).all():
        raise ValueError("per-cell alpha outside (0,1)")
    if not 0 <= rho_g < 1:
        raise ValueError(f"rho_g must be in [0,1), got {rho_g}")
    n_gc = np.asarray(n_gc, dtype=np.int64)
    if alpha_per_cell.shape != n_gc.shape:
        raise ValueError("alpha_per_cell and n_gc must align cell-for-cell")
    if rho_g <= 0:
        alpha = alpha_per_cell
    else:
        nu = (1.0 - rho_g) / rho_g
        alpha = rng.beta(alpha_per_cell * nu, (1.0 - alpha_per_cell) * nu)
    return rng.binomial(n_gc, alpha)


def effective_vectors_ct(gene_row, e_recipe):
    """(p_A, p_B, effective_e) for one gene under ONE cell type's recipe.
    e_recipe is the config value; the realized effect is s_g_astu-signed, the
    same convention as tier_e (flip-ASTU's ±tier flips every gene RELATIVE to
    its own direction). e_recipe == 0 is bit-identical to the baseline, for
    the same reason tier_e's zero is (exact nulls, array_equal checks)."""
    p_g = np.asarray(gene_row["p_g"], dtype=float)
    if float(e_recipe) == 0.0:
        return p_g, p_g, 0.0
    if gene_row.get("v_g") is None or gene_row.get("k_star_index") is None:
        raise ValueError(
            f"gene {gene_row['gene_id']}: no v_g/k_star — the ACTV arm injects "
            f"from the baseline and needs the direction-carrying manifest (the "
            f"same one the ASTU arm reuses), not a bare ASE map")
    e = _signed_e(gene_row, e_recipe)
    p_A, p_B, _delta = inject_effect_direction(
        p_g, e, v=np.asarray(gene_row["v_g"], dtype=float),
        k_star=int(gene_row["k_star_index"]))
    return p_A, p_B, e


def actv_gene_run_columns(ct_mode, per_ct):
    """The ACTV arm's per-(gene, run) truth columns: JSON dicts keyed by the
    roster labels verbatim (🐟 列名定案 — ⛔ never positional _ct1/_ct2
    columns: position-vs-label misalignment is an index-vs-label fork)."""
    dumps = lambda d: json.dumps(d, sort_keys=True)
    return {
        "alpha_by_ct": dumps(ct_mode["alpha_by_ct"]),
        "e_by_ct": dumps(ct_mode["e_by_ct"]),
        "effective_e_by_ct": dumps({L: v["effective_e"]
                                    for L, v in per_ct.items()}),
        "delta_solved_by_ct": dumps({L: v["delta_built"]
                                     for L, v in per_ct.items()}),
        "effective_p_hapA_by_ct": dumps({L: v["p_A_rounded"]
                                         for L, v in per_ct.items()}),
        "effective_p_hapB_by_ct": dumps({L: v["p_B_rounded"]
                                         for L, v in per_ct.items()}),
    }


def astu_arm_columns(gene_row, run_cfg, p_A, p_B):
    """The ASTU arm's per-(gene, run) audit columns; empty for every other run.

    ⛔ Not gates. 老板 2026-09-02's A/B rule: a red meaning "the program did not
    do what we said" gates; "did it help" does not. These are what the gates in
    assert_astu_arm_matches_design read, plus what the delivery report cites.
    """
    if run_cfg.get("astu_effects") != "tier_e":
        return {}
    p_g = np.asarray(gene_row["p_g"], dtype=float)
    v_g = np.asarray(gene_row["v_g"], dtype=float)
    k_star = int(gene_row["k_star_index"])
    e = astu_run_effect(gene_row, run_cfg)
    achieved = (0.0 if e == 0.0
                else math.log2(float(p_A[k_star]) / float(p_B[k_star])))
    # the SECOND solver — see solve_delta_independently on why it is not a call
    # back into the production one
    delta_indep = solve_delta_independently(p_g, e, v_g, k_star)
    # delta RECOVERED FROM THE VECTORS ACTUALLY BUILT, not re-solved by the
    # production function: log(p_A/p_B) = delta*v + const, so any two
    # components with distinct v give delta exactly. This is what I4 compares
    # the independent solve against — it ties the check to the real p_A/p_B,
    # so a corrupted vector, a crossed row, or a mis-solve all land here.
    #
    # ⚠️ The first wiring of I4 read a `delta_g` column the production rows
    # never carried — the TEST fixtures supplied it by hand, so 280 tests were
    # green while the first real build died on a KeyError (2026-09-02, caught
    # by the green-path demo). A fixture that hands the code what production
    # does not is the checked-object-as-witness failure in one more costume.
    delta_built = delta_recovered_from_vectors(p_A, p_B, v_g, e)
    return {
        "astu_e_tier": run_cfg.get("astu_tier_name", run_cfg.get("astu_e")),
        "astu_delta_built": delta_built,
        "s_g_astu": int(gene_row["s_g_astu"]),
        "s_g_manifest": (None if gene_row.get("s_g") is None
                         else int(gene_row["s_g"])),
        "astu_e_target": e,
        "astu_e_achieved": achieved,
        "astu_delta_independent": delta_indep,
        "astu_kstar_covers_het_snv": bool(gene_row.get("k_star_covers_het_snv",
                                                        False)),
    }


def generate_run(cfg, cfg_root, run, gene_map, out_dir, molecule_serial_start=0):
    """gene_map: list of dicts with gene_id, panel, isoform_ids (list),
    covers_mask (list of 0/1), p_g, p_hapA, p_hapB, assigned_e, rho_g, n_g_sim.
    Returns (cell_manifest_df, molecule_df, gene_run_rows, next_serial)."""
    seed = cfg["meta"]["master_seed"]
    run_cfg = cfg["runs"][run]
    c0 = float(cfg["cell_noise"]["c0"])
    phi = float(cfg["cell_noise"]["phi"])

    ct_mode = resolve_celltype_mode(cfg, cfg_root, run_cfg)
    if ct_mode is None:
        alpha_run = float(run_cfg["alpha_A"])
        cells = make_cell_manifest(cfg, cfg_root, run,
                                   child_rng(seed, "s4", run, "cells"))
    else:
        # An ACTV run REUSES dnull's cells (barcodes AND ell_c) under this
        # run's name — no draw at all: the roster is defined over that frozen
        # set, and six runs sharing cells is what makes per-cell pairing across
        # runs meaningful. ⛔ make_cell_manifest would mint a disjoint barcode
        # set (each run's make_barcodes differs), orphaning the roster.
        alpha_run = None
        cells = ct_mode["cells"].copy()
        cells["run"] = run
        validate_columns(cells, "cell_manifest")
        label_of = dict(zip(ct_mode["roster"]["Cell"],
                            ct_mode["roster"]["CellType"]))
        cell_labels = np.array([label_of[b] for b in cells["cell_barcode"]])
        idx_by_ct = {L: np.nonzero(cell_labels == L)[0]
                     for L in ct_mode["labels"]}
        alpha_per_cell = np.array([ct_mode["alpha_by_ct"][L]
                                   for L in cell_labels])
    ell_c = cells["ell_c"].to_numpy()
    barcodes = cells["cell_barcode"].to_numpy()

    mol_cols = {k: [] for k in ("molecule_id", "run", "cell_barcode", "hap",
                                 "gene_id", "isoform_id", "panel")}
    gene_run_rows = []
    serial = molecule_serial_start
    for g in gene_map:
        rng = child_rng(seed, "s4", run, "gene", g["gene_id"])
        covers = np.asarray(g["covers_mask"], dtype=bool)
        n_gc = allocate_reads_to_cells(g["n_g_sim"], ell_c, phi, rng)
        if ct_mode is None:
            p_A, p_B, eff_e = effective_vectors(g, run_cfg)
            n_A = split_haps(n_gc, alpha_run, float(g["rho_g"]), rng)
            n_B = n_gc - n_A
            iso_by_hap = {"A": assign_isoforms(n_A, p_A, c0, rng),
                          "B": assign_isoforms(n_B, p_B, c0, rng)}
        else:
            per_ct = {}
            for L in ct_mode["labels"]:            # sorted ⇒ one rng order
                pA_L, pB_L, e_L = effective_vectors_ct(g, ct_mode["e_by_ct"][L])
                per_ct[L] = {
                    "p_A": pA_L, "p_B": pB_L, "effective_e": e_L,
                    "p_A_rounded": list(np.round(pA_L, EFFECTIVE_ROUND)),
                    "p_B_rounded": list(np.round(pB_L, EFFECTIVE_ROUND)),
                    "delta_built": delta_recovered_from_vectors(
                        pA_L, pB_L, g["v_g"], e_L),
                }
            n_A = split_haps_by_ct(n_gc, alpha_per_cell, float(g["rho_g"]), rng)
            n_B = n_gc - n_A
            iso_by_hap = {}
            for hap, n_h in (("A", n_A), ("B", n_B)):
                full = np.zeros((n_h.size, len(g["isoform_ids"])),
                                dtype=np.int64)
                for L in ct_mode["labels"]:
                    idx = idx_by_ct[L]
                    full[idx] = assign_isoforms(
                        n_h[idx], per_ct[L]["p_A" if hap == "A" else "p_B"],
                        c0, rng)
                iso_by_hap[hap] = full
        iso_ids = np.array(g["isoform_ids"], dtype=object)
        for hap, mat in iso_by_hap.items():
            # vectorized expansion (yuyu ①② advisory #3): np.repeat over nonzero
            # counts in row-major order — same molecule sequence as the old
            # per-molecule loop, ~22M-iteration Python triple loop avoided
            cell_idx, iso_idx = np.nonzero(mat)
            reps = mat[cell_idx, iso_idx].astype(np.int64)
            n_mol = int(reps.sum())
            if n_mol == 0:
                continue
            mol_cols["molecule_id"].extend(f"m{s_}" for s_ in range(serial, serial + n_mol))
            mol_cols["run"].extend([run] * n_mol)
            mol_cols["cell_barcode"].extend(np.repeat(barcodes[cell_idx], reps))
            mol_cols["hap"].extend([hap] * n_mol)
            mol_cols["gene_id"].extend([g["gene_id"]] * n_mol)
            mol_cols["isoform_id"].extend(np.repeat(iso_ids[iso_idx], reps))
            mol_cols["panel"].extend([g["panel"]] * n_mol)
            serial += n_mol
        if ct_mode is None:
            gene_run_rows.append(dict(
                gene_id=g["gene_id"], panel=g["panel"], run=run,
                alpha_run=alpha_run, effective_e=eff_e,
                effective_p_hapA=list(np.round(p_A, EFFECTIVE_ROUND)),
                effective_p_hapB=list(np.round(p_B, EFFECTIVE_ROUND)),
                effective_structural_unphasable_frac_A=structural_unphasable_frac(p_A, covers),
                effective_structural_unphasable_frac_B=structural_unphasable_frac(p_B, covers),
                **astu_arm_columns(g, run_cfg, p_A, p_B),
            ))
        else:
            # per-CT truth lives in the JSON dict columns; the scalar legacy
            # columns are None ON PURPOSE — an actv run has no single alpha or
            # effect, and a filled-in scalar would be a lie someone joins on.
            dumps = lambda d: json.dumps(d, sort_keys=True)
            gene_run_rows.append(dict(
                gene_id=g["gene_id"], panel=g["panel"], run=run,
                alpha_run=None, effective_e=None,
                effective_p_hapA=None, effective_p_hapB=None,
                effective_structural_unphasable_frac_A=None,
                effective_structural_unphasable_frac_B=None,
                effective_structural_unphasable_frac_A_by_ct=dumps(
                    {L: structural_unphasable_frac(per_ct[L]["p_A"], covers)
                     for L in per_ct}),
                effective_structural_unphasable_frac_B_by_ct=dumps(
                    {L: structural_unphasable_frac(per_ct[L]["p_B"], covers)
                     for L in per_ct}),
                s_g_astu=int(g["s_g_astu"]),
                **actv_gene_run_columns(ct_mode, per_ct),
            ))

    mol_df = pd.DataFrame(mol_cols)
    validate_columns(mol_df, "molecule_manifest")
    if out_dir is not None:
        os.makedirs(out_dir, exist_ok=True)
        cells.to_csv(os.path.join(out_dir, f"cell_manifest_{run}.csv"), index=False)
        write_table(mol_df, os.path.join(out_dir, f"molecule_manifest_{run}.parquet"))
    return cells, mol_df, gene_run_rows, serial


# Decimals the per-run effective vectors are stored at. Named because the null
# check has to compare against a baseline rounded the same way: S3 serializes
# p_g at 12 places, so comparing a 10-place vector to it fails for any gene
# whose proportions are not exact at 10 -- which is nearly all of them. That
# defect passed its own unit test because the fixture used [0.6, 0.4], values
# that survive rounding unchanged.
EFFECTIVE_ROUND = 10


def assert_null_runs_are_exact(cfg, gene_run_rows, gene_map):
    """A run declared `astu_effects: zero` must carry no effect at all.

    The manifest stores the vectors WITH the effect already injected, so a null
    run is null only because effective_vectors substitutes the baseline for
    them. If that substitution ever stopped happening, the run would still
    produce output, still look like a null run, and quietly contain real ASTU --
    and every method's true detections in it would be counted as false
    positives. That inverts the calibration rather than degrading it.

    This is the run-level half of acceptance check 13; the other half runs on
    the manifest (simulation/tools/check_paired_panels.py) and checks the
    injection maths instead. They catch different failures: one that the formula
    is right, one that this run actually applied it.
    """
    null_runs = {r for r, c in cfg["runs"].items() if c["astu_effects"] == "zero"}
    if not null_runs:
        return {}
    baseline = {(g["gene_id"], g["panel"]):
                np.round(np.asarray(g["p_g"], dtype=float), EFFECTIVE_ROUND)
                for g in gene_map}
    seen_keys = set()
    checked = 0
    for row in gene_run_rows:
        if row["run"] not in null_runs:
            continue
        key = (row["gene_id"], row["panel"])
        p_a = np.asarray(row["effective_p_hapA"], dtype=float)
        p_b = np.asarray(row["effective_p_hapB"], dtype=float)
        if float(row["effective_e"]) != 0.0:
            raise ValueError(f"{row['run']} {key}: effective_e="
                             f"{row['effective_e']}, expected exactly 0")
        if not np.array_equal(p_a, p_b):
            raise ValueError(f"{row['run']} {key}: haplotype vectors differ — "
                             f"the injected vectors leaked into a null run")
        if not np.array_equal(p_a, baseline[key]):
            raise ValueError(f"{row['run']} {key}: haplotype vector is not the "
                             f"baseline p_g")
        if (row["effective_structural_unphasable_frac_A"]
                != row["effective_structural_unphasable_frac_B"]):
            raise ValueError(f"{row['run']} {key}: unphasable fractions differ "
                             f"under a null effect")
        seen_keys.add((row["run"], key))
        checked += 1
    # A run that produced no rows at all would otherwise pass silently: the loop
    # simply never executes and the count comes back zero, which reads like
    # success.
    expected = len(null_runs) * len(gene_map)
    if checked != expected:
        raise ValueError(f"null-run check saw {checked} rows, expected "
                         f"{expected} ({len(null_runs)} null run(s) x "
                         f"{len(gene_map)} genes) -- rows are missing")
    return {"null_runs": sorted(null_runs), "rows_checked": checked,
            "rows_expected": expected}

def assert_actv_rows_match_design(cfg, gene_run_rows, gene_map):
    """The ACTV arm's I-A2 gate (contract v1-draft5 §2): every (gene, CT)'s
    realized parameters equal the recipe. ⛔ Identities, not outcomes (老板's
    A/B rule) — the same three checks the ASTU arm runs, per cell type:

      recipe columns == the config's dicts, exactly
      effective e per CT == s_g × recipe (0 recipe ⇒ vectors ARE the baseline,
          array_equal — an exact null, same reason tier_e's zero is exact)
      an INDEPENDENTLY re-solved delta agrees with the one recovered from the
          vectors actually built (I4's shape; 1e-9, the ASTU arm's number)

    Plus the 500/500 sign split per run (same ratified literal — the five runs
    share ONE draw with the ASTU arm's seed path, so the arms stay comparable).
    Molecule-level alpha is checked separately (assert_actv_molecules_...);
    molecule-level isoform composition rides on the SAME assign_isoforms path
    the ASTU arm's molecule gate already covers.
    """
    arm_runs = {r for r, c in cfg["runs"].items()
                if c.get("astu_effects") == "ct_e"}
    if not arm_runs:
        return {}
    base = {(g["gene_id"], g["panel"]): g for g in gene_map}
    checked = 0
    signs_by_run = {}
    for row in gene_run_rows:
        run = row["run"]
        if run not in arm_runs:
            continue
        key = (row["gene_id"], row["panel"])
        g = base[key]
        run_cfg = cfg["runs"][run]
        alpha_recipe = {str(k): float(v)
                        for k, v in run_cfg["alpha_A_by_ct"].items()}
        e_recipe = {str(k): float(v)
                    for k, v in run_cfg["astu_e_by_ct"].items()}
        if json.loads(row["alpha_by_ct"]) != alpha_recipe:
            raise ValueError(f"{run} {key}: alpha_by_ct "
                             f"{row['alpha_by_ct']} != recipe {alpha_recipe}")
        if json.loads(row["e_by_ct"]) != e_recipe:
            raise ValueError(f"{run} {key}: e_by_ct {row['e_by_ct']} != "
                             f"recipe {e_recipe}")
        eff = json.loads(row["effective_e_by_ct"])
        delta = json.loads(row["delta_solved_by_ct"])
        pA = json.loads(row["effective_p_hapA_by_ct"])
        pB = json.loads(row["effective_p_hapB_by_ct"])
        s = float(row["s_g_astu"])
        if s not in (-1.0, 1.0):
            # ⛔ validated BEFORE int() would coerce it: int(1.5) == 1 reads
            # like a legal sign, and 1000 zeros coerce to a passing "split"
            raise ValueError(f"{run} {key}: s_g_astu={row['s_g_astu']!r}, "
                             f"expected ±1")
        s = int(s)
        signs_by_run.setdefault(run, {})[row["gene_id"]] = s
        baseline = np.round(np.asarray(g["p_g"], dtype=float), EFFECTIVE_ROUND)
        for L, e_r in e_recipe.items():
            want = 0.0 if e_r == 0.0 else s * e_r
            if float(eff[L]) != want:
                raise ValueError(f"{run} {key} {L}: effective_e {eff[L]!r} != "
                                 f"s_g×recipe = {want!r} (exact)")
            a_L = np.asarray(pA[L], dtype=float)
            b_L = np.asarray(pB[L], dtype=float)
            if e_r == 0.0:
                if not (np.array_equal(a_L, b_L)
                        and np.array_equal(a_L, baseline)):
                    raise ValueError(f"{run} {key} {L}: a zero-recipe cell "
                                     f"type must carry the baseline p_g "
                                     f"exactly — injected vectors leaked in")
                if float(delta[L]) != 0.0:
                    raise ValueError(f"{run} {key} {L}: delta {delta[L]!r} "
                                     f"under a zero recipe")
                continue
            # the STORED vectors themselves must BE the injection's output —
            # reconstructed here from the baseline + recipe and compared
            # EXACTLY (both went through the same EFFECTIVE_ROUND). This is
            # whole-vector: a corrupted non-k* component, a NaN (array_equal
            # is False for NaN), or a k*-only fixup all red — the round-1 fix
            # checked only the k* ratio and trusted the rest (Codex round 2).
            w_A, w_B, _d = inject_effect_direction(
                np.asarray(g["p_g"], dtype=float), want,
                v=np.asarray(g["v_g"], dtype=float),
                k_star=int(g["k_star_index"]))
            if not (np.array_equal(a_L, np.round(w_A, EFFECTIVE_ROUND))
                    and np.array_equal(b_L, np.round(w_B, EFFECTIVE_ROUND))):
                raise ValueError(
                    f"{run} {key} {L}: the stored vectors are not the "
                    f"injection's output for e={want} — corrupted truth")
            d_ind = solve_delta_independently(
                np.asarray(g["p_g"], dtype=float), want,
                np.asarray(g["v_g"], dtype=float), int(g["k_star_index"]))
            if d_ind is None or not math.isfinite(float(d_ind)):
                raise ValueError(
                    f"{run} {key} {L}: the independent solver could not reach "
                    f"e={want} — ⛔ this is NOT a pass (see I4)")
            if abs(float(d_ind) - float(delta[L])) > 1e-9:
                raise ValueError(
                    f"{run} {key} {L}: independently solved delta {d_ind!r} "
                    f"!= the delta recovered from the built vectors "
                    f"{delta[L]!r}")
        checked += 1
    expected = len(arm_runs) * len(gene_map)
    if checked != expected:
        raise ValueError(f"actv row check saw {checked} rows, expected "
                         f"{expected} — rows are missing")
    for run, signs in sorted(signs_by_run.items()):
        pos = sum(1 for v in signs.values() if v == 1)
        neg = len(signs) - pos
        if (pos, neg) != (ASTU_SIGN_POSITIVE, ASTU_SIGN_NEGATIVE):
            raise ValueError(
                f"{run}: sign split {pos}/{neg}, expected "
                f"{ASTU_SIGN_POSITIVE}/{ASTU_SIGN_NEGATIVE} exactly — if the "
                f"gene count is not 1000, THAT is what changed; the literal is "
                f"ratified (SPEC v10 §1c), ⛔ not scaled")
    return {"actv_runs": sorted(arm_runs), "rows_checked": checked}


def assert_actv_molecules_match_design(run, run_cfg, mol_df, ct_mode,
                                       gene_run_rows, gene_map, c0):
    """I-A2's molecule half, both axes.

    ASE axis: per cell type, the realized hap-A share across the whole run
    sits on its recipe alpha (aggregate over all genes — millions of
    molecules, tight binomial band; the Beta jitter is mean-zero around each
    CT's alpha and only widens it slightly, hence the floor term).

    ASTU axis: per (cell type, hap), the k*-isoform mass across all genes
    sits on the recipes' stored vectors, conditioned on the realized per-gene
    hap counts. This exists because the hap-share check alone cannot see two
    cell types' VECTORS SWAPPED — the exact confusion this arm measures
    (Codex 2026-09-06)."""
    label_of = dict(zip(ct_mode["roster"]["Cell"],
                        ct_mode["roster"]["CellType"]))
    ct = mol_df["cell_barcode"].map(label_of)
    if ct.isna().any():
        raise ValueError(f"{run}: molecules from barcodes the roster does not "
                         f"know — I-A1 should have made this impossible")
    rows_by_key = {(r["gene_id"], r["panel"]): r for r in gene_run_rows
                   if r["run"] == run}
    # ⛔ every gene, not "every gene that happens to have a k*": a missing
    # k_star_index (or a generator bug that emits no molecules for a gene)
    # used to contribute neither observed nor expected mass and pass — and if
    # ALL genes dropped out, obs == exp == 0 was accepted (Codex round 2)
    no_k = [(g["gene_id"], g["panel"]) for g in gene_map
            if g.get("k_star_index") is None]
    if no_k:
        raise ValueError(f"{run}: {len(no_k)} gene(s) without k_star_index "
                         f"(e.g. {no_k[:3]}) — the ACTV arm needs the "
                         f"direction-carrying manifest for every gene")
    kstar = {(g["gene_id"], g["panel"]):
             (g["isoform_ids"][int(g["k_star_index"])], int(g["k_star_index"]))
             for g in gene_map}
    genes_seen = set()
    out = {}
    for L, alpha in sorted(ct_mode["alpha_by_ct"].items()):
        in_ct = (ct == L)
        n = int(in_ct.sum())
        if n == 0:
            raise ValueError(f"{run} {L}: no molecules for this cell type")
        frac = float((mol_df.loc[in_ct, "hap"] == "A").mean())
        tol = max(8.0 * math.sqrt(alpha * (1 - alpha) / n), 0.015)
        if abs(frac - alpha) > tol:
            raise ValueError(
                f"{run} {L}: realized hap-A share {frac:.4f} vs recipe alpha "
                f"{alpha} (|diff| > {tol:.4f} over {n} molecules) — the "
                f"per-cell alpha vector did not follow the roster")
        out[L] = {"n_molecules": n, "hapA_share": round(frac, 6),
                  "alpha_recipe": alpha}
        for hap, col in (("A", "effective_p_hapA_by_ct"),
                         ("B", "effective_p_hapB_by_ct")):
            sub = mol_df[in_ct & (mol_df["hap"] == hap)]
            gc_sizes = sub.groupby(["gene_id", "panel", "cell_barcode"],
                                   sort=False).size()
            n1 = gc_sizes.groupby(level=[0, 1]).sum()
            n2 = (gc_sizes ** 2).groupby(level=[0, 1]).sum()
            per_gene = sub.groupby(["gene_id", "panel"], sort=False)
            obs = exp = var = 0.0
            for key in n1.index:
                genes_seen.add(key)
                k_iso, k_idx = kstar[key]
                p = float(json.loads(rows_by_key[key][col])[L][k_idx])
                if not (math.isfinite(p) and 0.0 <= p <= 1.0):
                    # a NaN p would poison exp/var and the rejection
                    # comparison is False for NaN — a silent pass (Codex r2)
                    raise ValueError(f"{run} {key} {L} hap{hap}: stored "
                                     f"k*-probability {p!r} is not a "
                                     f"probability")
                obs += int((per_gene.get_group(key)["isoform_id"]
                            == k_iso).sum())
                exp += n1[key] * p
                # binomial + the Dirichlet layer's overdispersion: per cell,
                # π ~ Dirichlet(c0·p) puts Var(π_k) = p(1−p)/(c0+1), so the
                # total gains (Σn² − Σn)·p(1−p)/(c0+1) — without it the pure
                # binomial band false-reds at production depth
                var += (n1[key] * p * (1.0 - p)
                        + (n2[key] - n1[key]) * p * (1.0 - p) / (c0 + 1.0))
            if exp <= 0.0:
                raise ValueError(
                    f"{run} {L} hap{hap}: no expected k*-isoform mass at all "
                    f"— a vacuous pass is not a pass (Codex round 2)")
            # 8σ + a small floor for toy-sized fixtures. A coarse-corruption
            # tripwire, not a distributional test — a CT/hap vector swap moves
            # the mass by whole percentage points, far outside this band.
            if abs(obs - exp) > 8.0 * math.sqrt(max(var, 1.0)) + 5.0:
                raise ValueError(
                    f"{run} {L} hap{hap}: k*-isoform mass {obs:.0f} vs "
                    f"expected {exp:.1f} under the recipes' vectors — the "
                    f"per-CT isoform vectors did not follow the roster "
                    f"(swapped cell types or haps?)")
            out[L][f"kstar_mass_hap{hap}"] = {"obs": int(obs),
                                              "exp": round(exp, 1)}
    missing = {(g["gene_id"], g["panel"]) for g in gene_map} - genes_seen
    if missing:
        raise ValueError(
            f"{run}: {len(missing)} gene(s) emitted no molecules in any "
            f"(cell type, hap) slice (e.g. {sorted(missing)[:3]}) — a gene "
            f"the generator dropped would otherwise pass unexamined")
    return out


def astu_manifest_fingerprint(cfg, cfg_root):
    """Verify the reused ASE-arm manifest is the very file the contract names.

    ⇒ Invariant I1. 老板 2026-09-02 ratified reuse-by-construction: the three
    ASTU runs read the SAME file the ASE arm was built from, so there is no
    resampling step to get wrong. What is left to check is only that it IS that
    file -- and a fingerprint settles that, whereas an element-wise comparison
    would only be as good as the comparison code.

    ⛔ Absent or mismatching stops the run. A manifest that is not the delivered
    one silently makes the two arms incomparable, and nothing downstream would
    notice: every artifact would still say 1000 genes.
    """
    spec = cfg.get("astu_arm") or {}
    path, want = spec.get("manifest_path"), spec.get("manifest_md5")
    if not path or not want:
        raise ValueError(
            "astu_arm.manifest_path and astu_arm.manifest_md5 are both required "
            "for a tier_e run; ⛔ there is no default and no 'skip if absent'")
    resolved = path if os.path.isabs(path) else os.path.join(cfg_root, path)
    if not os.path.exists(resolved):
        raise ValueError(f"ASTU arm manifest not found: {resolved}")
    got = hashlib.md5(open(resolved, "rb").read()).hexdigest()
    if got != want:
        raise ValueError(
            f"ASTU arm manifest fingerprint mismatch\n  file: {resolved}\n  "
            f"want: {want}\n  got : {got}\n⛔ This is not the manifest the "
            f"contract names. Do NOT relax this and do NOT substitute a copy — "
            f"report it (contract §1).")
    return {"manifest_path": resolved, "manifest_md5": got}


def assert_astu_arm_matches_design(cfg, gene_run_rows, gene_map):
    """The ASTU arm's A-class gates. ⛔ Identities, not outcomes.

    老板 2026-09-02's A/B rule: a red meaning "the program did not do what we
    said" gates; "did this help" does not and is read off the finished run.

      I3   every gene's realized log2 ratio at k* equals s_g x this run's tier
      I4   an INDEPENDENTLY re-solved delta agrees with the production one
      I10  the effect sizes present are exactly {0, ±mid, ±high}
      I9   the rows carrying e == 0 are exactly the null run's

    ⚠️ I4 exists because the obvious form of it cannot fail: checking the
    production vectors against the production formula is an algebraic identity
    (snow 2026-09-02). The independent solve is the part that can go red.
    """
    arm_runs = {r for r, c in cfg["runs"].items()
                if c.get("astu_effects") == "tier_e"}
    if not arm_runs:
        return {}
    tiers = {r: float(cfg["runs"][r]["astu_e"]) for r in arm_runs}
    per_run, zero_rows = {}, {}
    for row in gene_run_rows:
        run = row["run"]
        if run not in arm_runs:
            continue
        key = (row["gene_id"], row["panel"])
        e = float(row["astu_e_target"])
        got = float(row["astu_e_achieved"])
        # I3 -- 1e-10, the same number the injector itself verifies to
        if abs(got - e) > 1e-10:
            raise ValueError(
                f"{run} {key}: realized effect {got!r} != requested {e!r} "
                f"(|diff| {abs(got - e):.3g} > 1e-10)")
        if abs(e) not in (0.0, tiers[run]):
            raise ValueError(
                f"{run} {key}: effect magnitude {abs(e)} is not this run's "
                f"tier {tiers[run]}")
        # I4 -- the independent solve against the delta RECOVERED from the
        # vectors actually built (astu_delta_built), ⛔ not against a stored
        # value production never wrote
        d_ind = row["astu_delta_independent"]
        if e != 0.0:
            if d_ind is None or not math.isfinite(float(d_ind)):
                raise ValueError(
                    f"{run} {key}: the independent solver could not reach "
                    f"e={e} — ⛔ this is NOT a pass; the tilt this gene needs is "
                    f"outside the bracket and must be judged by hand")
            if abs(float(d_ind) - float(row["astu_delta_built"])) > 1e-9:
                raise ValueError(
                    f"{run} {key}: independently solved delta {d_ind!r} != the "
                    f"delta recovered from the built vectors "
                    f"{row['astu_delta_built']!r} — the vectors were not built "
                    f"from the tilt this gene's (p, v, e) demand")
        st = per_run.setdefault(run, {"genes": 0, "negative": 0,
                                      "kstar_no_het_snv": 0, "max_e_err": 0.0})
        st["genes"] += 1
        st["negative"] += int(e < 0)
        st["kstar_no_het_snv"] += int(not row["astu_kstar_covers_het_snv"])
        st["max_e_err"] = max(st["max_e_err"], abs(got - e))
        zero_rows.setdefault(run, 0)
        zero_rows[run] += int(e == 0.0)
    # ⇒ The sign split is EXACT, and it is the same in all three runs.
    #   ⛔ Literal 500/500 per SPEC v10 §1c, ⛔ not read from config: a gate that
    #     reads its expectation from the thing it is checking cannot fail.
    by_run_sign = {}
    for row in gene_run_rows:
        if row["run"] in arm_runs:
            by_run_sign.setdefault(row["run"], {})[row["gene_id"]] = \
                int(row["s_g_astu"])
    for run, signs in sorted(by_run_sign.items()):
        bad = {g: v for g, v in signs.items() if v not in (-1, 1)}
        if bad:
            raise ValueError(f"{run}: s_g_astu outside {{-1,+1}}: "
                             f"{dict(list(bad.items())[:3])}")
        pos = sum(1 for v in signs.values() if v == 1)
        neg = len(signs) - pos
        if (pos, neg) != (ASTU_SIGN_POSITIVE, ASTU_SIGN_NEGATIVE):
            # ⚠️ The literal 500 quietly encodes "the gene set is 1000". Say so:
            # if the gene set legitimately changed, the right fix is a ratified
            # new literal, and the person reading this error should go check the
            # gene count first, ⛔ not the sign draw (snow 2026-09-02).
            raise ValueError(
                f"{run}: sign split is {pos}/{neg} over {pos + neg} genes, "
                f"expected {ASTU_SIGN_POSITIVE}/{ASTU_SIGN_NEGATIVE} exactly — "
                f"老板 2026-09-02: 「为啥不能 50/50 分」. ⛔ An approximate split "
                f"is what this replaces, so 'close enough' is not a pass. If the "
                f"GENE COUNT is not {ASTU_SIGN_POSITIVE + ASTU_SIGN_NEGATIVE}, "
                f"that is the thing that changed — the 500/500 literal is "
                f"ratified for the 1000-gene set (SPEC v10 §1c) and must be "
                f"re-ratified, ⛔ not scaled.")
    if len(by_run_sign) > 1:
        runs_sorted = sorted(by_run_sign)
        first = by_run_sign[runs_sorted[0]]
        for other in runs_sorted[1:]:
            if by_run_sign[other] != first:
                diff = [g for g in first
                        if first[g] != by_run_sign[other].get(g)][:3]
                raise ValueError(
                    f"{other} and {runs_sorted[0]} disagree on s_g_astu (e.g. "
                    f"{diff}) — ⛔ mid and high must be two strengths of ONE "
                    f"experiment, not two experiments")
    for run in sorted(arm_runs):
        seen = per_run.get(run, {}).get("genes", 0)
        if seen != len(gene_map):
            raise ValueError(f"ASTU arm check saw {seen} rows for run {run!r}, "
                             f"expected {len(gene_map)} — rows are missing")
        # I9: e == 0 exactly on the null run, nowhere else
        want_zero = len(gene_map) if tiers[run] == 0.0 else 0
        if zero_rows.get(run, 0) != want_zero:
            raise ValueError(
                f"{run}: {zero_rows.get(run, 0)} rows carry e == 0, expected "
                f"{want_zero} — ⛔ the injection side excludes no gene "
                f"(contract I9, yuyu 2026-09-02)")
    return {r: dict(st) for r, st in sorted(per_run.items())}


def assert_astu_molecules_match_design(run, run_cfg, mol_df, gene_run_rows,
                                       gene_map):
    """Invariants I4' and I13b — the ONLY gates that read the actual molecules.

    ⭐ SPEC v10 §7's rule: a gate's evidence must come from ANOTHER layer —
    either a written literal or the molecules actually produced. The design
    table cannot be both defendant and witness. Everything upstream of here
    checks the table against itself (to 1e-10, via a second solver); these two
    check the table against what was WRITTEN OUT, and they are the only ones
    that can catch "the table says one thing, the generator does another".

    ⛔ Raises — the run dies on red. 掌柜 2026-09-02: these wait for DATA, not
    for permission, so they live on the run path and stop the job, ⛔ not in a
    notebook someone remembers to open afterwards.

    I13b (SPEC 9a/9b, snow's α gate — α previously had NO gate at all):
      aggregate hapA share over ALL molecules in 0.5 ± 0.005, and the per-gene
      median in 0.50 ± 0.01. Aggregate, ⛔ not per-gene-with-a-CI: 1000 x 3
      per-gene tests expect 3 false reds per build, while the shallowest genes
      (29 molecules) cannot detect the error worth catching. At ~1M molecules
      the aggregate SD is 0.0005, so alpha left at 0.3 sits 397 SDs out —
      ⛔ cannot miss, cannot false-red (both numbers re-derived independently
      by yuyu; the binomial premise holds at this depth, rho amplification
      measured ≤ 1.054).

    I4' (SPEC 7b), as it stands after 老板 2026-09-08: per gene x hap, a
    molecule in an isoform whose RECORDED truth probability is exactly 0 is an
    immediate red (the generator draws zeros exactly — no tolerance applies).
    That is the whole of I4' now.

    ⛔ WITHDRAWN 2026-09-08 (老板, verbatim): 「你有真的p，multinomial一下，怎么能
    从别的distribution出来呢？」 → 「撤了检验行么？这不是改设计吧」 → 「撤，然后
    赶紧发车」. The chi-square goodness-of-fit that used to sit here compared
    the pooled isoform counts against the recorded vector with a p ≤ 1e-6 line.
    Statistically it could only ever go red by mistake: the molecules ARE
    multinomial draws from that vector, so the only thing it could catch was a
    wiring bug (sampling from one vector, recording another) — and for that a
    p-value is the wrong tool. It false-redded calib replica s3
    (ENSG00000095209 hap B, p=1.9e-14): two isoforms driven to p≈1e-5 by the
    strong tier were merged into a tail bucket expecting 0.017 molecules, one
    molecule landed there (a 1.7% event under the truth), and the chi-square
    approximation does not hold on such a cell. Under CORRECT generation the
    old gate expected ~0.34 reds per astu_high build (Monte Carlo, 2026-09-08),
    so one red per three replicates was the norm. The Rao-Scott design-effect
    correction added the same morning did not touch that (DEFF=1.0056 there)
    and went out with the test. ⛔ Do not reinstate a statistical test here; if
    a wiring check is wanted, redraw from the written truth table under the
    same seed and compare molecules exactly.
    """
    tier = float(run_cfg["astu_e"])
    truth = {(r["gene_id"], r["panel"]): r for r in gene_run_rows
             if r["run"] == run}
    iso_index = {(g["gene_id"], g["panel"]):
                 {iso: k for k, iso in enumerate(g["isoform_ids"])}
                 for g in gene_map}

    # ---- I13b -------------------------------------------------------------
    hap_a = (mol_df["hap"] == "A").to_numpy()
    n_total = len(mol_df)
    if n_total == 0:
        raise ValueError(f"{run}: no molecules at all — nothing to gate")
    share = float(hap_a.sum()) / n_total
    if not 0.495 <= share <= 0.505:
        raise ValueError(
            f"⛔ I13b RED — {run}: hapA share over all {n_total} molecules is "
            f"{share:.6f}, outside 0.5 ± 0.005. At this depth the SD is ~0.0005, "
            f"so this is not sampling noise: the alpha actually generated is "
            f"not the 0.5 the config claims. STOP; do not widen the band.")
    per_gene = mol_df.assign(_a=hap_a).groupby("gene_id")["_a"].mean()
    med = float(per_gene.median())
    if not 0.49 <= med <= 0.51:
        raise ValueError(
            f"⛔ I13b RED — {run}: per-gene hapA share median {med:.4f} outside "
            f"0.50 ± 0.01 while the aggregate passed — a subset of genes is "
            f"being split at a different alpha. STOP.")

    # ---- I4' (exact-zero rule only; see docstring for the withdrawn test) --
    checked = 0
    grouped = mol_df.groupby(["gene_id", "panel", "hap"])["isoform_id"] \
                    .value_counts()
    counts_by = {}
    for (gid, panel, hap, iso), n in grouped.items():
        counts_by.setdefault((gid, panel, hap), {})[iso] = int(n)
    for key, row in truth.items():
        order = iso_index[key]
        for hap, col in (("A", "effective_p_hapA"), ("B", "effective_p_hapB")):
            p_vec = np.asarray(row[col], dtype=float)
            got = np.zeros(len(order), dtype=float)
            for iso, n in counts_by.get((key[0], key[1], hap), {}).items():
                got[order[iso]] = n
            n = got.sum()
            if n == 0:
                continue                      # a hap can draw empty at low depth
            zero = p_vec <= 0
            if zero.any() and got[zero].any():
                bad = int(np.flatnonzero(zero & (got > 0))[0])
                raise ValueError(
                    f"⛔ I4' RED — {run} {key} hap {hap}: {int(got[bad])} "
                    f"molecule(s) in isoform index {bad}, whose truth "
                    f"probability is exactly 0. The generator draws zeros "
                    f"exactly, so this is not noise: the molecules were drawn "
                    f"from a different vector than the recorded truth. STOP.")
            checked += 1
    if checked == 0:
        raise ValueError(f"{run}: I4' checked 0 (gene, hap) cells — the gate "
                         f"did not run; this is NOT a pass")
    return {"hapA_share": round(share, 6), "per_gene_median": round(med, 4),
            "gene_hap_cells_checked": checked, "tier": tier}


def generate_all_runs(cfg, cfg_root, gene_map, out_dir, runs=None):
    """The selected runs off the ONE shared gene map (D8). Returns summary dict.

    `runs=None` keeps the historical behaviour (every configured run) — the ASE
    arm's path, unchanged. An explicit selection exists because of 2026-09-03:
    the first ASTU launch iterated the config and manufactured a10..dnull
    COPIES inside astu_v1/ — the same run name in two places, different
    directory, supposedly identical content, which is the exact same-name-
    different-origin failure the whole day was spent killing. 老板: 「老的四个
    为什么还要跑」— they ran only because iteration was the default, ⛔ not
    because anyone needed them.
    """
    selected = sorted(cfg["runs"]) if runs is None else sorted(runs)
    unknown = [r for r in selected if r not in cfg["runs"]]
    if unknown:
        raise ValueError(f"--runs names {unknown} not present in the config")
    serial = 0
    all_gene_run = []
    counts = {}
    molecule_checks = {}
    for run in selected:
        _, mol_df, gr_rows, serial = generate_run(cfg, cfg_root, run, gene_map,
                                                  out_dir, serial)
        all_gene_run.extend(gr_rows)
        counts[run] = len(mol_df)
        run_cfg = cfg["runs"][run]
        if run_cfg.get("astu_effects") == "tier_e":
            # I4' + I13b: on the run path, red kills the job (掌柜 2026-09-02:
            # they wait for data, not for permission)
            molecule_checks[run] = assert_astu_molecules_match_design(
                run, run_cfg, mol_df, gr_rows, gene_map)
        elif run_cfg.get("astu_effects") == "ct_e":
            molecule_checks[run] = assert_actv_molecules_match_design(
                run, run_cfg, mol_df,
                resolve_celltype_mode(cfg, cfg_root, run_cfg),
                gr_rows, gene_map, float(cfg["cell_noise"]["c0"]))
    sub = {**cfg, "runs": {r: cfg["runs"][r] for r in selected}}
    null_check = assert_null_runs_are_exact(sub, all_gene_run, gene_map)
    astu_check = assert_astu_arm_matches_design(sub, all_gene_run, gene_map)
    actv_check = assert_actv_rows_match_design(sub, all_gene_run, gene_map)
    gr_df = pd.DataFrame(all_gene_run)
    validate_columns(gr_df, "truth_gene_run_parameter")
    # the strictness the nullable alpha_run domain rule gave up (schemas.py):
    # a null alpha_run is legal ONLY on an actv row, and mandatory there
    is_actv = gr_df["run"].isin(ACTV_ARM_RUNS)
    if gr_df.loc[~is_actv, "alpha_run"].isna().any():
        raise ValueError("null alpha_run on a non-actv row — the per-run "
                         "scalar is that arm's truth and must be filled")
    if is_actv.any() and gr_df.loc[is_actv, "alpha_run"].notna().any():
        raise ValueError("scalar alpha_run on an actv row — its truth is "
                         "alpha_by_ct; a filled scalar is a lie someone joins on")
    if out_dir is not None:
        gr_df.to_csv(os.path.join(out_dir, "truth_gene_run_parameter.csv"), index=False)
    return {"molecules_per_run": counts, "gene_run_rows": len(gr_df),
            "null_run_check": null_check, "astu_arm_check": astu_check,
            "actv_arm_check": actv_check,
            "astu_molecule_checks": molecule_checks}


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--config", required=True)
    p.add_argument("--gene-map", required=True,
                   help="gene_manifest.csv from S3 (schema §3)")
    p.add_argument("--out-dir", required=True)
    p.add_argument("--runs", default=None,
                   help="comma-separated subset of configured runs to build. "
                        "⛔ REQUIRED for an ASTU build, and must then be exactly "
                        "the three astu_* runs — see the gate below.")
    args = p.parse_args(argv)

    cfg = load_config(args.config)
    # relative calibration paths resolve against the REPO ROOT (parent of the
    # simulation package) — stable regardless of where the config file lives
    cfg_root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    import json
    gm = pd.read_csv(args.gene_map)
    validate_columns(gm, "gene_manifest")
    # The column validator passes a file that is two manifests concatenated:
    # every panel value is legal and (gene_id, panel) stays unique. S03 checks
    # the shape when it writes, but the file crosses a disk boundary before it
    # gets here, and this is the stage that would then simulate three copies of
    # those genes and fold all three into the depth calibration -- wrong totals,
    # wrong scaling factor, no error (Codex 2026-08-30). A check that only runs
    # on the producing side does not protect the consuming one.
    assert_arm_shape(gm)
    gene_map = []
    for _, r in gm.iterrows():
        iso = json.loads(r["isoform_set"])
        n_sim_raw = r.get("n_g_sim")
        if not pd.isna(n_sim_raw) and float(n_sim_raw) != int(float(n_sim_raw)):
            raise ValueError(f"gene {r['gene_id']}: fractional n_g_sim={n_sim_raw} "
                             "in input manifest — integrality required (CR3 N5)")
        gene_map.append(dict(
            gene_id=r["gene_id"], panel=r["panel"],
            isoform_ids=[x["id"] for x in iso],
            covers_mask=[int(x["covers_het_snv"]) for x in iso],
            p_g=json.loads(r["p_g"]), p_hapA=json.loads(r["p_hapA"]),
            p_hapB=json.loads(r["p_hapB"]), assigned_e=r["assigned_e"],
            rho_g=r["rho_g"], n_g_real=float(r["n_g_real"]),
            # ⇒ Carried for the ASTU arm, which re-injects from the baseline
            # under its own effect size. The ASE arm ignores them (it consumes
            # p_hapA/p_hapB directly), so no ASE behaviour changes.
            # k_star is stored as an isoform ID; the injector wants its POSITION.
            s_g=r.get("s_g"), v_g=json.loads(r["v_g"]) if "v_g" in r else None,
            k_star_index=([x["id"] for x in iso].index(r["k_star"])
                          if "k_star" in r and r["k_star"] in
                          [x["id"] for x in iso] else None),
            k_star_covers_het_snv=bool(r.get("k_star_covers_het_snv", False)),
            n_g_sim=None if pd.isna(n_sim_raw) else int(n_sim_raw)))

    # ⇒ The ASTU arm's two entry gates, BEFORE anything is generated: the
    # version ring (I12) and the reused manifest's fingerprint (I1). Both are
    # cheap and both fail early — an arm that is going to be rejected should be
    # rejected before it writes a single molecule.
    astu_prov = {}
    if any(c.get("astu_effects") == "tier_e" for c in cfg["runs"].values()):
        assert_version_ring()
        # ⇒ Invariant I16. 老板 2026-09-02: 「最好 output 加上 astu」 — the run
        # names already carry it (astu_null/...), so every per-run artifact
        # does; the DIRECTORY is the one output name the run names cannot
        # reach, so it is gated here. ⛔ Never rely on which directory a file
        # sits in: paths get copied and pasted into other scripts; the name
        # travels with the file.
        if "astu" not in os.path.basename(os.path.normpath(args.out_dir)).lower():
            raise SystemExit(
                f"⛔ I16 — the ASTU arm's output directory must carry 'astu' in "
                f"its name, got {args.out_dir!r}. Rename the target; ⛔ do not "
                f"drop the rule — an unlabelled ASTU directory is one copy-paste "
                f"away from being read as the ASE arm.")
        # ⇒ Invariant I18 (掌柜 2026-09-03, after the first launch had to be
        # scancelled at minute one): an ASTU build must SELECT its three runs
        # explicitly — iterating the config would also manufacture a10..dnull
        # copies inside the astu tree. "Only launch three downstream" is a
        # thing someone remembers; this is a thing that refuses. 掌柜: 「这条
        # 比『记得别跑』硬」. The four ASE runs STAY in the config (the
        # two-configs-differ-only-in test depends on them); configured ≠ built.
        from simulation.common.config import ASTU_ARM_RUNS
        want = sorted(ASTU_ARM_RUNS)
        got = sorted(args.runs.split(",")) if args.runs else None
        if got != want:
            raise SystemExit(
                f"⛔ I18 — an ASTU build must pass --runs with exactly "
                f"{','.join(want)} (got {args.runs!r}). ⇒ Without the explicit "
                f"selection s04 would ALSO build the four ASE runs into this "
                f"tree — the same run names in a second place, which is the "
                f"failure that forced scancel 20368478. The ASE names stay in "
                f"the config on purpose; configured is not built.")
        astu_prov = astu_manifest_fingerprint(cfg, cfg_root)
        signs = draw_astu_signs([g["gene_id"] for g in gene_map],
                                cfg["meta"]["master_seed"])
        for g in gene_map:
            g["s_g_astu"] = signs[g["gene_id"]]
        astu_prov["sign_split"] = {
            "positive": sum(1 for v in signs.values() if v == 1),
            "negative": sum(1 for v in signs.values() if v == -1),
            "seed_path": "s4/astu/signs",
        }

    # ⇒ The ASE alpha-scan tiers get the SAME entry gate as the other arms, for
    # the same reason (I18): a config that merely CONTAINS a20/a40 must not be
    # allowed to rebuild the four ASE runs beside them. Those four are already
    # built and are pinned by a golden test; rebuilding them into a scan tree
    # would put the same run names in a second place — the failure that forced
    # scancel 20368478. Configured is not built.
    from simulation.common.config import ASE_SCAN_RUNS as _SCAN
    if set(_SCAN) <= set(cfg["runs"]):
        want = sorted(_SCAN)
        got = sorted(args.runs.split(",")) if args.runs else None
        if got != want:
            raise SystemExit(
                f"⛔ I18-scan — a build from the ASE alpha-scan config must pass "
                f"--runs with exactly {','.join(want)} (got {args.runs!r}). The "
                f"four ASE runs stay in that file so the scan tiers are provably "
                f"the same design, ⛔ not so they can be rebuilt: they already "
                f"exist and a golden test pins them.")

    # ⇒ The ACTV arm's entry gates — the ASTU arm's four, one per failure the
    # ASTU launches actually hit, applied to this arm's five runs.
    if any(c.get("astu_effects") == "ct_e" for c in cfg["runs"].values()):
        from simulation.common.version_stamp import (
            ACTV_CONTRACT_PATH, ACTV_DESIGN_PATH, ACTV_IMPLEMENTS_DESIGN,
            ACTV_IMPLEMENTS_SPEC)
        assert_version_ring(contract_path=ACTV_CONTRACT_PATH,
                            design_path=ACTV_DESIGN_PATH,
                            implements_spec=ACTV_IMPLEMENTS_SPEC,
                            implements_design=ACTV_IMPLEMENTS_DESIGN)
        if "actv" not in os.path.basename(os.path.normpath(args.out_dir)).lower():
            raise SystemExit(
                f"⛔ I16-actv — the ACTV arm's output directory must carry "
                f"'actv' in its name, got {args.out_dir!r} (identity in the "
                f"name, 老板 9-02 铁律; the run names already carry it, the "
                f"directory is the one output name they cannot reach)")
        want = sorted(ACTV_ARM_RUNS)
        got = sorted(args.runs.split(",")) if args.runs else None
        if got != want:
            raise SystemExit(
                f"⛔ I18-actv — an ACTV build must pass --runs with exactly "
                f"{','.join(want)} (got {args.runs!r}): without the explicit "
                f"selection s04 would ALSO rebuild the four ASE runs into this "
                f"tree — and dnull is REUSED by this arm (「纯null…就变成一组」), "
                f"never rebuilt. Configured is not built.")
        astu_prov = astu_manifest_fingerprint(cfg, cfg_root)
        # ⇒ SAME seed path as the ASTU arm, on purpose: keyed on the sorted
        # gene list, so the two arms give every gene the SAME direction and
        # stay one experiment family, not two.
        signs = draw_astu_signs([g["gene_id"] for g in gene_map],
                                cfg["meta"]["master_seed"])
        for g in gene_map:
            g["s_g_astu"] = signs[g["gene_id"]]
        astu_prov["sign_split"] = {
            "positive": sum(1 for v in signs.values() if v == 1),
            "negative": sum(1 for v in signs.values() if v == -1),
            "seed_path": "s4/astu/signs",
        }

    # S4(b): scaling happens HERE, in the production path (Codex-CR B1)
    s, scaling_summary = apply_depth_scaling(cfg, gene_map)
    gm_final = gm.copy()
    gm_final["n_g_sim"] = [g["n_g_sim"] for g in gene_map]
    # final-boundary contract check (Codex-CR2 SF4): fully-filled, integral totals
    validate_columns(gm_final, "gene_manifest")
    if gm_final["n_g_sim"].isna().any():
        raise ValueError("gene_manifest_final: n_g_sim must be fully filled at S4")
    if not (gm_final["n_g_sim"].astype(float) ==
            gm_final["n_g_sim"].astype(int)).all():
        raise ValueError("gene_manifest_final: n_g_sim must be integral")
    os.makedirs(args.out_dir, exist_ok=True)
    gm_final.to_csv(os.path.join(args.out_dir, "gene_manifest_final.csv"), index=False)

    summary = generate_all_runs(cfg, cfg_root, gene_map, args.out_dir,
                                runs=args.runs.split(",") if args.runs else None)
    write_provenance(
        args.out_dir, "s04", config_hash(cfg),
        seeds={"scheme": "s4/<run>/{cells,gene/<gene_id>}"},
        extra={**summary, "depth_scaling": scaling_summary,
               "astu_arm_inputs": astu_prov,
               "inputs": {"gene_map": file_fingerprint(args.gene_map),
                           "lc_files": [file_fingerprint(
                               p if os.path.isabs(p) else os.path.join(cfg_root, p))
                               for p in cfg["cell_noise"]["lc_empirical_files"]]}})
    print(f"[s04] s={s:.6g} {summary}")


if __name__ == "__main__":
    sys.exit(main())
