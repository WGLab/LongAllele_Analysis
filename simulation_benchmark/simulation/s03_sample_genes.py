"""S3 (second half) — quota sampling + per-gene assignments + logit injection
→ the ONE shared gene_manifest.csv (D8; ROADMAP S3).

Consumes the s03_precompute output plus 师兄's two pre-work deliverables:
  --isoform-counts  CSV/TSV: gene_id, isoform_id, count
                    (bulk-aggregated SCOTCH known-isoform counts from HG005 cDNA,
                     annotation-only run — the p_g source, snow P2#9)
  --depth-table     CSV/TSV: gene_id, n_reads (per-gene cDNA totals, eq 1 source);
                    optional — defaults to summing --isoform-counts per gene.

TWO KNOBS, both REQUIRED and both without a default (老板 2026-08-30 asked for
the natural arm as a knob rather than a replacement: 「我觉得不需要删。可以加
argument，if panel=r 这种」):
  panels.mode     paired  -> two rows per gene, F and P
                  natural -> one row per gene, R: the real composition copied,
                             nothing zeroed and nothing scaled
  genes.sampling  stratified | random

Pipeline (all RNG via the seed-42 hierarchy, deterministic):
 1. Re-check eligibility on EXPRESSED isoforms (count>0): precompute flags used
    annotation isoforms, and an isoform nobody expresses cannot play any role.
    WHICH criterion applies depends on `panels.mode`:
      paired  -- the gene must yield BOTH versions: >=2 expressed covering AND
                 >=2 expressed uncovered isoforms (§4 F1). A one-member block
                 has no internal composition, so the question Panel-P poses does
                 not exist for that gene.
      natural -- >=2 exonic het SNVs and >=2 expressed isoforms. The natural arm
                 manufactures no covering/uncovered split, so it asserts nothing
                 about one. 老板 2026-08-30: 「是啥就是啥」.
 2. Candidate floor: n_g_real >= genes.min_reads_floor (design §3, 20).
 3. Depth strata: terciles of n_g_real over the CANDIDATE pool (after the
    pairing criteria and the reads floor, not over all of HG005 — see
    sample_genes). n_g_real is the gene's OWN real count: design eq 1 says
    n_g ~ Empirical(real per-gene counts), and own-gene counts ARE that
    empirical draw, which keeps the depth strata coherent with sim depth.
 4. ONE stratified sample over (snv_density × depth) cells with per-cell floor
    panels.min_per_stratum, remainder proportional to cell sizes. Every sampled
    gene gets both an F and a P row (§4 F1) -- the disjoint two-panel sampling
    this replaces let panel membership correlate with SNV density, so cross-panel
    differences carried a gene-composition effect the comparison was meant to
    isolate away.
 5. Per sampled gene, drawn ONCE and shared by both versions: e tier from
    astu.tier_fractions (+ random sign), rho ~ HalfNormal(sigma) (resampled if
    >=1, counted), and t ~ U(panels.unphasable_frac_uniform) — the assigned
    baseline unphasable mass. Then per version: chosen isoform set (F:
    covering-only; P: all expressed), p_g from counts, block-scaled to t for P,
    logit injection across ALL isoforms (exact es == assigned_e), realized
    unphasable fractions per hap.
 6. gene_manifest.csv (schema-validated; n_g_sim left null for S4) +
    sampling_ledger.csv funnel + provenance.

Acceptance checks for the paired invariants: simulation/tools/check_paired_panels.py.
"""

import argparse
import json
import os
import sys

import numpy as np
import pandas as pd

from simulation.common.config import load_config, config_hash
from simulation.common.provenance import write_provenance, file_fingerprint
from simulation.common.rng import child_rng
from simulation.common.schemas import assert_arm_shape, validate_columns
from simulation.s04_generate_truth_manifest import (inject_effect_direction,
                                                    draw_direction_vector)


def natural_markers(flags, counts_by_iso, min_frac):
    """The markers a gene actually offers: the UNION of the SNVs carried by its
    well-expressed isoforms.

    老板 2026-08-30: 「大于等于两个 snv 不是在 annotation 上找。是 expr isoform」
    /「如果就只存在 rarely exp isoform 上没用。isoform 至少 10%」.

    Two separate corrections to the old criterion, and both matter on their own:
      * counted on EXPRESSED isoforms, not on the annotation -- a marker on an
        isoform this sample does not transcribe cannot phase any read;
      * only on isoforms carrying at least `min_frac` of the gene -- a marker on
        an isoform at 1% is technically reachable and practically never read.

    Returns (n_markers, n_qualifying_isoforms, exact). `exact` is False when the
    precompute predates snv_ids: counts cannot be unioned, since two isoforms
    each carrying "1" may carry the SAME one, so the fallback is the per-isoform
    maximum -- a LOWER bound. Reported rather than hidden: an approximate gate
    that does not say it is approximate is worse than none.
    """
    tot = sum(counts_by_iso.get(f["id"], 0.0) for f in flags)
    if tot <= 0:
        return 0, 0, True
    q = [f for f in flags
         if counts_by_iso.get(f["id"], 0.0) / tot >= min_frac]
    if not q:
        return 0, 0, True
    if all("snv_ids" in f for f in q):
        union = set()
        for f in q:
            union |= set(f["snv_ids"])
        return len(union), len(q), True
    return max((f["n_snv"] for f in q), default=0), len(q), False


def recheck_eligibility(precompute_df, counts_df, min_isoform_frac=0.10,
                        min_markers=2):
    """Join precompute isoform flags with expression; return per-gene dict rows
    with expressed covering/uncovered isoform lists (+ counts)."""
    counts = {(r.gene_id, r.isoform_id): r.count
              for r in counts_df.itertuples(index=False)}
    rows, n_approx = [], 0
    for r in precompute_df.itertuples(index=False):
        flags = json.loads(r.isoform_flags)
        by_iso = {f["id"]: float(counts.get((r.gene_id, f["id"]), 0.0))
                  for f in flags}
        n_mark, n_qual, exact = natural_markers(flags, by_iso, min_isoform_frac)
        n_approx += (not exact)
        cov, unc = [], []
        for f in flags:
            c = counts.get((r.gene_id, f["id"]), 0)
            # `NaN <= 0` is False, so a NaN count would sail through this filter,
            # make cnts.sum() NaN and turn the whole composition into NaNs --
            # a wrong number rather than an error (Codex 2026-08-30).
            if not np.isfinite(c):
                raise ValueError(f"{r.gene_id}/{f['id']}: count is {c!r}; a "
                                 f"non-finite count silently becomes a NaN "
                                 f"composition rather than a rejected gene")
            if c <= 0:
                continue
            (cov if f["covers_het_snv"] else unc).append((f["id"], float(c)))
        rows.append(dict(gene_id=r.gene_id, chrom=r.chrom,
                         stratum_snv=r.snv_density_stratum,
                         n_exonic_het_snv=r.n_exonic_het_snv,
                         covering=cov, uncovered=unc,
                         # design §4 F1: ONE gene set, both versions
                         # constructible. Both bounds are existence conditions,
                         # not sampling preferences, and they mirror each other:
                         # with one covering isoform the F version collapses and
                         # the ASTU effect has nowhere to live; with one
                         # uncovered isoform the hidden part of the P version is
                         # a single scalar mass with no internal shape, and the
                         # question Panel-P asks -- can a method stay honest when
                         # the unseen composition differs by haplotype -- does not
                         # exist for that gene. Neither failure raises anything.
                         paired_eligible=len(cov) >= 2 and len(unc) >= 2,
                         # The natural arm asserts nothing about the covering /
                         # uncovered split -- it does not manufacture one -- so
                         # its criterion is about the gene: it HAS markers, and
                         # it has enough isoforms for an ASTU effect to live on.
                         # 老板 2026-08-30: 「实际上就不需要人为构造 isoform 了。
                         # 是啥就是啥。」
                         # Counted on EXPRESSED isoforms carrying at least
                         # genes.min_isoform_expr_frac of the gene, so the two
                         # ways a marker can be useless -- sitting on an isoform
                         # nobody transcribes, or on one transcribed at 1% --
                         # are both excluded at the gate rather than surfacing
                         # later as genes that no read length can phase.
                         n_markers_on_expressed=n_mark,
                         n_isoforms_above_frac=n_qual,
                         natural_eligible=(n_mark >= min_markers
                                            and len(cov) + len(unc) >= 2)))
    if n_approx:
        print(f"[s03-sample] WARNING: {n_approx} gene(s) have no snv_ids in the "
              f"precompute, so their marker count is a LOWER bound (the union "
              f"of two isoforms' markers cannot be computed from counts). "
              f"Re-run s03_precompute to make the gate exact.")
    return rows


def stratified_quota_sample(pool_df, quota, floor, rng, report=None):
    """Sample `quota` genes from pool_df over (stratum_snv × stratum_depth) cells:
    per-cell floor first (capped by cell size), remainder proportional to
    remaining cell sizes. Deterministic under rng. Returns sampled gene_ids.

    `report`, if given, is filled with the cells whose supply was smaller than
    the floor. That capping is silent otherwise: a thin cell simply contributes
    fewer genes and the run completes, so the stratum that most needed coverage
    is the one that quietly gets least. Low depth is exactly where phasing and
    testing are hardest, so an under-filled low-depth cell would weaken the
    comparison in the direction that flatters us.
    """
    cells = list(pool_df.groupby(["stratum_snv", "stratum_depth"]))
    if report is not None:
        # A cell with zero supply does not appear in groupby at all, so
        # reporting only the cells that showed up would make the emptiest
        # stratum the one nothing is said about. Enumerate what was expected.
        present = {k for k, _ in cells}
        for snv in sorted(pool_df["stratum_snv"].unique()):
            for dep in sorted(pool_df["stratum_depth"].unique()):
                if (snv, dep) not in present:
                    report[(snv, dep)] = {"supply": 0, "floor": floor}
    take = {}
    for key, sub in cells:
        take[key] = min(floor, len(sub))
        if report is not None and len(sub) < floor:
            report[key] = {"supply": len(sub), "floor": floor}
    remaining = quota - sum(take.values())
    if remaining > 0:
        rem_sizes = {k: len(sub) - take[k] for k, sub in cells}
        total_rem = sum(rem_sizes.values())
        if total_rem > 0:
            for k, sub in cells:
                extra = int(round(remaining * rem_sizes[k] / total_rem))
                take[k] = min(len(sub), take[k] + extra)
    chosen = []
    for key, sub in cells:
        ids = sub["gene_id"].to_numpy()
        idx = rng.choice(len(ids), size=min(take[key], len(ids)), replace=False)
        chosen.extend(ids[i] for i in sorted(idx))
    # trim overshoot from rounding, deterministically
    if len(chosen) > quota:
        keep = rng.choice(len(chosen), size=quota, replace=False)
        chosen = [chosen[i] for i in sorted(keep)]
    return chosen


def random_sample(pool_df, quota, rng):
    """Uniform sample without replacement. Deliberately NOT a degenerate case of
    the stratified sampler: that one lays down a per-cell floor and would still
    equalise the strata, which is the very thing this mode exists to avoid.

    The eligibility filters upstream (>=2 markers, reads floor, top-expression
    exclusion) still shape the pool -- "random" means no further preference is
    applied, not that the pool is unfiltered, and the ledger records each filter
    so a reader can see what the sample is random OVER (2026-08-30: the sampled
    median SNV/gene came out below the pool's, and it took a day to trace that to
    the equal-quota design rather than to a loss of SNVs).
    """
    ids = sorted(pool_df["gene_id"])
    if quota > len(ids):
        raise ValueError(f"quota {quota} exceeds the pool ({len(ids)} genes); "
                         f"drawing everything and calling it a sample would "
                         f"hide that the pool was the binding constraint")
    idx = rng.choice(len(ids), size=quota, replace=False)
    return [ids[i] for i in sorted(idx)]


def block_scale(p, covers, t):
    """Scale the covering block to 1-t and the uncovered block to t, keeping the
    real proportions inside each block (design §4 F2 step 2)."""
    out = np.empty_like(p)
    out[covers] = p[covers] / p[covers].sum() * (1.0 - t)
    out[~covers] = p[~covers] / p[~covers].sum() * t
    return out


def draw_rho(rng, sigma, counters):
    while True:
        rho = abs(rng.normal(0.0, sigma))
        if rho < 1.0:
            return float(rho)
        counters["rho_ge1_resampled"] += 1     # astronomically rare at σ=0.035


def draw_shared_assignments(g, cfg, rng, counters):
    """The per-gene quantities BOTH versions must carry identically (§4 F7 #2).

    Drawn once per gene, before either version is built. Drawing them inside
    build_manifest_row -- as the unpaired design did -- gives the two versions
    different effects and silently breaks the pairing the whole design rests on.
    """
    tiers = cfg["astu"]["effect_tiers"]
    fracs = np.asarray(cfg["astu"]["tier_fractions"], dtype=float)
    tier = float(tiers[rng.choice(len(tiers), p=fracs / fracs.sum())])
    sign = int(rng.choice([-1, 1])) if (tier > 0 and
                                        cfg["astu"]["sign_randomization"]) else 1
    # ORDER MATTERS and it is not cosmetic: rho is drawn before t, because that
    # is the order the paired arm has always drawn them in. Computing t first --
    # which reads more naturally -- shifts every subsequent draw and changes the
    # paired arm's output for the same seed. The knob must not disturb the arm it
    # was added beside (caught by test_t_is_not_drawn_at_all_in_the_natural_arm).
    rho = draw_rho(rng, float(cfg["cell_noise"]["rho_halfnormal_sigma"]), counters)
    # t is the assigned unphasable mass of Panel-P's baseline. The natural arm
    # does not assign one -- unphasability is observed there, not set -- so it is
    # NaN rather than the paired arm's number carried over under a different
    # meaning. Not drawn and discarded either: that would consume a value from
    # this gene's stream and leave the two modes disagreeing gene by gene on
    # everything drawn afterwards, for a quantity one of them does not have.
    if cfg["panels"]["mode"] == "natural":
        t = float("nan")
    else:
        lo, hi = cfg["panels"]["unphasable_frac_uniform"]
        t = float(rng.uniform(float(lo), float(hi)))
    return dict(
        assigned_e=sign * tier, s_g=sign,
        rho_g=rho,
        # t: the assigned unphasable mass of the P version's BASELINE (§4 F4).
        # It is NOT a constraint on the realized fractions -- the effect moves
        # mass across the block boundary and is meant to (that movement is the
        # MNAR the panel exists to test). Anything that renormalizes frac back
        # onto t would erase it.
        t_assigned=t)


def build_manifest_row(g, panel, shared, cfg, rng):
    """One version of one gene. `shared` comes from draw_shared_assignments;
    `rng` is this version's own stream, for the isoform-indexed draws that
    cannot be shared (the two versions hold different isoform sets)."""
    if panel == "F":
        chosen = list(g["covering"])                    # covering only (D11)
    else:
        # P and R hold the same isoforms -- every expressed one. What differs is
        # what happens to their proportions below: P block-scales to an assigned
        # unphasable mass, R does not touch them.
        chosen = list(g["covering"]) + list(g["uncovered"])
    ids = [i for i, _ in chosen]
    cnts = np.array([c for _, c in chosen], dtype=float)
    covers = np.array([i < len(g["covering"]) for i in range(len(chosen))])

    # §4 F2 step 1-2: real composition, then block-scale to the assigned t.
    # Ratios WITHIN each block stay real -- t is the only manufactured number,
    # and this is also what makes the F version equal to the P baseline
    # restricted to covering isoforms (check #8).
    p_g = cnts / cnts.sum()
    t_assigned = float(shared["t_assigned"])
    if panel == "P":
        p_g = block_scale(p_g, covers, t_assigned)
    elif panel == "R":
        # Nothing. Written as a branch rather than left to fall through, because
        # "R happens to skip the scaling" and "R is defined as the unscaled
        # composition" read the same in a diff and only one survives someone
        # reordering this function (老板 2026-08-30: 「是啥就是啥」).
        pass
    # The F version carries the same t on its row even though it has no
    # uncovered isoforms to place it on: t is a per-GENE design factor, and
    # zeroing it here would make the two rows disagree on a shared truth and
    # send acceptance check #2 chasing a difference that is not one. F's
    # realized unphasable fraction is 0 by construction -- that is check #3.

    # §4 F2 step 3 / §2.4: k* = argmax of the baseline AFTER block scaling
    # (the step order in F2 pins which baseline this is), and the effect spans
    # ALL isoforms including the uncovered block -- see F3. Restricting it to
    # the covering block would let phasable reads carry the whole effect, i.e.
    # would build the assumption we are trying to falsify into the generator.
    assigned_e = shared["assigned_e"]
    # k* = argmax of the baseline the effect is applied to. For F and P that is
    # AFTER block scaling (the F2 step order pins it); for R no scaling happened,
    # so the same expression is the argmax of the real counts, which is what 老板
    # ruled it should be. Same line, and under R it is the real-counts argmax
    # only because nothing moved -- if a scaling step is ever added to R this
    # must be revisited rather than inherited.
    k_star = int(np.argmax(p_g))
    # Drawn per version: v is indexed by isoform and anchored on k*, and the
    # two versions share neither (老板 8-29: the panels are paired on gene and
    # gene expression, not on isoform-level quantities -- the isoform sets
    # differ by construction, so requiring a match is over-constraining).
    # blocks=False for R: the covering/uncovered split is an observation there,
    # not a partition the design hides one side of, so the two-members-per-block
    # rule would reject genes for failing a condition that arm never asserts.
    v_g = draw_direction_vector(rng, covers, k_star, blocks=(panel != "R"))
    if assigned_e == 0:
        p_a, p_b, delta = p_g.copy(), p_g.copy(), 0.0
    else:
        p_a, p_b, delta = inject_effect_direction(p_g, assigned_e, v=v_g,
                                                  k_star=k_star)

    # What the effect looks like to a method that only sees phasable reads:
    # the same log2 ratio, on the covering block renormalized. Anchored on the
    # covering block's own dominant isoform, which coincides with k* whenever k*
    # is covering and stays defined when it is not. This is the target a Panel-P
    # bias curve has to be scored against -- e_g itself is anchored on an
    # isoform that may be invisible, so scoring against it charges every method
    # for a gap none of them created.
    if covers.any():
        v_a = p_a[covers] / p_a[covers].sum()
        v_b = p_b[covers] / p_b[covers].sum()
        k_ph = int(np.argmax(p_g[covers]))
        e_g_ph = float(np.log2(v_a[k_ph] / v_b[k_ph]))
    else:
        # Reachable only under R, where a gene can carry markers without any
        # EXPRESSED isoform holding one. NaN, not 0.0: zero is a legitimate
        # effect size and would enter the tables as a measured null.
        e_g_ph = float("nan")

    unc = ~covers
    return dict(
        gene_id=g["gene_id"], panel=panel, stratum_snv=g["stratum_snv"],
        stratum_depth=g["stratum_depth"], K_g=len(chosen),
        isoform_set=json.dumps([{"id": i, "covers_het_snv": int(c),
                                  "p": round(float(p), 12)}
                                 for i, c, p in zip(ids, covers, p_g)]),
        # 12 places, not 8: the solver realizes the effect to ~1e-13, and
        # rounding at 8 both discards that and can send a proportion below
        # 5e-9 to exactly zero -- which the next injection would reject as a
        # non-positive baseline.
        p_g=json.dumps([round(float(x), 12) for x in p_g]),
        assigned_e=assigned_e, s_g=shared["s_g"], delta_g=delta,
        p_hapA=json.dumps([round(float(x), 12) for x in p_a]),
        p_hapB=json.dumps([round(float(x), 12) for x in p_b]),
        rho_g=shared["rho_g"],
        t_assigned=round(t_assigned, 12),
        v_g=json.dumps([round(float(x), 12) for x in v_g]),
        e_g_ph=round(e_g_ph, 12),
        k_star=ids[k_star],
        # Recorded because t all but determines it: the dominant isoform is
        # almost always uncovered once t is large, and that flips what a
        # phasable-only method can see from "attenuated effect" to "no effect
        # at all". The dose-response has to be read within each regime.
        k_star_covers_het_snv=int(covers[k_star]),
        structural_unphasable_frac_A=round(float(p_a[unc].sum()), 12),
        structural_unphasable_frac_B=round(float(p_b[unc].sum()), 12),
        n_g_real=g["n_g_real"], n_g_sim=None)


def _mode(cfg, key, allowed):
    """Read a mode key. No default, on purpose: a default here is a silent
    choice about what the whole benchmark IS, and the run that inherits it looks
    exactly like the run that asked for it (zhanggui §2k -- a default kept for
    testing convenience is paid for on the production path)."""
    section, name = key.split(".")
    val = (cfg.get(section) or {}).get(name)
    if val not in allowed:
        raise ValueError(
            f"{key} must be one of {sorted(allowed)}, got {val!r}. There is no "
            f"default: this key decides which benchmark is being built, and a "
            f"run that fell into a mode is indistinguishable afterwards from a "
            f"run that chose it.")
    return val


def sample_genes(cfg, precompute_df, counts_df, depth_df):
    seed = cfg["meta"]["master_seed"]
    mode = _mode(cfg, "panels.mode", {"paired", "natural"})
    sampling = _mode(cfg, "genes.sampling", {"stratified", "random"})
    arms = ("R",) if mode == "natural" else ("F", "P")
    from collections import Counter
    counters = Counter()
    genes = recheck_eligibility(
        precompute_df, counts_df,
        min_isoform_frac=float(cfg["genes"]["min_isoform_expr_frac"]),
        min_markers=int(cfg["genes"]["min_markers_natural"]))

    depth = dict(zip(depth_df["gene_id"], depth_df["n_reads"]))
    floor_reads = int(cfg["genes"]["min_reads_floor"])
    elig_key = "natural_eligible" if mode == "natural" else "paired_eligible"
    pool = []
    for g in genes:
        n = float(depth.get(g["gene_id"], 0))
        if not g[elig_key]:
            counters["not_eligible"] += 1
            continue
        if n < floor_reads:
            counters["below_reads_floor"] += 1
            continue
        g["n_g_real"] = n
        pool.append(g)
    if not pool:
        raise ValueError("empty candidate pool — check counts/depth inputs")

    # Terciles are cut on the CANDIDATE pool -- after both the pairing criteria
    # and the reads floor -- because a quantile should be taken over the set
    # that will actually be sampled from. Genes below the floor are never drawn,
    # so counting them only drags the cut points down and hollows out the
    # low-depth cell, which is the regime the stratification exists to protect.
    # Reported labels are therefore relative to this pool, not to all of HG005;
    # the cut points' read counts and their quantiles in the full distribution
    # are published alongside so a reader can convert (老板/yuyu 8-29).
    # Exclude the top-expression tail BEFORE sampling, not by capping n_g after
    # (老板 2026-08-30: "我说的是 sample gene 的时候不选 95 quantile 以上的").
    # Capping produced a gene that is in the panel carrying a FABRICATED n_g,
    # and it made the sim depth distribution a shape the real one does not have
    # -- which is why per-cell and per-gene alignment could not both hold at
    # once. Excluding leaves every remaining gene's n_g exactly real, so the sim
    # is the real distribution times one constant.
    hi_q = cfg["genes"].get("exclude_above_quantile")
    n_excluded_high = 0
    if hi_q is not None:
        hi_q = float(hi_q)
        if not 0.5 <= hi_q <= 1.0:
            raise ValueError(f"genes.exclude_above_quantile {hi_q} outside [0.5, 1]")
        cap = float(np.quantile([g["n_g_real"] for g in pool], hi_q))
        before = len(pool)
        pool = [g for g in pool if g["n_g_real"] <= cap]
        n_excluded_high = before - len(pool)
        counters["excluded_above_quantile"] = n_excluded_high
        if not pool:
            raise ValueError("every candidate was above the exclusion quantile")

    depths = np.array([g["n_g_real"] for g in pool])
    t1, t2 = np.quantile(depths, [1 / 3, 2 / 3])
    for g in pool:
        g["stratum_depth"] = ("low" if g["n_g_real"] <= t1
                              else "mid" if g["n_g_real"] <= t2 else "high")

    pool_df = pd.DataFrame([{k: g[k] for k in
                             ("gene_id", "stratum_snv", "stratum_depth")}
                            for g in pool])
    by_id = {g["gene_id"]: g for g in pool}
    quota = int(cfg["panels"]["target_per_panel"])
    floor = int(cfg["panels"]["min_per_stratum"])

    # ONE stratified sample; both versions are built from it. The disjoint
    # two-panel sampling this replaces let panel membership correlate with SNV
    # density, so cross-panel differences carried a gene-composition effect the
    # comparison was supposed to isolate away.
    rng_g = child_rng(seed, "s3", "sample", mode)   # "paired" keeps the historical stream
    thin = {}
    if sampling == "stratified":
        chosen = sorted(set(stratified_quota_sample(pool_df, quota, floor,
                                                    rng_g, report=thin)))
    else:
        # The strata are still COMPUTED and recorded above -- they are the axes
        # any post-hoc stratification will use. What `random` drops is using
        # them to decide who gets drawn.
        chosen = sorted(set(random_sample(pool_df, quota, rng_g)))
    if thin:
        # loud, in the ledger and on stdout: the sample is not what was asked for
        print(f"[s03-sample] WARNING: {len(thin)} stratum cell(s) below the "
              f"per-cell floor {floor}: "
              + "; ".join(f"{k}={v['supply']}" for k, v in sorted(thin.items())))

    rows = []
    for gid in chosen:
        rng = child_rng(seed, "s3", "assign", gid)
        shared = draw_shared_assignments(by_id[gid], cfg, rng, counters)
        for panel in arms:
            rows.append(build_manifest_row(
                by_id[gid], panel, shared, cfg,
                child_rng(seed, "s3", "assign", gid, panel)))
    manifest = pd.DataFrame(rows)
    validate_columns(manifest, "gene_manifest")
    assert_arm_shape(manifest)

    _by = {lab: np.array([g["n_g_real"] for g in pool
                          if g["stratum_depth"] == lab], dtype=float)
           for lab in ("low", "mid", "high")}
    ledger = [
        ("mode", float("nan"), f"panels.mode={mode} (arms {'/'.join(arms)}); "
                                f"genes.sampling={sampling}"),
        ("candidate_pool_eligible", len(pool),
         f"{mode}-eligible on EXPRESSED isoforms + reads floor"),
        # Key name follows the mode. Renaming the paired arm's row would break
        # anyone reading provenance["extra"]["ledger"]["not_paired_eligible"]
        # with a KeyError -- for a paired run whose manifest did not change at
        # all (Codex 2026-08-30). An unchanged path should keep an unchanged
        # contract, and a ledger key is part of the contract.
        (("not_paired_eligible" if mode == "paired" else "not_natural_eligible"),
         counters["not_eligible"],
         "needs >=2 expressed covering AND >=2 expressed uncovered isoforms"
         if mode == "paired" else
         f">= {cfg['genes']['min_markers_natural']} markers on isoforms "
         f"carrying >= {cfg['genes']['min_isoform_expr_frac']:.0%} of the gene, "
         f"AND >= 2 expressed isoforms"),
        ("below_reads_floor", counters["below_reads_floor"],
         f"n_g_real < {floor_reads}"),
        # Excluded, not capped: the benchmark therefore does not cover the
        # highest-expressing genes, which are the EASIEST ones (most reads, most
        # phasable) -- a conservative direction, but the scope of the conclusion
        # has to say so.
        ("excluded_above_quantile", counters.get("excluded_above_quantile", 0),
         f"n_g_real above the {cfg['genes'].get('exclude_above_quantile')} "
         f"quantile of the candidate pool"
         + (f" (cap {cap:.0f} reads)" if hi_q is not None else "")),
        # `chosen` can fall short of the quota: the per-cell floor is laid down
        # first and the remainder is split proportionally with round(), which
        # rounds to zero when the leftover is small relative to the cell count.
        # Recorded as delivered-vs-asked rather than as the quota alone.
        ("genes_sampled", len(chosen),
         f"quota {quota}; delivered {len(chosen)}; "
         f"each yields {len(arms)} row(s): {'/'.join(arms)}"),
        # Admitted but structurally unphasable: markers exist on the gene, none
        # on an EXPRESSED isoform. Not an error and not hidden.
        # Counted over the SAMPLED genes, not the candidate pool: the pool
        # number can be large while none of them was drawn, or small while many
        # were. The claim this row is read for -- how much of THIS benchmark is
        # unphasable before a single read is drawn -- is only true of the genes
        # that ended up in it (Codex 2026-08-30).
        ("markers_on_no_expressed_isoform",
         (0 if mode == "paired"
          else sum(1 for gid in chosen if not by_id[gid]["covering"])),
         "SAMPLED genes with >=2 markers but no expressed isoform carrying one; "
         "unphasable at any read length (natural arm only)"),
        ("cells_below_floor", len(thin),
         ("; ".join(f"{k}: supply {v['supply']} < floor {v['floor']}"
                    for k, v in sorted(thin.items())) or f"all cells >= {floor}")
         if sampling == "stratified" else
         "n/a -- random sampling applies no per-cell floor"),
        ("rho_ge1_resampled", counters["rho_ge1_resampled"], "HalfNormal tail"),
        # Derived, not configured: the terciles are a property of the candidate
        # pool, so they change whenever the eligibility rules or the inputs do.
        # Recording them is what lets a reader check that a depth label means
        # the same thing across two runs.
        ("depth_cutpoint_low_mid", float(t1), "n_g_real tercile on the candidate pool"),
        ("depth_cutpoint_mid_high", float(t2), "n_g_real tercile on the candidate pool"),
    ] + [
        # "low/mid/high" carries no units. The cut points give the boundaries;
        # these say what a typical gene in each stratum actually looks like,
        # which is what a reader needs to judge how low our low is.
        (f"depth_{lab}_{stat}", val, f"n_g_real in the {lab} stratum")
        for lab in ("low", "mid", "high")
        for stat, val in (
            ("median", float(np.median(_by[lab])) if _by[lab].size else float("nan")),
            ("iqr", float(np.subtract(*np.percentile(_by[lab], [75, 25])))
                    if _by[lab].size else float("nan")))
    ]
    return manifest, ledger


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--config", required=True)
    p.add_argument("--precompute", required=True, help="gene_precompute.csv")
    p.add_argument("--isoform-counts", required=True,
                   help="CSV/TSV: gene_id, isoform_id, count")
    p.add_argument("--depth-table", default=None,
                   help="CSV/TSV: gene_id, n_reads (default: sum isoform counts)")
    p.add_argument("--out-dir", required=True)
    args = p.parse_args(argv)

    cfg = load_config(args.config)
    precompute = pd.read_csv(args.precompute)
    sep = "\t" if args.isoform_counts.endswith((".tsv", ".txt")) else ","
    counts = pd.read_csv(args.isoform_counts, sep=sep)
    if args.depth_table:
        dsep = "\t" if args.depth_table.endswith((".tsv", ".txt")) else ","
        depth = pd.read_csv(args.depth_table, sep=dsep)
    else:
        depth = (counts.groupby("gene_id")["count"].sum()
                 .reset_index().rename(columns={"count": "n_reads"}))

    manifest, ledger = sample_genes(cfg, precompute, counts, depth)
    os.makedirs(args.out_dir, exist_ok=True)
    manifest.to_csv(os.path.join(args.out_dir, "gene_manifest.csv"), index=False)
    pd.DataFrame(ledger, columns=["step", "n", "note"]).to_csv(
        os.path.join(args.out_dir, "sampling_ledger.csv"), index=False)
    write_provenance(
        args.out_dir, "s03_sample_genes", config_hash(cfg),
        seeds={"scheme": "s3/{sample/<panels.mode>, assign/<gene>/<panel>}",
               "master_seed": cfg["meta"]["master_seed"]},
        extra={"ledger": {k: n for k, n, _ in ledger},
               # Pin the VALUES that steer the sampling, not just a digest of
               # the file that holds them. A whole-file checksum changes when
               # any unrelated line does -- a comment, an unrelated knob -- so
               # it raises false alarms, and worse, it discourages editing the
               # file at all in order to keep the digest matching. These are the
               # quantities a downstream reader actually needs to have been
               # told. The depth cut points are not here because they are not
               # config -- they are derived from the pool, and travel in the
               # ledger alongside the counts they were computed from.
               "load_bearing": {
                   "genes.min_reads_floor": cfg["genes"]["min_reads_floor"],
                   "panels.target_per_panel": cfg["panels"]["target_per_panel"],
                   "panels.min_per_stratum": cfg["panels"]["min_per_stratum"],
                   "panels.unphasable_frac_uniform":
                       cfg["panels"]["unphasable_frac_uniform"],
                   "astu.effect_tiers": cfg["astu"]["effect_tiers"],
                   "astu.tier_fractions": cfg["astu"]["tier_fractions"],
                   "astu.sign_randomization": cfg["astu"]["sign_randomization"],
                   "cell_noise.rho_halfnormal_sigma":
                       cfg["cell_noise"]["rho_halfnormal_sigma"]},
               "panel_counts": manifest["panel"].value_counts().to_dict(),
               "inputs": {"precompute": file_fingerprint(args.precompute),
                           "isoform_counts": file_fingerprint(args.isoform_counts),
                           "depth_table": file_fingerprint(args.depth_table)
                           if args.depth_table else "derived-from-counts"}})
    print(f"[s03-sample] panels={manifest['panel'].value_counts().to_dict()} "
          f"ledger={[(k, n) for k, n, _ in ledger]}")


if __name__ == "__main__":
    sys.exit(main())
