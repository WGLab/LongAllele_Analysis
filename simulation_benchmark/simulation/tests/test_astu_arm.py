"""ASTU arm — the second arm beside the ASE arm (contract v8 / SPEC v8).

老板 2026-09-02 (verbatim): 「不是改代码。是新加 astu arm，之前的 sim 是 ase arm。
别弄丢了。」

⚠️ This file replaces the tests for an earlier draft (commit f4e80694) that
injected an ADDITIVE per-gene delta from a design table, with structural
capping. ⛔ That mechanism is retired: it was derived from a power formula rather
than from the generator, so the two arms would not have shared a recipe. The
ratified arm reuses inject_effect_direction exactly as the ASE arm does and
varies only the effect size (SPEC v8 §6).

Two halves, as before:
  * the arm does what the spec says (tier x sign, one recipe, gates that can red)
  * ⛔ the ASE arm is untouched — see test_ase_arm_unchanged.py
"""
import copy
import json
import math
import os

import numpy as np
import pytest
import yaml

from simulation.common.config import (ASE_ARM_RUNS, ASTU_ARM_RUNS, load_config)
from simulation.s04_generate_truth_manifest import (
    ASTU_SIGN_NEGATIVE, ASTU_SIGN_POSITIVE, astu_arm_columns,
    astu_manifest_fingerprint, astu_run_effect,
    assert_astu_arm_matches_design, draw_astu_signs, effective_vectors,
    inject_effect_direction, solve_delta_independently)

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
ASE_CFG = os.path.join(ROOT, "simulation", "sim_config.yaml")
ASTU_CFG = os.path.join(ROOT, "simulation", "sim_config_astu.yaml")
MANIFEST = os.path.join(ROOT, "research", "transfers", "natural_v1_yuyu",
                        "gene_manifest_final.csv")

TIER = {"astu_effects": "tier_e", "astu_e": 1.24, "astu_tier_name": "mid",
        "alpha_A": 0.5}


def _gene(p_g=(0.5, 0.3, 0.2), s_g=1, v_g=(1.0, -0.3, 0.2), k_star=0,
          s_g_astu=None):
    return {"gene_id": "G1", "panel": "R", "p_g": list(p_g), "s_g": s_g,
            "s_g_astu": s_g if s_g_astu is None else s_g_astu,
            "v_g": list(v_g), "k_star_index": k_star,
            "k_star_covers_het_snv": True,
            # the ASE arm's stored vectors — the ASTU arm must NOT use them
            "p_hapA": [0.6, 0.25, 0.15], "p_hapB": [0.4, 0.35, 0.25],
            "assigned_e": 0.585}


# --------------------------------------------------------------------------
# the effect size: tier x the gene's own sign
# --------------------------------------------------------------------------

def test_the_effect_is_the_tier_signed_by_this_arms_own_direction():
    assert astu_run_effect(_gene(s_g_astu=1), TIER) == pytest.approx(1.24)
    assert astu_run_effect(_gene(s_g_astu=-1), TIER) == pytest.approx(-1.24)


def test_a_sign_that_is_not_plus_or_minus_one_is_refused():
    with pytest.raises(ValueError, match="s_g_astu"):
        astu_run_effect(_gene(s_g_astu=0.5), TIER)


def test_the_arm_refuses_to_fall_back_on_the_manifest_sign():
    """⛔ The manifest's s_g carries a PLACEHOLDER for the 267 genes that were on
    the zero tier in the ASE arm and never had a sign drawn (s03:285). This arm
    has no zero-effect genes, so inheriting it would turn a placeholder into a
    real direction (yuyu 2026-09-02, 老板: 「设计改了。现在 astu。为啥不能 50/50 分」).
    """
    g = _gene()
    del g["s_g_astu"]
    with pytest.raises(ValueError, match="must not fall back"):
        astu_run_effect(g, TIER)


# --------------------------------------------------------------------------
# the direction draw: exactly half each way, one draw for all three runs
# --------------------------------------------------------------------------

def test_the_sign_split_is_exact_not_random():
    """⛔ Not a random 50/50 — that has expectation 500 and a spread of ±16.
    The direction is a design knob, not a quantity being estimated, so there is
    no reason to let it carry noise."""
    signs = draw_astu_signs([f"G{i}" for i in range(1000)], 42)
    assert len(signs) == 1000
    assert sum(1 for v in signs.values() if v == 1) == ASTU_SIGN_POSITIVE == 500
    assert sum(1 for v in signs.values() if v == -1) == ASTU_SIGN_NEGATIVE == 500


def test_the_sign_draw_is_deterministic_and_order_independent():
    """One draw for the whole arm, so the three runs share it — mid and high have
    to be two strengths of ONE experiment."""
    ids = [f"G{i}" for i in range(1000)]
    a = draw_astu_signs(ids, 42)
    b = draw_astu_signs(list(reversed(ids)), 42)
    assert a == b, "the assignment must not depend on row order"


def test_the_sign_draw_actually_shuffles():
    """A guard against the obvious wrong implementation: first half +1, second
    half -1 would satisfy the count check and be a systematic split by gene id."""
    signs = draw_astu_signs([f"G{i:04d}" for i in range(1000)], 42)
    first_half = [signs[f"G{i:04d}"] for i in range(500)]
    assert 0 < sum(1 for v in first_half if v == 1) < 500


def test_an_odd_gene_count_is_refused_rather_than_rounded():
    with pytest.raises(ValueError, match="even gene count"):
        draw_astu_signs([f"G{i}" for i in range(999)], 42)


def test_the_arm_reaches_the_requested_effect_exactly():
    g = _gene()
    p_A, p_B, e = effective_vectors(g, TIER)
    assert e == pytest.approx(1.24)
    got = math.log2(p_A[0] / p_B[0])
    assert abs(got - 1.24) < 1e-10, "the contract's I3 threshold"


def test_the_check_reds_on_an_inexact_sign_split():
    """⛔ 'Close enough' is exactly what the exact split replaces."""
    cfg = {"runs": {"astu_mid": TIER}}
    genes, rows = _full_arm(cfg["runs"])
    assert assert_astu_arm_matches_design(cfg, rows, genes)["astu_mid"]["genes"] == 1000
    flipped = next(r for r in rows if r["s_g_astu"] == -1)
    flipped["s_g_astu"] = 1                      # 501/499
    with pytest.raises(ValueError, match="sign split is 501/499"):
        assert_astu_arm_matches_design(cfg, rows, genes)


def test_the_check_reds_when_two_runs_disagree_on_direction():
    cfg = {"runs": {"astu_mid": TIER,
                    "astu_high": dict(TIER, astu_e=4.43, astu_tier_name="high")}}
    genes, rows = _full_arm(cfg["runs"])
    # flip one gene in ONE run only: counts stay 500/500 in both, so only the
    # cross-run comparison can catch it
    for r in rows:
        if r["run"] == "astu_high" and r["s_g_astu"] == 1:
            r["s_g_astu"] = -1
            break
    for r in rows:
        if r["run"] == "astu_high" and r["s_g_astu"] == -1 and \
                r["gene_id"] != rows[0]["gene_id"]:
            r["s_g_astu"] = 1
            break
    with pytest.raises(ValueError, match="disagree on s_g_astu"):
        assert_astu_arm_matches_design(cfg, rows, genes)


def test_negative_genes_put_the_dominant_isoform_on_the_other_haplotype():
    """⛔ Not cosmetic. Forcing every gene positive would invent a systematic
    direction the real data does not have — invisible to a two-sided chi-square
    and fatal to anything averaging a signed effect (snow 2026-09-02)."""
    p_A, _, _ = effective_vectors(_gene(s_g_astu=1), TIER)
    n_A, _, _ = effective_vectors(_gene(s_g_astu=-1), TIER)
    assert p_A[0] > 0.5 > n_A[0]


def test_the_astu_arm_ignores_the_vectors_the_ase_arm_stored():
    g = _gene()
    p_A, _, _ = effective_vectors(g, TIER)
    assert not np.allclose(p_A, g["p_hapA"])


def test_the_null_tier_is_bit_identical_to_the_baseline():
    """The null run is the denominator of every false-positive rate this arm
    reports, so 'close to the baseline' is not good enough — the null-run check
    compares with array_equal."""
    null = dict(TIER, astu_e=0.0, astu_tier_name="null")
    g = _gene()
    p_A, p_B, e = effective_vectors(g, null)
    assert e == 0.0
    assert np.array_equal(p_A, np.asarray(g["p_g"], dtype=float))
    assert np.array_equal(p_A, p_B)


# --------------------------------------------------------------------------
# the independent solver — the part of I4 that can actually go red
# --------------------------------------------------------------------------

def test_the_independent_solver_agrees_with_the_production_one():
    g = _gene()
    p = np.asarray(g["p_g"], float)
    v = np.asarray(g["v_g"], float)
    _, _, delta = inject_effect_direction(p, 1.24, v=v, k_star=0)
    indep = solve_delta_independently(p, 1.24, v, 0)
    assert abs(indep - delta) < 1e-9


def test_the_independent_solver_says_so_when_it_cannot_reach_the_target():
    """⛔ A bare bisection that runs out of range returns its endpoint, and an
    endpoint reads exactly like an answer (yuyu 2026-09-02, who noticed only
    because 40.0000 looked like a limit). It must return nan instead."""
    p = np.array([0.5, 0.5])
    v = np.array([1.0, 0.999999])       # almost no direction => tiny reachable e
    out = solve_delta_independently(p, 50.0, v, 0, hi_cap=1.0)
    assert math.isnan(out)


def test_the_check_reds_when_the_stored_delta_does_not_match():
    """The whole point of I4: the obvious form (production output vs production
    formula) is an algebraic identity and cannot fail (snow 2026-09-02)."""
    cfg = {"runs": {"astu_mid": TIER}}
    genes, rows = _full_arm(cfg["runs"])
    rows[0]["astu_delta_built"] = 999.0
    with pytest.raises(ValueError, match="independently solved delta"):
        assert_astu_arm_matches_design(cfg, rows, genes)


def test_the_check_reds_when_the_realized_effect_is_wrong():
    cfg = {"runs": {"astu_mid": TIER}}
    genes, rows = _full_arm(cfg["runs"])
    rows[0]["astu_e_achieved"] += 1e-8         # inside 1e-6, outside 1e-10
    with pytest.raises(ValueError, match="realized effect"):
        assert_astu_arm_matches_design(cfg, rows, genes)


def test_a_missing_row_cannot_pass_by_the_loop_never_running():
    cfg = {"runs": {"astu_mid": TIER}}
    with pytest.raises(ValueError, match="rows are missing"):
        assert_astu_arm_matches_design(cfg, [], [_gene()])


def _full_arm(run_cfgs, n=1000):
    """A whole arm's worth of rows — the sign gate is a whole-arm property, so a
    one-gene fixture cannot exercise the checks that matter."""
    signs = draw_astu_signs([f"G{i}" for i in range(n)], 42)
    genes, rows = [], []
    for gid, sgn in signs.items():
        g = _gene(s_g_astu=sgn)
        g["gene_id"] = gid
        genes.append(g)
        for run, rc in run_cfgs.items():
            p_A, p_B, _ = effective_vectors(g, rc)
            cols = astu_arm_columns(g, rc, p_A, p_B)
            # ⛔ nothing hand-supplied: the rows are exactly what production
            # writes. The first fixture handed the check a delta_g column the
            # run path never produced — 280 green tests, first real build dead
            # on a KeyError.
            rows.append(dict(gene_id=gid, panel="R", run=run, **cols))
    return genes, rows


def test_the_null_run_must_carry_zero_on_every_gene():
    """I9 = 0 (yuyu 2026-09-02): the injection side excludes NO gene, so e == 0
    appears on the null run and nowhere else."""
    null = dict(TIER, astu_e=0.0, astu_tier_name="null")
    cfg = {"runs": {"astu_null": null}}
    genes, rows = _full_arm(cfg["runs"])
    summary = assert_astu_arm_matches_design(cfg, rows, genes)
    assert summary["astu_null"]["genes"] == 1000
    rows[0]["astu_e_target"] = 1.24            # a gene that should have been null
    rows[0]["astu_e_achieved"] = 1.24
    with pytest.raises(ValueError):
        assert_astu_arm_matches_design(cfg, rows, genes)


# --------------------------------------------------------------------------
# I1 — reuse by fingerprint
# --------------------------------------------------------------------------

def test_a_wrong_manifest_fingerprint_stops_the_run(tmp_path):
    f = tmp_path / "gene_manifest_final.csv"
    f.write_text("gene_id\nG1\n", encoding="utf-8")
    cfg = {"astu_arm": {"manifest_path": str(f), "manifest_md5": "0" * 32}}
    with pytest.raises(ValueError, match="fingerprint mismatch"):
        astu_manifest_fingerprint(cfg, ROOT)


def test_a_missing_fingerprint_declaration_is_refused(tmp_path):
    """⛔ No default and no 'skip if absent': the fingerprint is the whole of
    invariant I1."""
    with pytest.raises(ValueError, match="both required"):
        astu_manifest_fingerprint({"astu_arm": {}}, ROOT)


@pytest.mark.skipif(not os.path.exists(MANIFEST), reason="manifest absent")
def test_the_local_copy_matches_the_declared_fingerprint():
    """⚠️ The config points at the SERVER ORIGINAL, which is not on this machine.
    The local copy exists precisely to be compared against that declaration —
    so this checks the copy, and the run itself will check the original.
    ⛔ The two must never be swapped: a copy that has drifted would pass a check
    aimed at itself."""
    cfg = load_config(ASTU_CFG)
    local = dict(cfg, astu_arm=dict(cfg["astu_arm"], manifest_path=MANIFEST))
    prov = astu_manifest_fingerprint(local, ROOT)
    assert prov["manifest_md5"] == cfg["astu_arm"]["manifest_md5"]
    assert prov["manifest_md5"] == "6dc26f226525a82f614fb9cb47310f86"


# --------------------------------------------------------------------------
# config
# --------------------------------------------------------------------------

def test_the_astu_config_holds_ase_at_the_null_and_carries_the_sourced_tiers():
    cfg = load_config(ASTU_CFG)
    got = {r: cfg["runs"][r]["astu_e"] for r in ASTU_ARM_RUNS}
    # 老板 2026-09-02: 「记住，以后任何数字，都需要有出处。」 Provenance:
    # revision/results/sim_eval/code/astu_level_solve.py
    assert got == {"astu_null": 0.0, "astu_mid": 1.24, "astu_high": 4.43}
    for r in ASTU_ARM_RUNS:
        assert cfg["runs"][r]["alpha_A"] == 0.5
        assert cfg["runs"][r]["astu_effects"] == "tier_e"


def test_the_two_configs_differ_only_in_runs_and_astu_arm():
    """The duplication between the two config files is a checked invariant, not
    a hope."""
    ase = yaml.safe_load(open(ASE_CFG))
    astu = yaml.safe_load(open(ASTU_CFG))
    differing = {k for k in set(ase) | set(astu) if ase.get(k) != astu.get(k)}
    assert differing <= {"runs", "astu_arm"}, differing
    assert ase["runs"]["a10"] == astu["runs"]["a10"]


def test_the_ase_config_does_not_name_the_astu_arm():
    cfg = yaml.safe_load(open(ASE_CFG))
    assert not (set(cfg["runs"]) & set(ASTU_ARM_RUNS))
    assert "astu_arm" not in cfg


def test_a_half_configured_astu_arm_is_refused():
    from simulation.common.config import _validate_runs
    bad = copy.deepcopy(yaml.safe_load(open(ASTU_CFG)))
    del bad["runs"]["astu_high"]
    with pytest.raises(ValueError, match="all-or-none"):
        _validate_runs(bad["runs"])


def test_the_astu_arm_may_not_move_ase_off_the_null():
    from simulation.common.config import _validate_runs
    bad = copy.deepcopy(yaml.safe_load(open(ASTU_CFG)))
    bad["runs"]["astu_mid"]["alpha_A"] = 0.30
    with pytest.raises(ValueError, match="holds ASE"):
        _validate_runs(bad["runs"])


def test_every_astu_output_identifier_carries_astu():
    """Invariant I16. 老板 2026-09-02: 「最好 output 加上 astu」 — ⛔ never rely on
    which directory a file sits in: paths get copied, moved, and pasted into
    another script; the name travels with the file."""
    cfg = load_config(ASTU_CFG)
    for r in ASTU_ARM_RUNS:
        assert "astu" in r
        for artifact in (f"cell_manifest_{r}.csv",
                         f"molecule_manifest_{r}.parquet"):
            assert "astu" in artifact
    assert "astu" in os.path.basename(ASTU_CFG)


# --------------------------------------------------------------------------
# ⛔ the ASE arm's dispatch is untouched
# --------------------------------------------------------------------------

def test_the_ase_arm_dispatch_is_unchanged():
    g = _gene()
    p_A, p_B, e = effective_vectors(g, {"astu_effects": "assigned"})
    assert np.array_equal(p_A, np.asarray(g["p_hapA"], dtype=float))
    assert e == g["assigned_e"]
    p_A, p_B, e = effective_vectors(g, {"astu_effects": "zero"})
    assert np.array_equal(p_A, np.asarray(g["p_g"], dtype=float))
    assert e == 0.0


def test_the_ase_config_still_refuses_to_lose_a_run():
    from simulation.common.config import _validate_runs
    cfg = yaml.safe_load(open(ASE_CFG))
    assert set(cfg["runs"]) == set(ASE_ARM_RUNS)
    for drop in ASE_ARM_RUNS:
        bad = copy.deepcopy(cfg)
        del bad["runs"][drop]
        with pytest.raises(ValueError, match="ASE arm"):
            _validate_runs(bad["runs"])


@pytest.mark.skipif(not os.path.exists(MANIFEST), reason="manifest absent")
def test_on_the_real_1000_genes_every_tier_lands_within_the_gate():
    """The check that matters: the real manifest, all three tiers, both signs.
    A rule that is right on a fixture and wrong on the data is the failure this
    arm cannot afford."""
    import pandas as pd
    g = pd.read_csv(MANIFEST)
    n = 0
    for i, r in enumerate(g.itertuples()):
        iso = json.loads(r.isoform_set)
        gene = {"gene_id": r.gene_id, "panel": r.panel,
                "p_g": json.loads(r.p_g), "v_g": json.loads(r.v_g),
                "s_g": r.s_g, "s_g_astu": 1 if (i % 2 == 0) else -1,
                "k_star_index": [x["id"] for x in iso].index(r.k_star),
                "k_star_covers_het_snv": bool(r.k_star_covers_het_snv)}
        for tier, name in ((0.0, "null"), (1.24, "mid"), (4.43, "high")):
            rc = {"astu_effects": "tier_e", "astu_e": tier,
                  "astu_tier_name": name, "alpha_A": 0.5}
            p_A, p_B, e = effective_vectors(gene, rc)
            assert e == pytest.approx(gene["s_g_astu"] * tier)
            if tier:
                assert abs(math.log2(p_A[gene["k_star_index"]] /
                                     p_B[gene["k_star_index"]]) - e) < 1e-10
            n += 1
    assert n == 3 * len(g) == 3000


# --------------------------------------------------------------------------
# the molecule gates — I4' and I13b, the only ones reading actual data
# --------------------------------------------------------------------------

def _molecules_for(genes, rng, alpha=0.5, betray=None):
    """Draw a molecule table the way S4 would: per gene, hap ~ Binomial(alpha),
    isoform ~ the gene's truth vector. `betray` swaps in a WRONG vector for one
    gene — the failure I4' exists to catch."""
    import pandas as pd
    rows = []
    for g in genes:
        p_A, p_B, _ = effective_vectors(g, TIER)
        if betray == g["gene_id"]:
            p_A = p_A[::-1].copy()          # molecules from a different vector
        n = 400
        # alpha == 0.5 splits EXACTLY: the fixtures are 3-4 orders of magnitude
        # shallower than a real run (16k molecules vs ~1M), so binomial noise
        # here is ~0.004 — the same order as I13b's ±0.005 band, which is
        # calibrated for real-run depth. A flaking green test would teach
        # people to rerun until it passes, which is the widen-the-band failure
        # in another costume. The red test keeps a REAL binomial at its wrong
        # alpha: 0.3 sits 40+ fixture-SDs from the band edge, so it cannot
        # flake back to green.
        n_a = n // 2 if alpha == 0.5 else rng.binomial(n, alpha)
        for hap, p_vec, cnt in (("A", p_A, n_a), ("B", p_B, n - n_a)):
            draw = rng.multinomial(cnt, p_vec)
            for k, c in enumerate(draw):
                rows += [{"gene_id": g["gene_id"], "panel": g["panel"],
                          "hap": hap, "isoform_id": f"t{k}"}] * int(c)
    return pd.DataFrame(rows)


def _truth_rows(genes, run="astu_mid"):
    out = []
    for g in genes:
        p_A, p_B, _ = effective_vectors(g, TIER)
        out.append({"gene_id": g["gene_id"], "panel": g["panel"], "run": run,
                    "effective_p_hapA": list(p_A), "effective_p_hapB": list(p_B)})
    return out


def _sign_genes(n=40):
    genes = []
    for i in range(n):
        g = _gene(s_g_astu=1 if i % 2 == 0 else -1)
        g["gene_id"] = f"G{i:03d}"
        g["isoform_ids"] = ["t0", "t1", "t2"]
        genes.append(g)
    return genes


def test_the_molecule_gates_stay_green_on_correct_data():
    """鱼儿's first question: does it red when the data is RIGHT? A gate that
    does is worse than none — it teaches people to widen bands."""
    from simulation.s04_generate_truth_manifest import \
        assert_astu_molecules_match_design
    rng = np.random.default_rng(7)
    genes = _sign_genes()
    mol = _molecules_for(genes, rng)
    rep = assert_astu_molecules_match_design("astu_mid", TIER, mol,
                                            _truth_rows(genes), genes)
    assert rep["gene_hap_cells_checked"] > 0
    assert 0.495 <= rep["hapA_share"] <= 0.505


def test_i13b_reds_when_alpha_is_not_the_null():
    """The error worth catching: alpha left at 0.3 while the config says 0.5 —
    previously NOTHING checked alpha at all (snow 2026-09-02)."""
    from simulation.s04_generate_truth_manifest import \
        assert_astu_molecules_match_design
    rng = np.random.default_rng(7)
    genes = _sign_genes()
    mol = _molecules_for(genes, rng, alpha=0.3)
    with pytest.raises(ValueError, match="I13b RED"):
        assert_astu_molecules_match_design("astu_mid", TIER, mol,
                                           _truth_rows(genes), genes)


def test_i4prime_no_longer_reds_on_the_s3_tail_bucket_shape():
    """老板 2026-09-08 「撤了检验」: the chi-square goodness-of-fit is withdrawn.
    This is calib replica s3's exact (gene, hap) cell — 499 molecules, two
    isoforms at p≈1e-5, one molecule landing in one of them — which the old
    test redded at p=1.9e-14 although the molecules were provably drawn from
    this very vector (re-generated byte-identical under seed 44). It must pass,
    and this test is what stops the statistical gate from coming back."""
    from simulation.s04_generate_truth_manifest import \
        assert_astu_molecules_match_design
    import pandas as pd
    p_b = [0.971812, 0.000012, 0.010661, 0.017493, 0.000022]
    counts = [474, 0, 12, 12, 1]
    iso = [f"t{i}" for i in range(5)]
    rows = []
    for k, c in enumerate(counts):
        rows += [{"gene_id": "G1", "panel": "R", "hap": "B",
                  "isoform_id": iso[k]}] * c
    rows += [{"gene_id": "G1", "panel": "R", "hap": "A",
              "isoform_id": "t0"}] * sum(counts)      # keeps I13b at 0.5
    truth = [{"gene_id": "G1", "panel": "R", "run": "astu_mid",
              "effective_p_hapA": [1.0, 0.0, 0.0, 0.0, 0.0],
              "effective_p_hapB": p_b}]
    g = {"gene_id": "G1", "panel": "R", "isoform_ids": iso}
    rep = assert_astu_molecules_match_design("astu_mid", TIER,
                                            pd.DataFrame(rows), truth, [g])
    assert rep["gene_hap_cells_checked"] == 2


def test_i4prime_reds_on_a_molecule_in_a_zero_probability_category():
    """Zeros are exact truth (assign_isoforms draws over positive support only),
    so a single molecule there is proof of a wrong vector, ⛔ not noise."""
    from simulation.s04_generate_truth_manifest import \
        assert_astu_molecules_match_design
    import pandas as pd
    g = _gene(p_g=(0.9, 0.1), v_g=(1.0, -0.5), s_g_astu=1)
    g["isoform_ids"] = ["t0", "t1"]
    p_A, p_B, _ = effective_vectors(g, TIER)
    truth = [{"gene_id": "G1", "panel": "R", "run": "astu_mid",
              "effective_p_hapA": [1.0, 0.0],       # t1 impossible on hap A
              "effective_p_hapB": list(p_B)}]
    mol = pd.DataFrame([{"gene_id": "G1", "panel": "R", "hap": "A",
                         "isoform_id": "t1"}] * 10
                       + [{"gene_id": "G1", "panel": "R", "hap": "B",
                           "isoform_id": "t0"}] * 10)
    with pytest.raises(ValueError, match="exactly 0"):
        assert_astu_molecules_match_design("astu_mid", TIER, mol, truth, [g])


def test_the_molecule_gate_refuses_to_pass_by_checking_nothing():
    """The loop-never-ran hole, same as the null-run check plugs."""
    from simulation.s04_generate_truth_manifest import \
        assert_astu_molecules_match_design
    import pandas as pd
    genes = _sign_genes(4)
    mol = _molecules_for(genes, np.random.default_rng(7))
    with pytest.raises(ValueError, match="checked 0"):
        assert_astu_molecules_match_design("astu_mid", TIER, mol, [], genes)


# --------------------------------------------------------------------------
# I15 — step 5 and beyond is the SAME code for both arms
# --------------------------------------------------------------------------

def test_s05_contains_no_astu_branch():
    """I15. The run list reaches S5 from the one home in config.py; the string
    'astu' must not appear in any S5 CODE (comments excepted) — an astu-specific
    branch there would mean the arms stopped sharing a step 5, which I11 cannot
    see (it only pins the ASE arm's own products)."""
    import ast
    src_path = os.path.join(ROOT, "simulation", "s05_realize_reads.py")
    tree = ast.parse(open(src_path, encoding="utf-8").read())
    hits = [n.value for n in ast.walk(tree)
            if isinstance(n, ast.Constant) and isinstance(n.value, str)
            and "astu" in n.value.lower()]
    assert not hits, f"S5 carries astu-specific strings: {hits[:3]}"


def test_s05_accepts_the_astu_runs_through_the_same_argparse():
    from simulation.common.config import ASTU_ARM_RUNS as RUNS
    import simulation.s05_realize_reads as s05
    src = open(os.path.join(ROOT, "simulation", "s05_realize_reads.py"),
               encoding="utf-8").read()
    assert "ASE_ARM_RUNS) + list(ASE_SCAN_RUNS)" in src
    assert "list(ASTU_ARM_RUNS) + list(ACTV_ARM_RUNS)" in src
    # and the schema layer accepts an astu molecule manifest
    import pandas as pd
    from simulation.common.schemas import validate_columns
    df = pd.DataFrame([{"molecule_id": "m0", "run": "astu_mid",
                        "cell_barcode": "AA", "hap": "A", "gene_id": "G1",
                        "isoform_id": "t0", "panel": "R"}])
    validate_columns(df, "molecule_manifest")


# --------------------------------------------------------------------------
# I16 — every output identifier carries astu
# --------------------------------------------------------------------------

def test_an_astu_build_into_an_unlabelled_directory_is_refused(tmp_path):
    """老板 2026-09-02: 「最好 output 加上 astu」 — the directory is the one
    output name the run names cannot reach."""
    from simulation.s04_generate_truth_manifest import main as s04_main
    out = tmp_path / "plain_dir"                    # no 'astu' in the name
    with pytest.raises(SystemExit, match="I16"):
        s04_main(["--config", ASTU_CFG,
                  "--gene-map", MANIFEST if os.path.exists(MANIFEST)
                  else str(tmp_path / "absent.csv"),
                  "--out-dir", str(out)])


# --------------------------------------------------------------------------
# I18 — an ASTU build must select exactly its three runs
# --------------------------------------------------------------------------

def test_an_astu_build_without_an_explicit_run_selection_is_refused(tmp_path):
    """老板 2026-09-03: 「老的四个为什么还要跑」. The first launch iterated the
    config and manufactured a10..dnull COPIES inside the astu tree — the same
    run name in a second place — and had to be scancelled at minute one. "Only
    launch three downstream" is a thing someone remembers; this refuses."""
    from simulation.s04_generate_truth_manifest import main as s04_main
    out = tmp_path / "astu_dir"
    with pytest.raises(SystemExit, match="I18"):
        s04_main(["--config", ASTU_CFG, "--gene-map", MANIFEST,
                  "--out-dir", str(out)])
    with pytest.raises(SystemExit, match="I18"):
        s04_main(["--config", ASTU_CFG, "--gene-map", MANIFEST,
                  "--out-dir", str(out),
                  "--runs", "astu_null,astu_mid,astu_high,a50"])


def test_the_ase_arm_needs_no_run_selection():
    """⛔ The gate is the ASTU build's, not the ASE arm's: the golden-pin test
    (test_ase_arm_unchanged) already exercises the ASE path with no --runs and
    must stay green — this is just the explicit statement of that boundary."""
    import inspect
    from simulation.s04_generate_truth_manifest import generate_all_runs
    assert inspect.signature(generate_all_runs).parameters["runs"].default is None


