"""The two knobs 老板 asked for (2026-08-30): keep the paired arms, add a natural
one beside them, and make the sampling mode a choice rather than an assumption.

    「我觉得不需要删。可以加 argument，if panel=r 这种。…我是觉得可以做成旋钮。」
    「实际上就不需要人为构造 isoform 了。是啥就是啥。」

Every test here is about the trap zhanggui named: a new branch that silently
inherits the old branch's assumptions.
"""
import copy
import json
import os
import sys

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__)))))

from simulation.common.config import load_config          # noqa: E402
from simulation.common.rng import child_rng               # noqa: E402
from simulation.s03_sample_genes import (                 # noqa: E402
    build_manifest_row, draw_shared_assignments, random_sample,
    recheck_eligibility)

CFG = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   "sim_config.yaml")


@pytest.fixture
def cfg():
    return load_config(CFG)


# The production config is whatever the campaign is running TODAY: it was paired
# with two platforms, then paired/ONT-only, and since 2026-08-31 it is the
# natural arm. Tests of the paired construction state that they want it, exactly
# as they already state their own platform matrix and target. Borrowing the live
# config makes a test go red when the campaign moves on, which is a false alarm
# about the code and trains people to edit tests to make them pass.
def _paired(cfg, target=None):
    c = copy.deepcopy(cfg)
    c["panels"]["mode"] = "paired"
    c["genes"]["sampling"] = "stratified"
    c["platforms"] = {"ont": {"panels": ["F", "P"]}}
    if target is not None:
        c["panels"]["target_per_panel"] = target
    return c


def _natural(cfg, sampling="random"):
    c = copy.deepcopy(cfg)
    c["panels"]["mode"] = "natural"
    c["genes"]["sampling"] = sampling
    return c


def _gene(cov, unc, n_snv=4):
    return dict(gene_id="g1", chrom="chr1", stratum_snv="3-5",
                stratum_depth="mid", n_exonic_het_snv=n_snv,
                covering=cov, uncovered=unc, n_g_real=500.0)


def test_neither_knob_has_a_default(cfg):
    """A default here is a silent choice about which benchmark is being built,
    and the run that inherits it is indistinguishable afterwards from the run
    that asked for it (zhanggui trap 3, §2k)."""
    from simulation.s03_sample_genes import _mode
    for key, good in (("panels.mode", "natural"), ("genes.sampling", "random")):
        section, name = key.split(".")
        missing = copy.deepcopy(cfg)
        del missing[section][name]
        with pytest.raises(ValueError, match="no default"):
            _mode(missing, key, {"paired", "natural", "stratified", "random"})
        typo = copy.deepcopy(cfg)
        typo[section][name] = "Natural"          # case, a realistic typo
        with pytest.raises(ValueError, match="must be one of"):
            _mode(typo, key, {"paired", "natural", "stratified", "random"})
        ok = copy.deepcopy(cfg)
        ok[section][name] = good
        assert _mode(ok, key, {"paired", "natural", "stratified", "random"}) == good


def test_the_natural_arm_copies_the_real_composition_untouched(cfg):
    """「是啥就是啥」: p_g must be the real counts renormalised, with no block
    scaling anywhere. Checked against the counts themselves, not against the
    absence of a function call -- the point is the number, not the code path."""
    cov = [("i1", 30.0), ("i2", 10.0)]
    unc = [("i3", 60.0)]
    g = _gene(cov, unc)
    c = _natural(cfg)
    shared = draw_shared_assignments(g, c, child_rng(42, "t"), {"rho_ge1_resampled": 0})
    row = build_manifest_row(g, "R", shared, c, child_rng(42, "t", "R"))
    p = np.array(json.loads(row["p_g"]))
    assert np.allclose(p, [0.3, 0.1, 0.6])                # exactly the counts
    assert row["K_g"] == 3                                # nothing dropped
    assert np.isnan(row["t_assigned"])                    # nothing assigned


PINNED = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__)))), "research", "benchmarks", "hg005_sim")
PAIRED_MD5 = "408c4a822719cd158cc5b06ead0893c1"


@pytest.mark.skipif(not os.path.exists(os.path.join(PINNED, "isoform_counts.csv")),
                    reason="pinned inputs absent")
def test_the_paired_manifest_is_byte_identical_to_the_one_on_the_server():
    """The real regression guard. The property test below checks one number on
    one row and would survive a change to gene selection, to the RNG streams, to
    the F rows, or to serialization -- Codex called that out, and it was right:
    an assertion that a knob "did not disturb" the old arm has to compare the
    whole artifact.

    The digest is the one baizhantang's dispatched run produced on the server, so
    a green here says the code still reproduces THAT file -- not merely that it
    reproduces itself. The inputs are pinned in the repo, so this runs anywhere.
    """
    import hashlib
    from simulation.s03_sample_genes import sample_genes
    # The digest is a function of the code AND the parameters, so the test
    # states ALL of them: the paired arm, the stratified sampler and 996 genes.
    # Reading them from the live config would make this go red every time the
    # campaign changes its settings -- and it has changed three times this week
    # -- while the thing under test, whether the code still reproduces the
    # server's artifact, had not moved at all.
    cfg = _paired(load_config(CFG), target=996)
    manifest, ledger = sample_genes(
        cfg,
        pd.read_csv(os.path.join(PINNED, "gene_precompute_a50base.csv.gz")),
        pd.read_csv(os.path.join(PINNED, "isoform_counts.csv")),
        pd.read_csv(os.path.join(PINNED, "depth_table.csv")))
    got = hashlib.md5(manifest.to_csv(index=False).encode()).hexdigest()
    assert got == PAIRED_MD5, (
        f"the paired manifest changed: {got} != {PAIRED_MD5}. If this was "
        f"intended, the server's artifact is now stale and has to be rebuilt -- "
        f"do not just update the digest here")
    # the ledger key the paired arm has always used, kept through the rename
    keys = [k for k, _, _ in ledger]
    assert "not_paired_eligible" in keys and "not_natural_eligible" not in keys


def test_the_paired_arm_is_bit_for_bit_what_it_was(cfg):
    """A property check on one P row. Kept beside the digest test above because
    when the digest goes red this says WHICH property broke -- the digest alone
    reports only that something did."""
    cfg = _paired(cfg)
    g = _gene([("i1", 30.0), ("i2", 10.0)], [("i3", 60.0), ("i4", 40.0)])
    shared = draw_shared_assignments(g, cfg, child_rng(42, "t"),
                                     {"rho_ge1_resampled": 0})
    t = shared["t_assigned"]
    assert 0.1 <= t <= 0.9                                 # still drawn
    row = build_manifest_row(g, "P", shared, cfg, child_rng(42, "t", "P"))
    p = np.array(json.loads(row["p_g"]))
    assert np.isclose(p[2:].sum(), t)                      # uncovered block -> t
    assert np.isclose(p[:2].sum(), 1 - t)


def test_t_is_not_drawn_at_all_in_the_natural_arm(cfg):
    """Drawing it and discarding it would consume a value from this gene's
    stream, so the two modes would disagree gene by gene on everything drawn
    afterwards -- for a quantity the natural arm does not even have."""
    cfg = _paired(cfg)
    g = _gene([("i1", 1.0), ("i2", 1.0)], [("i3", 1.0), ("i4", 1.0)])
    a = draw_shared_assignments(g, cfg, child_rng(42, "t"), {"rho_ge1_resampled": 0})
    b = draw_shared_assignments(g, _natural(cfg), child_rng(42, "t"),
                                {"rho_ge1_resampled": 0})
    assert np.isnan(b["t_assigned"]) and not np.isnan(a["t_assigned"])
    # everything drawn BEFORE t is identical; that is what makes the two modes
    # comparable on the quantities they share
    assert (a["assigned_e"], a["s_g"], a["rho_g"]) == \
           (b["assigned_e"], b["s_g"], b["rho_g"])


def test_the_natural_arm_accepts_a_gene_the_paired_one_could_not(cfg):
    """A single covering isoform is fatal to Panel-P -- the hidden block needs an
    internal shape -- and harmless in the natural arm, which hides nothing. The
    new branch must not inherit that rejection."""
    g = _gene([("i1", 50.0)], [("i2", 30.0), ("i3", 20.0)])
    c = _natural(cfg)
    shared = draw_shared_assignments(g, c, child_rng(42, "t"), {"rho_ge1_resampled": 0})
    row = build_manifest_row(g, "R", shared, c, child_rng(42, "t", "R"))
    assert row["K_g"] == 3
    with pytest.raises(ValueError, match="one member"):
        build_manifest_row(g, "P", shared, cfg, child_rng(42, "t", "P"))


def test_k_star_is_the_argmax_of_the_real_counts_in_the_natural_arm(cfg):
    """老板's rule. It coincides with the argmax of p_g only because the natural
    arm does not scale -- the assertion is written against the COUNTS so that
    adding a scaling step to R makes this fail rather than silently redefine k*."""
    cov = [("i1", 10.0), ("i2", 20.0)]
    unc = [("i3", 70.0)]                       # the real dominant isoform
    g = _gene(cov, unc)
    c = _natural(cfg)
    shared = draw_shared_assignments(g, c, child_rng(42, "t"), {"rho_ge1_resampled": 0})
    row = build_manifest_row(g, "R", shared, c, child_rng(42, "t", "R"))
    assert row["k_star"] == "i3"
    assert row["k_star_covers_het_snv"] == 0    # and it is NOT a covering one


def test_unphasable_mass_is_observed_in_R_and_assigned_in_P(cfg):
    """The same column means different things in the two arms, which is the
    point: in P it was set, in R it is whatever the real composition gives."""
    g = _gene([("i1", 90.0), ("i2", 5.0)], [("i3", 3.0), ("i4", 2.0)])
    c = _natural(cfg)
    shared = draw_shared_assignments(g, c, child_rng(42, "t"), {"rho_ge1_resampled": 0})
    row = build_manifest_row(g, "R", shared, c, child_rng(42, "t", "R"))
    assert np.isclose(row["structural_unphasable_frac_A"], 0.05, atol=0.02)


def test_a_gene_whose_expressed_isoforms_carry_no_marker_gets_nan_not_zero(cfg):
    """Reachable only in the natural arm: markers exist on the gene but every
    EXPRESSED isoform lacks one. Zero is a legitimate effect size and would enter
    the tables as a measured null."""
    g = _gene([], [("i1", 60.0), ("i2", 40.0)])
    c = _natural(cfg)
    shared = draw_shared_assignments(g, c, child_rng(42, "t"), {"rho_ge1_resampled": 0})
    row = build_manifest_row(g, "R", shared, c, child_rng(42, "t", "R"))
    assert np.isnan(row["e_g_ph"])
    assert np.isclose(row["structural_unphasable_frac_A"], 1.0)


def test_random_sampling_does_not_equalise_the_strata(cfg):
    """The whole reason the knob exists: equal quota lifts the sparse strata, so
    the sampled SNV density sits below the pool's -- 2.5 vs 3.0 on 2026-08-30,
    and it took a day to trace because it looks exactly like losing markers."""
    pool = pd.DataFrame({"gene_id": [f"g{i}" for i in range(400)],
                         "stratum_snv": ["1"] * 40 + ["6+"] * 360,
                         "stratum_depth": ["mid"] * 400})
    got = random_sample(pool, 200, child_rng(42, "t"))
    assert len(got) == 200 and len(set(got)) == 200
    share = np.mean([g in set(pool.gene_id[:40]) for g in got])
    assert share < 0.25                       # tracks the pool's 10%, not 50%


def test_random_sampling_refuses_to_draw_the_whole_pool(cfg):
    """Returning everything and calling it a sample hides that the pool, not the
    quota, was the binding constraint."""
    pool = pd.DataFrame({"gene_id": ["g1", "g2"], "stratum_snv": ["1", "1"],
                         "stratum_depth": ["mid", "mid"]})
    with pytest.raises(ValueError, match="exceeds the pool"):
        random_sample(pool, 3, child_rng(42, "t"))


def test_the_two_eligibility_rules_are_different_questions(cfg):
    """paired asks about the covering/uncovered split it manufactures; natural
    asks whether the gene can be phased at all and can hold an ASTU effect."""
    pre = pd.DataFrame([{
        "gene_id": "g1", "chrom": "chr1", "snv_density_stratum": "3-5",
        "n_exonic_het_snv": 4,
        "isoform_flags": json.dumps([{"id": "i1", "covers_het_snv": 1, "n_snv": 4},
                                     {"id": "i2", "covers_het_snv": 0, "n_snv": 0}])}])
    counts = pd.DataFrame({"gene_id": ["g1", "g1"], "isoform_id": ["i1", "i2"],
                           "count": [10.0, 10.0]})
    row = recheck_eligibility(pre, counts)[0]
    assert row["paired_eligible"] is False      # needs 2 covering AND 2 uncovered
    assert row["natural_eligible"] is True      # 4 markers, 2 isoforms


def test_the_two_arm_keys_must_agree(cfg):
    """The arms are named in two distant places -- panels.mode decides what S3
    builds, platforms.<plat>.panels what S5 may realize and the gates expect --
    and nothing downstream compares them. Unchecked, mode=natural with platforms
    [F] makes S3 emit only R rows, S5 accept a request for F because the config
    permits it, and the panel filter fail on "no molecules": a message about
    molecules for a fault in the config (Codex 2026-08-30).

    Not derived one from the other: a mismatch is someone asking to deliver an
    arm the manifest never built, and deriving would silently repair it."""
    import tempfile
    import yaml
    from simulation.common.config import load_config as _load
    raw = yaml.safe_load(open(CFG))

    def _write(mutate, tmpdir):
        r = copy.deepcopy(raw)
        mutate(r)
        path = os.path.join(tmpdir, "c.yaml")
        with open(path, "w") as fh:
            yaml.safe_dump(r, fh)
        return path

    with tempfile.TemporaryDirectory() as tmp:
        for mode, panels in (("natural", ["F"]), ("paired", ["R"]), ("paired", ["Q"])):
            def m(r, mode=mode, panels=panels):
                r["panels"]["mode"] = mode
                r["platforms"] = {"ont": {"panels": panels}}
            with pytest.raises(ValueError, match="never builds"):
                _load(_write(m, tmp))

        # the shapes Codex pointed out were still getting through
        with pytest.raises(ValueError, match="missing or empty"):
            _load(_write(lambda r: r.pop("platforms"), tmp))
        with pytest.raises(ValueError, match="missing or empty"):
            _load(_write(lambda r: r.__setitem__("platforms", {}), tmp))
        for scalar in ("R", "FP", "F"):
            # set("FP") == {"F","P"} and set("R") == {"R"}: a scalar string
            # passes a membership test while being the wrong type, so it would
            # have been reported valid here and refused much later by s05
            def m(r, scalar=scalar):
                r["platforms"] = {"ont": {"panels": scalar}}
            with pytest.raises(ValueError, match="must be a list"):
                _load(_write(m, tmp))
        for bad_mode in ("Natural", "PAIRED", "", None, "r"):
            # unknown used to fall through to the paired branch, so every stage
            # after S3 -- none of which calls S3's _mode -- would accept and
            # operate under an invalid mode
            def m(r, bad_mode=bad_mode):
                r["panels"]["mode"] = bad_mode
            with pytest.raises(ValueError, match="panels.mode must be"):
                _load(_write(m, tmp))
    # and the matching pairs load
        # delivering FEWER arms than were built is a choice (ONT-only today);
        # delivering one that was never built is the error. The contract is
        # subset, not equality.
        for mode, panels in (("natural", ["R"]), ("paired", ["F", "P"]),
                             ("paired", ["F"])):
            def m(r, mode=mode, panels=panels):
                r["panels"]["mode"] = mode
                r["platforms"] = {"ont": {"panels": panels}}
            assert _load(_write(m, tmp))["panels"]["mode"] == mode


def test_a_manifest_mixing_arms_is_refused():
    """Two manifests concatenated pass the column validator -- every panel value
    is legal and (gene_id, panel) stays unique -- and S04 would then simulate
    three copies of those genes and fold all three into the depth calibration.
    Wrong molecule totals, wrong scaling factor, no error anywhere. Only a check
    on the shape of the whole file can see it (Codex 2026-08-30)."""
    from simulation.s03_sample_genes import assert_arm_shape
    ok_paired = pd.DataFrame({"gene_id": ["g1", "g1", "g2", "g2"],
                              "panel": ["F", "P", "F", "P"]})
    ok_nat = pd.DataFrame({"gene_id": ["g1", "g2"], "panel": ["R", "R"]})
    assert_arm_shape(ok_paired)
    assert_arm_shape(ok_nat)
    with pytest.raises(ValueError, match="never a mix"):
        assert_arm_shape(pd.DataFrame({"gene_id": ["g1", "g1", "g2"],
                                       "panel": ["F", "P", "R"]}))
    with pytest.raises(ValueError, match="an F row and a P row"):
        assert_arm_shape(pd.DataFrame({"gene_id": ["g1", "g2"],
                                       "panel": ["F", "P"]}))
    with pytest.raises(ValueError, match="never a mix"):
        assert_arm_shape(pd.DataFrame({"gene_id": [], "panel": []}))


def test_s04_refuses_a_mixed_manifest_read_from_disk(tmp_path):
    """The check has to sit at the CONSUMING boundary too. A manifest crosses a
    disk boundary between s03 and s04, and s04 is the stage that would simulate
    three copies of a gene and fold all three into the depth calibration --
    wrong totals, wrong scaling factor, no error (Codex 2026-08-30)."""
    from simulation.s04_generate_truth_manifest import main as s04_main
    iso = json.dumps([{"id": "t1", "covers_het_snv": 1, "p": 0.6},
                      {"id": "t2", "covers_het_snv": 1, "p": 0.4}])
    def row(panel):
        return dict(gene_id="G1", panel=panel, stratum_snv="1",
                    stratum_depth="mid", K_g=2, isoform_set=iso,
                    p_g=json.dumps([0.6, 0.4]), assigned_e=0.0, s_g=1,
                    delta_g=0.0, p_hapA=json.dumps([0.6, 0.4]),
                    p_hapB=json.dumps([0.6, 0.4]), rho_g=0.02, t_assigned=0.4,
                    v_g=json.dumps([1.0, -0.3]), e_g_ph=0.0, k_star="t1",
                    k_star_covers_het_snv=1, structural_unphasable_frac_A=0.0,
                    structural_unphasable_frac_B=0.0, n_g_real=400.0,
                    n_g_sim=None)
    path = tmp_path / "gene_manifest.csv"
    pd.DataFrame([row("F"), row("P"), row("R")]).to_csv(path, index=False)
    with pytest.raises(ValueError, match="never a mix"):
        s04_main(["--config", CFG, "--gene-map", str(path),
                  "--out-dir", str(tmp_path)])


def test_a_non_finite_count_is_refused_rather_than_becoming_a_nan_composition(cfg):
    """`NaN <= 0` is False, so a NaN count sails through the expression filter,
    makes cnts.sum() NaN and turns the whole composition into NaNs -- a wrong
    number rather than a rejected gene."""
    pre = pd.DataFrame([{
        "gene_id": "g1", "chrom": "chr1", "snv_density_stratum": "3-5",
        "n_exonic_het_snv": 4,
        "isoform_flags": json.dumps([{"id": "i1", "covers_het_snv": 1, "n_snv": 4},
                                     {"id": "i2", "covers_het_snv": 0, "n_snv": 0}])}])
    counts = pd.DataFrame({"gene_id": ["g1", "g1"], "isoform_id": ["i1", "i2"],
                           "count": [float("nan"), 10.0]})
    with pytest.raises(ValueError, match="non-finite count"):
        recheck_eligibility(pre, counts)


def test_the_gate_excludes_genes_no_read_length_could_phase(cfg):
    """老板 2026-08-30: 「大于等于两个 snv 不是在 annotation 上找。是 expr
    isoform」/「如果就只存在 rarely exp isoform 上没用。isoform 至少 10%」.

    Before this the criterion counted the ANNOTATION's markers, so a gene whose
    markers all sat on isoforms nobody transcribes passed the gate and then had
    no way to be phased at any read length -- 21 of them in the sampled 996.
    Counting on well-expressed isoforms removes them at the door instead of
    leaving them to surface later as an unexplained floor on the phasable rate.
    """
    from simulation.s03_sample_genes import sample_genes
    base = os.path.join(os.path.dirname(CFG), "..", "research", "benchmarks",
                        "hg005_sim")
    c = _natural(cfg)
    c["platforms"] = {"ont": {"panels": ["R"]}}
    manifest, ledger = sample_genes(
        c,
        pd.read_csv(os.path.join(base, "gene_precompute_a50base.csv.gz")),
        pd.read_csv(os.path.join(base, "isoform_counts.csv")),
        pd.read_csv(os.path.join(base, "depth_table.csv")))
    row = {k: n for k, n, _ in ledger}
    assert row["markers_on_no_expressed_isoform"] == 0
    # and the manifest agrees -- the ledger is not the only place this could be
    # wrong, and the two are computed from different objects
    assert all(any(d["covers_het_snv"] for d in json.loads(cell))
               for cell in manifest["isoform_set"])
    assert manifest["e_g_ph"].notna().all()


def test_markers_are_counted_as_a_union_over_well_expressed_isoforms():
    """Three things this must get right, each of which was wrong in some earlier
    version of the criterion:
      * the ANNOTATION's count is not the gene's usable count;
      * a marker on a 1%-expressed isoform does not count;
      * two isoforms each carrying "1" may be carrying the SAME one, so counts
        cannot be summed -- the quantity is a union.
    """
    from simulation.s03_sample_genes import natural_markers
    flags = [{"id": "big", "covers_het_snv": 1, "n_snv": 1, "snv_ids": ["s1"]},
             {"id": "also", "covers_het_snv": 1, "n_snv": 1, "snv_ids": ["s1"]},
             {"id": "rare", "covers_het_snv": 1, "n_snv": 5,
              "snv_ids": [f"s{i}" for i in range(2, 7)]}]
    counts = {"big": 50.0, "also": 49.0, "rare": 1.0}       # rare is 1%
    n, n_q, exact = natural_markers(flags, counts, 0.10)
    assert (n, n_q, exact) == (1, 2, True), \
        "the rare isoform's five markers must not count, and the two shared " \
        "ones are ONE marker, not two"
    # lift the threshold's victim into range and the union grows properly
    n, n_q, _ = natural_markers(flags, {"big": 50.0, "also": 25.0, "rare": 25.0},
                                0.10)
    assert (n, n_q) == (6, 3)
    # a precompute without snv_ids cannot union: the fallback is the per-isoform
    # maximum, a LOWER bound, and it says so rather than pretending
    old = [{k: v for k, v in f.items() if k != "snv_ids"} for f in flags]
    n, _, exact = natural_markers(old, {"big": 50.0, "also": 25.0, "rare": 25.0},
                                  0.10)
    assert exact is False and n == 5
    # nothing expressed at all
    assert natural_markers(flags, {"big": 0.0, "also": 0.0, "rare": 0.0},
                           0.10) == (0, 0, True)
