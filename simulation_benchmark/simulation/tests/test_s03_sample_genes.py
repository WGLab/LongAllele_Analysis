"""S3 sampling tests: expressed-isoform eligibility recheck, quota/floor
sampling determinism, panel isoform-set semantics (F drops uncovered, P keeps),
tier/sign assignment, injection exactness on manifest rows, ledger accounting,
and the paired-panel invariants of design §4 F1-F8."""

import json
import os
import sys
import tempfile

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", ".."))

from simulation.common.config import load_config
from simulation.s03_sample_genes import (recheck_eligibility, sample_genes,
                                         stratified_quota_sample, main as s3_main)
from simulation.common.rng import child_rng

CFG_PATH = os.path.join(os.path.dirname(__file__), "..", "sim_config.yaml")


def _precompute(n_genes=60):
    rows = []
    for i in range(n_genes):
        # two uncovered isoforms: F1 requires n_unc >= 2 as well, so the
        # hidden block has an internal composition at all
        flags = [{"id": f"g{i}t1", "covers_het_snv": 1, "n_snv": 2},
                 {"id": f"g{i}t2", "covers_het_snv": 1, "n_snv": 1},
                 {"id": f"g{i}t3", "covers_het_snv": 0, "n_snv": 0},
                 {"id": f"g{i}t4", "covers_het_snv": 0, "n_snv": 0}]
        rows.append(dict(gene_id=f"g{i}", chrom="chr1", n_isoforms=4,
                         n_isoforms_covering=2, n_exonic_het_snv=3,
                         snv_density_stratum=["1", "2", "3-5"][i % 3],
                         panel_f_constructible=1, panel_p_constructible=1,
                         exonic_snv_ids="", isoform_flags=json.dumps(flags)))
    return pd.DataFrame(rows)


def _counts(n_genes=60, drop_uncovered_for=(), drop_cov2_for=()):
    rows = []
    for i in range(n_genes):
        rows.append(dict(gene_id=f"g{i}", isoform_id=f"g{i}t1", count=60 + i))
        if f"g{i}" not in drop_cov2_for:
            rows.append(dict(gene_id=f"g{i}", isoform_id=f"g{i}t2", count=30))
        if f"g{i}" not in drop_uncovered_for:
            rows.append(dict(gene_id=f"g{i}", isoform_id=f"g{i}t3", count=10))
        rows.append(dict(gene_id=f"g{i}", isoform_id=f"g{i}t4", count=7))
    return pd.DataFrame(rows)


def _depth(n_genes=60):
    return pd.DataFrame([dict(gene_id=f"g{i}", n_reads=100 + 40 * i)
                         for i in range(n_genes)])


def _cfg(quota=15, floor=1):
    """The PAIRED arm, stated rather than borrowed.

    The production config is whatever the campaign runs today -- natural / ONT /
    [R] since 2026-08-31 -- and this file tests the paired construction. Reading
    the live mode made every test here go red the moment the campaign switched
    arms, which is a false alarm about code that had not changed."""
    cfg = load_config(CFG_PATH)
    cfg["panels"]["mode"] = "paired"
    cfg["genes"]["sampling"] = "stratified"
    cfg["platforms"] = {"ont": {"panels": ["F", "P"]}}
    cfg["panels"]["target_per_panel"] = quota
    cfg["panels"]["min_per_stratum"] = floor
    return cfg


def test_eligibility_recheck_on_expression():
    pre = _precompute(3)
    # g1 drops to one expressed uncovered isoform → the hidden block has no
    # internal shape; g2 drops to one covering isoform → the effect has nowhere
    # to live. Either one disqualifies the gene from the paired set.
    counts = _counts(3, drop_uncovered_for=("g1",), drop_cov2_for=("g2",))
    rows = {r["gene_id"]: r for r in recheck_eligibility(pre, counts)}
    # paired design: a gene qualifies only if BOTH versions are constructible,
    # so losing either side disqualifies it outright
    assert rows["g0"]["paired_eligible"]
    assert not rows["g1"]["paired_eligible"]      # no expressed uncovered isoform
    assert not rows["g2"]["paired_eligible"]      # only one covering isoform


def test_sampling_quota_floor_and_determinism():
    cfg = _cfg(quota=15, floor=1)
    m1, ledger1 = sample_genes(cfg, _precompute(), _counts(), _depth())
    m2, _ = sample_genes(cfg, _precompute(), _counts(), _depth())
    assert m1.equals(m2)                                  # deterministic
    counts = m1["panel"].value_counts().to_dict()
    assert counts["F"] == 15 and counts["P"] == 15
    # paired: the two versions are the SAME genes, not disjoint sets
    assert (set(m1.loc[m1["panel"] == "F", "gene_id"])
            == set(m1.loc[m1["panel"] == "P", "gene_id"]))
    led = {k: n for k, n, _ in ledger1}
    # 60 eligible, minus the top-expression tail excluded BEFORE sampling
    # (老板 2026-08-30: exclude at sampling, do not cap afterwards). The two
    # numbers must add back up, or genes went missing somewhere unnamed.
    assert led["candidate_pool_eligible"] + led["excluded_above_quantile"] == 60
    assert led["excluded_above_quantile"] > 0
    # every (snv, depth) stratum present in a panel got >= floor where possible
    f_rows = m1[m1["panel"] == "F"]
    assert f_rows.groupby(["stratum_snv", "stratum_depth"]).size().min() >= 1


def test_panel_isoform_set_semantics_and_injection():
    cfg = _cfg(quota=10, floor=1)
    manifest, _ = sample_genes(cfg, _precompute(), _counts(), _depth())
    for _, r in manifest.iterrows():
        iso = json.loads(r["isoform_set"])
        p_a = np.array(json.loads(r["p_hapA"]))
        p_b = np.array(json.loads(r["p_hapB"]))
        if r["panel"] == "F":
            assert all(f["covers_het_snv"] == 1 for f in iso)      # F: covering only
            assert r["structural_unphasable_frac_A"] == 0.0
        else:
            assert any(f["covers_het_snv"] == 0 for f in iso)      # P: keeps uncovered
            assert r["structural_unphasable_frac_A"] > 0.0
        if r["assigned_e"] == 0:
            assert np.allclose(p_a, p_b) and r["delta_g"] == 0.0
        else:
            k = int(np.argmax(json.loads(r["p_g"])))
            assert abs(np.log2(p_a[k] / p_b[k]) - r["assigned_e"]) < 1e-6
            assert r["s_g"] in (-1, 1)
        assert pd.isna(r["n_g_sim"])                               # S4 fills


def test_reads_floor_and_cli():
    with tempfile.TemporaryDirectory() as tmp:
        pre, cnt, dep = _precompute(30), _counts(30), _depth(30)
        dep.loc[dep["gene_id"] == "g0", "n_reads"] = 5      # below floor 20
        pre_p = os.path.join(tmp, "pre.csv"); pre.to_csv(pre_p, index=False)
        cnt_p = os.path.join(tmp, "cnt.csv"); cnt.to_csv(cnt_p, index=False)
        dep_p = os.path.join(tmp, "dep.csv"); dep.to_csv(dep_p, index=False)
        import yaml
        with open(CFG_PATH) as fh:
            raw = yaml.safe_load(fh)
        raw["panels"]["target_per_panel"] = 8
        raw["panels"]["min_per_stratum"] = 1
        cfg_p = os.path.join(tmp, "cfg.yaml")
        with open(cfg_p, "w") as fh:
            yaml.safe_dump(raw, fh)
        s3_main(["--config", cfg_p, "--precompute", pre_p,
                 "--isoform-counts", cnt_p, "--depth-table", dep_p,
                 "--out-dir", tmp])
        man = pd.read_csv(os.path.join(tmp, "gene_manifest.csv"))
        led = pd.read_csv(os.path.join(tmp, "sampling_ledger.csv"))
        assert "g0" not in set(man["gene_id"])              # floored out
        assert int(led.set_index("step").loc["below_reads_floor", "n"]) == 1
        assert os.path.exists(os.path.join(tmp, "provenance_s03_sample_genes.json"))


# --------------------------------------------------------------------------
# Paired-panel invariants (design §4 F1-F8)
# --------------------------------------------------------------------------

def _paired_manifest(quota=12):
    return sample_genes(_cfg(quota=quota, floor=1), _precompute(), _counts(),
                        _depth())[0]


def test_shared_truth_is_identical_across_the_two_versions():
    """F7 #2. The effect/dispersion draws used to happen inside the per-panel
    row builder, which gave the same gene a different e_g in each version --
    invisible in the output, and the pairing the design rests on would have been
    fictional."""
    m = _paired_manifest()
    f = m[m.panel == "F"].set_index("gene_id").sort_index()
    p = m[m.panel == "P"].set_index("gene_id").sort_index()
    assert list(f.index) == list(p.index)
    for col in ("assigned_e", "s_g", "rho_g", "t_assigned", "n_g_real",
                "stratum_snv", "stratum_depth"):
        assert f[col].equals(p[col]), col


def test_baseline_unphasable_mass_equals_assigned_t():
    """F7 #7: t is a property of the BASELINE, and there it is exact."""
    m = _paired_manifest()
    for _, r in m[m.panel == "P"].iterrows():
        base = np.array(json.loads(r["p_g"]))
        cov = np.array([d["covers_het_snv"] == 1
                        for d in json.loads(r["isoform_set"])])
        assert abs(base[~cov].sum() - r["t_assigned"]) < 1e-9
    # F carries the same t (a per-gene design factor) but realizes none of it
    assert (m.loc[m.panel == "F", "structural_unphasable_frac_A"] == 0).all()
    assert (m.loc[m.panel == "F", "structural_unphasable_frac_B"] == 0).all()


def test_F_baseline_equals_P_baseline_restricted_to_covering():
    """F7 #8. Block scaling keeps within-block ratios, so conditional on being
    phasable the two versions have the same isoform composition -- this is the
    mechanical half of the claim that the versions differ only by the mass that
    can never be phased."""
    m = _paired_manifest()
    f = m[m.panel == "F"].set_index("gene_id")
    p = m[m.panel == "P"].set_index("gene_id")
    for gid in f.index:
        fp = np.array(json.loads(f.at[gid, "p_g"]))
        pb = np.array(json.loads(p.at[gid, "p_g"]))
        cov = np.array([d["covers_het_snv"] == 1
                        for d in json.loads(p.at[gid, "isoform_set"])])
        assert np.allclose(fp, pb[cov] / pb[cov].sum(), atol=1e-8)


def test_effect_spans_the_uncovered_block_so_realized_fracs_move():
    """F3/F4. The effect must be able to shift mass across the phasable
    boundary; if frac_A == frac_B for every gene with a nonzero effect, the
    injection was confined to the covering block and Panel-P has stopped being
    a test."""
    m = _paired_manifest(quota=40)
    p = m[(m.panel == "P") & (m.assigned_e != 0)]
    moved = (p.structural_unphasable_frac_A
             != p.structural_unphasable_frac_B).mean()
    assert moved == 1.0, f"only {moved:.0%} of genes moved mass across the block"


def test_k_star_block_is_recorded_and_tracks_t():
    """The dominant isoform's block decides whether a phasable-only view sees an
    attenuated effect or nothing at all, and t all but selects it -- so it is
    recorded per gene rather than left to be re-derived downstream."""
    m = _paired_manifest(quota=40)
    p = m[m.panel == "P"]
    assert set(p.k_star_covers_het_snv.unique()) <= {0, 1}
    for _, r in p.iterrows():
        iso = json.loads(r["isoform_set"])
        k = int(np.argmax(json.loads(r["p_g"])))
        assert r["k_star"] == iso[k]["id"]
        assert r["k_star_covers_het_snv"] == iso[k]["covers_het_snv"]
    assert (m.loc[m.panel == "F", "k_star_covers_het_snv"] == 1).all()


def test_acceptance_checker_passes_on_a_real_manifest_and_catches_a_break():
    from simulation.tools.check_paired_panels import check
    m = _paired_manifest(quota=20)
    results, diag = check(m)
    failed = [(c, msg) for c, ok, msg in results if ok is False]
    assert not failed, failed
    assert "mean_frac_minus_t" in diag
    # the failure mode 10' exists for: someone "tidies up" a realized fraction
    # back onto the assigned t. Nothing else notices -- the manifest still looks
    # entirely reasonable -- and it deletes the cross-block movement Panel-P is
    # built to test.
    tidied = m.copy()
    i = tidied.index[tidied.panel == "P"][0]
    for col in ("structural_unphasable_frac_A", "structural_unphasable_frac_B"):
        tidied.loc[i, col] = tidied.loc[i, "t_assigned"]
    assert "10'" in [c for c, ok, _ in check(tidied)[0] if ok is False]
    # and a shared-truth divergence is caught by 2
    split = m.copy()
    j = split.index[split.panel == "P"][0]
    split.loc[j, "assigned_e"] = float(split.loc[j, "assigned_e"]) + 0.3
    assert 2 in [c for c, ok, _ in check(split)[0] if ok is False]


def test_direction_reaches_the_phasable_subset():
    """The whole point of the direction vector. Under the old k*-only rule every
    non-k* isoform moved by one common factor, so whenever k* was unphasable the
    phasable subset was byte-identical between haplotypes and no method could
    see anything, at any effect size."""
    m = _paired_manifest(quota=40)
    p = m[(m.panel == "P") & (m.assigned_e != 0)]
    blind = 0
    for _, r in p.iterrows():
        cov = np.array([d["covers_het_snv"] == 1
                        for d in json.loads(r["isoform_set"])])
        a = np.array(json.loads(r["p_hapA"]))[cov]
        b = np.array(json.loads(r["p_hapB"]))[cov]
        blind += np.abs(a / a.sum() - b / b.sum()).max() < 1e-12
    assert blind == 0, f"{blind}/{len(p)} genes carry no phasable signal at all"
    # and the effect a phasable-only method can see is recorded, not left to be
    # rediscovered downstream
    assert p.e_g_ph.notna().all()
    assert (np.sign(p.e_g_ph) == np.sign(p.assigned_e)).mean() > 0.5


def test_direction_is_drawn_per_version_and_anchored_on_its_own_k_star():
    """v is indexed by isoform, and the two versions hold different isoform sets,
    so it is drawn per version. Each one anchors on its own k*, which is what
    keeps the effect solvable; a single shared direction would leave the anchor
    off k* in one version, where the effect is often unreachable outright."""
    m = _paired_manifest(quota=30)
    for _, row in m.iterrows():
        v = np.array(json.loads(row["v_g"]))
        iso = json.loads(row["isoform_set"])
        k = [d["id"] for d in iso].index(row["k_star"])
        assert v[k] == v.max() == 1.0, (row["gene_id"], row["panel"])
        assert len(np.unique(v)) == v.size
        cov = np.array([d["covers_het_snv"] == 1 for d in iso])
        assert np.ptp(v[cov]) > 0
        if row["panel"] == "P":
            assert np.ptp(v[~cov]) > 0
    # the versions are paired on gene and gene expression, not on isoform-level
    # quantities -- those cannot match, the isoform sets differ
    f = m[m.panel == "F"].set_index("gene_id")
    p = m[m.panel == "P"].set_index("gene_id")
    assert f["n_g_real"].equals(p["n_g_real"])
    assert f["assigned_e"].equals(p["assigned_e"])


def test_indicator_direction_reproduces_the_old_k_star_only_rule():
    """The migration path: the direction form with v = indicator(k*) is the
    earlier rule exactly, which is what lets the pre-direction regression tests
    keep meaning something."""
    from simulation.s04_generate_truth_manifest import (inject_effect_direction,
                                                        inject_effect_logit)
    rng = np.random.default_rng(3)
    for _ in range(50):
        p = rng.dirichlet(np.full(int(rng.integers(2, 7)), 1.5))
        e = float(rng.choice([0.05, 0.25, 0.5])) * rng.choice([-1, 1])
        a1, b1, d1 = inject_effect_logit(p, e)
        v = np.zeros(len(p)); v[int(np.argmax(p))] = 1.0
        a2, b2, d2 = inject_effect_direction(p, e, v=v)
        assert np.allclose(a1, a2) and np.allclose(b1, b2)
        assert abs(d1 - d2) < 1e-9


def test_injection_refuses_a_direction_whose_peak_is_not_at_k_star():
    """Solving anyway is not an option: measured over the genes where a shared
    anchor lands off k*, the requested effect is unreachable in 76% and es(delta)
    is non-monotone in 81%, so bisection would return an arbitrary root."""
    import pytest
    from simulation.s04_generate_truth_manifest import inject_effect_direction
    p = np.array([0.5, 0.3, 0.2])
    with pytest.raises(ValueError, match="maximum at k"):
        inject_effect_direction(p, 0.5, v=np.array([0.1, 1.0, -0.4]), k_star=0)


def test_injection_refuses_non_finite_and_survives_a_near_constant_direction():
    """Two things Codex's review put a finger on. The tolerance test is
    `abs(achieved - e) > 1e-6`, and that comparison is False for nan -- so a
    non-finite result would have been returned as ground truth rather than
    raising. And exp overflows above ~709.8, which a direction of scale 1
    reaches at |delta| ~ 1420, inside the range the bracketing loop walks
    through; shifting before exponentiating removes that entirely."""
    from simulation.s04_generate_truth_manifest import inject_effect_direction
    for gap in (1e-3, 5e-4, 1e-4):
        v = np.array([1.0, 1.0 - gap])
        a, b, delta = inject_effect_direction(np.array([0.5, 0.5]), 1.0, v=v,
                                              k_star=0)
        assert np.isfinite(a).all() and np.isfinite(b).all()
        assert (a > 0).all() and (b > 0).all()
        assert abs(np.log2(a[0] / b[0]) - 1.0) < 1e-9, gap
    assert delta > 1420          # past where the unshifted form overflowed


def test_direction_draw_names_the_reason_for_a_one_member_block():
    """No number of redraws fixes a block that has one member, so it should say
    so rather than retry 64 times and report bad luck."""
    import pytest
    from simulation.s04_generate_truth_manifest import draw_direction_vector
    rng = np.random.default_rng(1)
    for mask in (np.array([True]), np.array([True, False])):
        with pytest.raises(ValueError, match="one member"):
            draw_direction_vector(rng, mask, 0)


def test_checker_catches_a_haplotype_pair_that_realizes_the_wrong_effect():
    """The defining equation of the artifact. Every other check passes on a
    manifest whose haplotype vectors realize an effect other than the assigned
    one -- 10' recomputes the unphasable fraction, which is a different
    quantity -- and every downstream accuracy number is scored against it."""
    from simulation.tools.check_paired_panels import check
    from simulation.s04_generate_truth_manifest import inject_effect_direction
    m = _paired_manifest(quota=20)
    assert not [c for c, ok, _ in check(m)[0] if ok is False]
    wrong = m.copy()
    i = next(j for j in wrong.index if wrong.loc[j, "assigned_e"] != 0)
    r = wrong.loc[i]
    a, b, _ = inject_effect_direction(np.array(json.loads(r["p_g"])),
                                      float(r["assigned_e"]) * 1.5,
                                      v=np.array(json.loads(r["v_g"])),
                                      k_star=_ids_of(r).index(r["k_star"]))
    wrong.loc[i, "p_hapA"] = json.dumps(list(a))
    wrong.loc[i, "p_hapB"] = json.dumps(list(b))
    assert 14 in [c for c, ok, _ in check(wrong)[0] if ok is False]


def _ids_of(row):
    return [d["id"] for d in json.loads(row["isoform_set"])]


def test_a_stratum_cell_thinner_than_the_floor_is_reported_not_swallowed():
    """The floor is applied as min(floor, cell size), so a thin cell just
    contributes fewer genes and the run completes normally. The stratum with
    the least supply is then the one that quietly gets least coverage -- and
    low depth, where supply is thinnest, is exactly where phasing and testing
    are hardest."""
    cfg = _cfg(quota=15, floor=1)
    manifest, ledger = sample_genes(cfg, _precompute(), _counts(), _depth())
    led = {k: (n, note) for k, n, note in ledger}
    assert led["cells_below_floor"][0] == 0

    report = {}
    pool = pd.DataFrame([{"gene_id": f"x{i}", "stratum_snv": "1",
                          "stratum_depth": ["low", "mid"][i % 2]}
                         for i in range(5)])          # 3 low, 2 mid
    got = stratified_quota_sample(pool, 5, 4, np.random.default_rng(0),
                                  report=report)
    assert ("1", "mid") in report and report[("1", "mid")]["supply"] == 2
    assert len(got) <= 5


def test_the_top_expression_tail_is_excluded_not_capped():
    """老板 2026-08-30: "sample gene 的时候不选 95 quantile 以上的". Capping kept
    those genes in the panel carrying a fabricated n_g, and gave the simulated
    depth distribution a shape the real one does not have — which is why the
    per-cell and per-gene scales could not be aligned at the same time. After
    exclusion every surviving n_g is a real count."""
    cfg = _cfg(quota=15, floor=1)
    manifest, ledger = sample_genes(cfg, _precompute(), _counts(), _depth())
    led = {k: n for k, n, _ in ledger}
    assert led["excluded_above_quantile"] > 0

    # nothing sampled sits above the cut
    dep = _depth().set_index("gene_id")["n_reads"]
    kept = dep[dep.index.isin(set(manifest.gene_id))]
    q = cfg["genes"]["exclude_above_quantile"]
    assert kept.max() <= np.quantile(dep[dep >= cfg["genes"]["min_reads_floor"]], q)

    # and turning it off keeps them
    import copy
    off = copy.deepcopy(cfg); off["genes"]["exclude_above_quantile"] = None
    m2, l2 = sample_genes(off, _precompute(), _counts(), _depth())
    assert {k: n for k, n, _ in l2}["excluded_above_quantile"] == 0
    assert {k: n for k, n, _ in l2}["candidate_pool_eligible"] > \
        led["candidate_pool_eligible"]


if __name__ == "__main__":
    for name, fn in sorted(globals().items()):
        if name.startswith("test_"):
            fn()
            print(f"ok {name}")
