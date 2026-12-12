"""S4 math-core tests (ROADMAP §5.1).

Covers: logit injection exactness (assigned_e naming, Codex-R3 #3); E[α]=α_r and
ρ→0 degeneracy; Dirichlet-Multinomial moments; conditional allocation conservation;
pre-allocation scaling (approximate shape invariance — Spearman + quantile deviation,
Codex-R2 SF5); dnull nullity (Codex-R2 B2); seed determinism; D9/D12 registry
properties; molecule-count conservation across the full generate_run path.
"""

import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", ".."))

from simulation.common.config import load_config
from simulation.common.rng import child_rng
from simulation.s04_generate_truth_manifest import (
    inject_effect_logit, structural_unphasable_frac, make_barcodes,
    calibrate_scaling_factor, scale_gene_totals, apply_depth_scaling,
    allocate_reads_to_cells, split_haps, assign_isoforms, effective_vectors,
    generate_run, main as s04_main)

CFG_PATH = os.path.join(os.path.dirname(__file__), "..", "sim_config.yaml")
REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))


def _spearman(x, y):
    rx = np.argsort(np.argsort(x)).astype(float)
    ry = np.argsort(np.argsort(y)).astype(float)
    rx -= rx.mean(); ry -= ry.mean()
    return float((rx * ry).sum() / np.sqrt((rx**2).sum() * (ry**2).sum()))


def test_logit_injection_exact():
    for p, e in [((0.6, 0.3, 0.1), 1.0), ((0.9, 0.1), 0.5), ((0.6, 0.3, 0.1), 0.05),
                 ((0.5, 0.25, 0.25), -0.5), ((0.6, 0.4), 0.0)]:
        p_A, p_B, delta = inject_effect_logit(p, e)
        k = int(np.argmax(p))
        assert abs(np.log2(p_A[k] / p_B[k]) - e) < 1e-6, (p, e)
        assert np.isclose(p_A.sum(), 1) and np.isclose(p_B.sum(), 1)
        assert (p_A > 0).all() and (p_A < 1).all()          # no truncation ever
        if e == 0:
            assert delta == 0 and np.allclose(p_A, p_B)
    # design v2.2 numeric example: p_k*=0.9, e=0.5 (old multiplicative法 only 0.39)
    p_A, p_B, _ = inject_effect_logit((0.9, 0.1), 0.5)
    assert abs(np.log2(p_A[0] / p_B[0]) - 0.5) < 1e-6
    assert abs(p_A[0] - 0.973) < 5e-3 and abs(p_B[0] - 0.689) < 5e-3
    # near-boundary robustness (Codex-CR SF10): extreme p_k* both directions
    for p, e in [((0.999, 0.001), 0.5), ((0.999, 0.001), -0.5),
                 ((0.001, 0.999), 0.5)]:
        p_A, p_B, _ = inject_effect_logit(p, e)
        kk = int(np.argmax(p))
        assert abs(np.log2(p_A[kk] / p_B[kk]) - e) < 1e-6, (p, e)
        assert (p_A > 0).all() and (p_A < 1).all() and (p_B > 0).all() and (p_B < 1).all()
    # invalid inputs rejected
    for bad_call in (lambda: inject_effect_logit((0.6, 0.4), float("nan")),
                     lambda: inject_effect_logit((0.6, 0.5), 0.1),
                     lambda: inject_effect_logit((0.6, 0.4), 0.1, k_star=5)):
        try:
            bad_call()
            raise AssertionError("invalid input must raise")
        except (ValueError, RuntimeError):
            pass


def test_structural_unphasable_frac():
    assert structural_unphasable_frac([0.6, 0.3, 0.1], [1, 1, 0]) == 0.1
    assert structural_unphasable_frac([0.5, 0.5], [1, 1]) == 0.0


def test_alpha_expectation_and_rho_degeneracy():
    rng = child_rng(42, "test", "alpha")
    n_gc = np.full(4000, 50)
    # ρ=0: exact binomial with fixed alpha — mean tight around 0.3
    nA = split_haps(n_gc, 0.3, 0.0, rng)
    est = nA.sum() / n_gc.sum()
    assert abs(est - 0.3) < 0.01
    # ρ>0: E[α]=α_r still holds, variance visibly larger
    nA_disp = split_haps(n_gc, 0.3, 0.1, rng)
    est_disp = nA_disp.sum() / n_gc.sum()
    assert abs(est_disp - 0.3) < 0.02
    assert nA_disp.var() > nA.var() * 1.5


def test_dirichlet_multinomial_moments():
    rng = child_rng(42, "test", "dm")
    p = np.array([0.6, 0.3, 0.1])
    counts = assign_isoforms(np.full(3000, 40), p, 63.0, rng)
    frac = counts.sum(axis=0) / counts.sum()
    assert np.abs(frac - p).max() < 0.02
    assert (counts.sum(axis=1) == 40).all()          # multinomial conservation


def test_allocation_conservation_and_phi_zero():
    rng = child_rng(42, "test", "alloc")
    ell = np.abs(rng.normal(4000, 800, 500)) + 1
    n = allocate_reads_to_cells(1234, ell, 1.0, rng)
    assert n.sum() == 1234
    n0 = allocate_reads_to_cells(1_000_000, ell, 0.0, rng)  # φ→0: pure size weighting
    corr = np.corrcoef(n0, ell)[0, 1]                       # noise sd ≪ signal sd at 1M
    assert corr > 0.98


def test_scaling_shape_invariance():
    cfg = load_config(CFG_PATH)
    cfg["depth"]["scaling_target_reads_per_cell"] = 500.0  # arbitrary fixture: these test the
    # calibration mechanics, so they state a target instead of inheriting the
    # production one, which has changed three times in three days.
    rng = child_rng(42, "test", "scaling")
    n_hg = np.exp(rng.normal(6.96, 1.39, 2000))              # design's empirical scale
    s = calibrate_scaling_factor(n_hg, 2000, cfg["depth"]["scaling_target_reads_per_cell"])
    scaled = scale_gene_totals(n_hg, s)
    assert abs(scaled.sum() / 2000 - cfg["depth"]["scaling_target_reads_per_cell"]) \
        / cfg["depth"]["scaling_target_reads_per_cell"] < 0.01
    keep = scaled > 0
    rho = _spearman(n_hg[keep], scaled[keep])
    assert rho >= cfg["scaling_test"]["spearman_min"]
    q_orig = np.quantile(n_hg[keep] / n_hg[keep].sum(), [0.25, 0.5, 0.75])
    q_scal = np.quantile(scaled[keep] / scaled[keep].sum(), [0.25, 0.5, 0.75])
    assert np.abs(q_orig - q_scal).max() / q_orig.max() < cfg["scaling_test"]["quantile_dev_max"]


def _toy_gene_map():
    p_A, p_B, delta = inject_effect_logit([0.6, 0.3, 0.1], 0.5)
    return [dict(gene_id="G1", panel="F", isoform_ids=["t1", "t2", "t3"],
                 covers_mask=[1, 1, 1], p_g=[0.6, 0.3, 0.1],
                 p_hapA=list(p_A), p_hapB=list(p_B), assigned_e=0.5,
                 rho_g=0.03, n_g_sim=300),
            dict(gene_id="G2", panel="P", isoform_ids=["u1", "u2"],
                 covers_mask=[1, 0], p_g=[0.7, 0.3],
                 p_hapA=[0.8, 0.2], p_hapB=[0.6, 0.4], assigned_e=0.42,
                 rho_g=0.0, n_g_sim=200)]


def test_dnull_nullity_and_effective_vectors():
    cfg = load_config(CFG_PATH)
    g = _toy_gene_map()[0]
    pA, pB, e = effective_vectors(g, cfg["runs"]["dnull"])
    assert e == 0.0 and np.allclose(pA, pB) and np.allclose(pA, g["p_g"])
    pA2, pB2, e2 = effective_vectors(g, cfg["runs"]["a30"])
    assert e2 == 0.5 and not np.allclose(pA2, pB2)


def test_generate_run_conservation_and_determinism():
    cfg = load_config(CFG_PATH)
    cfg["cells"]["n_per_run"] = 50                       # toy scale
    gm = _toy_gene_map()
    cells, mol, gr_rows, serial = generate_run(cfg, REPO_ROOT, "a30", gm, None)
    # molecule conservation: rows == Σ n_g_sim
    assert len(mol) == sum(g["n_g_sim"] for g in gm) == serial
    # registry properties: barcodes unique, ℓ_c positive
    assert cells["cell_barcode"].is_unique and (cells["ell_c"] > 0).all()
    # D9: disjoint across runs
    cells_b, _, _, _ = generate_run(cfg, REPO_ROOT, "a50", gm, None)
    assert not set(cells["cell_barcode"]) & set(cells_b["cell_barcode"])
    # determinism: regeneration is identical
    _, mol2, _, _ = generate_run(cfg, REPO_ROOT, "a30", gm, None)
    assert mol.equals(mol2)
    # dnull PARAMETER nullity (Codex-CR N14: this checks effective vectors, not
    # stochastic realized proportions — those fluctuate at finite n by design)
    _, mol_dn, gr_dn, _ = generate_run(cfg, REPO_ROOT, "dnull", gm, None)
    row = [r for r in gr_dn if r["gene_id"] == "G1"][0]
    assert row["effective_e"] == 0.0
    assert np.allclose(row["effective_p_hapA"], row["effective_p_hapB"])
    # structural truth quantity (D11): Panel-P gene, uncovered isoform p sums
    rowP = [r for r in gr_dn if r["gene_id"] == "G2"][0]
    assert abs(rowP["effective_structural_unphasable_frac_A"] - 0.3) < 1e-9




def test_apply_depth_scaling_fills_and_rejects_stale():
    cfg = load_config(CFG_PATH)
    cfg["depth"]["scaling_target_reads_per_cell"] = 500.0  # arbitrary fixture: these test the
    # calibration mechanics, so they state a target instead of inheriting the
    # production one, which has changed three times in three days.

    gm = [dict(gene_id=f"G{i}", n_g_real=100.0 * (i + 1), n_g_sim=None)
          for i in range(5)]
    s, summary = apply_depth_scaling(cfg, gm)
    assert all(g["n_g_sim"] == int(round(g["n_g_real"] * s)) for g in gm)
    n_cells = cfg["cells"]["n_per_run"]
    target = cfg["depth"]["scaling_target_reads_per_cell"]
    assert abs(summary["mean_reads_per_cell"] - target) / target < 0.01
    assert summary["scaling_source"] == "calibrated"
    assert summary["scaling_factor_multiplies"] == "n_g_real"


def test_s04_no_longer_caps_anything():
    """The top-expression tail is excluded when genes are SAMPLED (s03), not
    capped here. Capping left a gene in the panel carrying a fabricated n_g and
    gave the simulated depth distribution a shape the real one does not have —
    which is why per-cell and per-gene alignment could never both hold. With
    nothing fabricated, n_g_sim is n_g_real times one constant, exactly.
    """
    cfg = load_config(CFG_PATH)
    cfg["depth"]["scaling_target_reads_per_cell"] = 500.0  # arbitrary fixture: these test the
    # calibration mechanics, so they state a target instead of inheriting the
    # production one, which has changed three times in three days.
    assert "n_g_winsorize_quantile" not in cfg["depth"]
    genes = [dict(gene_id=f"g{i}", panel="F", n_g_real=float(v))
             for i, v in enumerate([100] * 19 + [1_000_000])]   # one mega-gene
    gmap = [dict(g) for g in genes]
    s, summary = apply_depth_scaling(cfg, gmap)
    assert summary["scaling_factor_multiplies"] == "n_g_real"
    assert summary["total_n_g_real"] == sum(g["n_g_real"] for g in genes)
    # every gene, the mega one included, is its OWN real count times s -- not
    # some shared cap. Rounding is the only departure allowed (n_g_sim is an
    # integer), so the test is |n_g_sim - s*n_g_real| <= 0.5 rather than equal
    # ratios: identical ratios would fail on rounding alone and say nothing
    # about capping.
    for g in gmap:
        assert abs(g["n_g_sim"] - s * g["n_g_real"]) <= 0.5, g
    mega = max(gmap, key=lambda g: g["n_g_real"])
    assert mega["n_g_sim"] > 100 * max(
        g["n_g_sim"] for g in gmap if g is not mega)   # not clipped to the pack

def test_s04_cli_end_to_end_performs_scaling():
    """Codex-CR B1: the CLI path itself must scale, emit gene_manifest_final and
    provenance with the calibrated s — not just expose helper functions."""
    import json
    import tempfile
    import yaml
    import pandas as pd

    with tempfile.TemporaryDirectory() as tmp:
        with open(CFG_PATH) as fh:
            cfg_raw = yaml.safe_load(fh)
        cfg_raw["cells"]["n_per_run"] = 20
        cfg_raw["depth"]["scaling_target_reads_per_cell"] = 30
        cfg_path = os.path.join(tmp, "cfg.yaml")
        with open(cfg_path, "w") as fh:
            yaml.safe_dump(cfg_raw, fh)

        p_A, p_B, delta = inject_effect_logit([0.6, 0.4], 0.25)
        # BOTH arms, because that is what a paired manifest is. The fixture used
        # to carry only F, which s04 now refuses at its read boundary: a
        # single-arm paired manifest is a truncated file, and the check that
        # catches a truncated one is the same check that catches two manifests
        # concatenated (2026-08-30).
        def _row(panel):
            return dict(
            gene_id="G1", panel=panel, stratum_snv="1", stratum_depth="mid", K_g=2,
            isoform_set=json.dumps([{"id": "t1", "covers_het_snv": 1, "p": 0.6},
                                     {"id": "t2", "covers_het_snv": 1, "p": 0.4}]),
            p_g=json.dumps([0.6, 0.4]), assigned_e=0.25, s_g=1, delta_g=delta,
            p_hapA=json.dumps(list(p_A)), p_hapB=json.dumps(list(p_B)),
            rho_g=0.02, t_assigned=0.4, v_g=json.dumps([1.0, -0.3]),
            v_shared=json.dumps([0.2, -0.3]), e_g_ph=0.25,
            k_star="t1", k_star_covers_het_snv=1,
            structural_unphasable_frac_A=0.0,
            structural_unphasable_frac_B=0.0, n_g_real=400.0, n_g_sim=None)
        gm = pd.DataFrame([_row("F"), _row("P")])
        gm_path = os.path.join(tmp, "gene_manifest.csv")
        gm.to_csv(gm_path, index=False)

        s04_main(["--config", cfg_path, "--gene-map", gm_path, "--out-dir", tmp])

        final = pd.read_csv(os.path.join(tmp, "gene_manifest_final.csv"))
        assert final["n_g_sim"].notna().all() and int(final["n_g_sim"].iloc[0]) > 0
        prov = json.load(open(os.path.join(tmp, "provenance_s04.json")))
        assert "depth_scaling" in prov["extra"]
        assert prov["extra"]["depth_scaling"]["scaling_factor"] > 0
        gr = pd.read_csv(os.path.join(tmp, "truth_gene_run_parameter.csv"))
        assert set(gr["run"]) == {"a10", "a30", "a50", "dnull"}
        assert (gr.loc[gr["run"] == "dnull", "effective_e"] == 0).all()
        # molecule manifests exist for all four runs (parquet or csv.gz fallback)
        for run in ("a10", "a30", "a50", "dnull"):
            base = os.path.join(tmp, f"molecule_manifest_{run}")
            assert os.path.exists(base + ".parquet") or os.path.exists(base + ".csv.gz")


def test_assign_isoforms_zero_probability_category():
    """8-27 regression (ENSG00000144426): a 0-probability isoform is legal
    truth — deterministically 0 counts, Dirichlet drawn on the positive
    support only; conservation intact; negatives still rejected."""
    import numpy as np
    from simulation.s04_generate_truth_manifest import assign_isoforms
    from simulation.common.rng import child_rng
    rng = child_rng(42, "test", "zerocat")
    n_cells = np.array([50, 0, 120, 7])
    p_h = np.array([0.99999987, 3e-08, 9e-08, 2e-08, 0.0])   # the real vector
    out = assign_isoforms(n_cells, p_h, 63.0, rng)
    assert out.shape == (4, 5)
    assert (out[:, 4] == 0).all()                    # zero category stays zero
    assert (out.sum(axis=1) == n_cells).all()        # conservation
    # single-positive degenerate support
    out1 = assign_isoforms(np.array([9]), np.array([0.0, 1.0, 0.0]), 63.0, rng)
    assert out1.tolist() == [[0, 9, 0]]
    # negatives / non-normalized still rejected
    for bad in (np.array([-0.1, 1.1]), np.array([0.6, 0.6]),
                np.array([0.0, 0.0])):
        try:
            assign_isoforms(np.array([5]), bad, 63.0, rng)
            raise AssertionError(f"accepted {bad}")
        except ValueError:
            pass


def test_depth_calibration_is_per_library_not_per_concatenated_map():
    """Paired panels put every gene in the map twice. Calibrating on the sum
    would halve s and hand every gene half its intended depth -- with no error
    and totals that still look sane."""
    from simulation.s04_generate_truth_manifest import apply_depth_scaling
    cfg = load_config(CFG_PATH)
    cfg["depth"]["scaling_target_reads_per_cell"] = 450.0
    cfg["depth"]["scaling_factor"] = None
    cfg["depth"]["n_g_winsorize_quantile"] = None
    genes = [dict(gene_id=f"g{i}", panel="F", n_g_real=100.0 + i)
             for i in range(20)]
    s_solo, _ = apply_depth_scaling(cfg, [dict(g) for g in genes])
    paired = [dict(g) for g in genes] + [dict(g, panel="P") for g in genes]
    s_paired, summary = apply_depth_scaling(cfg, paired)
    assert abs(s_paired - s_solo) < 1e-12, (s_solo, s_paired)
    assert summary["n_genes_in_map"] == 40
    assert summary["n_genes_per_library"] == 20
    target = float(cfg["depth"]["scaling_target_reads_per_cell"])
    assert abs(summary["mean_reads_per_cell"] - target) / target < 0.01


def test_a_null_run_that_stopped_being_null_is_caught():
    """The manifest holds the vectors WITH the effect injected, and dnull is
    null only because effective_vectors swaps the baseline back in. If that ever
    stopped, the run would still produce output and still look like a null run
    while containing real ASTU -- and every true detection in it would be
    counted as a false positive, inverting the calibration rather than
    degrading it."""
    import pytest
    from simulation.s04_generate_truth_manifest import assert_null_runs_are_exact
    cfg = {"runs": {"a50": {"alpha_A": 0.5, "astu_effects": "assigned"},
                    "dnull": {"alpha_A": 0.5, "astu_effects": "zero"}}}
    # NOT [0.6, 0.4]: those survive rounding unchanged, which is exactly why the
    # first version of this check passed its test while it would have failed on
    # every real gene -- S4 stores the effective vectors at 10 decimals and S3
    # writes the baseline at 12.
    import numpy as _np
    p_g = [0.333333333333, 0.666666666667]
    gene_map = [dict(gene_id="G1", panel="P", p_g=p_g)]
    stored = list(_np.round(_np.asarray(p_g), 10))
    good = [dict(gene_id="G1", panel="P", run="dnull", effective_e=0.0,
                 effective_p_hapA=stored, effective_p_hapB=stored,
                 effective_structural_unphasable_frac_A=0.4,
                 effective_structural_unphasable_frac_B=0.4)]
    assert assert_null_runs_are_exact(cfg, good, gene_map)["rows_checked"] == 1

    leaked = [dict(good[0], effective_p_hapA=[0.65, 0.35])]
    with pytest.raises(ValueError, match="differ"):
        assert_null_runs_are_exact(cfg, leaked, gene_map)
    with_effect = [dict(good[0], effective_e=0.25)]
    with pytest.raises(ValueError, match="effective_e"):
        assert_null_runs_are_exact(cfg, with_effect, gene_map)
    # a run that is not declared null is not policed by this -- but a null run
    # that produced no rows must not read as success
    other = [dict(good[0], run="a50", effective_e=0.25)]
    with pytest.raises(ValueError, match="rows are missing"):
        assert_null_runs_are_exact(cfg, other, gene_map)
    assert assert_null_runs_are_exact({"runs": {"a50": cfg["runs"]["a50"]}},
                                      other, gene_map) == {}


if __name__ == "__main__":
    for name, fn in sorted(globals().items()):
        if name.startswith("test_"):
            fn()
            print(f"ok {name}")


def test_null_target_stops_s04_instead_of_calibrating_on_a_stale_number():
    """s04 must refuse a null target rather than calibrate against nothing.

    The production key is 267 again (measured 2026-08-30), so the half of this
    test that asserted "production is null" is gone -- kept, it would have
    degraded into "confirm some number exists", which is what its own docstring
    warned about. The MECHANISM stays: the config comment tells the next person
    to set this key back to null if the value is ever invalidated again, and
    that instruction is only worth giving while the refusal still works.
    """
    cfg = load_config(CFG_PATH)
    cfg["depth"]["scaling_target_reads_per_cell"] = None
    with pytest.raises(ValueError, match="is null"):
        apply_depth_scaling(cfg, [dict(gene_id="G1", n_g_real=100.0, n_g_sim=None)])
