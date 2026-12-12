"""ACTV contract §6 — the pre-registration generator.

The load-bearing pin: the generalized 2xk noncentrality REDUCES EXACTLY to
the §四 machine's at an equal hap split — the prereg must speak the ratified
口径, generalized only where alpha != 0.5 forces it."""
import os

import numpy as np
import pandas as pd
import pytest

from simulation.common.config import ACTV_ARM_RUNS, load_config
from simulation.tools.actv_prereg import (astu_axis_alpha_bg,
                                          build_equiv_curve, build_prereg,
                                          ct_depth_shares, general_lambda_df,
                                          load_solver, _suffix_of)

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
ACTV_CFG = os.path.join(ROOT, "simulation", "sim_config_actv.yaml")
LABELS = ["CT1", "CT2"]


@pytest.fixture(scope="module")
def mod():
    return load_solver()


def _toy_genes():
    return [dict(gene_id="G1", p=np.array([0.6, 0.3, 0.1]),
                 v=np.array([1.0, -0.3, 0.2]), ks=0, d=80.0),
            dict(gene_id="G2", p=np.array([0.5, 0.5]),
                 v=np.array([1.0, -1.0]), ks=0, d=40.0)]


def _toy_shares(tmp_path):
    cells = pd.DataFrame({
        "run": "dnull",
        "cell_barcode": ["AAAA", "CCCC", "GGGG", "TTTT"],
        "ell_c": [400.0, 600.0, 1000.0, 2000.0],   # CT1: 1000, CT2: 3000
    })
    roster = pd.DataFrame({"Cell": ["AAAA", "CCCC", "GGGG", "TTTT"],
                           "CellType": ["CT1", "CT1", "CT2", "CT2"]})
    cp, rp = tmp_path / "cells.csv", tmp_path / "roster.csv"
    cells.to_csv(cp, index=False)
    roster.to_csv(rp, index=False)
    return str(rp), str(cp)


# --------------------------------------------------------------------------
# the 口径 pin
# --------------------------------------------------------------------------

def test_general_lambda_reduces_to_the_machines_at_equal_split(mod):
    a = np.array([0.7, 0.2, 0.1])
    b = np.array([0.5, 0.3, 0.2])
    for d in (100.0, 4000.0):
        lam_m, df_m = mod.astu_lambda_df(a, b, d)
        lam_g, df_g = general_lambda_df(a, b, d / 2.0, d / 2.0)
        assert df_g == df_m
        assert lam_g == pytest.approx(lam_m, rel=1e-12)


def test_unequal_split_shrinks_the_information(mod):
    a = np.array([0.7, 0.3])
    b = np.array([0.5, 0.5])
    lam_eq, _ = general_lambda_df(a, b, 500.0, 500.0)
    lam_03, _ = general_lambda_df(a, b, 300.0, 700.0)
    assert lam_03 < lam_eq                      # nA*nB/(nA+nB) is maximal at 50/50


def test_unequal_formula_matches_a_literal_pearson_cell_sum(mod):
    """The independent spelling (Codex 2026-09-06: the reduction test alone
    would pass an implementation that is right only at 50/50): build the
    expected 2xk table under the alternative, take Pearson's sum over the
    cells against the homogeneity expectations from the margins, and the
    closed form must reproduce it exactly."""
    rng = np.random.default_rng(11)
    for _ in range(5):
        k = int(rng.integers(2, 6))
        a = rng.dirichlet(np.ones(k))
        b = rng.dirichlet(np.ones(k))
        n_A, n_B = float(rng.uniform(50, 900)), float(rng.uniform(50, 900))
        O = np.vstack([n_A * a, n_B * b])              # expected counts under H1
        col = O.sum(axis=0)
        row = O.sum(axis=1)
        E = np.outer(row, col) / O.sum()               # homogeneity expectations
        lam_lit = float(((O - E) ** 2 / E).sum())
        lam, df = general_lambda_df(a, b, n_A, n_B)
        assert lam == pytest.approx(lam_lit, rel=1e-10)
        assert df == k - 1


# --------------------------------------------------------------------------
# exact per-CT depth shares
# --------------------------------------------------------------------------

def test_shares_are_the_exact_ell_c_fractions(tmp_path):
    rp, cp = _toy_shares(tmp_path)
    shares = ct_depth_shares(rp, cp, LABELS)
    assert shares == {"CT1": 0.25, "CT2": 0.75}


def test_a_wrong_run_or_cell_set_refuses(tmp_path):
    rp, cp = _toy_shares(tmp_path)
    cells = pd.read_csv(cp)
    cells["run"] = "a30"
    cells.to_csv(cp, index=False)
    with pytest.raises(SystemExit, match="expected 'dnull'"):
        ct_depth_shares(rp, cp, LABELS)
    cells["run"] = "dnull"
    cells.loc[0, "cell_barcode"] = "NNNN"
    cells.to_csv(cp, index=False)
    with pytest.raises(SystemExit, match="I-A1"):
        ct_depth_shares(rp, cp, LABELS)


def test_duplicate_barcodes_refuse(tmp_path):
    """Set equality is blind to duplicates; a duplicated barcode multiplies
    its ell_c through the merge (Codex 2026-09-06)."""
    rp, cp = _toy_shares(tmp_path)
    cells = pd.read_csv(cp)
    cells.loc[1, "cell_barcode"] = "AAAA"          # duplicate, set unchanged?
    cells.loc[1, "ell_c"] = 600.0
    dup = pd.concat([cells, cells.iloc[[0]]])      # true duplicate, same set
    dup.to_csv(cp, index=False)
    with pytest.raises(SystemExit, match="duplicate"):
        ct_depth_shares(rp, cp, LABELS)


def test_odd_roster_labels_refuse_the_column_mapping():
    with pytest.raises(SystemExit, match="ct1/ct2"):
        _suffix_of(["Tcell", "Bcell"])


# --------------------------------------------------------------------------
# the prereg table
# --------------------------------------------------------------------------

@pytest.fixture(scope="module")
def prereg(mod, tmp_path_factory):
    rp, cp = _toy_shares(tmp_path_factory.mktemp("shares"))
    cfg = load_config(ACTV_CFG)
    shares = ct_depth_shares(rp, cp, LABELS)
    return build_prereg(mod, cfg, _toy_genes(), shares, LABELS)


def test_shape_and_design_view_only(prereg):
    assert len(prereg) == len(ACTV_ARM_RUNS) * 2         # 5 runs x 2 genes
    want = {"run", "gene_id", "n_g_sim", "n_ct1_exact", "n_ct2_exact",
            "truth_alpha_ct1", "truth_alpha_ct2",
            "truth_delta_ase_ct1", "truth_delta_ase_ct2",
            "truth_e_ct1", "truth_e_ct2",
            "truth_delta_astu_ct1", "truth_delta_astu_ct2",
            "truth_actv_ase", "truth_actv_astu"} | {
            f"exp_power_{ax}_{mode}" for ax in ("ase", "astu")
            for mode in ("bulk", "ct1", "ct2", "single_ct1", "single_ct2")}
    assert set(prereg.columns) == want                   # ⛔ nothing observed


def test_exact_depths_and_actv_ranges_match_the_design_table(prereg):
    flip = prereg[(prereg["run"] == "actv_flip_ase")
                  & (prereg["gene_id"] == "G1")].iloc[0]
    assert flip["n_ct1_exact"] == pytest.approx(20.0)    # 80 x 0.25
    assert flip["n_ct2_exact"] == pytest.approx(60.0)
    assert flip["truth_actv_ase"] == pytest.approx(0.8)  # design §三: 0.8
    onoff = prereg[(prereg["run"] == "actv_onoff_ase")
                   & (prereg["gene_id"] == "G1")].iloc[0]
    assert onoff["truth_actv_ase"] == pytest.approx(0.4)
    const = prereg[(prereg["run"] == "actv_const")
                   & (prereg["gene_id"] == "G1")].iloc[0]
    assert const["truth_actv_ase"] == 0.0
    assert const["truth_actv_astu"] == pytest.approx(0.0, abs=1e-12)


def test_signs_come_from_the_shared_direction_draw(prereg):
    flip = prereg[prereg["run"] == "actv_flip_astu"]
    es = sorted(flip["truth_e_ct1"])
    assert es[0] == pytest.approx(-1.24) and es[1] == pytest.approx(1.24)
    for _, r in flip.iterrows():                   # ±tier flips per gene
        assert r["truth_e_ct2"] == pytest.approx(-r["truth_e_ct1"])
        assert np.sign(r["truth_delta_astu_ct2"]) == -np.sign(
            r["truth_delta_astu_ct1"])


def test_zero_recipe_ct_carries_exact_zeros(prereg):
    onoff = prereg[prereg["run"] == "actv_onoff_astu"]
    assert (onoff["truth_e_ct2"] == 0.0).all()
    assert (onoff["truth_delta_astu_ct2"] == 0.0).all()


def test_flip_ase_collapses_in_bulk_but_not_per_ct(prereg):
    """The arm's headline: alpha 0.3/0.7 at these shares mixes to 0.6 in
    bulk (0.25x0.3 + 0.75x0.7) — attenuated toward null vs either CT's own
    |2a-1|=0.4; with equal shares it would collapse to exactly 0.05."""
    flip = prereg[(prereg["run"] == "actv_flip_ase")
                  & (prereg["gene_id"] == "G1")].iloc[0]
    assert flip["exp_power_ase_ct2"] > flip["exp_power_ase_bulk"]
    assert flip["exp_power_ase_single_ct1"] == flip["exp_power_ase_ct1"]


def test_powers_are_probabilities(prereg):
    pw = prereg[[c for c in prereg.columns if c.startswith("exp_power_")]]
    vals = pw.to_numpy(dtype=float)
    finite = np.isfinite(vals)
    assert ((vals[finite] >= 0) & (vals[finite] <= 1)).all()


# --------------------------------------------------------------------------
# the per-CT equivalence curve
# --------------------------------------------------------------------------

def test_alpha_bg_is_read_from_the_astu_axis_runs():
    cfg = load_config(ACTV_CFG)
    assert astu_axis_alpha_bg(cfg, LABELS) == 0.3    # flip/onoff-ASTU recipes
    bad = {**cfg, "runs": {**cfg["runs"]}}
    bad["runs"]["actv_flip_astu"] = dict(
        cfg["runs"]["actv_flip_astu"],
        alpha_A_by_ct={"CT1": 0.3, "CT2": 0.4})
    with pytest.raises(SystemExit, match="ONE background alpha"):
        astu_axis_alpha_bg(bad, LABELS)


def test_curve_at_half_alpha_reproduces_the_equal_split_exactly(mod, tmp_path):
    """❄️ 🔴 pin: alpha_bg=0.5 must equal the old d/2,d/2 behaviour, and the
    true 0.3 regime must price ASTU strictly harder (lower power) wherever
    power is not saturated."""
    rp, cp = _toy_shares(tmp_path)
    shares = ct_depth_shares(rp, cp, LABELS)
    genes = _toy_genes()
    half = build_equiv_curve(mod, genes, shares, LABELS, 0.5, e_max=1.0)
    # exact reproduction of the old equal-split value, spot-checked by hand
    pws = []
    for g in genes:
        d = g["d"] * shares["CT2"]
        delta = mod.solve_delta(g["p"], g["v"], g["ks"], 0.5)
        a, b = mod.hap_props(g["p"], g["v"], delta)
        am, bm = mod.merge_rare(a, b, "either", g["p"])
        lam_eq, df = general_lambda_df(am, bm, d / 2, d / 2)
        pws.append(mod.power(lam_eq, df))
    row = half[(half["ct"] == "CT2") & (np.isclose(half["e"], 0.5))].iloc[0]
    assert row["mean_power_astu"] == pytest.approx(np.nanmean(pws), rel=1e-12)
    skew = build_equiv_curve(mod, genes, shares, LABELS, 0.3, e_max=1.0)
    m = (half["mean_power_astu"] < 0.999) & (half["mean_power_astu"] > 1e-6)
    assert (skew.loc[m.values, "mean_power_astu"].to_numpy()
            < half.loc[m.values, "mean_power_astu"].to_numpy() + 1e-12).all()
    assert (skew.loc[m.values, "mean_power_astu"].to_numpy()
            < half.loc[m.values, "mean_power_astu"].to_numpy()).any()
    assert (half["alpha_bg"] == 0.5).all() and (skew["alpha_bg"] == 0.3).all()


def test_equiv_curve_shape_and_monotone_low_end(mod, tmp_path):
    rp, cp = _toy_shares(tmp_path)
    shares = ct_depth_shares(rp, cp, LABELS)
    curve = build_equiv_curve(mod, _toy_genes(), shares, LABELS, 0.3,
                              e_max=2.0)
    assert set(curve["ct"]) == set(LABELS)
    one = curve[curve["ct"] == "CT2"].sort_values("e")
    # over the low-e range power grows with e, and the ASE equivalent grows
    # with it wherever it is on the invertible range
    pw = one["mean_power_astu"].to_numpy()
    assert (np.diff(pw[:10]) >= -1e-9).all()
    eq = one["delta_ase_equiv"].dropna().to_numpy()
    assert len(eq) > 5 and (np.diff(eq[:5]) >= -1e-6).all()
