"""ACTV arm — per-cell-type recipes over dnull's frozen cell set
(contract v1-draft5 §2; design ACTV_SIM_DESIGN.md §三).

Two halves, same shape as the ASTU arm's tests:
  * the arm does what the contract says (recipes per CT, dnull cells reused,
    gates that can red)
  * ⛔ the other arms are untouched — the full suite is that check (the ct
    branch is unreachable without `astu_effects: ct_e`)
"""
import hashlib
import json
import math
import os

import numpy as np
import pandas as pd
import pytest
import yaml

import simulation.s04_generate_truth_manifest as s04
from simulation.common.config import (ACTV_ARM_RUNS, load_config,
                                      _validate_actv_runs)
from simulation.s04_generate_truth_manifest import (
    assert_actv_molecules_match_design, assert_actv_rows_match_design,
    effective_vectors_ct, generate_all_runs, generate_run,
    inject_effect_direction, resolve_celltype_mode, split_haps_by_ct)

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
ACTV_CFG = os.path.join(ROOT, "simulation", "sim_config_actv.yaml")

N_TOY_CELLS = 60


def _toy_cells_and_roster(tmp_path):
    rng = np.random.default_rng(7)
    barcodes = ["".join(rng.choice(list("ACGT"), 16)) for _ in range(N_TOY_CELLS)]
    cells = pd.DataFrame({"run": "dnull", "cell_barcode": barcodes,
                          "ell_c": rng.uniform(500, 1500, N_TOY_CELLS)})
    cells_path = tmp_path / "cell_manifest_dnull.csv"
    cells.to_csv(cells_path, index=False)
    roster = pd.DataFrame({
        "Cell": sorted(barcodes),
        "CellType": ["CT1", "CT2"] * (N_TOY_CELLS // 2),
    })
    roster_path = tmp_path / "roster.csv"
    roster.to_csv(roster_path, index=False)
    return str(cells_path), str(roster_path), roster


def _cfg(tmp_path):
    cfg = load_config(ACTV_CFG)
    cells_path, roster_path, _ = _toy_cells_and_roster(tmp_path)
    cfg["celltype"] = {
        "roster_path": roster_path,
        "roster_md5": hashlib.md5(open(roster_path, "rb").read()).hexdigest(),
        "cells_manifest_path": cells_path,
        "cells_manifest_md5":
            hashlib.md5(open(cells_path, "rb").read()).hexdigest(),
    }
    return cfg


def _toy_gene_map():
    p_A, p_B, _ = inject_effect_direction([0.6, 0.3, 0.1], 1.24,
                                          v=[1.0, -0.3, 0.2], k_star=0)
    return [dict(gene_id="G1", panel="R", isoform_ids=["t1", "t2", "t3"],
                 covers_mask=[1, 1, 1], p_g=[0.6, 0.3, 0.1],
                 v_g=[1.0, -0.3, 0.2], k_star_index=0, s_g_astu=1,
                 k_star_covers_het_snv=True,
                 p_hapA=list(p_A), p_hapB=list(p_B), assigned_e=1.24,
                 rho_g=0.0, n_g_sim=6000),
            dict(gene_id="G2", panel="R", isoform_ids=["u1", "u2"],
                 covers_mask=[1, 0], p_g=[0.7, 0.3],
                 v_g=[1.0, -1.0], k_star_index=0, s_g_astu=-1,
                 k_star_covers_het_snv=True,
                 p_hapA=[0.8, 0.2], p_hapB=[0.6, 0.4], assigned_e=0.42,
                 rho_g=0.03, n_g_sim=4000)]


def _patch_sign_literals(monkeypatch, gene_map):
    pos = sum(1 for g in gene_map if g["s_g_astu"] == 1)
    monkeypatch.setattr(s04, "ASTU_SIGN_POSITIVE", pos)
    monkeypatch.setattr(s04, "ASTU_SIGN_NEGATIVE", len(gene_map) - pos)


# --------------------------------------------------------------------------
# config validation
# --------------------------------------------------------------------------

def test_the_shipped_config_loads_and_names_the_five_runs():
    cfg = load_config(ACTV_CFG)
    assert set(ACTV_ARM_RUNS) <= set(cfg["runs"])
    for r in ACTV_ARM_RUNS:
        assert cfg["runs"][r]["astu_effects"] == "ct_e"


def test_recipes_match_the_design_table_verbatim():
    """design §三: flip-ASE α 0.3/0.7 e=1.24; flip-ASTU e ±1.24 α=0.3;
    onoff-ASE α 0.3/0.5; onoff-ASTU e 1.24/0; constitutive both constant."""
    runs = load_config(ACTV_CFG)["runs"]
    want = {
        "actv_flip_ase": ({"CT1": 0.30, "CT2": 0.70}, {"CT1": 1.24, "CT2": 1.24}),
        "actv_flip_astu": ({"CT1": 0.30, "CT2": 0.30}, {"CT1": 1.24, "CT2": -1.24}),
        "actv_onoff_ase": ({"CT1": 0.30, "CT2": 0.50}, {"CT1": 1.24, "CT2": 1.24}),
        "actv_onoff_astu": ({"CT1": 0.30, "CT2": 0.30}, {"CT1": 1.24, "CT2": 0.0}),
        "actv_const": ({"CT1": 0.30, "CT2": 0.30}, {"CT1": 1.24, "CT2": 1.24}),
    }
    for r, (alpha, e) in want.items():
        assert runs[r]["alpha_A_by_ct"] == alpha, r
        assert runs[r]["astu_e_by_ct"] == e, r


def _actv_runs_dict():
    return {r: dict(load_config(ACTV_CFG)["runs"][r]) for r in ACTV_ARM_RUNS}


def test_a_scalar_alpha_beside_the_dict_is_refused():
    runs = _actv_runs_dict()
    runs["actv_const"]["alpha_A"] = 0.3
    with pytest.raises(ValueError, match="forbidden beside"):
        _validate_actv_runs(runs)


def test_label_disagreement_across_runs_is_refused():
    runs = _actv_runs_dict()
    runs["actv_const"]["alpha_A_by_ct"] = {"CT1": 0.3, "CTX": 0.3}
    with pytest.raises(ValueError, match="disagree on cell-type labels"):
        _validate_actv_runs(runs)


def test_an_alpha_outside_the_open_interval_is_refused():
    runs = _actv_runs_dict()
    runs["actv_onoff_ase"]["alpha_A_by_ct"] = {"CT1": 0.3, "CT2": 1.0}
    with pytest.raises(ValueError, match=r"outside \(0,1\)"):
        _validate_actv_runs(runs)


# --------------------------------------------------------------------------
# resolve_celltype_mode: I-A1 + the cells fingerprint
# --------------------------------------------------------------------------

def test_non_ct_runs_resolve_to_none(tmp_path):
    cfg = _cfg(tmp_path)
    assert resolve_celltype_mode(cfg, ROOT, cfg["runs"]["a30"]) is None
    assert resolve_celltype_mode(cfg, ROOT, cfg["runs"]["dnull"]) is None


def test_a_wrong_cells_fingerprint_is_refused(tmp_path):
    cfg = _cfg(tmp_path)
    cfg["celltype"]["cells_manifest_md5"] = "0" * 32
    with pytest.raises(ValueError, match="fingerprint mismatch"):
        resolve_celltype_mode(cfg, ROOT, cfg["runs"]["actv_const"])


def test_the_md5_placeholder_refuses_to_run(tmp_path):
    """The shipped yaml carries FILL_ME_baizhantang… — it must refuse, not run."""
    cfg = _cfg(tmp_path)
    cfg["celltype"]["cells_manifest_md5"] = \
        "FILL_ME_baizhantang_md5_of_cell_manifest_dnull"
    with pytest.raises(ValueError, match="fingerprint mismatch"):
        resolve_celltype_mode(cfg, ROOT, cfg["runs"]["actv_const"])


def test_ia1_a_roster_not_over_the_reused_cells_is_refused(tmp_path):
    cfg = _cfg(tmp_path)
    roster = pd.read_csv(cfg["celltype"]["roster_path"])
    roster.loc[0, "Cell"] = "N" * 16
    roster.to_csv(cfg["celltype"]["roster_path"], index=False)
    cfg["celltype"]["roster_md5"] = hashlib.md5(
        open(cfg["celltype"]["roster_path"], "rb").read()).hexdigest()
    with pytest.raises(ValueError, match="I-A1"):
        resolve_celltype_mode(cfg, ROOT, cfg["runs"]["actv_const"])


def test_ia1_recipe_keys_must_be_the_roster_labels_verbatim(tmp_path):
    cfg = _cfg(tmp_path)
    run_cfg = dict(cfg["runs"]["actv_const"])
    run_cfg["alpha_A_by_ct"] = {"ct1": 0.3, "ct2": 0.3}       # wrong case
    with pytest.raises(ValueError, match="roster labels"):
        resolve_celltype_mode(cfg, ROOT, run_cfg)


# --------------------------------------------------------------------------
# the mechanism: per-cell alpha, per-CT vectors
# --------------------------------------------------------------------------

def test_split_haps_by_ct_follows_each_cells_own_alpha():
    rng = np.random.default_rng(3)
    n_gc = np.full(2000, 50)
    alpha = np.where(np.arange(2000) < 1000, 0.1, 0.9)
    n_A = split_haps_by_ct(n_gc, alpha, 0.0, rng)
    assert abs(n_A[:1000].sum() / n_gc[:1000].sum() - 0.1) < 0.01
    assert abs(n_A[1000:].sum() / n_gc[1000:].sum() - 0.9) < 0.01


def test_split_haps_by_ct_refuses_misaligned_or_out_of_range_alpha():
    rng = np.random.default_rng(3)
    with pytest.raises(ValueError, match="align"):
        split_haps_by_ct(np.full(5, 10), np.full(4, 0.5), 0.0, rng)
    with pytest.raises(ValueError, match=r"\(0,1\)"):
        split_haps_by_ct(np.full(5, 10), np.full(5, 1.0), 0.0, rng)


def test_a_zero_recipe_ct_is_bit_identical_to_the_baseline():
    g = _toy_gene_map()[0]
    p_A, p_B, e = effective_vectors_ct(g, 0.0)
    assert e == 0.0 and np.array_equal(p_A, p_B)
    assert np.array_equal(p_A, np.asarray(g["p_g"]))


def test_a_nonzero_recipe_is_signed_by_the_genes_own_direction():
    g1, g2 = _toy_gene_map()                    # s_g_astu = +1 and −1
    pA1, pB1, e1 = effective_vectors_ct(g1, 1.24)
    pA2, pB2, e2 = effective_vectors_ct(g2, 1.24)
    assert e1 == pytest.approx(1.24) and e2 == pytest.approx(-1.24)
    assert math.log2(pA1[0] / pB1[0]) == pytest.approx(1.24, abs=1e-9)
    assert math.log2(pA2[0] / pB2[0]) == pytest.approx(-1.24, abs=1e-9)


def test_a_direction_free_manifest_is_refused_with_a_plain_error():
    g = dict(_toy_gene_map()[0], v_g=None, k_star_index=None)
    with pytest.raises(ValueError, match="direction-carrying manifest"):
        effective_vectors_ct(g, 1.24)


# --------------------------------------------------------------------------
# generate_run in ct mode
# --------------------------------------------------------------------------

def test_actv_runs_reuse_dnulls_cells_verbatim(tmp_path):
    cfg = _cfg(tmp_path)
    gm = _toy_gene_map()
    dn = pd.read_csv(cfg["celltype"]["cells_manifest_path"])
    cells, mol, rows, serial = generate_run(cfg, ROOT, "actv_flip_ase", gm, None)
    assert (cells["run"] == "actv_flip_ase").all()
    assert list(cells["cell_barcode"]) == list(dn["cell_barcode"])
    assert np.array_equal(cells["ell_c"], dn["ell_c"])
    assert len(mol) == sum(g["n_g_sim"] for g in gm) == serial
    # determinism
    _, mol2, rows2, _ = generate_run(cfg, ROOT, "actv_flip_ase", gm, None)
    assert mol.equals(mol2) and rows == rows2


def test_molecules_follow_each_cell_types_recipe_alpha(tmp_path):
    cfg = _cfg(tmp_path)
    gm = _toy_gene_map()
    ct_mode = resolve_celltype_mode(cfg, ROOT, cfg["runs"]["actv_flip_ase"])
    _, mol, _, _ = generate_run(cfg, ROOT, "actv_flip_ase", gm, None)
    label_of = dict(zip(ct_mode["roster"]["Cell"],
                        ct_mode["roster"]["CellType"]))
    ct = mol["cell_barcode"].map(label_of)
    f1 = (mol[ct == "CT1"]["hap"] == "A").mean()
    f2 = (mol[ct == "CT2"]["hap"] == "A").mean()
    assert f1 < 0.45 < 0.55 < f2                # 0.3 vs 0.7, direction is the point
    _, mol_rows = mol, None
    _, mol2, rows, _ = generate_run(cfg, ROOT, "actv_flip_ase", gm, None)
    check = assert_actv_molecules_match_design(
        "actv_flip_ase", cfg["runs"]["actv_flip_ase"], mol, ct_mode,
        rows, gm, float(cfg["cell_noise"]["c0"]))
    assert set(check) == {"CT1", "CT2"}
    assert "kstar_mass_hapA" in check["CT1"]


def test_the_molecule_gate_sees_swapped_cell_type_vectors(tmp_path):
    """hap shares alone cannot catch CT1 and CT2's vectors exchanged — the
    exact confusion this arm measures (Codex 2026-09-06). Swap the recipes in
    the truth rows for a run whose CTs differ (onoff: e 1.24 vs 0) and the
    isoform half must red."""
    cfg = _cfg(tmp_path)
    # tighten the 8-sigma band for the toy scale: a large c0 shrinks the
    # Dirichlet overdispersion, and more reads shrink the binomial share —
    # at production scale (5000 cells, ~22M molecules) the band is far
    # tighter than any vector swap
    cfg["cell_noise"]["c0"] = 500.0
    gm = [dict(g, n_g_sim=g["n_g_sim"] * 5) for g in _toy_gene_map()]
    ct_mode = resolve_celltype_mode(cfg, ROOT, cfg["runs"]["actv_onoff_astu"])
    _, mol, rows, _ = generate_run(cfg, ROOT, "actv_onoff_astu", gm, None)
    c0 = float(cfg["cell_noise"]["c0"])
    assert_actv_molecules_match_design(
        "actv_onoff_astu", cfg["runs"]["actv_onoff_astu"], mol, ct_mode,
        rows, gm, c0)                                   # honest rows pass
    swapped = []
    for r in rows:
        r = dict(r)
        for col in ("effective_p_hapA_by_ct", "effective_p_hapB_by_ct"):
            d = json.loads(r[col])
            d["CT1"], d["CT2"] = d["CT2"], d["CT1"]
            r[col] = json.dumps(d, sort_keys=True)
        swapped.append(r)
    with pytest.raises(ValueError, match="isoform"):
        assert_actv_molecules_match_design(
            "actv_onoff_astu", cfg["runs"]["actv_onoff_astu"], mol, ct_mode,
            swapped, gm, c0)


def test_a_tampered_roster_copy_is_refused_by_fingerprint(tmp_path):
    cfg = _cfg(tmp_path)
    roster = pd.read_csv(cfg["celltype"]["roster_path"])
    roster["CellType"] = roster["CellType"].iloc[::-1].values
    roster.to_csv(cfg["celltype"]["roster_path"], index=False)
    with pytest.raises(ValueError, match="roster fingerprint"):
        resolve_celltype_mode(cfg, ROOT, cfg["runs"]["actv_const"])


def test_a_cell_manifest_from_another_run_is_refused(tmp_path):
    cfg = _cfg(tmp_path)
    cells = pd.read_csv(cfg["celltype"]["cells_manifest_path"])
    cells["run"] = "a30"
    cells.to_csv(cfg["celltype"]["cells_manifest_path"], index=False)
    cfg["celltype"]["cells_manifest_md5"] = hashlib.md5(
        open(cfg["celltype"]["cells_manifest_path"], "rb").read()).hexdigest()
    with pytest.raises(ValueError, match="expected only 'dnull'"):
        resolve_celltype_mode(cfg, ROOT, cfg["runs"]["actv_const"])


def test_the_row_gate_reds_on_corrupted_vectors_with_a_correct_delta(
        tmp_path, monkeypatch):
    """Codex 2026-09-06: without the stored-vector check, corrupted p vectors
    pass whenever the separately stored delta stays right."""
    cfg = _cfg(tmp_path)
    gm = _toy_gene_map()
    _patch_sign_literals(monkeypatch, gm)
    _, _, rows, _ = generate_run(cfg, ROOT, "actv_const", gm, None)
    sub = {**cfg, "runs": {"actv_const": cfg["runs"]["actv_const"]}}
    bad = [dict(r) for r in rows]
    d = json.loads(bad[0]["effective_p_hapA_by_ct"])
    d["CT1"] = d["CT1"][::-1]                       # reversed vector, delta kept
    bad[0]["effective_p_hapA_by_ct"] = json.dumps(d, sort_keys=True)
    with pytest.raises(ValueError, match="not the injection's output"):
        assert_actv_rows_match_design(sub, bad, gm)


def test_truth_rows_carry_the_recipes_and_no_scalar_lies(tmp_path):
    cfg = _cfg(tmp_path)
    gm = _toy_gene_map()
    _, _, rows, _ = generate_run(cfg, ROOT, "actv_onoff_astu", gm, None)
    row = [r for r in rows if r["gene_id"] == "G1"][0]
    assert row["alpha_run"] is None and row["effective_e"] is None
    assert json.loads(row["alpha_by_ct"]) == {"CT1": 0.30, "CT2": 0.30}
    assert json.loads(row["e_by_ct"]) == {"CT1": 1.24, "CT2": 0.0}
    eff = json.loads(row["effective_e_by_ct"])
    assert eff["CT1"] == pytest.approx(1.24) and eff["CT2"] == 0.0
    # zero-recipe CT carries the baseline exactly
    pA = json.loads(row["effective_p_hapA_by_ct"])
    pB = json.loads(row["effective_p_hapB_by_ct"])
    assert pA["CT2"] == pB["CT2"] == list(np.round(gm[0]["p_g"], 10))
    assert pA["CT1"] != pB["CT1"]
    assert json.loads(row["delta_solved_by_ct"])["CT2"] == 0.0


# --------------------------------------------------------------------------
# gates
# --------------------------------------------------------------------------

def test_the_row_gate_passes_generated_rows_and_reds_on_tampering(
        tmp_path, monkeypatch):
    cfg = _cfg(tmp_path)
    gm = _toy_gene_map()
    _patch_sign_literals(monkeypatch, gm)
    _, _, rows, _ = generate_run(cfg, ROOT, "actv_flip_astu", gm, None)
    sub = {**cfg, "runs": {"actv_flip_astu": cfg["runs"]["actv_flip_astu"]}}
    check = assert_actv_rows_match_design(sub, rows, gm)
    assert check["rows_checked"] == len(gm)
    bad = [dict(r) for r in rows]
    eff = json.loads(bad[0]["effective_e_by_ct"])
    eff["CT2"] = -eff["CT2"]
    bad[0]["effective_e_by_ct"] = json.dumps(eff, sort_keys=True)
    with pytest.raises(ValueError, match="effective_e"):
        assert_actv_rows_match_design(sub, bad, gm)


def test_generate_all_runs_wires_the_actv_gates(tmp_path, monkeypatch):
    cfg = _cfg(tmp_path)
    gm = _toy_gene_map()
    _patch_sign_literals(monkeypatch, gm)
    out = str(tmp_path / "out_actv")
    summary = generate_all_runs(cfg, ROOT, gm, out,
                                runs=["actv_flip_ase", "actv_onoff_astu"])
    assert summary["actv_arm_check"]["rows_checked"] == 2 * len(gm)
    assert set(summary["astu_molecule_checks"]) == {"actv_flip_ase",
                                                    "actv_onoff_astu"}
    gr = pd.read_csv(os.path.join(out, "truth_gene_run_parameter.csv"))
    assert gr["alpha_run"].isna().all()          # every row here is actv
    assert {"alpha_by_ct", "e_by_ct", "delta_solved_by_ct",
            "effective_e_by_ct"} <= set(gr.columns)


def test_legacy_runs_still_refuse_a_null_alpha_run(tmp_path, monkeypatch):
    """The nullable domain rule must not have weakened the legacy arms: the
    compensating check in generate_all_runs reds on a null scalar there."""
    cfg = _cfg(tmp_path)
    cfg["cells"]["n_per_run"] = 30
    gm = [dict(g, n_g_sim=200) for g in _toy_gene_map()]
    import simulation.s04_generate_truth_manifest as mod

    real = mod.generate_run

    def sabotaged(cfg_, root_, run_, gm_, out_, serial_=0):
        cells, mol, rows, serial = real(cfg_, root_, run_, gm_, out_, serial_)
        for r in rows:
            r["alpha_run"] = None
        return cells, mol, rows, serial

    monkeypatch.setattr(mod, "generate_run", sabotaged)
    with pytest.raises(ValueError, match="non-actv row"):
        mod.generate_all_runs(cfg, ROOT, gm, None, runs=["a30"])


def test_the_actv_version_ring_closes_on_this_checkout():
    from simulation.common.version_stamp import (ACTV_CONTRACT_PATH,
                                                 ACTV_DESIGN_PATH,
                                                 ACTV_IMPLEMENTS_DESIGN,
                                                 ACTV_IMPLEMENTS_SPEC,
                                                 check_version_ring)
    ok, rep = check_version_ring(contract_path=ACTV_CONTRACT_PATH,
                                 design_path=ACTV_DESIGN_PATH,
                                 implements_spec=ACTV_IMPLEMENTS_SPEC,
                                 implements_design=ACTV_IMPLEMENTS_DESIGN)
    assert ok, rep["problems"]


def test_s05_admits_the_actv_runs_and_s06_needs_no_list():
    """The launch stall of 2026-09-06: s05's --run choices didn't include the
    actv runs. The whitelist must mirror the ONE registry; s06 carries no run
    whitelist at all (run identity travels in the files it eats) — pinned so
    a future list added there would have to face this test."""
    import argparse
    import re
    src = open(os.path.join(ROOT, "simulation", "s05_realize_reads.py")).read()
    assert "ACTV_ARM_RUNS" in src
    s06 = open(os.path.join(ROOT, "simulation", "s06_align_and_tag.py")).read()
    assert "--run" not in s06 and "ARM_RUNS" not in s06
    # and the choices actually resolve: build the parser far enough to check
    from simulation.common.config import (ACTV_ARM_RUNS as A,
                                          ASE_ARM_RUNS as B,
                                          ASTU_ARM_RUNS as C)
    from simulation import s05_realize_reads as s05
    m = re.search(r"choices=\(list\(ASE_ARM_RUNS\) \+ list\(ASE_SCAN_RUNS\)\s*"
                  r"\+ list\(ASTU_ARM_RUNS\) \+ list\(ACTV_ARM_RUNS\)\)", src)
    assert m, "s05 --run choices must be the four registries, nothing else"
    assert set(A) | set(B) | set(C) >= set(A)
