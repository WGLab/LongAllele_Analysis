"""S6b, exercised by putting each way-of-looking-green back in.

S6b is the release gate: a false green here does not stop at the gate, it lets
every benchmark number computed on this simulation be reported. So each case is
a shape that must reach the EXIT CODE.
"""
import json
import os
import sys

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__)))))

from simulation.tools.s06b_diagnostic_gate import (  # noqa: E402
    METRICS, check, load_reference, simulated_metrics, _md5)


_LEDGER_CFG = {"platforms": {"ont": {"panels": ["F", "P"]}},
                "runs": {"a50": {}}}


def _cfg(reference=None, pooling="pooled"):
    gate = {"reference_dataset": "PBMC sample7/8 v1 matrices",
            "metrics": {
                "reads_per_cell": {"stat": "median_ratio", "tol": 0.25},
                "genes_per_cell": {"stat": "median_ratio", "tol": 0.25},
                "zero_fraction_per_cell": {"stat": "abs_diff", "tol": 0.05},
                "reads_per_gene": {"stat": ["median_ratio", "q50_q90_ratio"],
                                   "tol": {"median_ratio": 0.30,
                                           "q50_q90_ratio": 0.30}},
            },
            "pass_rule": "all_metrics_within_tol"}
    if reference is not None:
        gate["reference"] = reference
        gate["reference_pooling"] = pooling
    return {"diagnostic_gate": gate}


def _ref_file(tmp_path, name, values, column="v"):
    p = tmp_path / name
    pd.DataFrame({column: values}).to_csv(p, index=False)
    return str(p), _md5(str(p))


def _full_reference(tmp_path, sim, scale=1.0):
    """A reference that matches the simulation, optionally scaled."""
    ref = {}
    for m in METRICS:
        path, md5 = _ref_file(tmp_path, f"{m}.csv", np.asarray(sim[m]) * scale)
        ref[m] = {"path": path, "md5": md5, "column": "v"}
    return ref


@pytest.fixture
def sim():
    rng = np.random.default_rng(0)
    return {"reads_per_cell": rng.gamma(4, 500, 400),
            "genes_per_cell": rng.gamma(4, 300, 400),
            "zero_fraction_per_cell": rng.uniform(0.4, 0.6, 400),
            "reads_per_gene": rng.gamma(2, 200, 900)}


def test_a_matching_reference_passes(tmp_path, sim):
    ref = _full_reference(tmp_path, sim)
    # F10.2: zero_fraction only evaluates on a declared, shared gene list
    ref["zero_fraction_per_cell"].update(gene_list_size=996, genes_absent=10)
    cfg = _cfg(ref)
    cfg["diagnostic_gate"]["max_absent_share"] = 0.05
    lines, problems, _notes = check(cfg, sim, load_reference(cfg))
    assert problems == [], problems
    assert all("NOT EVALUATED" not in ln for ln in lines)


def test_prose_reference_is_refused(tmp_path, sim):
    """The config shipped a sentence. A gate whose reference is a sentence has a
    reference that quietly becomes whatever the reader assumes."""
    cfg = _cfg()                                    # no `reference` block at all
    lines, problems, _notes = check(cfg, sim, load_reference(cfg))
    assert any("NOT EVALUATED" in p for p in problems)
    assert all("NOT EVALUATED" in ln for ln in lines)


def test_unevaluated_never_counts_as_pass(tmp_path, sim):
    """Four metrics fine, the fifth unresolvable: `all_metrics_within_tol` cannot
    be satisfied, and the rest must not be reported as a pass."""
    ref = _full_reference(tmp_path, sim)
    ref["zero_fraction_per_cell"].update(gene_list_size=996, genes_absent=10)
    del ref["reads_per_gene"]                       # one axis unresolvable
    cfg = _cfg(ref)
    cfg["diagnostic_gate"]["max_absent_share"] = 0.05
    lines, problems, _notes = check(cfg, sim, load_reference(cfg))
    assert any("NOT EVALUATED" in p and "reads_per_gene" in p for p in problems)


def test_a_reference_whose_md5_moved_is_refused(tmp_path, sim):
    """The file on disk is no longer the one the tolerance was set against."""
    ref = _full_reference(tmp_path, sim)
    ref["reads_per_cell"]["md5"] = "0" * 32
    cfg = _cfg(ref)
    _, problems, _notes = check(cfg, sim, load_reference(cfg))
    assert any("md5" in p or "NOT EVALUATED" in p for p in problems)


def test_single_donor_reference_is_refused(tmp_path, sim):
    """ℓ_c was drawn pooled over both donors; design §2.2 says a mismatched
    reference makes this gate misjudge, so pooling is asserted not assumed."""
    cfg = _cfg(_full_reference(tmp_path, sim), pooling="sample7")
    _, problems, _notes = check(cfg, sim, load_reference(cfg))
    assert any("pooled" in p or "NOT EVALUATED" in p for p in problems)


def test_a_metric_outside_tolerance_reds(tmp_path, sim):
    cfg = _cfg(_full_reference(tmp_path, sim, scale=2.0))   # every median 2x off
    lines, problems, _notes = check(cfg, sim, load_reference(cfg))
    assert any("reads_per_cell" in p and "exceeds tol" in p for p in problems)


def test_the_simulated_side_comes_from_the_ledger(tmp_path):
    """Failed slots are recorded in the ledger but never written as reads;
    counting them would inflate every per-cell and per-gene statistic."""
    mols = pd.DataFrame({"molecule_id": [f"m{i}" for i in range(6)],
                         "gene_id": ["gA"] * 3 + ["gB"] * 3, "panel": ["F"] * 6})
    mp = tmp_path / "mol.csv.gz"
    mols.to_csv(mp, index=False)
    ledger = pd.DataFrame({
        "molecule_id": [f"m{i}" for i in range(6)],
        "cell_barcode": ["c1", "c1", "c2", "c2", "c3", "c3"],
        "snv_loci_covered": ["s1", "", "s2", "", "", ""],
        "engine_status": ["ok", "ok", "ok", "ok", "ok", "failed"]})
    ledger.to_csv(tmp_path / "read_realization_a50_ont.csv.gz", index=False)
    got, prov = simulated_metrics(str(tmp_path), str(mp), _LEDGER_CFG, "a50", "ont", "F")
    assert got["reads_per_cell"].sum() == 5           # the failed one is not a read
    assert got["phasable_reads_per_gene"].sum() == 2  # only the two with loci


def test_a_missing_snv_field_is_not_a_phasable_read(tmp_path):
    """`.astype(str)` on a missing value yields the string "nan", three
    characters long — every read then counts as phasable and the metric reads
    high with nothing looking wrong. The gate that grades realism must not be
    the thing that is unrealistic."""
    mols = pd.DataFrame({"molecule_id": ["m0", "m1"],
                  "gene_id": ["gA", "gA"],
                  "panel": "F"})
    mp = tmp_path / "mol.csv.gz"
    mols.to_csv(mp, index=False)
    pd.DataFrame({"molecule_id": ["m0", "m1"],
                  "cell_barcode": ["c1", "c1"],
                  "snv_loci_covered": ["s1", None],      # None -> NaN on read
                  "engine_status": ["ok", "ok"]}).to_csv(
        tmp_path / "read_realization_a50_ont.csv.gz", index=False)
    got, prov = simulated_metrics(str(tmp_path), str(mp), _LEDGER_CFG, "a50", "ont", "F")
    assert got["phasable_reads_per_gene"].sum() == 1


def test_a_cell_whose_reads_all_failed_still_exists(tmp_path):
    """999 dead cells out of 1000 leaves the gate looking at the one that
    worked, if cells are defined by grouping the reads that survived."""
    mols = pd.DataFrame({"molecule_id": ["m0", "m1", "m2"],
                  "gene_id": ["gA", "gA", "gB"],
                  "panel": "F"})
    mp = tmp_path / "mol.csv.gz"
    mols.to_csv(mp, index=False)
    pd.DataFrame({"molecule_id": ["m0", "m1", "m2"],
                  "cell_barcode": ["dead", "dead", "alive"],
                  "snv_loci_covered": ["", "", "s1"],
                  "engine_status": ["failed", "failed", "ok"]}).to_csv(
        tmp_path / "read_realization_a50_ont.csv.gz", index=False)
    got, prov = simulated_metrics(str(tmp_path), str(mp), _LEDGER_CFG, "a50", "ont", "F")
    assert prov["n_cells"] == 2
    assert sorted(got["reads_per_cell"]) == [0.0, 1.0]      # the dead cell is a 0
    assert sorted(got["genes_per_cell"]) == [0.0, 1.0]


def test_a_gene_with_no_realized_read_still_exists(tmp_path):
    """99% gene dropout leaves a short array whose q90/q50 is unchanged."""
    mols = pd.DataFrame({"molecule_id": ["m0"],
                  "gene_id": ["gA"],
                  "panel": "F"})
    extra = pd.DataFrame({"molecule_id": [f"x{i}" for i in range(9)],
                  "gene_id": [f"g{i}" for i in range(9)],
                  "panel": "F"})
    mp = tmp_path / "mol.csv.gz"
    pd.concat([mols, extra]).to_csv(mp, index=False)
    pd.DataFrame({"molecule_id": ["m0"], "cell_barcode": ["c1"],
                  "snv_loci_covered": ["s1"], "engine_status": ["ok"]}).to_csv(
        tmp_path / "read_realization_a50_ont.csv.gz", index=False)
    got, prov = simulated_metrics(str(tmp_path), str(mp), _LEDGER_CFG, "a50", "ont", "F")
    assert len(got["reads_per_gene"]) == 10          # not 1
    assert (got["reads_per_gene"] == 0).sum() == 9
    assert (got["phasable_reads_per_gene"] == 0).sum() == 9


def test_a_stray_ledger_copy_is_refused(tmp_path):
    mols = pd.DataFrame({"molecule_id": ["m0"],
                  "gene_id": ["gA"],
                  "panel": "F"})
    mp = tmp_path / "mol.csv.gz"
    mols.to_csv(mp, index=False)
    row = pd.DataFrame({"molecule_id": ["m0"], "cell_barcode": ["c1"],
                        "snv_loci_covered": ["s1"], "engine_status": ["ok"]})
    row.to_csv(tmp_path / "read_realization_a50_ont.csv.gz", index=False)
    row.to_csv(tmp_path / "read_realization_a50_ont_copy.csv.gz", index=False)
    cfg = {"platforms": {"ont": {"panels": ["F"]}}, "runs": {"a50": {}}}
    with pytest.raises(SystemExit, match="outside the requested library"):
        simulated_metrics(str(tmp_path), str(mp), cfg, "a50", "ont", "F")


def test_manifests_that_disagree_are_refused(tmp_path):
    """Otherwise the answer depends on the order of a CLI argument."""
    a, b = tmp_path / "a.csv.gz", tmp_path / "b.csv.gz"
    pd.DataFrame({"molecule_id": ["m1"],
                  "gene_id": ["gA"],
                  "panel": "F"}).to_csv(a, index=False)
    pd.DataFrame({"molecule_id": ["m1"],
                  "gene_id": ["gB"],
                  "panel": "F"}).to_csv(b, index=False)
    pd.DataFrame({"molecule_id": ["m1"], "cell_barcode": ["c1"],
                  "snv_loci_covered": [""], "engine_status": ["ok"]}).to_csv(
        tmp_path / "read_realization_a50_ont.csv.gz", index=False)
    with pytest.raises(SystemExit, match="more than one gene"):
        simulated_metrics(str(tmp_path), f"{a},{b}", _LEDGER_CFG, "a50", "ont", "F")


def test_an_unrecognised_engine_status_is_refused(tmp_path):
    """Excluding only the literal lowercase "failed" lets FAILED count as an
    emitted read and inflate every metric."""
    mp = tmp_path / "mol.csv.gz"
    pd.DataFrame({"molecule_id": ["m0"],
                  "gene_id": ["gA"],
                  "panel": "F"}).to_csv(mp, index=False)
    pd.DataFrame({"molecule_id": ["m0"], "cell_barcode": ["c1"],
                  "snv_loci_covered": [""], "engine_status": ["FAILED"]}).to_csv(
        tmp_path / "read_realization_a50_ont.csv.gz", index=False)
    with pytest.raises(SystemExit, match="frozen schema"):
        simulated_metrics(str(tmp_path), str(mp), _LEDGER_CFG, "a50", "ont", "F")


def test_a_read_whose_molecule_is_unknown_is_refused(tmp_path):
    """It would count toward the per-cell metrics and vanish from the per-gene
    ones, leaving the two sides of the gate internally inconsistent."""
    mp = tmp_path / "mol.csv.gz"
    pd.DataFrame({"molecule_id": ["m0"],
                  "gene_id": ["gA"],
                  "panel": "F"}).to_csv(mp, index=False)
    pd.DataFrame({"molecule_id": ["m0", "ghost"], "cell_barcode": ["c1", "c1"],
                  "snv_loci_covered": ["", ""], "engine_status": ["ok", "ok"]}).to_csv(
        tmp_path / "read_realization_a50_ont.csv.gz", index=False)
    with pytest.raises(SystemExit, match="absent from the supplied"):
        simulated_metrics(str(tmp_path), str(mp), _LEDGER_CFG, "a50", "ont", "F")


def test_a_one_row_reference_is_refused(tmp_path, sim):
    """The cheapest way to fake this gate is to point it at a single number: a
    one-row file has a median and a q90/q50 of exactly 1."""
    ref = {}
    for m in METRICS:
        path, md5 = _ref_file(tmp_path, f"one_{m}.csv", [float(np.median(sim[m]))])
        ref[m] = {"path": path, "md5": md5, "column": "v"}
    cfg = _cfg(ref)
    _, problems, _notes = check(cfg, sim, load_reference(cfg))
    assert any("fewer than two" in p or "NOT EVALUATED" in p for p in problems)


def test_a_non_finite_value_is_not_reported_as_a_tolerance_failure(tmp_path, sim):
    """`nan > tol` reddens, but it describes an undefined computation as a
    numerical miss and sends the reader to the wrong place."""
    bad = dict(sim)
    bad["zero_fraction_per_cell"] = np.full(10, np.nan)
    ref = _full_reference(tmp_path, sim)
    cfg = _cfg(ref)
    lines, problems, _notes = check(cfg, bad, load_reference(cfg))
    assert any("zero_fraction_per_cell" in ln and "NOT EVALUATED" in ln
               for ln in lines)


def test_the_config_is_not_optional(tmp_path):
    """It was, for one revision, and in that revision omitting it skipped the
    whole ledger check: a duplicated ledger double-counted every read and four
    runs' metrics could come from one. A fix that only holds when the caller
    remembers differs from no fix by luck (xiaoxiong 2026-08-30)."""
    mp = tmp_path / "mol.csv.gz"
    pd.DataFrame({"molecule_id": ["m0"],
                  "gene_id": ["gA"],
                  "panel": "F"}).to_csv(mp, index=False)
    pd.DataFrame({"molecule_id": ["m0"], "cell_barcode": ["c1"],
                  "snv_loci_covered": ["s1"], "engine_status": ["ok"]}).to_csv(
        tmp_path / "read_realization_a50_ont.csv.gz", index=False)
    with pytest.raises(TypeError):
        simulated_metrics(str(tmp_path), str(mp))          # no cfg at all
    with pytest.raises(SystemExit, match="needs the config"):
        simulated_metrics(str(tmp_path), str(mp), None, "a50", "ont")    # cfg explicitly None


def test_a_missing_ledger_is_reported_even_when_the_rest_are_fine(tmp_path):
    """Four runs' metrics used to be producible from one ledger, silently."""
    mp = tmp_path / "mol.csv.gz"
    pd.DataFrame({"molecule_id": ["m0"],
                  "gene_id": ["gA"],
                  "panel": "F"}).to_csv(mp, index=False)
    pd.DataFrame({"molecule_id": ["m0"], "cell_barcode": ["c1"],
                  "snv_loci_covered": ["s1"], "engine_status": ["ok"]}).to_csv(
        tmp_path / "read_realization_a50_ont.csv.gz", index=False)
    cfg = {"platforms": {"ont": {"panels": ["F"]}},
           "runs": {"a50": {}, "a10": {}}}
    # grading a10/ont when only a50/ont's ledger exists: a10's is missing
    with pytest.raises(SystemExit, match="missing ledger"):
        simulated_metrics(str(tmp_path), str(mp), cfg, "a10", "ont", "F")


def test_a_shape_only_axis_is_refused(tmp_path, sim):
    """F10.1's demonstrated hole: a scale-invariant statistic passes any overall
    shift, and the defence that reads_per_cell would catch it fails because
    reads_per_cell is the target the depth scaling factor is calibrated against
    — a knob cannot witness the thing it was tuned for."""
    cfg = _cfg(_full_reference(tmp_path, sim))
    cfg["diagnostic_gate"]["metrics"]["reads_per_gene"] = {
        "stat": "q50_q90_ratio", "tol": 0.30}
    with pytest.raises(SystemExit, match="only shape statistic"):
        check(cfg, sim, load_reference(cfg))


def test_a_location_only_axis_is_reported_not_refused(tmp_path, sim):
    """The other half of the rule is not enforced here: F10.1's rationale covers
    only the shape-only case, and extending a spec is the spec author's call."""
    cfg = _cfg(_full_reference(tmp_path, sim))
    _, problems, notes = check(cfg, sim, load_reference(cfg))
    assert any("reads_per_cell" in n and "only location" in n for n in notes)
    assert not any("reads_per_cell" in p for p in problems)


def test_zero_fraction_needs_a_declared_shared_gene_list(tmp_path, sim):
    """F10.2: a zero fraction over 996 pair-eligible genes and one over a whole
    filtered transcriptome are different quantities; the difference would come
    entirely from the denominator."""
    ref = _full_reference(tmp_path, sim)          # no gene-list provenance
    cfg = _cfg(ref)
    _, problems, _ = check(cfg, sim, load_reference(cfg))
    assert any("zero_fraction_per_cell" in p for p in problems)


def test_zero_fraction_absence_above_the_cap_is_not_evaluated(tmp_path, sim):
    ref = _full_reference(tmp_path, sim)
    ref["zero_fraction_per_cell"].update(gene_list_size=996, genes_absent=400)
    cfg = _cfg(ref)
    cfg["diagnostic_gate"]["max_absent_share"] = 0.05
    lines, problems, _ = check(cfg, sim, load_reference(cfg))
    assert any("absent" in ln and "NOT EVALUATED" in ln for ln in lines)


def test_zero_fraction_with_a_shared_list_and_a_declared_cap_evaluates(tmp_path, sim):
    ref = _full_reference(tmp_path, sim)
    ref["zero_fraction_per_cell"].update(gene_list_size=996, genes_absent=10)
    cfg = _cfg(ref)
    cfg["diagnostic_gate"]["max_absent_share"] = 0.05
    lines, problems, _ = check(cfg, sim, load_reference(cfg))
    assert not any("zero_fraction_per_cell" in p for p in problems), problems


def test_pooling_libraries_is_refused(tmp_path):
    """ROADMAP D13: the platforms realize THE SAME molecules, so a cell appears
    in both its run's ledgers; D9 only makes barcodes disjoint across runs.
    Pooling all eight counted each cell twice and each gene up to eight times,
    against a reference that is one donor's library — every number off by a
    whole factor, with nothing looking wrong."""
    mp = tmp_path / "mol.csv.gz"
    pd.DataFrame({"molecule_id": ["m0"],
                  "gene_id": ["gA"],
                  "panel": "F"}).to_csv(mp, index=False)
    pd.DataFrame({"molecule_id": ["m0"], "cell_barcode": ["c1"],
                  "snv_loci_covered": ["s1"], "engine_status": ["ok"]}).to_csv(
        tmp_path / "read_realization_a50_ont.csv.gz", index=False)
    with pytest.raises(SystemExit, match="are all required"):
        simulated_metrics(str(tmp_path), str(mp), _LEDGER_CFG, None, None, None)


def test_a_second_library_in_the_directory_is_not_absorbed(tmp_path):
    """The other library's ledger sits in the same directory by construction —
    grading a10/ont must not quietly include a50/ont's reads."""
    mp = tmp_path / "mol.csv.gz"
    pd.DataFrame({"molecule_id": ["m0", "m1"],
                  "gene_id": ["gA", "gA"],
                  "panel": "F"}).to_csv(mp, index=False)
    for run, mol in (("a10", "m0"), ("a50", "m1")):
        pd.DataFrame({"molecule_id": [mol], "cell_barcode": ["c1"],
                      "snv_loci_covered": ["s1"], "engine_status": ["ok"]}).to_csv(
            tmp_path / f"read_realization_{run}_ont.csv.gz", index=False)
    cfg = {"platforms": {"ont": {"panels": ["F"]}},
           "runs": {"a10": {}, "a50": {}}}
    got, prov = simulated_metrics(str(tmp_path), str(mp), cfg, "a10", "ont", "F")
    assert prov["library"] == "a10/ont/F"
    assert got["reads_per_cell"].sum() == 1        # not 2


def test_the_unit_is_run_platform_panel(tmp_path):
    """ONT realizes BOTH panels and PacBio only F, and per-cell reads are
    additive across panels — so a (run, platform) unit makes every ONT dataset
    twice a PacBio one BY DESIGN. Grading them against one reference would red
    every ONT unit while nothing is wrong (yuyu 2026-08-30). The unit is the one
    F9 ships: (run, platform, panel)."""
    mp = tmp_path / "mol.csv.gz"
    pd.DataFrame({"molecule_id": ["mF", "mP"], "gene_id": ["gA", "gB"],
                  "panel": ["F", "P"]}).to_csv(mp, index=False)
    pd.DataFrame({"molecule_id": ["mF", "mP"], "cell_barcode": ["c1", "c1"],
                  "snv_loci_covered": ["s1", "s2"],
                  "engine_status": ["ok", "ok"]}).to_csv(
        tmp_path / "read_realization_a50_ont.csv.gz", index=False)
    gotF, provF = simulated_metrics(str(tmp_path), str(mp), _LEDGER_CFG,
                                    "a50", "ont", "F")
    assert provF["library"] == "a50/ont/F"
    assert gotF["reads_per_cell"].sum() == 1        # not 2 — P's read is not ours
    assert provF["n_genes"] == 1                    # gene universe is the panel's


def test_a_panel_the_platform_does_not_carry_is_refused(tmp_path):
    """PacBio ships only Panel-F; asking for its P unit asks for a deliverable
    that does not exist."""
    mp = tmp_path / "mol.csv.gz"
    pd.DataFrame({"molecule_id": ["m0"], "gene_id": ["gA"],
                  "panel": "F"}).to_csv(mp, index=False)
    pd.DataFrame({"molecule_id": ["m0"], "cell_barcode": ["c1"],
                  "snv_loci_covered": ["s1"], "engine_status": ["ok"]}).to_csv(
        tmp_path / "read_realization_a50_pacbio.csv.gz", index=False)
    cfg = {"platforms": {"pacbio": {"panels": ["F"]}}, "runs": {"a50": {}}}
    with pytest.raises(SystemExit, match="carries panels"):
        simulated_metrics(str(tmp_path), str(mp), cfg, "a50", "pacbio", "P")


def test_report_only_metric_does_not_fail_the_gate(tmp_path, sim):
    """reads_per_cell is out of pass_rule: a quantity the scaling factor was
    tuned to hit cannot witness that the depth is right (F10.1). It is still
    printed — with the ratio the calibration predicts — because if the observed
    ratio is not the predicted one, that is itself a finding."""
    ref = _full_reference(tmp_path, sim, scale=3.0)      # way outside tol
    ref["zero_fraction_per_cell"].update(gene_list_size=996, genes_absent=10)
    cfg = _cfg(ref)
    cfg["diagnostic_gate"]["max_absent_share"] = 0.05
    cfg["diagnostic_gate"]["metrics"]["reads_per_cell"]["report_only"] = True
    lines, problems, _ = check(cfg, sim, load_reference(cfg))
    assert any("reads_per_cell" in ln and "REPORT" in ln for ln in lines)
    assert not any("reads_per_cell" in p for p in problems)
