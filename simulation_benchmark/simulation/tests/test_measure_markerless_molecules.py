"""This tool's single number decides whether the phasable-rate shortfall is
explained here or somewhere else entirely, so it has to be right about which
molecules it calls markerless."""
import os
import sys

import pandas as pd
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__)))))

from simulation.tools.measure_markerless_molecules import (  # noqa: E402
    markerless, render)


def _run(monkeypatch, per_hap, mols, panel="F"):
    """per_hap: {"A": {tid: [snv ids]}, "B": ...}. The mapper is patched, so what
    is under test is the join and the accounting -- NOT coordinate mapping, hap
    filtering inside the mapper, strand, or exon boundaries. Those need the real
    truth/exon-map inputs, which are server-side."""
    import simulation.tools.measure_markerless_molecules as mod
    monkeypatch.setattr(mod, "build_snv_tx_map",
                        lambda snv, emap, hap: {t: [(s, 0) for s in ids]
                                                for t, ids in per_hap[hap].items()})
    return mod.markerless(pd.DataFrame(mols), pd.DataFrame(),
                          {"A": pd.DataFrame(), "B": pd.DataFrame()}, panel)


def test_a_molecule_is_judged_on_its_own_haplotype(monkeypatch):
    """A marker on hap A does not help a molecule realized from hap B. Collapsing
    the two would hide the asymmetry that is worth finding."""
    per_hap = {"A": {"t1": ["s1"]}, "B": {"t1": []}}
    mols = {"hap": ["A", "B"], "isoform_id": ["t1", "t1"], "panel": ["F", "F"]}
    rows, summary = _run(monkeypatch, per_hap, mols)
    assert list(rows["markerless"]) == [False, True]
    assert summary["by_hap"]["A"]["markerless"] == 0
    assert summary["by_hap"]["B"]["markerless"] == 1


def test_an_isoform_absent_from_the_map_counts_as_markerless(monkeypatch):
    """Absent and present-but-empty are the same thing for this question, and
    treating absence as "unknown, skip" would quietly shrink the denominator."""
    rows, summary = _run(monkeypatch, {"A": {"t1": ["s1"]}, "B": {}},
                         {"hap": ["A", "A"], "isoform_id": ["t1", "t_missing"],
                          "panel": ["F", "F"]})
    assert list(rows["markerless"]) == [False, True]
    assert summary["n_molecules"] == 2                 # denominator intact


def test_the_panel_filter_is_applied_before_anything_is_counted(monkeypatch):
    rows, summary = _run(monkeypatch, {"A": {"t1": ["s1"], "t2": []}, "B": {}},
                         {"hap": ["A", "A"], "isoform_id": ["t1", "t2"],
                          "panel": ["F", "P"]})
    assert summary["n_molecules"] == 1 and summary["n_markerless"] == 0


def test_a_manifest_without_a_panel_column_is_refused(monkeypatch):
    """Measuring both panels and reporting it under a Panel-F label is how a
    number ends up answering a question nobody asked."""
    with pytest.raises(ValueError, match="no `panel` column"):
        _run(monkeypatch, {"A": {"t1": ["s1"]}, "B": {}},
             {"hap": ["A"], "isoform_id": ["t1"]})


def test_an_empty_panel_selection_raises_rather_than_reporting_zero(monkeypatch):
    """0 of 0 markerless would print as a clean pass -- the exact false green
    this whole measurement exists to avoid."""
    with pytest.raises(ValueError, match="no molecules of panel"):
        _run(monkeypatch, {"A": {"t1": ["s1"]}, "B": {}},
             {"hap": ["A"], "isoform_id": ["t1"], "panel": ["P"]}, panel="F")


def test_concentration_is_reported_not_just_the_rate(monkeypatch):
    """A few genes is a data problem, everywhere is a wiring problem, and the
    rate alone cannot tell them apart."""
    per_hap = {"A": {"t1": [], "t2": ["s1"]}, "B": {}}
    rows, summary = _run(monkeypatch, per_hap,
                         {"hap": ["A"] * 4,
                          "isoform_id": ["t1", "t1", "t2", "t2"],
                          "gene_id": ["g1", "g1", "g2", "g2"],
                          "panel": ["F"] * 4})
    assert summary["frac_markerless"] == 0.5
    assert summary["n_isoforms_affected"] == 1 and summary["n_isoforms_total"] == 2
    assert summary["n_genes_affected"] == 1 and summary["n_genes_total"] == 2


def test_the_two_verdicts_say_different_next_steps(monkeypatch):
    clean = render(_run(monkeypatch, {"A": {"t1": ["s1"]}, "B": {"x": ["s"]}},
                        {"hap": ["A"], "isoform_id": ["t1"], "panel": ["F"]})[1])
    assert "nothing found HERE" in "\n".join(clean) and "read span" in "\n".join(clean)
    dirty = render(_run(monkeypatch, {"A": {"t1": []}, "B": {"x": ["s"]}},
                        {"hap": ["A"], "isoform_id": ["t1"], "panel": ["F"]})[1])
    assert "no read length would phase them" in "\n".join(dirty)
    # and it does not overclaim: a nonzero share is not asserted to be the cause
    assert "before calling it the whole cause" in "\n".join(dirty)


def test_malformed_identifiers_are_refused_not_counted_as_the_finding(monkeypatch):
    """Every way an identifier can be wrong lands in the same bucket as the
    finding. A relabelling upstream (haps written 0/1) would report 100%
    markerless and read as the dramatic answer this tool was built to look for."""
    m = {"A": {"t1": ["s1"]}, "B": {}}
    with pytest.raises(ValueError, match="not A/B"):
        _run(monkeypatch, m, {"hap": ["0"], "isoform_id": ["t1"], "panel": ["F"]})
    with pytest.raises(ValueError, match="null hap or isoform_id"):
        _run(monkeypatch, m, {"hap": [None], "isoform_id": ["t1"], "panel": ["F"]})
    with pytest.raises(ValueError, match="duplicated molecule_id"):
        _run(monkeypatch, m, {"hap": ["A", "A"], "isoform_id": ["t1", "t1"],
                              "molecule_id": ["m1", "m1"], "panel": ["F", "F"]})


def test_a_hap_whose_map_is_empty_says_so_instead_of_reporting_100_percent(monkeypatch):
    """An empty or wrong exon map for one hap reports 100% for that hap, which is
    indistinguishable from a real hap-specific finding unless it is said."""
    rows, summary = _run(monkeypatch, {"A": {"t1": ["s1"]}, "B": {}},
                         {"hap": ["A", "B"], "isoform_id": ["t1", "t1"],
                          "panel": ["F", "F"]})
    assert summary["haps_with_empty_map"] == ["B"]
    out = "\n".join(render(summary))
    assert "have NO marker-bearing transcript in the map at all" in out
    assert "statement about the inputs given to this run" in out


def test_neither_verdict_claims_more_than_the_measurement_supports(monkeypatch):
    """Zero does not kill the hypothesis: it says nothing was found under THESE
    inputs, and it cannot see a marker set that changed while staying non-empty."""
    clean = "\n".join(render(_run(monkeypatch, {"A": {"t1": ["s1"]}, "B": {"x": ["s"]}},
                                  {"hap": ["A"], "isoform_id": ["t1"],
                                   "panel": ["F"]})[1]))
    assert "nothing found HERE" in clean          # scoped to these inputs
    assert "narrower than calling the hypothesis dead" in clean
    assert "cannot see a marker set that CHANGED" in clean
    dirty = "\n".join(render(_run(monkeypatch, {"A": {"t1": []}, "B": {"x": ["s"]}},
                                  {"hap": ["A"], "isoform_id": ["t1"],
                                   "panel": ["F"]})[1]))
    assert "locates where the markers are missing, NOT why" in dirty
