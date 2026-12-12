"""The measurement tool has to be right about the thing it measures, or its
number decides a question wrongly (yuyu asked for it to settle whether the
both-hap AND is what suppresses the phasable rate)."""
import os
import sys

import pandas as pd
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__)))))

from simulation.tools.measure_both_hap_intersection import (  # noqa: E402
    measure, report)


class _Maps(dict):
    pass


def _run(monkeypatch, per_hap, weights=None, keep=None, a_tids=None):
    """per_hap: {"A": {tid: [snv ids]}, "B": ...}. The mapper is replaced so the
    test states the two haplotype coverages directly -- what is under test is the
    set arithmetic and the reporting, not the coordinate mapping.

    NOT COVERED because of that patch, and it is a real gap: hap filtering
    through the exon map, mapped/unmapped handling, contig matching, exon
    boundaries, strand, and whether the real mapper makes measure() agree with
    compute_gene_precompute. Those need the actual truth/exon-map inputs, which
    live on the server (Codex 2026-08-30).

    `a_tids` sets hap A's transcript universe independently of B's, which is how
    the A-only-universe blind spot becomes testable at all."""
    import simulation.tools.measure_both_hap_intersection as mod
    monkeypatch.setattr(mod, "build_snv_tx_map",
                        lambda snv, emap, hap: {t: [(s, 0) for s in ids]
                                                for t, ids in per_hap[hap].items()})
    tids = a_tids if a_tids is not None else sorted(
        {t for h in per_hap.values() for t in h})
    emap = pd.DataFrame({"transcript_id": tids,
                         "gene_id": [f"g{t[-1]}" for t in tids]})
    return mod.measure(pd.DataFrame(), {"A": emap, "B": emap}, keep, weights)


def test_the_loss_is_the_union_minus_the_intersection(monkeypatch):
    df = _run(monkeypatch, {"A": {"t1": ["s1", "s2"], "t2": ["s3"]},
                            "B": {"t1": ["s2"], "t2": ["s3"]}})
    row = df.set_index("transcript_id").loc["t1"]
    assert (row.n_a, row.n_b, row.n_union, row.n_inter) == (2, 1, 2, 1)
    assert df.set_index("transcript_id").loc["t2"].n_inter == 1     # no loss


def test_a_transcript_with_no_snv_on_either_hap_is_not_counted(monkeypatch):
    """Including it would dilute every rate with transcripts that were never in
    the covering set -- the question is what the AND costs, not how many
    transcripts carry no SNV."""
    df = _run(monkeypatch, {"A": {"t1": ["s1"], "t2": []},
                            "B": {"t1": ["s1"], "t2": []}})
    assert list(df["transcript_id"]) == ["t1"]


def test_wiped_to_zero_is_reported_apart_from_losing_one_of_several(monkeypatch):
    """A transcript left with zero markers drops OUT of the covering set, so it
    stops being a Panel-F isoform at all. That is a different effect, and a
    larger one, than losing one marker out of three."""
    df = _run(monkeypatch, {"A": {"t1": ["s1"], "t2": ["s1", "s2", "s3"]},
                            "B": {"t1": ["s9"], "t2": ["s1", "s2"]}})
    line = next(l for l in report(df) if "ZERO after the AND" in l)
    assert "ZERO after the AND : 1 (50.0%)" in line     # the whole line, so the
    # percentage cannot come from some other metric that happens to be 50%


def test_expression_weighting_can_reverse_the_unweighted_picture(monkeypatch):
    """The whole reason for weighting: a big loss in a transcript nobody
    expresses costs the simulation nothing, and an unweighted number would call
    it a finding."""
    per_hap = {"A": {"t1": ["s1", "s2", "s3", "s4"], "t2": ["s5"]},
               "B": {"t1": [], "t2": ["s5"]}}
    unweighted = "\n".join(report(_run(monkeypatch, per_hap)))
    assert "80.0% of union" in unweighted          # 4 of 5 union SNVs dropped
    weighted = "\n".join(report(_run(monkeypatch, per_hap,
                                     weights={"t1": 0.0, "t2": 1000.0})))
    assert "expression-weighted loss : 0.0%" in weighted


def test_the_weighted_number_is_an_aggregate_not_a_mean_of_rates(monkeypatch):
    """These two differ by more than an order of magnitude and only one matches
    the label. t1 loses 1 of 100, t2 loses 1 of 1, equally expressed:
      mean of per-transcript rates : (1% + 100%)/2 = 50.5%
      fraction of union incidences : 2/101          =  2.0%
    "of union SNV incidences" means the second (Codex 2026-08-30)."""
    per_hap = {"A": {"t1": [f"s{i}" for i in range(100)], "t2": ["x1"]},
               "B": {"t1": [f"s{i}" for i in range(1, 100)], "t2": []}}
    out = "\n".join(report(_run(monkeypatch, per_hap,
                                weights={"t1": 5.0, "t2": 5.0})))
    assert "expression-weighted loss : 2.0% of union SNV incidences" in out
    assert "50.5%" not in out


def test_a_transcript_with_no_count_is_weighted_zero_and_declared(monkeypatch):
    """Dropping it and renormalising answered a question about the transcripts
    that happened to be in the counts file, while calling them "the expressed
    transcripts". Weighted 0, and the reader is told how many there were."""
    per_hap = {"A": {"t1": ["s1"], "t2": ["s2", "s3"]},
               "B": {"t1": ["s1"], "t2": []}}
    out = "\n".join(report(_run(monkeypatch, per_hap, weights={"t1": 10.0})))
    assert "expression-weighted loss : 0.0%" in out
    assert "1 transcript(s) had no count" in out


def test_negative_or_infinite_counts_are_refused_not_quietly_dropped(monkeypatch):
    per_hap = {"A": {"t1": ["s1"], "t2": ["s2"]}, "B": {"t1": [], "t2": ["s2"]}}
    for bad in ({"t1": -2.0, "t2": 1.0}, {"t1": float("inf"), "t2": 1.0}):
        out = "\n".join(report(_run(monkeypatch, per_hap, weights=bad)))
        assert "WEIGHTS REJECTED" in out, bad
    allzero = "\n".join(report(_run(monkeypatch, per_hap,
                                    weights={"t1": 0.0, "t2": 0.0})))
    assert "every supplied count is zero" in allzero
    assert "no isoform counts given" not in allzero   # counts WERE given


def test_a_hap_b_only_transcript_is_counted_and_flagged(monkeypatch):
    """The blind spot the tool shares with the precompute: A supplies the
    universe, so a B-only transcript's SNVs are dropped before the AND and no
    row can show it. Silence there would read as "no loss"."""
    per_hap = {"A": {"t1": ["s1"]}, "B": {"t1": ["s1"], "t2": ["s7", "s8"]}}
    df = _run(monkeypatch, per_hap, a_tids=["t1"])
    assert list(df["transcript_id"]) == ["t1"]
    out = "\n".join(report(df))
    assert "1 transcript(s) exist only on hap B (2 SNV incidences)" in out


def test_a_gene_list_matching_nothing_is_a_join_problem_not_a_finding(monkeypatch):
    """Saying "no transcript carries a het SNV" there would hide a wrong
    identifier namespace behind a sentence about biology."""
    df = _run(monkeypatch, {"A": {"t1": ["s1"]}, "B": {"t1": ["s1"]}},
              keep=["nosuchgene"])
    assert "EMPTY UNIVERSE" in "\n".join(report(df))


def test_incidences_and_distinct_variants_are_reported_separately(monkeypatch):
    """One SNV on two isoforms is two incidences and one variant. Reporting only
    the sum invites reading it as the number of variants suppressed."""
    df = _run(monkeypatch, {"A": {"t1": ["s1"], "t2": ["s1"]},
                            "B": {"t1": ["s1"], "t2": []}})
    out = "\n".join(report(df))
    assert "union SNVs (incidences) : 2   distinct 1" in out
    assert "intersection (incidences): 1   distinct 1" in out


def test_gene_restriction_actually_restricts(monkeypatch):
    df = _run(monkeypatch, {"A": {"t1": ["s1"], "t2": ["s2"]},
                            "B": {"t1": ["s1"], "t2": ["s2"]}}, keep=["g1"])
    assert list(df["transcript_id"]) == ["t1"]


def test_an_empty_result_says_so_rather_than_dividing_by_zero(monkeypatch):
    df = _run(monkeypatch, {"A": {"t1": []}, "B": {"t1": []}})
    assert df.empty
    assert "not the one this tool assumes" in "\n".join(report(df))
