"""ACTV contract §5 — the per-cell-type splitter's gates (I-S1/I-S2/I-S3),
green path and every refusal, all verified on WRITTEN files."""
import os

import pandas as pd
import pysam
import pytest

from simulation.tools.make_truth_read_mapping import SCOTCH_COLUMNS
from simulation.tools.split_by_celltype import (load_roster, run_split,
                                                verify_written)

CELLS = ["AAAA", "CCCC", "GGGG", "TTTT"]          # CT1: AAAA/CCCC, CT2 rest
CT_OF = {"AAAA": "CT1", "CCCC": "CT1", "GGGG": "CT2", "TTTT": "CT2"}


def _qname(cell, serial, run="actv_const", hap="A"):
    return f"{run}:{cell}:{hap}:0:{serial}"


def _write_fixture(tmp_path, n_per_cell=3, extra_qnames=(), secondary_for=None):
    roster = tmp_path / "roster.csv"
    pd.DataFrame({"Cell": CELLS,
                  "CellType": [CT_OF[c] for c in CELLS]}).to_csv(
        roster, index=False)
    header = {"HD": {"VN": "1.6", "SO": "unsorted"},
              "SQ": [{"SN": "chr1", "LN": 100000}]}
    bam = tmp_path / "sim.bam"
    qnames = [_qname(c, i) for c in CELLS for i in range(n_per_cell)]
    qnames += list(extra_qnames)
    with pysam.AlignmentFile(bam, "wb", header=header) as f:
        for i, q in enumerate(qnames):
            rec = pysam.AlignedSegment()
            rec.query_name = q
            rec.query_sequence = "ACGT" * 5
            rec.query_qualities = pysam.qualitystring_to_array("I" * 20)
            rec.reference_id = 0
            rec.reference_start = 100 + i
            rec.cigarstring = "20M"
            rec.mapping_quality = 60
            f.write(rec)
            if secondary_for is not None and q == secondary_for:
                sec = pysam.AlignedSegment()
                sec.query_name = q
                sec.reference_id = 0
                sec.reference_start = 999
                sec.cigarstring = "20M"
                sec.is_secondary = True
                f.write(sec)
    tsv = tmp_path / "all_read_isoform_exon_mapping.tsv"
    rows = pd.DataFrame({c: "" for c in SCOTCH_COLUMNS},
                        index=range(len(qnames)))
    rows["Read"] = qnames
    rows["Cell"] = [q.split(":")[1] for q in qnames]
    rows["Keep"] = "1"
    rows.to_csv(tsv, sep="\t", index=False)
    return str(bam), str(tsv), str(roster)


def test_green_path_counts_and_routing(tmp_path):
    bam, tsv, roster = _write_fixture(tmp_path,
                                      secondary_for=_qname("AAAA", 0))
    out = run_split(bam, tsv, roster, str(tmp_path / "out"), "actv_const")
    assert out["primary_records"] == 12 and out["tsv_rows"] == 12
    assert out["per_ct_primary"] == {"CT1": 6, "CT2": 6}
    with pysam.AlignmentFile(out["bam"]["CT1"], "rb") as f:
        recs = list(f.fetch(until_eof=True))
    assert len(recs) == 7                    # 6 primaries + 1 secondary rides
    assert all(r.query_name.split(":")[1] in ("AAAA", "CCCC") for r in recs)
    sub = pd.read_csv(out["tsv"]["CT2"], sep="\t")
    assert len(sub) == 6
    assert set(sub["Cell"]) == {"GGGG", "TTTT"}
    assert list(sub.columns) == SCOTCH_COLUMNS       # column order preserved


def test_split_is_deterministic(tmp_path):
    bam, tsv, roster = _write_fixture(tmp_path)
    a = run_split(bam, tsv, roster, str(tmp_path / "a"), "p")
    b = run_split(bam, tsv, roster, str(tmp_path / "b"), "p")
    for L in ("CT1", "CT2"):
        assert (open(a["tsv"][L]).read() == open(b["tsv"][L]).read())


def test_an_unknown_barcode_refuses_the_whole_split(tmp_path):
    bam, tsv, roster = _write_fixture(
        tmp_path, extra_qnames=[_qname("NNNN", 0)])
    with pytest.raises(SystemExit, match="not in the roster"):
        run_split(bam, tsv, roster, str(tmp_path / "out"), "p")


def test_a_tsv_contradicting_its_qname_refuses(tmp_path):
    bam, tsv, roster = _write_fixture(tmp_path)
    df = pd.read_csv(tsv, sep="\t", dtype=str)
    df.loc[0, "Cell"] = "GGGG"                       # QNAME says AAAA
    df.to_csv(tsv, sep="\t", index=False)
    with pytest.raises(SystemExit, match="identity anchor"):
        run_split(bam, tsv, roster, str(tmp_path / "out"), "p")


def test_is1_lost_read_reds_on_the_written_files(tmp_path):
    bam, tsv, roster = _write_fixture(tmp_path)
    out = run_split(bam, tsv, roster, str(tmp_path / "out"), "p")
    label_of, labels = load_roster(roster)
    with pytest.raises(SystemExit, match="I-S1"):
        verify_written(bam, tsv, out["bam"], out["tsv"], label_of, labels,
                       out["primary_records"] + 1, out["tsv_rows"])


def test_is2_lost_row_reds_on_the_written_files(tmp_path):
    bam, tsv, roster = _write_fixture(tmp_path)
    out = run_split(bam, tsv, roster, str(tmp_path / "out"), "p")
    sub = pd.read_csv(out["tsv"]["CT1"], sep="\t", dtype=str)
    sub.iloc[1:].to_csv(out["tsv"]["CT1"], sep="\t", index=False)
    label_of, labels = load_roster(roster)
    with pytest.raises(SystemExit, match="I-S2"):
        verify_written(bam, tsv, out["bam"], out["tsv"], label_of, labels,
                       out["primary_records"], out["tsv_rows"])


def test_is3_misrouted_row_reds_on_the_written_files(tmp_path):
    bam, tsv, roster = _write_fixture(tmp_path)
    out = run_split(bam, tsv, roster, str(tmp_path / "out"), "p")
    ct1 = pd.read_csv(out["tsv"]["CT1"], sep="\t", dtype=str)
    ct2 = pd.read_csv(out["tsv"]["CT2"], sep="\t", dtype=str)
    swapped = pd.concat([ct1.iloc[1:], ct2.iloc[:1]])    # a CT2 row sneaks in
    swapped.to_csv(out["tsv"]["CT1"], sep="\t", index=False)
    ct2.iloc[1:].to_csv(out["tsv"]["CT2"], sep="\t", index=False)
    label_of, labels = load_roster(roster)
    with pytest.raises(SystemExit, match="I-S3"):
        verify_written(bam, tsv, out["bam"], out["tsv"], label_of, labels,
                       out["primary_records"], out["tsv_rows"])


def test_run_split_catches_its_own_buggy_split(tmp_path, monkeypatch):
    """The end-to-end gate: sabotage split_bam itself (drop one record) and
    run_split must red via verification of the written temporaries — and no
    final output may appear (Codex 2026-09-06: the red tests must exercise
    the tool's own path, not just verify_written with doctored args)."""
    import simulation.tools.split_by_celltype as mod
    bam, tsv, roster = _write_fixture(tmp_path)
    real = mod.split_bam

    def dropping(bam_path, label_of, labels, out_paths):
        n_in, counts = real(bam_path, label_of, labels, out_paths)
        return n_in + 1, counts          # claims one more read than written

    monkeypatch.setattr(mod, "split_bam", dropping)
    out_dir = tmp_path / "out"
    with pytest.raises(SystemExit, match="I-S1"):
        mod.run_split(bam, tsv, roster, str(out_dir), "p")
    assert not any(f.name.endswith((".bam", ".tsv", ".tmp"))
                   for f in out_dir.rglob("*") if f.is_file())


def test_a_refusal_leaves_no_orphan_outputs(tmp_path):
    """The BAM half used to publish before the TSV was even parsed — a TSV
    contradiction then left final subset BAMs on disk (Codex 2026-09-06)."""
    bam, tsv, roster = _write_fixture(tmp_path)
    df = pd.read_csv(tsv, sep="\t", dtype=str)
    df.loc[0, "Cell"] = "GGGG"
    df.to_csv(tsv, sep="\t", index=False)
    out_dir = tmp_path / "out"
    with pytest.raises(SystemExit, match="identity anchor"):
        run_split(bam, tsv, roster, str(out_dir), "p")
    assert not any(f.is_file() for f in out_dir.rglob("*"))


def test_a_stale_index_beside_a_republished_bam_is_removed(tmp_path):
    """A .bai surviving from an earlier run would silently serve the OLD
    file's offsets (Codex 2026-09-06)."""
    bam, tsv, roster = _write_fixture(tmp_path)
    out_dir = tmp_path / "out"
    stale = out_dir / "p_CT1.bam.bai"
    os.makedirs(out_dir)
    stale.write_bytes(b"stale index bytes")
    before = stale.read_bytes()
    run_split(bam, tsv, roster, str(out_dir), "p")
    assert not stale.exists() or stale.read_bytes() != before
