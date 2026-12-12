"""The truth read-mapping fabricator (老板: 「当scotch全对」) — the four ratified
column rules, and the identity check that refuses to mix two builds."""
import json
import os

import pandas as pd
import pysam
import pytest

from simulation.tools.make_truth_read_mapping import (SCOTCH_COLUMNS,
                                                      build_truth_mapping)


def _world(tmp_path, bad_cell=False):
    gm = pd.DataFrame([
        {"gene_id": "ENSG01", "isoform_set": json.dumps(
            [{"id": "ENST_A0"}, {"id": "ENST_A1"}])},
        {"gene_id": "ENSG02", "isoform_set": json.dumps(
            [{"id": "ENST_B0"}])},
    ])
    gm_path = tmp_path / "gene_manifest_final.csv"
    gm.to_csv(gm_path, index=False)
    mols = pd.DataFrame([
        {"molecule_id": "m0", "run": "astu_mid", "cell_barcode": "CELL1",
         "hap": "A", "gene_id": "ENSG01", "isoform_id": "ENST_A1", "panel": "R"},
        {"molecule_id": "m1", "run": "astu_mid", "cell_barcode": "CELL2",
         "hap": "B", "gene_id": "ENSG02", "isoform_id": "ENST_B0", "panel": "R"},
    ])
    mol_path = tmp_path / "molecule_manifest_astu_mid.csv.gz"
    mols.to_csv(mol_path, index=False)
    bam_path = str(tmp_path / "reads.bam")
    header = {"HD": {"VN": "1.6"}, "SQ": [{"LN": 1000, "SN": "chr1"}]}
    cell = "WRONG" if bad_cell else "CELL1"
    with pysam.AlignmentFile(bam_path, "wb", header=header) as bam:
        a = pysam.AlignedSegment()
        a.query_name = f"astu_mid:{cell}:A:1:0"       # -> m0, iso ordinal 1
        a.query_sequence = "ACGT"; a.flag = 0; a.reference_id = 0
        a.reference_start = 10; a.cigar = [(0, 4)]
        bam.write(a)
        b = pysam.AlignedSegment()                     # unmapped read of m1
        b.query_name = "astu_mid:CELL2:B:0:1"
        b.query_sequence = "ACGT"; b.flag = 4
        bam.write(b)
    return bam_path, str(mol_path), str(gm_path)


def test_the_eight_consumed_columns_are_real_and_the_rest_empty(tmp_path):
    bam, mols, gm = _world(tmp_path)
    df = build_truth_mapping(bam, mols, gm, run="astu_mid")
    assert list(df.columns) == SCOTCH_COLUMNS, \
        "column ORDER is SCOTCH's verbatim — seek sidecars address by position"
    r0 = df[df["Read"] == "astu_mid:CELL1:A:1:0"].iloc[0]
    assert (r0["Isoform"], r0["geneID"], r0["Cell"], r0["Keep"]) == \
        ("ENST_A1", "ENSG01", "CELL1", 1)
    # Exon columns are placeholders, ⛔ never pseudo-truth
    assert (df["Exon Index"] == "").all() and (df["Exon Coordinates"] == "").all()
    assert (df["Keep"] == 1).all(), "truth has no assignment failures"


def test_an_unmapped_read_keeps_its_truth_assignment(tmp_path):
    """Its chromosome comes from a mapped sibling of the same gene — absent
    that it would sit blank; either way the truth row EXISTS (pileup will
    simply never fetch it), keeping per-gene totals truth-complete."""
    bam, mols, gm = _world(tmp_path)
    df = build_truth_mapping(bam, mols, gm, run="astu_mid")
    r1 = df[df["Read"] == "astu_mid:CELL2:B:0:1"].iloc[0]
    assert r1["geneID"] == "ENSG02" and r1["Isoform"] == "ENST_B0"


def test_a_qname_manifest_disagreement_refuses_to_write(tmp_path):
    """⛔ A BAM and a manifest from different builds must not be quietly merged
    into one table — the qname carries its own cell and isoform ordinal, and
    the manifest must agree read by read."""
    bam, mols, gm = _world(tmp_path, bad_cell=True)
    with pytest.raises(SystemExit, match="not from the same build"):
        build_truth_mapping(bam, mols, gm, run="astu_mid")
