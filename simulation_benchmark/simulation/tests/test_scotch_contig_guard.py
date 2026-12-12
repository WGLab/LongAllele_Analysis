"""Regression test for SCOTCH's fetch_reads_safe contig guard (compatible.py —
小熊 fix, 老板点名 2026-08-25): a contig present in the annotation pickle but
absent from the BAM header (CellRanger vs UCSC scaffold naming) must yield an
EMPTY region, not a job-killing pysam ValueError. Skips cleanly if the local
SCOTCH clone is absent."""

import os
import sys
import tempfile

SCOTCH_SRC = os.path.expanduser("~/Documents/ResearchProject/SCOTCH/src")


def test_contig_guard():
    if not os.path.isdir(SCOTCH_SRC):
        print("skip: local SCOTCH clone not found")
        return
    sys.path.insert(0, SCOTCH_SRC)
    import pysam
    try:
        from compatible import fetch_reads_safe
    except ImportError as exc:            # SCOTCH deps (e.g. Bio) absent locally
        print(f"skip: SCOTCH import failed ({exc}) — run on the server env")
        return

    with tempfile.TemporaryDirectory() as tmp:
        bam_path = os.path.join(tmp, "t.bam")
        header = {"HD": {"VN": "1.6"}, "SQ": [{"SN": "chr1", "LN": 1000}]}
        with pysam.AlignmentFile(bam_path, "wb", header=header) as bam:
            a = pysam.AlignedSegment(bam.header)
            a.query_name = "r1"
            a.flag = 0
            a.reference_id = 0
            a.reference_start = 100
            a.cigarstring = "10M"
            a.mapping_quality = 60
            a.query_sequence = "ACGTACGTAC"
            bam.write(a)
        pysam.index(bam_path)
        with pysam.AlignmentFile(bam_path) as bam:
            # present contig: normal fetch, one read
            assert len(list(fetch_reads_safe(bam, "chr1", 0, 1000))) == 1
            # absent contig: empty iterator, no crash
            assert list(fetch_reads_safe(bam, "GL000009.2", 0, 1000)) == []
            # the unguarded path really does raise (documents the original bug)
            try:
                bam.fetch("GL000009.2", 0, 1000)
                raise AssertionError("unpatched fetch should raise ValueError")
            except ValueError:
                pass


if __name__ == "__main__":
    test_contig_guard()
    print("ok test_contig_guard")
