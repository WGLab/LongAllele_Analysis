"""Derive IsoSeqSim 5'/3' completeness tables from SCOTCH read→isoform assignments
(route C, yuyu 判决 2026-08-25 — no AlignQC; the whole chain is our own tooling and
the profile is Revio/HG005-specific).

Inputs
  --gtf          annotation (REFERENCE coords — real data, no hap lift)
  --scotch-tsv   SCOTCH all_read_isoform_exon_mapping.tsv (Keep==1 rows; reads
                 assigned to KNOWN transcripts only — novel/uncategorized skipped)
  --bam          the aligned HG005 Iso-Seq BAM (primary alignments give each
                 read's genomic span)
  --out-prefix   writes <prefix>_5_end_completeness.tab, <prefix>_3_end_completeness.tab
                 + <prefix>_per_read.csv.gz (audit: per-read missing nt / fractions)

Method: for each assigned read, project its primary-alignment genomic span onto
the assigned transcript's exonic coordinates (the same transcript-coordinate
machinery as S5's build_snv_tx_map, minus the hap lift); missing5/missing3 =
uncovered transcript nt at the biological 5'/3' end (strand-aware).

⚠️ TABLE FORMAT MUST BE VERIFIED against the stock IsoSeqSim tab before use:
`head utilities/5_end_completeness.PacBio-*.tab` on the server and pick
--table-format accordingly:
  fraction : rows "<completeness_fraction 0.00-1.00> <probability>" (default)
  nt       : rows "<missing_nt> <probability>" (capped at --nt-cap)
If the stock format differs from both, paste its head back and I'll add it.
"""

import argparse
import gzip
import sys
from collections import Counter

import numpy as np

from simulation.common.gtf import parse_transcripts


class TranscriptProjector:
    """Project a genomic interval onto one transcript's exonic (plus-orientation)
    coordinates. Returns (tx_first, tx_last) covered positions or None."""

    def __init__(self, exons):
        self.exons = exons                        # sorted genomic [(s,e)...]
        self.cum = []
        off = 0
        for s, e in exons:
            self.cum.append(off)
            off += e - s
        self.length = off

    def project(self, g_start, g_end):
        tx_first = tx_last = None
        for (s, e), off in zip(self.exons, self.cum):
            lo, hi = max(g_start, s), min(g_end, e)
            if lo < hi:
                if tx_first is None:
                    tx_first = off + (lo - s)
                tx_last = off + (hi - s) - 1
        return None if tx_first is None else (tx_first, tx_last)


def read_scotch_assignments(tsv_path):
    """{read_name: isoform} for Keep==1 rows with a known (non-novel,
    non-uncategorized) isoform."""
    import pandas as pd
    out = {}
    skipped = 0
    for chunk in pd.read_csv(tsv_path, sep="\t", chunksize=200_000,
                             usecols=["Read", "Isoform", "Keep"]):
        chunk = chunk[chunk["Keep"] == 1]
        mask = ~chunk["Isoform"].str.contains("novel|uncategorized", case=False,
                                              na=True)
        skipped += int((~mask).sum())
        for r, i in zip(chunk.loc[mask, "Read"], chunk.loc[mask, "Isoform"]):
            out[r] = i
    return out, skipped


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--gtf", required=True)
    p.add_argument("--scotch-tsv", required=True)
    p.add_argument("--bam", required=True)
    p.add_argument("--out-prefix", required=True)
    p.add_argument("--table-format", choices=["fraction", "nt"], default="fraction")
    p.add_argument("--nt-cap", type=int, default=2000)
    p.add_argument("--min-reads", type=int, default=50_000,
                   help="hard floor: refuse to emit tables from fewer reads")
    args = p.parse_args(argv)

    import pysam

    tx = parse_transcripts(args.gtf)
    projectors = {tid: (TranscriptProjector(e["exons"]), e["strand"], e["chrom"])
                  for tid, e in tx.items()}
    assign, n_novel_skipped = read_scotch_assignments(args.scotch_tsv)
    print(f"[completeness] assignments: {len(assign)} known-isoform reads "
          f"({n_novel_skipped} novel/uncategorized skipped)", file=sys.stderr)

    counts = Counter()
    m5s, m3s, rows = [], [], []
    with pysam.AlignmentFile(args.bam) as bam:
        for rec in bam.fetch(until_eof=True):
            if rec.is_unmapped or rec.is_secondary or rec.is_supplementary:
                continue
            tid = assign.get(rec.query_name)
            if tid is None:
                counts["no_assignment"] += 1
                continue
            proj = projectors.get(tid)
            if proj is None:
                counts["isoform_not_in_gtf"] += 1
                continue
            projector, strand, chrom = proj
            if rec.reference_name != chrom:
                counts["chrom_mismatch"] += 1
                continue
            span = projector.project(rec.reference_start, rec.reference_end)
            if span is None:
                counts["no_exon_overlap"] += 1
                continue
            tx_first, tx_last = span
            L = projector.length
            if strand == "+":
                m5, m3 = tx_first, L - 1 - tx_last
            else:
                m5, m3 = L - 1 - tx_last, tx_first
            m5s.append((m5, L))
            m3s.append((m3, L))
            rows.append((rec.query_name, tid, L, m5, m3))
            counts["used"] += 1

    if counts["used"] < args.min_reads:
        raise SystemExit(f"only {counts['used']} usable reads (< {args.min_reads}) "
                         f"— refusing to emit tables. counters={dict(counts)}")

    def write_table(pairs, path):
        with open(path, "w") as fh:
            if args.table_format == "fraction":
                fracs = np.round([1.0 - m / L for m, L in pairs], 2)
                hist = Counter(fracs)
                for f in np.round(np.arange(0.0, 1.01, 0.01), 2):
                    fh.write(f"{f:.2f}\t{hist.get(f, 0) / len(pairs):.6g}\n")
            else:
                nts = [min(m, args.nt_cap) for m, _ in pairs]
                hist = Counter(nts)
                for nt in range(args.nt_cap + 1):
                    fh.write(f"{nt}\t{hist.get(nt, 0) / len(pairs):.6g}\n")

    write_table(m5s, f"{args.out_prefix}_5_end_completeness.tab")
    write_table(m3s, f"{args.out_prefix}_3_end_completeness.tab")
    with gzip.open(f"{args.out_prefix}_per_read.csv.gz", "wt") as fh:
        fh.write("read,transcript,tx_len,missing5,missing3\n")
        for r in rows:
            fh.write(",".join(map(str, r)) + "\n")
    print(f"[completeness] done: {dict(counts)}", file=sys.stderr)


if __name__ == "__main__":
    main()
