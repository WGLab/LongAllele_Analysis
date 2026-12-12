"""S2 — build per-haplotype transcript sequences (ROADMAP S2).

GTF (reference coords) --[LiftMap ref→hap, §0b]--> hap-coordinate exons
  --> slice G_hap per exon --> splice --> reverse-complement for minus strand
  --> append polyA (D3) --> transcripts_{hap}.fa

The lift is the whole point: het indels shift hap coordinates, so slicing the hap
FASTA with reference GTF coordinates is wrong after the first upstream indel.
Boundary-indel effects are CLASSIFIED AND RECORDED per isoform (Codex-R SF12 —
never silently excluded here; exclusion, if ever, is a config decision at S3):
per-exon lift statuses (exact / shifted_len / truncated / lost) + realized vs ref
transcript length go to transcriptome_build_log.csv.

Usage:
  python -m simulation.s02_build_hap_transcriptome --config simulation/sim_config.yaml \
      --gtf annotation.gtf --hap-fasta simdata/base/G_A.fa \
      --chain simdata/base/ref_to_hapA.chain --hap A --out-dir simdata/base
"""

import argparse
import os
import sys

import pandas as pd

from simulation.common.config import load_config, config_hash
from simulation.common.coords import LiftMap, IntervalLift, LiftStatus
from simulation.common.gtf import parse_transcripts
from simulation.common.provenance import write_provenance, file_fingerprint
from simulation.common.schemas import validate_columns

_RC = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def reverse_complement(seq):
    return seq.translate(_RC)[::-1]


def build_transcript(entry, lift_map, fasta, polya_length):
    """Lift + slice + splice one transcript on this hap.

    Returns (sequence or None, per-exon status counts, realized_len). A transcript
    whose exons are ALL lost yields None (recorded; S3 decides what to do).
    """
    counts = {s: 0 for s in ("exact", "shifted_len", "truncated", "lost")}
    parts, hap_exons = [], []
    for start, end in entry["exons"]:
        res = lift_map.ref_interval_to_hap(entry["chrom"], start, end)
        if res.kind is IntervalLift.LOST and res.cause in (
                LiftStatus.UNKNOWN_CONTIG, LiftStatus.OUT_OF_BOUNDS):
            # annotation/chain mismatch is NOT biology — hard error (Codex-CR SF4)
            raise ValueError(
                f"exon [{start},{end}) of {entry['gene_id']} on contig "
                f"{entry['chrom']!r}: lift failed with {res.cause.value} — GTF vs "
                "chain contig mismatch (naming? wrong chain file?), refusing to "
                "record it as a biological loss")
        counts[res.kind.value] += 1
        if res.kind is IntervalLift.LOST:
            continue
        parts.append(fasta.fetch(entry["chrom"], res.start, res.end).upper())
        hap_exons.append((res.start, res.end))
    if not parts:
        return None, counts, 0, []
    seq = "".join(parts)
    if entry["strand"] == "-":
        seq = reverse_complement(seq)
    realized_len = len(seq)
    seq = seq + "A" * polya_length      # D3: polyA on the mRNA 3' end
    return seq, counts, realized_len, hap_exons


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--config", required=True)
    p.add_argument("--gtf", required=True)
    p.add_argument("--hap-fasta", required=True)
    p.add_argument("--chain", required=True)
    p.add_argument("--hap", required=True, choices=["A", "B"])
    p.add_argument("--out-dir", required=True)
    args = p.parse_args(argv)

    import pysam

    cfg = load_config(args.config)
    polya = int(cfg["reads"]["polya_length"])
    lift_map = LiftMap.from_chain_file(args.chain)
    tx = parse_transcripts(args.gtf)

    os.makedirs(args.out_dir, exist_ok=True)
    out_fa = os.path.join(args.out_dir, f"transcripts_{args.hap}.fa")
    log_rows, exon_map_rows = [], []
    n_written = n_lost = 0
    with pysam.FastaFile(args.hap_fasta) as fasta, open(out_fa, "w") as out:
        # NOTE: the hap FASTA's contig names must match the reference contig names
        # (bcftools consensus preserves them); §0b contract keeps GTF chroms valid.
        for tid, entry in tx.items():
            seq, counts, realized_len, hap_exons = build_transcript(entry, lift_map,
                                                                    fasta, polya)
            ref_len = sum(e - s for s, e in entry["exons"])
            log_rows.append(dict(hap=args.hap, transcript_id=tid,
                                 gene_id=entry["gene_id"], n_exons=len(entry["exons"]),
                                 n_exact=counts["exact"], n_shifted_len=counts["shifted_len"],
                                 n_truncated=counts["truncated"], n_lost=counts["lost"],
                                 ref_len=ref_len, realized_len=realized_len))
            if seq is None:
                n_lost += 1
                continue
            # exon map feeds S5's genomic→transcript SNV coordinate builder
            for ordinal, (hs, he) in enumerate(hap_exons):
                exon_map_rows.append(dict(hap=args.hap, transcript_id=tid,
                                          gene_id=entry["gene_id"],
                                          chrom=entry["chrom"],
                                          strand=entry["strand"], exon_ordinal=ordinal,
                                          hap_start=hs, hap_end=he))
            out.write(f">{tid}|{entry['gene_id']}|hap{args.hap}\n")
            for i in range(0, len(seq), 80):
                out.write(seq[i:i + 80] + "\n")
            n_written += 1

    log_df = pd.DataFrame(log_rows)
    validate_columns(log_df, "transcriptome_build_log")
    log_path = os.path.join(args.out_dir, f"transcriptome_build_log_{args.hap}.csv")
    log_df.to_csv(log_path, index=False)
    exon_map_df = pd.DataFrame(exon_map_rows)
    validate_columns(exon_map_df, "transcript_exon_map")
    exon_map_df.to_csv(os.path.join(args.out_dir,
                                    f"transcript_exon_map_{args.hap}.csv"), index=False)

    write_provenance(
        args.out_dir, f"s02_hap{args.hap}", config_hash(cfg),
        commands=[" ".join(["s02_build_hap_transcriptome"] + (argv or sys.argv[1:]))],
        extra={"inputs": {p: file_fingerprint(v) for p, v in
                           (("gtf", args.gtf), ("hap_fasta", args.hap_fasta),
                            ("chain", args.chain))},
               "transcripts_written": n_written, "transcripts_all_exons_lost": n_lost,
               "polya_length": polya},
    )
    print(f"[s02 hap{args.hap}] wrote {n_written} transcripts ({n_lost} fully lost) "
          f"→ {out_fa}; build log → {log_path}")


if __name__ == "__main__":
    sys.exit(main())
