"""Measure what the both-hap intersection in S3's precompute costs.

    python -m simulation.tools.measure_both_hap_intersection \
        --truth-snv <base>/truth_snv_annotated.csv \
        --exon-maps-dir <base> \
        [--genes <gene_manifest.csv>] [--isoform-counts <isoform_counts.csv>]

WHY
`s03_precompute.compute_gene_precompute` keeps only the SNVs that map onto a
transcript on BOTH haplotypes:

    covered = ids_a & ids_b            # both-hap coverage (D11 conservative)

The comment calls it conservative, and it is -- but "conservative" names a
direction, not an amount, and the amount has never been measured. Two haplotype
transcripts differ wherever a het indel sits between them, so a SNV that fails
to map on one side is dropped entirely and nothing reports it. If that loss is
large, the simulation is subtracting from its own phasable signal, which would
show up exactly as the phasable rate being lower than it should be (yuyu's
question, 2026-08-30).

This tool ONLY measures. It changes nothing and decides nothing: the union is
not proposed as the replacement, because taking a SNV that maps on one
haplotype only has its own consequences for phasing. First find out whether the
difference is even material.

READ IT AS A RATE, NOT A COUNT: what matters is the fraction of union SNVs the
intersection drops, weighted by expression where counts are available -- a large
absolute loss concentrated in transcripts nobody expresses costs the simulation
nothing.

TWO THINGS THE NUMBERS DO NOT SAY, both easy to read into them:
  * the sums count transcript-SNV INCIDENCES, not distinct variants: one SNV on
    a hundred isoforms counts a hundred times. The distinct counts are printed
    beside them for exactly that reason.
  * a loss rate is not a drop in the realized phasable rate. That also depends on
    which genes were sampled, which isoforms are expressed, and whether reads
    reach the markers at all.

BLIND SPOT, SHARED WITH THE PRECOMPUTE IT MEASURES: the transcript universe comes
from haplotype A's exon map, because that is what compute_gene_precompute
iterates. A transcript present only on B is invisible to both -- its SNVs are
dropped before the AND is ever reached, so this tool would report no loss for it.
Counted and printed separately rather than left unsaid (Codex 2026-08-30).
"""
import argparse
import json
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__)))))

from simulation.common.schemas import validate_columns      # noqa: E402
from simulation.s05_realize_reads import build_snv_tx_map   # noqa: E402


def measure(truth_snv_df, exon_maps, keep_genes=None, weights=None):
    """One row per transcript: |A|, |B|, |A∪B|, |A∩B|.

    Built through the SAME mapper the precompute uses, deliberately. Writing a
    second mapper here would measure the difference between two implementations
    rather than the difference between two set operations -- and the answer
    would be uninterpretable either way it came out.
    """
    cov = {hap: build_snv_tx_map(truth_snv_df, exon_maps[hap], hap)
           for hap in ("A", "B")}
    tx_meta = (exon_maps["A"][["transcript_id", "gene_id"]]
               .drop_duplicates("transcript_id"))
    if keep_genes is not None:
        tx_meta = tx_meta[tx_meta["gene_id"].isin(set(keep_genes))]
    rows = []
    uniq_union, uniq_inter = set(), set()
    for tid, gid in zip(tx_meta["transcript_id"], tx_meta["gene_id"]):
        a = {s for s, _ in cov["A"].get(tid, [])}
        b = {s for s, _ in cov["B"].get(tid, [])}
        if not (a or b):
            continue                    # carries no het SNV either way
        uniq_union |= a | b
        uniq_inter |= a & b
        w = (weights or {}).get(tid)
        rows.append(dict(transcript_id=tid, gene_id=gid, n_a=len(a), n_b=len(b),
                         n_union=len(a | b), n_inter=len(a & b),
                         weight=np.nan if w is None else float(w)))
    df = pd.DataFrame(rows)
    # Transcripts only B knows about: dropped before the AND, so the loss they
    # represent cannot appear in any row above.
    b_only = set(cov["B"]) - set(tx_meta["transcript_id"])
    if keep_genes is not None:
        b_only = set()          # gene ids for them are not available from A's map
    df.attrs["b_only_transcripts"] = len(
        [t for t in b_only if cov["B"].get(t)])
    df.attrs["b_only_snv_incidences"] = sum(
        len({s for s, _ in cov["B"][t]}) for t in b_only)
    df.attrs["distinct_union"] = len(uniq_union)
    df.attrs["distinct_inter"] = len(uniq_inter)
    df.attrs["gene_restricted"] = keep_genes is not None
    df.attrs["n_tx_in_universe"] = len(tx_meta)
    return df


def report(df):
    lines = []
    if df.empty:
        if df.attrs.get("n_tx_in_universe", 1) == 0:
            return ["EMPTY UNIVERSE: the gene restriction matched no transcript "
                    "in haplotype A's exon map. That is a join problem -- wrong "
                    "identifier namespace or a bad gene list -- not a statement "
                    "about SNVs, and reporting it as one would hide it"]
        return ["no transcript carries a het SNV on either haplotype -- that is "
                "itself the finding, and it is not the one this tool assumes"]
    lost = df["n_union"] - df["n_inter"]
    lines.append(f"transcripts carrying a het SNV on either hap : {len(df)}")
    lines.append(f"  union SNVs (incidences) : {int(df['n_union'].sum())}"
                 f"   distinct {df.attrs.get('distinct_union', '?')}")
    lines.append(f"  intersection (incidences): {int(df['n_inter'].sum())}"
                 f"   distinct {df.attrs.get('distinct_inter', '?')}")
    lines.append(f"  dropped by the AND      : {int(lost.sum())} "
                 f"({lost.sum() / max(df['n_union'].sum(), 1):.1%} of union)")
    lines.append(f"  per transcript, median union {df['n_union'].median():.0f} "
                 f"vs median intersection {df['n_inter'].median():.0f}")
    lines.append(f"  transcripts losing at least one SNV : "
                 f"{(lost > 0).mean():.1%}")
    # The one that decides the question: a transcript that HAD a SNV and ends up
    # with none is removed from the covering set entirely -- it stops being a
    # Panel-F isoform at all, which is a different and larger effect than losing
    # one marker out of several.
    wiped = (df["n_inter"] == 0) & (df["n_union"] > 0)
    lines.append(f"  transcripts left with ZERO after the AND : {wiped.sum()} "
                 f"({wiped.mean():.1%}) -- each stops counting as covering. "
                 f"Whether that changes a PANEL depends on the gene still "
                 f"having enough covering isoforms, which this does not say")
    w = df["weight"]
    if not w.notna().any():
        lines.append("  (no isoform counts given -- unweighted only, which "
                     "overstates the cost if the loss sits in transcripts "
                     "nobody expresses)")
    elif not np.isfinite(w[w.notna()]).all() or (w[w.notna()] < 0).any():
        lines.append("  WEIGHTS REJECTED: a count is negative or not finite. "
                     "Refusing rather than dropping them: a silently narrowed "
                     "weight set produces a number that looks like an answer")
    elif w.fillna(0).sum() <= 0:
        lines.append("  every supplied count is zero -- no expressed transcript "
                     "to weight, which is a finding about the counts file, not "
                     "about the intersection")
    else:
        # Missing count = not expressed. Dropping those rows and renormalising
        # was worse: it silently answered a question about the transcripts that
        # happened to appear in the counts file, while the line called them "the
        # expressed transcripts" (Codex 2026-08-30). Say how many had no count.
        n_nocount = int(w.isna().sum())
        wt = w.fillna(0.0).to_numpy(float)
        # AGGREGATE, not the mean of per-transcript rates. Those differ wildly:
        # one transcript losing 1 of 100 and another losing 1 of 1 average to
        # 50.5% while only 2 of 101 markers are actually lost, and the label
        # "of union SNVs" means the second one.
        denom = float((wt * df["n_union"].to_numpy()).sum())
        num = float((wt * lost.to_numpy()).sum())
        lines.append(f"  expression-weighted loss : {num / denom:.1%} of union "
                     f"SNV incidences" if denom > 0 else
                     "  expression-weighted loss : undefined (no expressed "
                     "transcript carries a union SNV)")
        share_wiped = float((wt * wiped.to_numpy()).sum() / wt.sum())
        lines.append(f"  expression-weighted share wiped to zero : "
                     f"{share_wiped:.1%}")
        if n_nocount:
            lines.append(f"  ({n_nocount} transcript(s) had no count and were "
                         f"weighted 0 -- if the counts file is incomplete rather "
                         f"than exhaustive, this understates the loss)")
    if df.attrs.get("b_only_transcripts"):
        lines.append(f"  ⚠️ {df.attrs['b_only_transcripts']} transcript(s) exist "
                     f"only on hap B ({df.attrs['b_only_snv_incidences']} SNV "
                     f"incidences): invisible to the precompute AND to the rows "
                     f"above, since both take their universe from hap A")
    elif df.attrs.get("gene_restricted"):
        lines.append("  (hap-B-only transcripts not counted under a gene "
                     "restriction: their gene id is not available from A's map)")
    return lines


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--truth-snv", required=True)
    ap.add_argument("--exon-maps-dir", required=True,
                    help="dir holding transcript_exon_map_{A,B}.csv (v32 build)")
    ap.add_argument("--genes", default=None,
                    help="gene_manifest.csv -- restrict to the sampled genes. "
                         "Without it the answer is about the whole annotation, "
                         "which is a different question from the one about our "
                         "benchmark")
    ap.add_argument("--isoform-counts", default=None,
                    help="isoform_counts.csv, to weight by expression")
    ap.add_argument("--out-csv", default=None, help="per-transcript table")
    a = ap.parse_args(argv)

    truth = pd.read_csv(a.truth_snv)
    exon_maps = {}
    for hap in ("A", "B"):
        path = os.path.join(a.exon_maps_dir, f"transcript_exon_map_{hap}.csv")
        df = pd.read_csv(path)
        validate_columns(df, "transcript_exon_map")
        exon_maps[hap] = df
    keep = None
    if a.genes:
        keep = sorted(set(pd.read_csv(a.genes)["gene_id"]))
        print(f"restricted to {len(keep)} sampled genes from {a.genes}")
    weights = None
    if a.isoform_counts:
        c = pd.read_csv(a.isoform_counts)
        weights = dict(zip(c["isoform_id"], c["count"]))

    df = measure(truth, exon_maps, keep, weights)
    for line in report(df):
        print(line)
    if a.out_csv:
        df.to_csv(a.out_csv, index=False)
        print(f"wrote {a.out_csv}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
