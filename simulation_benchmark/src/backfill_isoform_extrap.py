"""Backfill the v2 extrapolation table into a step4 output that predates it.

Every chain built before 2026-09-03 lacks `isoform_agg_extrap.csv`, and
downstream's es_astu is (loudly) skipped without it. The per-gene tables are
written by STEP3 (generate_count_hap_genes — step4 only MERGES them; 展堂's
correction, 2026-09-03), so getting them the honest way means rerunning the
EM (~33h a chain). But everything the builder needs is ALREADY ON DISK: the
four per-gene matrices (hapA/hapB, all and phasable) and the gene's alpha_hat
in the summary. This tool rebuilds the extrap tables from those, ⛔ without
rerunning the EM (snow's suggestion, 2026-09-03) — same builder function,
same inputs the step3 writer had in memory, so the values match to CSV
round-trip precision.

    python src/backfill_isoform_extrap.py --output_folder /path/to/step4_out \
        [--prefix results] [--min_frac 0.10] [--group_novel]

It writes, exactly as step4 would have:
    count_matrix_hap_<prefix>/all_genes_isoform_separate/<gene>_isoform_agg_extrap.csv
    count_matrix_hap_<prefix>/all_genes/isoform_agg_extrap.csv        (combined)

⛔ It never overwrites an existing extrap file (a v2-era step4 already wrote
the authoritative one) and never touches any other table. Per-cell-type extrap
tables are NOT backfilled: the per-ct matrices are not persisted per gene, so
they genuinely need a step4 rerun — the tool says so rather than pretending.
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

# utils.py imports as `from src.inference import ...`, so the REPO ROOT must
# be on the path, not just src/ — with only the latter, the documented
# `python src/backfill_isoform_extrap.py` dies with "No module named 'src'"
# (展堂 hit exactly this on the server, 2026-09-03).
_SRC = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(_SRC))
sys.path.insert(0, _SRC)
from utils import Haplotyping  # noqa: E402


def _load_alpha(summary_csv):
    df = pd.read_csv(summary_csv)
    if not {"geneID", "alpha_hat"}.issubset(df.columns):
        raise SystemExit(f"⛔ {summary_csv} lacks geneID/alpha_hat — cannot "
                         f"backfill without the gene-level alpha fallback")
    return dict(zip(df["geneID"].astype(str), df["alpha_hat"]))


def backfill(output_folder, prefix=None, min_frac=0.10, group_novel=False):
    tag = f"_{prefix}" if prefix else ""
    count_dir = os.path.join(output_folder, f"count_matrix_hap{tag}")
    sep = os.path.join(count_dir, "all_genes_separate")
    iso_sep = os.path.join(count_dir, "all_genes_isoform_separate")
    summary_csv = os.path.join(output_folder, f"summary_statistics{tag}",
                               "summary_statistics.csv")
    for path in (sep, iso_sep, summary_csv):
        if not os.path.exists(path):
            raise SystemExit(f"⛔ not a step4 output (missing {path})")
    alpha = _load_alpha(summary_csv)

    genes = sorted(f[:-len("_hapA.csv")] for f in os.listdir(sep)
                   if f.endswith("_hapA.csv") and not f.endswith("_phasable_hapA.csv"))
    made = skipped = failed = 0
    for stem in genes:
        out_csv = os.path.join(iso_sep, f"{stem}_isoform_agg_extrap.csv")
        if os.path.exists(out_csv):
            skipped += 1               # a v2-era step4 already wrote it — theirs wins
            continue
        gene_id = stem.rsplit("_", 1)[-1]
        a_hat = alpha.get(gene_id)
        if a_hat is None or pd.isna(a_hat):
            a_hat = 0.5
        try:
            A = pd.read_csv(os.path.join(sep, f"{stem}_hapA.csv"), index_col=0)
            B = pd.read_csv(os.path.join(sep, f"{stem}_hapB.csv"), index_col=0)
            Aph = pd.read_csv(os.path.join(sep, f"{stem}_hapA_phasable.csv"), index_col=0)
            Bph = pd.read_csv(os.path.join(sep, f"{stem}_hapB_phasable.csv"), index_col=0)
            exA, exB = Haplotyping._extrapolate_isoform_counts(
                A, B, Aph, Bph, float(a_hat))
            tab = Haplotyping._aggregate_isoform_hap_table(
                exA, exB, min_frac=min_frac, group_novel=group_novel)
            tab.to_csv(out_csv)
            made += 1
        except Exception as exc:       # per-gene: report, keep going
            failed += 1
            print(f"  ⚠️ {stem}: {type(exc).__name__}: {exc}")

    # combined stream, same shape step4 writes
    all_genes = os.path.join(count_dir, "all_genes")
    os.makedirs(all_genes, exist_ok=True)
    combined = os.path.join(all_genes, "isoform_agg_extrap.csv")
    parts = sorted(os.path.join(iso_sep, f) for f in os.listdir(iso_sep)
                   if f.endswith("_isoform_agg_extrap.csv"))
    frames = []
    for path in parts:
        df = pd.read_csv(path, index_col=0)
        stem = os.path.basename(path)[:-len("_isoform_agg_extrap.csv")]
        # geneID LAST — byte-matching the layout step4's combiner writes, so a
        # backfilled directory and a v2-era one are indistinguishable to readers
        df["geneID"] = stem.rsplit("_", 1)[-1]
        frames.append(df)
    if frames:
        pd.concat(frames).to_csv(combined)
    print(f"backfill: {made} built, {skipped} already present (untouched), "
          f"{failed} failed, combined -> {combined}")
    print("⚠️ per-cell-type extrap tables are NOT backfillable from disk — a "
          "per-ct es_astu needs a real step4 rerun.")
    return made, skipped, failed


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--output_folder", required=True)
    p.add_argument("--prefix", default=None)
    p.add_argument("--min_frac", type=float, default=0.10)
    p.add_argument("--group_novel", action="store_true")
    a = p.parse_args()
    backfill(a.output_folder, a.prefix, a.min_frac, a.group_novel)
