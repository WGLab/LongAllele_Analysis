"""S3-precompute — the two pre-work-independent stratification dimensions
(ROADMAP S3, first half; 材料 = S1 truth_snv + S2 transcript_exon_maps, all v32).

Computes, per gene:
  - exonic het SNV set + count → SNV-density stratum (design §3: 1 / 2 / 3-5 / 6+;
    0-exonic-SNV genes are recorded and excluded from the candidate pool);
  - per-isoform `covers_het_snv` flags (D11 raw material: which isoforms carry
    ≥1 exonic het SNV) → panel constructibility:
      Panel-F needs ≥2 covering isoforms (the chosen set keeps covering isoforms
      only, and an ASTU effect needs K ≥ 2);
      Panel-P needs ≥1 covering AND ≥1 non-covering isoform (retain an uncovered
      isoform with nonzero p → exact structural-missingness truth).

Coverage definition (conservative, per D11): an isoform covers a SNV iff the SNV
locus falls in that isoform's exons on BOTH haplotypes (hap coordinates from the
S2 exon maps; with the v4 admission gate the A/B sets differ only at other-hap-
deletion sites, of which HG005 has 0). A SNV is "exonic in gene g" iff ≥1 of g's
isoforms covers it.

The remaining S3 half (depth stratum from the HG005 empirical table + p_g from
SCOTCH quantification + quota sampling + logit injection → gene_manifest.csv)
plugs in when 师兄's pre-work lands; this precompute's outputs are its inputs.

Usage (server):
  python -m simulation.s03_precompute --truth-snv <out>/truth_snv.csv \
      --exon-maps-dir <out> --out-dir <out>
"""

import argparse
import json
import os
import sys

import pandas as pd

from simulation.common.provenance import write_provenance, file_fingerprint
from simulation.common.schemas import validate_columns
from simulation.s05_realize_reads import build_snv_tx_map


def density_stratum(n):
    if n <= 0:
        return "0"
    if n == 1:
        return "1"
    if n == 2:
        return "2"
    if n <= 5:
        return "3-5"
    return "6+"


def compute_gene_precompute(truth_snv_df, exon_maps):
    """exon_maps: {"A": df, "B": df} (transcript_exon_map schema).

    Returns (gene_df, ledger_rows). gene_df: one row per gene present in the
    annotation with its SNV/panel precompute; genes with 0 exonic het SNVs are
    INCLUDED here with stratum "0" (the sampling step excludes them — recording
    beats silent dropping, snow lens-3)."""
    # per-hap: {tid: [(snv_id, tx_pos)]} — reuse S5's contig-aware indexed mapper
    cov = {hap: build_snv_tx_map(truth_snv_df, exon_maps[hap], hap)
           for hap in ("A", "B")}
    # transcript → gene (+ per-gene isoform inventory) from the exon maps
    tx_meta = (exon_maps["A"][["transcript_id", "gene_id", "chrom"]]
               .drop_duplicates("transcript_id"))
    rows = []
    for gene_id, sub in tx_meta.groupby("gene_id"):
        iso_flags, gene_snvs = [], set()
        for tid in sub["transcript_id"]:
            ids_a = {s for s, _ in cov["A"].get(tid, [])}
            ids_b = {s for s, _ in cov["B"].get(tid, [])}
            covered = ids_a & ids_b            # both-hap coverage (D11 conservative)
            # The IDS, not only the count. A gene's marker count is the UNION
            # over its isoforms, and counts alone cannot be unioned -- two
            # isoforms carrying "1" may be carrying the same one. Downstream
            # eligibility asks "does this gene have >=2 markers on its
            # well-expressed isoforms", which is a union question (老板
            # 2026-08-30).
            iso_flags.append({"id": tid, "covers_het_snv": int(bool(covered)),
                              "n_snv": len(covered),
                              "snv_ids": sorted(covered)})
            gene_snvs |= covered
        n_cov = sum(f["covers_het_snv"] for f in iso_flags)
        n_iso = len(iso_flags)
        rows.append(dict(
            gene_id=gene_id, chrom=sub["chrom"].iloc[0],
            n_isoforms=n_iso, n_isoforms_covering=n_cov,
            n_exonic_het_snv=len(gene_snvs),
            snv_density_stratum=density_stratum(len(gene_snvs)),
            panel_f_constructible=int(n_cov >= 2),
            panel_p_constructible=int(n_cov >= 1 and n_cov < n_iso),
            exonic_snv_ids=",".join(sorted(gene_snvs)),
            isoform_flags=json.dumps(iso_flags)))
    gene_df = pd.DataFrame(rows)

    n_genes = len(gene_df)
    ledger = [
        ("annotation_genes", n_genes, "genes in the (v32) exon maps"),
        ("zero_exonic_snv_excluded",
         int((gene_df["n_exonic_het_snv"] == 0).sum()),
         "0-exonic-het-SNV → out of candidate pool (design §3)"),
        ("panel_f_constructible", int(gene_df["panel_f_constructible"].sum()),
         ">=2 covering isoforms (ASTU-capable fully-phasable set)"),
        ("panel_p_constructible", int(gene_df["panel_p_constructible"].sum()),
         ">=1 covering + >=1 uncovered isoform"),
        ("both_panels_constructible",
         int((gene_df["panel_f_constructible"]
              & gene_df["panel_p_constructible"]).sum()),
         "eligible for either panel (sampling decides)"),
    ]
    return gene_df, ledger


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--truth-snv", required=True)
    p.add_argument("--exon-maps-dir", required=True,
                   help="dir holding transcript_exon_map_{A,B}.csv (v32 build)")
    p.add_argument("--out-dir", required=True)
    args = p.parse_args(argv)

    truth_snv = pd.read_csv(args.truth_snv)
    exon_maps = {}
    for hap in ("A", "B"):
        path = os.path.join(args.exon_maps_dir, f"transcript_exon_map_{hap}.csv")
        df = pd.read_csv(path)
        validate_columns(df, "transcript_exon_map")
        exon_maps[hap] = df

    gene_df, ledger = compute_gene_precompute(truth_snv, exon_maps)

    os.makedirs(args.out_dir, exist_ok=True)
    gene_df.to_csv(os.path.join(args.out_dir, "gene_precompute.csv"), index=False)
    pd.DataFrame(ledger, columns=["step", "n_genes", "note"]).to_csv(
        os.path.join(args.out_dir, "sampling_ledger_precompute.csv"), index=False)

    # annotate truth_snv's deferred columns (s01 leaves them for S3):
    # exonic = covered in >=1 gene; gene_id = comma-joined covering genes
    snv_genes = {}
    for _, r in gene_df.iterrows():
        for sid in filter(None, r["exonic_snv_ids"].split(",")):
            snv_genes.setdefault(sid, []).append(r["gene_id"])
    truth_snv["exonic"] = truth_snv["snv_id"].map(
        lambda s: int(s in snv_genes))
    truth_snv["gene_id"] = truth_snv["snv_id"].map(
        lambda s: ",".join(sorted(snv_genes.get(s, []))))
    truth_snv.to_csv(os.path.join(args.out_dir, "truth_snv_annotated.csv"),
                     index=False)

    write_provenance(
        args.out_dir, "s03_precompute", "n/a-config-free",
        extra={"ledger": {k: n for k, n, _ in ledger},
               "inputs": {"truth_snv": file_fingerprint(args.truth_snv),
                           **{f"exon_map_{h}": file_fingerprint(
                               os.path.join(args.exon_maps_dir,
                                            f"transcript_exon_map_{h}.csv"))
                              for h in ("A", "B")}}})
    print(f"[s03-precompute] {dict((k, n) for k, n, _ in ledger)}")


if __name__ == "__main__":
    sys.exit(main())
