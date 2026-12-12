"""I19 / I20 — the two downstream seams, as gates that judge themselves.

掌柜 2026-09-03: last time (the ASE arm) these were numbers a person looked at
— SCOTCH recovered 1000/1000, 966 genes entered EM — and nobody wrote them
down as criteria, so this time they would be eyeballed again, ⛔ and eyes have
already missed twice today. 老板's admission rule for a gate: does it go in the
paper?

I19  (seam BAM → SCOTCH, class A):
     genes SCOTCH recognises ∩ our 1000 == 1000. Every read we manufactured
     came from those genes, so SCOTCH missing ANY of them means the upstream
     mapping dropped something. "All 1000 genes recovered" goes in Methods —
     it is an identity-grade expectation (the ASE arm measured exactly
     1000/1000), ⛔ not a hope. The Keep fraction is REPORTED, never gated.

I20  (seam SCOTCH → LongAllele step1+2, class A):
     the three runs' gene SETS entering EM must be identical. All three run at
     alpha 0.5 off one gene list; the only difference is the ASTU effect size,
     which must not change WHICH genes make it into EM. A differing set means
     something else moved. The per-run COUNT is reported, ⛔ never gated — it
     depends on how many sites get called, which is the thing under test, and
     gating it would judge the measurand (老板's morning ruling).
     ⚠️ Do NOT carry this back to the ASE arm: its runs differ in alpha
     (0.1/0.3/0.5), so their EM gene sets legitimately differ.

Exit codes: 0 green · 1 red · 5 the gate could not read its own inputs — which
is NEITHER pass nor fail and must never be dressed up as either.
"""
import argparse
import os
import sys

import pandas as pd


def load_manifest_genes(path):
    df = pd.read_csv(path, usecols=["gene_id"])
    return set(df["gene_id"].astype(str))


def _detect_gene_column(df, genes):
    """The SCOTCH mapping's gene column, found by CONTENT, not by name.

    Column names have drifted between SCOTCH versions; guessing one and being
    wrong would make this gate red (or worse, silently empty) on a perfectly
    good mapping. So: the column whose values actually hit our gene set is the
    gene column. Zero hits anywhere = the gate cannot decide (exit 5) — a
    mapping written in identifiers we cannot recognise is not a failed run and
    not a passed one.
    """
    best, best_hits = None, 0
    for col in df.columns:
        hits = df[col].astype(str).isin(genes).sum()
        if hits > best_hits:
            best, best_hits = col, hits
    return best, best_hits


def seam1(manifest, mapping_paths):
    genes = load_manifest_genes(manifest)
    seen = set()
    kept = total = 0
    for path in mapping_paths:
        if not os.path.exists(path):
            print(f"⚠️ GATE COULD NOT DECIDE — mapping not found: {path}")
            return 5
        df = pd.read_csv(path, sep="\t", low_memory=False)
        col, hits = _detect_gene_column(df, genes)
        if not hits:
            print(f"⚠️ GATE COULD NOT DECIDE — no column of {path} contains any "
                  f"of the manifest's gene ids. This is NOT a failed run and "
                  f"NOT a passed one; inspect the file by hand.")
            return 5
        keep_col = next((c for c in df.columns if c.lower() == "keep"), None)
        if keep_col is not None:
            total += len(df)
            kept_mask = df[keep_col] == 1
            kept += int(kept_mask.sum())
            seen |= set(df.loc[kept_mask, col].astype(str)) & genes
        else:
            seen |= set(df[col].astype(str)) & genes
    missing = genes - seen
    if total:
        print(f"REPORT keep fraction: {kept}/{total} = {kept/total:.4f}  "
              f"(⛔ reported, never gated)")
    print(f"I19: SCOTCH recognised {len(seen)}/{len(genes)} manifest genes")
    if missing:
        print(f"🔴 I19 RED — {len(missing)} manufactured genes never came back "
              f"from SCOTCH (e.g. {sorted(missing)[:5]}). Every read in this "
              f"BAM was built from those genes, so this is an upstream mapping "
              f"loss, ⛔ not sampling. STOP.")
        return 1
    print("✅ I19 green — all manufactured genes recovered (identity-grade; "
          "the ASE arm measured exactly this too)")
    return 0


def _em_gene_set(directory):
    if not os.path.isdir(directory):
        return None
    out = set()
    for fn in os.listdir(directory):
        if fn.endswith("_read_matrices.npz"):
            out.add(fn.rsplit("_read_matrices.npz", 1)[0])
        elif fn.endswith("_read_pi.csv"):
            out.add(fn.rsplit("_read_pi.csv", 1)[0])
    return out


def seam2(run_dirs):
    if len(run_dirs) < 2:
        print("⚠️ GATE COULD NOT DECIDE — need at least two runs' em_input "
              "directories to compare")
        return 5
    sets = {}
    for d in run_dirs:
        s = _em_gene_set(d)
        if s is None:
            print(f"⚠️ GATE COULD NOT DECIDE — not a directory: {d}")
            return 5
        if not s:
            print(f"⚠️ GATE COULD NOT DECIDE — {d} holds no EM-input files at "
                  f"all; that is an empty upstream, not a judged one")
            return 5
        sets[d] = s
        print(f"REPORT genes entering EM: {len(s):5d}  {d}  "
              f"(⛔ the count is reported, never gated — it depends on the "
              f"measurand)")
    names = sorted(sets)
    first = sets[names[0]]
    red = False
    for other in names[1:]:
        diff = first ^ sets[other]
        if diff:
            red = True
            print(f"🔴 I20 RED — gene sets differ between\n    {names[0]}\n    "
                  f"{other}\n  {len(diff)} genes disagree (e.g. "
                  f"{sorted(diff)[:5]}). All runs share one gene list at "
                  f"alpha 0.5; the effect size must not change WHICH genes "
                  f"enter EM — something else moved. STOP.")
    if red:
        return 1
    print(f"✅ I20 green — {len(run_dirs)} runs enter EM with the identical "
          f"{len(first)}-gene set")
    return 0


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = p.add_subparsers(dest="seam", required=True)
    s1 = sub.add_parser("seam1", help="BAM→SCOTCH: manifest recovery (I19)")
    s1.add_argument("--manifest", required=True,
                    help="gene_manifest_final.csv (the 1000 genes)")
    s1.add_argument("--mapping", required=True, nargs="+",
                    help="SCOTCH all_read_isoform_exon_mapping.tsv (one per "
                         "run, or one shared)")
    s2 = sub.add_parser("seam2", help="SCOTCH→LongAllele: identical EM gene "
                                      "sets across runs (I20)")
    s2.add_argument("--em-input-dirs", required=True, nargs="+",
                    help="each run's em_input/<sample> directory")
    args = p.parse_args(argv)
    if args.seam == "seam1":
        return seam1(args.manifest, args.mapping)
    return seam2(args.em_input_dirs)


if __name__ == "__main__":
    sys.exit(main())
