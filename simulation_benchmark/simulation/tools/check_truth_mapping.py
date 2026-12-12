"""Acceptance gate for the fabricated truth read-mapping (the `truthiso` arm).

Three checks before 掌柜 stamps and the 9 chains fire (鱼儿's ③, 掌柜's ②):

C1  same-build read set (class A gate):
    every Keep==1 read in SCOTCH's own mapping must EXIST in the truth table.
    Both tables describe the same BAM, and truth carries every simulated read
    — a SCOTCH read the truth table has never heard of means the two tables
    are not about the same build. The truth↔SCOTCH ISOFORM agreement rate is
    REPORTED, never gated: their disagreement is the measurand of this arm
    (upstream assignment error), and gating it would judge the thing under
    test. Gene-assignment disagreements are likewise counted and reported.

C2  counts against the molecule manifest (class A gate):
    per gene, truth rows == manifest molecules — EXCEPT the molecules s05's
    read engine failed to realize (they are FAILED rows in the realization
    ledger, never in the fastq, never in the BAM; the truth table must not
    invent rows for reads that do not exist). At full scope pass
    --emitted-reads (s06 provenance `ledger_emitted_reads`): the gate then
    requires len(truth) == emitted exactly, and per gene truth <= manifest
    (MORE truth rows than molecules is duplication, always red). Without
    --emitted-reads (the probe fixture, whose genes had no failures) the
    per-gene comparison is strict equality.

C3  label containment in the reference pickle (class A gate):
    every truth Isoform label must be known to the geneStructure pickle that
    will sit beside it in --scotch_target. LongAllele joins mapping rows to
    the pickle's isoform structures by label; an unknown label would silently
    fall out of step3's isoform accounting instead of erroring.

When the tables under test are gene subsets (the probe-3 fixture), pass
--genes to limit C2 to those genes; C1 needs the truth subset extracted as
(geneID ∈ probe genes) OR (Read ∈ SCOTCH probe reads) — the runbook's grep
does exactly that, so a cross-gene disagreement is not misread as a missing
read.

Exit codes: 0 green · 1 red · 5 the gate could not read its own inputs —
NEITHER pass nor fail, never dressed up as either.
"""
import argparse
import os
import sys

import pandas as pd


def _read_tsv(path):
    return pd.read_csv(path, sep="\t", dtype=str)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--truth", required=True,
                   help="fabricated all_read_isoform_exon_mapping.tsv[.gz]")
    p.add_argument("--scotch", required=True,
                   help="the real SCOTCH mapping for the same reads/genes")
    p.add_argument("--molecules", required=True,
                   help="molecule_manifest_{run}.csv.gz / .parquet")
    p.add_argument("--run", default=None,
                   help="restrict the manifest to one run")
    p.add_argument("--pkl-labels", required=True,
                   help="text file: one isoform label per line, dumped from "
                        "the reference geneStructure pickle")
    p.add_argument("--genes", default=None,
                   help="comma-separated geneIDs limiting C2 (probe fixture)")
    p.add_argument("--emitted-reads", type=int, default=None,
                   help="s06 provenance ledger_emitted_reads; full-scope C2 "
                        "gates len(truth)==this and truth<=manifest per gene")
    a = p.parse_args(argv)

    for path in (a.truth, a.scotch, a.molecules, a.pkl_labels):
        if not os.path.exists(path):
            print(f"⚠️ GATE COULD NOT DECIDE: missing input {path}")
            return 5
    try:
        truth = _read_tsv(a.truth)
        scotch = _read_tsv(a.scotch)
        from simulation.common.io import read_table
        mols = read_table(a.molecules)
        labels = {ln.strip() for ln in open(a.pkl_labels) if ln.strip()}
    except Exception as exc:
        print(f"⚠️ GATE COULD NOT DECIDE: unreadable input — "
              f"{type(exc).__name__}: {exc}")
        return 5
    need = {"Read", "Isoform", "geneID", "Keep"}
    if not (need <= set(truth.columns) and need <= set(scotch.columns)) \
            or not labels or mols.empty:
        print("⚠️ GATE COULD NOT DECIDE: a table lacks Read/Isoform/geneID/"
              "Keep columns, or the labels/manifest are empty")
        return 5
    if a.run is not None and "run" in mols.columns:
        mols = mols[mols["run"] == a.run]

    red = False

    # ---- C1: same-build read set --------------------------------------
    sc = scotch[scotch["Keep"].astype(str).isin(("1", "1.0", "True"))]
    truth_reads = set(truth["Read"])
    missing = set(sc["Read"]) - truth_reads
    if missing:
        red = True
        some = ", ".join(sorted(missing)[:3])
        print(f"🔴 C1 RED: {len(missing)} SCOTCH reads unknown to the truth "
              f"table (e.g. {some}) — the two tables are not about the same "
              f"build.")
    else:
        both = sc.merge(truth, on="Read", suffixes=("_sc", "_tr"))
        n = len(both)
        iso_agree = (both["Isoform_sc"] == both["Isoform_tr"]).mean() if n else float("nan")
        gene_dis = int((both["geneID_sc"] != both["geneID_tr"]).sum())
        print(f"✅ C1: all {len(sc)} SCOTCH Keep==1 reads exist in truth. "
              f"Isoform agreement {iso_agree:.1%} over {n} shared reads, "
              f"{gene_dis} gene-assignment disagreements — reported, never "
              f"gated (that disagreement is the measurand).")

    # ---- C2: counts vs the molecule manifest --------------------------
    genes = ([g.strip() for g in a.genes.split(",") if g.strip()]
             if a.genes else None)
    t_counts = truth.groupby("geneID").size()
    m_counts = mols.groupby("gene_id").size()
    scope = genes if genes is not None else sorted(set(t_counts.index) |
                                                  set(m_counts.index))
    if a.emitted_reads is not None:
        dup = [(g, int(t_counts.get(g, 0)), int(m_counts.get(g, 0)))
               for g in scope if int(t_counts.get(g, 0)) > int(m_counts.get(g, 0))]
        for g, t, m in dup[:5]:
            print(f"🔴 C2 RED: {g}: truth rows {t} > manifest molecules {m} "
                  f"— duplication")
        if len(truth) != a.emitted_reads or dup:
            red = True
            if len(truth) != a.emitted_reads:
                print(f"🔴 C2 RED: {len(truth)} truth rows != "
                      f"{a.emitted_reads} ledger-emitted reads")
        else:
            gap = int(m_counts.sum()) - len(truth)
            print(f"✅ C2: {len(truth)} truth rows == ledger-emitted reads "
                  f"exactly; manifest gap {gap} = engine-failed molecules "
                  f"(never realized, correctly absent), no gene duplicated.")
    else:
        bad = [(g, int(t_counts.get(g, 0)), int(m_counts.get(g, 0)))
               for g in scope if int(t_counts.get(g, 0)) != int(m_counts.get(g, 0))]
        if bad:
            red = True
            for g, t, m in bad[:5]:
                print(f"🔴 C2 RED: {g}: truth rows {t} != manifest molecules {m}")
            if len(bad) > 5:
                print(f"   … and {len(bad) - 5} more genes")
        else:
            total = sum(int(t_counts.get(g, 0)) for g in scope)
            print(f"✅ C2: truth rows == manifest molecules for all "
                  f"{len(scope)} genes in scope ({total} reads).")

    # ---- C3: label containment in the reference pickle ----------------
    unknown = set(truth["Isoform"]) - labels
    if unknown:
        red = True
        some = ", ".join(sorted(unknown)[:3])
        print(f"🔴 C3 RED: {len(unknown)} truth Isoform labels unknown to the "
              f"reference pickle (e.g. {some}) — they would silently fall out "
              f"of step3's isoform accounting.")
    else:
        print(f"✅ C3: all {truth['Isoform'].nunique()} truth isoform labels "
              f"are known to the reference pickle.")

    return 1 if red else 0


if __name__ == "__main__":
    sys.exit(main())
