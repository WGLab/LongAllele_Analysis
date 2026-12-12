"""Split one sim run's BAM + truthiso table into per-cell-type halves
(ACTV contract §5 — the single-CT subset runs).

    python -m simulation.tools.split_by_celltype \
        --bam       <s06 output>/sim_<run>_R_ont.bam \
        --truthiso  <truthiso root>/<run>/auxillary/all_read_isoform_exon_mapping.tsv \
        --roster    simulation/rosters/cell_type_roster.csv \
        --out-dir   <dir> --prefix <run-carrying name, e.g. actv_flip_ase_truthiso>

Per cell type CT it writes
    <out-dir>/<prefix>_<CT>.bam (+ .bai)
    <out-dir>/<prefix>_<CT>/auxillary/all_read_isoform_exon_mapping.tsv
so each half is one BAM + one scotch-target skeleton away from being an
independent single-sample chain (⛔ no roster given to it ⇒ its Bulk tier IS
that cell type — the whole point). The `reference/` symlink beside auxillary
is the launcher's job (server paths).

Identity comes from the QNAME's cell field via `parse_qname` — THE one D4
grammar definition (s05) — ⛔ never from a CB tag and never from a second
hand-rolled split (contract §5: QNAME is the identity-gate anchor). The
truthiso table's own Cell column is cross-checked against it, a free identity
check in the make_truth_read_mapping tradition.

Gates (⛔ every one verified on the WRITTEN files, never on in-memory
intermediates — the checked-object-as-witness lesson):
    I-S1  Σ primary records over the subset BAMs == the original's
    I-S2  Σ data rows over the subset tables == the original's
    I-S3  every record/row inside a subset carries a barcode of that CT
An unknown barcode (not in the roster) refuses the whole split — the roster
is defined over the run's exact cell set, so "unknown" means wrong pairing,
⛔ not something to drop.
"""
import argparse
import os
import sys

import pandas as pd
import pysam

_REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, _REPO)
from simulation.s05_realize_reads import parse_qname  # noqa: E402


def load_roster(path):
    roster = pd.read_csv(path)
    if not {"Cell", "CellType"} <= set(roster.columns):
        raise SystemExit(f"⛔ roster {path} lacks Cell/CellType columns — "
                         f"stale pre-2026-09-07 spelling (契约 §4: the roster "
                         f"carries the pipeline's own column names)")
    if not roster["Cell"].is_unique:
        raise SystemExit(f"⛔ roster {path} has duplicate barcodes")
    label_of = dict(zip(roster["Cell"], roster["CellType"]))
    labels = sorted(roster["CellType"].unique())
    return label_of, labels


def _cell_of(qname, source):
    """parse_qname with file context; ⛔ one failure type (SystemExit) for
    every refusal path, splitting and verification alike (Codex 2026-09-06)."""
    try:
        return parse_qname(qname)["cell_barcode"]
    except ValueError as e:
        raise SystemExit(f"⛔ {source}: {e}")


def _ct_of_qname(qname, label_of, source):
    cell = _cell_of(qname, source)
    ct = label_of.get(cell)
    if ct is None:
        raise SystemExit(
            f"⛔ {source}: barcode {cell!r} (from {qname!r}) is not in the "
            f"roster — the roster covers this run's exact cell set, so an "
            f"unknown barcode means a wrong BAM/roster pairing, ⛔ not a "
            f"record to drop.")
    return ct


def split_bam(bam_path, label_of, labels, out_paths):
    """Route every record (secondaries/supplementaries ride with their read)
    by QNAME cell field. Returns per-CT primary counts + the original's."""
    n_primary_in = 0
    counts = {ct: 0 for ct in labels}
    with pysam.AlignmentFile(bam_path, "rb", check_sq=False) as src:
        outs = {ct: pysam.AlignmentFile(out_paths[ct] + ".tmp", "wb",
                                        template=src) for ct in labels}
        try:
            for rec in src.fetch(until_eof=True):
                ct = _ct_of_qname(rec.query_name, label_of, bam_path)
                outs[ct].write(rec)
                if not (rec.is_secondary or rec.is_supplementary):
                    n_primary_in += 1
                    counts[ct] += 1
        finally:
            for f in outs.values():
                f.close()
    return n_primary_in, counts


def split_tsv(tsv_path, label_of, labels, out_paths):
    """Split the truthiso table on the Read column's QNAME cell field, with
    the table's own Cell column cross-checked. Header goes to every half."""
    df = pd.read_csv(tsv_path, sep="\t", dtype=str, keep_default_na=False)
    if "Read" not in df.columns or "Cell" not in df.columns:
        raise SystemExit(f"⛔ {tsv_path}: not a truthiso table (no Read/Cell)")
    parsed = df["Read"].map(lambda q: _cell_of(q, tsv_path))
    bad = df["Cell"] != parsed
    if bad.any():
        i = bad.idxmax()
        raise SystemExit(
            f"⛔ {tsv_path} row {i}: Cell column {df.at[i, 'Cell']!r} != the "
            f"QNAME's own cell field {parsed[i]!r} — the table contradicts "
            f"its identity anchor; report it, ⛔ do not pick a side.")
    unknown = ~parsed.isin(label_of.keys())
    if unknown.any():
        c = parsed[unknown].iloc[0]
        raise SystemExit(
            f"⛔ {tsv_path}: barcode {c!r} is not in the roster — the roster "
            f"covers this run's exact cell set, so an unknown barcode means "
            f"a wrong table/roster pairing, ⛔ not a row to drop.")
    ct = parsed.map(label_of)
    for L in labels:
        os.makedirs(os.path.dirname(out_paths[L]), exist_ok=True)
        df[ct == L].to_csv(out_paths[L] + ".tmp", sep="\t", index=False)
    return len(df)


def verify_written(bam_path, tsv_path, bam_outs, tsv_outs, label_of, labels,
                   n_primary_in, n_rows_in, suffix=""):
    """I-S1/I-S2/I-S3 read back from the files on disk. `suffix` lets the
    caller verify the not-yet-published '.tmp' spellings — same bytes the
    rename will publish, so nothing broken can reach a final name."""
    ct_cells = {L: {c for c, l in label_of.items() if l == L} for L in labels}
    n_primary_out = 0
    for L in labels:
        with pysam.AlignmentFile(bam_outs[L] + suffix, "rb",
                                 check_sq=False) as f:
            for rec in f.fetch(until_eof=True):
                cell = _cell_of(rec.query_name, bam_outs[L])
                if cell not in ct_cells[L]:                       # I-S3 (BAM)
                    raise SystemExit(
                        f"⛔ I-S3: {bam_outs[L]} carries {rec.query_name!r} "
                        f"whose barcode is not {L}'s — the split misrouted.")
                if not (rec.is_secondary or rec.is_supplementary):
                    n_primary_out += 1
    if n_primary_out != n_primary_in:                             # I-S1
        raise SystemExit(
            f"⛔ I-S1: subset BAMs hold {n_primary_out} primary records, the "
            f"original {bam_path} holds {n_primary_in} — reads were lost or "
            f"duplicated.")
    n_rows_out = 0
    for L in labels:
        sub = pd.read_csv(tsv_outs[L] + suffix, sep="\t", dtype=str,
                          keep_default_na=False)
        cells = sub["Read"].map(lambda q: _cell_of(q, tsv_outs[L]))
        if not cells.isin(ct_cells[L]).all():                     # I-S3 (TSV)
            raise SystemExit(f"⛔ I-S3: {tsv_outs[L]} carries rows outside "
                             f"{L} — the split misrouted.")
        if (sub["Cell"] != cells).any():
            # the identity-anchor cross-check must hold on the PUBLISHED
            # bytes too, not only on the input (Codex 2026-09-06)
            raise SystemExit(f"⛔ {tsv_outs[L]}: written Cell column "
                             f"contradicts its own QNAME identity anchor.")
        n_rows_out += len(sub)
    if n_rows_out != n_rows_in:                                   # I-S2
        raise SystemExit(
            f"⛔ I-S2: subset tables hold {n_rows_out} rows, the original "
            f"{tsv_path} holds {n_rows_in} — rows were lost or duplicated.")
    return {"primary_records": n_primary_in, "tsv_rows": n_rows_in}


def run_split(bam, truthiso, roster, out_dir, prefix):
    """Everything lands as '.tmp' first; the gates run on those bytes; only a
    fully verified set is published (per-file-atomic renames at the very
    end), and any failure sweeps the temporaries — ⛔ no orphan half-splits,
    no final name that verification never saw (Codex 2026-09-06)."""
    label_of, labels = load_roster(roster)
    os.makedirs(out_dir, exist_ok=True)
    bam_outs = {L: os.path.join(out_dir, f"{prefix}_{L}.bam") for L in labels}
    tsv_outs = {L: os.path.join(out_dir, f"{prefix}_{L}", "auxillary",
                                "all_read_isoform_exon_mapping.tsv")
                for L in labels}
    tmps = [p + ".tmp" for p in list(bam_outs.values()) + list(tsv_outs.values())]
    try:
        n_primary_in, per_ct = split_bam(bam, label_of, labels, bam_outs)
        n_rows_in = split_tsv(truthiso, label_of, labels, tsv_outs)
        stats = verify_written(bam, truthiso, bam_outs, tsv_outs, label_of,
                               labels, n_primary_in, n_rows_in, suffix=".tmp")
    except BaseException:
        for t in tmps:
            if os.path.exists(t):
                os.remove(t)
        raise
    for path in list(bam_outs.values()) + list(tsv_outs.values()):
        for idx in (path + ".bai", path + ".csi"):
            if os.path.exists(idx):
                # a stale index beside a replaced BAM silently serves the OLD
                # file's offsets (Codex 2026-09-06)
                os.remove(idx)
        os.replace(path + ".tmp", path)
    for L in labels:
        try:
            pysam.index(bam_outs[L])
        except pysam.utils.SamtoolsError:
            print(f"[split] {bam_outs[L]}: not indexable (unsorted?) — "
                  f"index it after sorting, the split itself is verified")
    for L in labels:
        print(f"[split] {L}: {per_ct[L]} primary records -> {bam_outs[L]}")
    print(f"[split] I-S1/I-S2/I-S3 verified on written files: {stats}")
    return {"bam": bam_outs, "tsv": tsv_outs, "per_ct_primary": per_ct,
            **stats}


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--bam", required=True)
    p.add_argument("--truthiso", required=True,
                   help="the run's all_read_isoform_exon_mapping.tsv")
    p.add_argument("--roster", required=True,
                   help="simulation/rosters/cell_type_roster.csv")
    p.add_argument("--out-dir", required=True)
    p.add_argument("--prefix", required=True,
                   help="run-carrying output name (identity in the name, "
                        "老板 9-02 铁律 — e.g. actv_flip_ase_truthiso)")
    a = p.parse_args(argv)
    run_split(a.bam, a.truthiso, a.roster, a.out_dir, a.prefix)
    return 0


if __name__ == "__main__":
    sys.exit(main())
