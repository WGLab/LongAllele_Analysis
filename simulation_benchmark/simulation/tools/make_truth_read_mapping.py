"""Fabricate the TRUTH version of SCOTCH's read→isoform mapping table.

Design (老板 2026-09-03, verbatim: 「反正就是当scotch全对」): the truth arm asks
what LongAllele would do IF SCOTCH's read→isoform assignment were perfect.
LongAllele is not changed by one line — this writes a drop-in
`all_read_isoform_exon_mapping.tsv` (+ the reference/ pickle symlinked from the
real SCOTCH output) and the arm is just a different --scotch_target.

Column policy (鱼儿-ratified engineering, all four from the grep ruling):
  * the EIGHT consumed columns are real:  Read · geneName · geneID · geneChr ·
    Cell · Umi · Isoform · Keep   (utils.py:1454 / :3993 / downstream.py:634)
  * every other SCOTCH column is present, in SCOTCH's exact order, EMPTY —
    ⛔ never pseudo-truth: no code reads them (zero consumers of the Exon
    columns repo-wide), and a filled-in value would read like it was produced
  * Keep == 1 everywhere: truth has no assignment failures
  * seek-mode sidecars read Read/Keep BY POSITION (utils.py:1471) ⇒ the column
    ORDER is copied from SCOTCH verbatim, not approximated

Truth source — the molecule manifest, not a side lookup: the D4 QNAME is
run:cell:hap:iso_ordinal:serial, and molecule_manifest_{run} maps m{serial} to
gene_id, cell_barcode and the TRUE isoform_id (ENST). Reading the manifest
gives the truth AND two free identity checks per read (the qname's own cell
and iso_ordinal must agree with the manifest row) — a disagreement means the
BAM and manifest are not from the same build, and the tool stops rather than
writing a table that quietly mixes two worlds.

    python -m simulation.tools.make_truth_read_mapping \
        --bam sim_astu_mid_R_ont.bam \
        --molecules molecule_manifest_astu_mid.parquet \
        --gene-map gene_manifest_final.csv \
        --gtf-chrom-map <from the gene structure pkl or manifest>  (see --help)
        --out truth_scotch/astu_mid/auxillary/all_read_isoform_exon_mapping.tsv

⛔ Generation only. Launching the truth arm needs 老板's separate approval of
its scale (铁律零).
"""
import argparse
import json
import os
import sys

import pandas as pd
import pysam

_REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, _REPO)
from simulation.s05_realize_reads import parse_qname  # noqa: E402

# SCOTCH's exact header, in SCOTCH's exact order (compatible.py:15-19) —
# position matters: LongAllele's seek sidecars address Read/Keep by column
# index, so this list is copied, not reconstructed.
SCOTCH_COLUMNS = [
    'Read', 'Isoform', 'Exon Index', 'Exon Coordinates', 'Cell', 'Umi', 'CBUMI',
    'geneName', 'geneID', 'geneChr', 'MappingScore', 'gene', 'priority',
    'GeneMapping', 'Keep',
]


def build_truth_mapping(bam_path, molecules_path, gene_map_path, run=None):
    from simulation.common.io import read_table
    mols = read_table(molecules_path)
    if run is not None:
        mols = mols[mols['run'] == run]
    if mols.empty:
        raise SystemExit(f"⛔ no molecules for run {run!r} in {molecules_path}")
    mol_by_serial = mols.set_index('molecule_id')[
        ['cell_barcode', 'hap', 'gene_id', 'isoform_id']]

    gm = pd.read_csv(gene_map_path)
    gene_meta = {}
    iso_by_ordinal = {}
    for r in gm.itertuples():
        iso_ids = [x['id'] for x in json.loads(r.isoform_set)]
        iso_by_ordinal[r.gene_id] = iso_ids
        # geneName: the manifest carries only gene_id; SCOTCH's geneName column
        # is consumed as an opaque label (it is concatenated into file stems and
        # group keys, never parsed) — the gene_id doubles as the name.
        gene_meta[r.gene_id] = {'geneName': getattr(r, 'geneName', r.gene_id)}

    rows, seen = [], set()
    mismatches = []
    bam = pysam.AlignmentFile(bam_path, 'rb', check_sq=False)
    for rec in bam.fetch(until_eof=True):
        if rec.is_secondary or rec.is_supplementary:
            continue
        qname = rec.query_name
        if qname in seen:
            continue
        seen.add(qname)
        f = parse_qname(qname)
        mol = mol_by_serial.loc[f"m{f['serial']}"]
        gene_id = mol['gene_id']
        # ---- the two free identity checks: qname vs manifest ---------------
        if mol['cell_barcode'] != f['cell_barcode']:
            mismatches.append((qname, 'cell', f['cell_barcode'],
                               mol['cell_barcode']))
        ordinals = iso_by_ordinal[gene_id]
        true_iso = mol['isoform_id']
        if not (0 <= f['iso_ordinal'] < len(ordinals)) or \
                ordinals[f['iso_ordinal']] != true_iso:
            mismatches.append((qname, 'isoform', f['iso_ordinal'], true_iso))
        chrom = rec.reference_name if rec.reference_name is not None else ''
        rows.append({
            'Read': qname,
            'Isoform': true_iso,
            'Cell': f['cell_barcode'],
            'Umi': qname,     # D4: the qname doubles as the unique molecule key
            'geneName': gene_meta[gene_id]['geneName'],
            'geneID': gene_id,
            'geneChr': chrom,
            'Keep': 1,
        })
    bam.close()
    if mismatches:
        for m in mismatches[:5]:
            print(f"  ⛔ {m[0]}: qname {m[1]} {m[2]!r} != manifest {m[3]!r}")
        raise SystemExit(
            f"⛔ {len(mismatches)} reads disagree between QNAME and molecule "
            f"manifest — the BAM and the manifest are not from the same build. "
            f"Refusing to write a table that mixes two worlds.")

    df = pd.DataFrame(rows)
    # unmapped reads carry no chromosome: they can never be fetched by the
    # per-gene pileup anyway, but their truth assignment exists — fill the
    # gene's chromosome from a mapped sibling so counts stay truth-complete
    chrom_by_gene = df[df['geneChr'] != ''].drop_duplicates('geneID') \
                                            .set_index('geneID')['geneChr']
    blank = df['geneChr'] == ''
    df.loc[blank, 'geneChr'] = df.loc[blank, 'geneID'].map(chrom_by_gene)

    out = pd.DataFrame({c: '' for c in SCOTCH_COLUMNS}, index=df.index)
    for c in ('Read', 'Isoform', 'Cell', 'Umi', 'geneName', 'geneID',
              'geneChr', 'Keep'):
        out[c] = df[c]
    return out[SCOTCH_COLUMNS]


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument('--bam', required=True)
    p.add_argument('--molecules', required=True,
                   help='molecule_manifest_{run}.parquet (or .csv.gz)')
    p.add_argument('--gene-map', required=True, help='gene_manifest_final.csv')
    p.add_argument('--run', default=None,
                   help='restrict the manifest to one run (recommended)')
    p.add_argument('--out', required=True,
                   help='.../auxillary/all_read_isoform_exon_mapping.tsv')
    a = p.parse_args(argv)
    df = build_truth_mapping(a.bam, a.molecules, a.gene_map, a.run)
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    df.to_csv(a.out, sep='\t', index=False)
    n_genes = df['geneID'].nunique()
    print(f"truth mapping: {len(df)} reads, {n_genes} genes, Keep=1 all -> {a.out}")
    print("⚠️ remember: --scotch_target needs reference/ beside auxillary/ — "
          "symlink the real SCOTCH reference/ dir (labels are the same GTF's).")


if __name__ == '__main__':
    sys.exit(main())
