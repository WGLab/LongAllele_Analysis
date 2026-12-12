# truthiso arm — server runbook (generation + acceptance materials)

> Scale ruling (老板 2026-09-03, verbatim): 「都跑，clf，clf-free 和 genotypeboth。」
> = 3 settings × 3 runs = 9 chains. ⛔ THIS runbook covers only the truth-table
> generation and the acceptance package. The 9 chains fire ONLY after 掌柜's
> stamp on the acceptance run (his ①②③④ order, 2026-09-03 16:50).

## What this arm answers (⚠️ paste into the delivery PROVENANCE.md — 掌柜's
## instruction, so it is never later misread as "yet another upper bound")

| | truth given | error stripped |
|---|---|---|
| `genotype-both` | true genotypes | the variant-calling half |
| `truthiso` (this arm) | true read→isoform assignment | the upstream assignment half |
| both together (`truthiso` + `gtboth`) | both | what remains is the EM's own error |

The `clf` / `clffree` cells tell us what our own site-selection step is worth
once assignment is true; the `gtboth` cell is the double-truth corner.

## Naming (老板 9-02 铁律: identity in the name, never the directory)

Every output path / prefix / delivery dir carries **`truthiso`**.
⛔ Never overwrite anything under `astu_v1`.

## A. Generate the three truth tables (sc_ase repo root, sim env with pysam)

For RUN in `astu_null` `astu_mid` `astu_high`:

```bash
python -m simulation.tools.make_truth_read_mapping \
    --bam       <s06 output>/sim_${RUN}_R_ont.bam \
    --molecules <s05 output>/molecule_manifest_${RUN}.parquet \
    --gene-map  <s04 output>/gene_manifest_final.csv \
    --run       ${RUN} \
    --out       <astu_v1 root>/truthiso_scotch/${RUN}/auxillary/all_read_isoform_exon_mapping.tsv
```

Keep the stdout of each run (it prints read/gene totals). The tool REFUSES to
write on any qname↔manifest disagreement — ⛔ that refusal is a gate, do not
work around it; report it instead.

## B. Reference beside auxillary (what --scotch_target needs)

```bash
ln -s <real SCOTCH output>/reference truthiso_scotch/${RUN}/reference
```

(same GTF ⇒ same labels; the truth arm only replaces the mapping TSV).

## C. Dump the pickle's isoform labels (for acceptance C3)

```bash
python - <<'EOF' > truthiso_pkl_labels.txt
import pickle
d = pickle.load(open('<real SCOTCH output>/reference/geneStructureInformationupdated.pkl', 'rb'))
labels = set()
for v in d.values():
    if isinstance(v, (tuple, list)) and len(v) >= 3 and isinstance(v[2], dict):
        labels |= set(v[2].keys())          # flat: (geneInfo, exons, isoform_info)
    elif isinstance(v, list):
        for gi, ei, ii in v:                # meta: list of gene triples
            labels |= set(ii.keys())
print('\n'.join(sorted(labels)))
EOF
```

## D. Probe-3 truth subset (for acceptance C1, against the already-delivered
## `astu_probe3_yuyu/scotch_read_isoform_probe3.tsv.gz` — that table came from
## the astu_high chain, so the subset comes from the astu_high truth table)

Genes: `ENSG00000101361` `ENSG00000148484` `ENSG00000197471`.
The subset must be (geneID ∈ the 3 genes) **OR** (Read named in the SCOTCH
probe file) — the OR keeps a cross-gene disagreement from being misread as a
missing read:

```bash
zcat scotch_read_isoform_probe3.tsv.gz | cut -f1 | tail -n +2 | sort -u > probe3_reads.txt
awk -F'\t' 'NR==1 || $9=="ENSG00000101361" || $9=="ENSG00000148484" || $9=="ENSG00000197471"' \
    truthiso_scotch/astu_high/auxillary/all_read_isoform_exon_mapping.tsv > truth_probe3.tsv
awk -F'\t' 'NR==FNR{r[$1];next} FNR>1 && ($1 in r)' probe3_reads.txt \
    truthiso_scotch/astu_high/auxillary/all_read_isoform_exon_mapping.tsv >> truth_probe3.tsv
sort -u truth_probe3.tsv -o /dev/stdout | head -0   # (dedupe if both awks caught a row)
gzip truth_probe3.tsv
```

(any equivalent extraction is fine — the OR condition is the contract.)

## E. Delivery → `research/transfers/truthiso_accept_xiaoxiong/`

| file | why |
|---|---|
| `truth_probe3.tsv.gz` | acceptance C1 (read-set alignment vs SCOTCH) |
| `truthiso_pkl_labels.txt` | acceptance C3 (label containment) |
| `molecule_manifest_astu_{null,mid,high}.parquet` (or csv.gz) | acceptance C2 (counts) |
| full `all_read_isoform_exon_mapping.tsv.gz` ×3 **if** each < ~300 MB, else a per-run `truth_gene_counts_{RUN}.csv` (geneID,n_rows) | full-scope C2/C3 |
| the three generator stdouts + `PARAMS.txt` with `commit=` | provenance (展堂's own rule) |
| `MD5SUMS.txt` | usual |

Acceptance itself runs locally (xiaoxiong):

```bash
python -m simulation.tools.check_truth_mapping \
    --truth truth_probe3.tsv.gz \
    --scotch research/transfers/astu_probe3_yuyu/scotch_read_isoform_probe3.tsv.gz \
    --molecules molecule_manifest_astu_high.parquet --run astu_high \
    --pkl-labels truthiso_pkl_labels.txt \
    --genes ENSG00000101361,ENSG00000148484,ENSG00000197471
```

Exit 0 → 掌柜 stamps → step ④ (the 9 chains, each setting with its own
step1/step2 — ⛔ no shared base, 老板 9-02).

---

# ASE arm (truthiso_ase) — 老板 2026-09-06 (verbatim: 「宝宝，ase和astu都要」)

Same A→E as above, four differences only:

| | ASTU arm (above) | **ASE arm** |
|---|---|---|
| runs | astu_{null,mid,high} | **a10 / a30 / a50 / dnull** (natural_v1) |
| inputs | astu BAM + molecule_manifest_astu_* | **natural_v1 BAM + molecule_manifest_{run}.parquet** (schema verified identical, generator unchanged) |
| output root | truthiso_scotch/ | **truthiso_ase_scotch/** (naming carries `truthiso_ase`) |
| chains after stamp | 9 | **12** (4 runs × clf / clf-free / gtboth, step1→5, own bases, ⛔ don't touch natural_v1 products) |

Acceptance package → `research/transfers/truthiso_ase_accept_xiaoxiong/`:
probe subset from ONE run (same OR contract as §D — pick a10, 3 probe genes of
yuyu's choosing or reuse the coverage probes), pkl label dump from a
natural_v1 run's reference (same GTF ⇒ should equal the astu dump — diff it,
report if not byte-equal), per-run ledger_emitted_reads from the s06
provenance — ⚠️ the key is NESTED at `/extra/audit/ledger_emitted_reads`
inside provenance_s06_tag_*.json, ⛔ not top-level (展堂 probed for it
2026-09-06 after a top-level lookup came back empty) — generator stdouts,
PARAMS with commit=. Identity gates ⛔ never bypassed.
