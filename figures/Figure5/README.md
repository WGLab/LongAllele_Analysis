# Figure 5 — Human brain constraint analysis

Reproduces Figure 5: LongAllele applied to Nanopore long-read single-nucleus
RNA-seq of postmortem human hippocampus (6 donors), relating allele-specific
expression and isoform usage to gene constraint, GWAS/QTL annotations, and
rare-variant burden.

## Reproduce

```bash
Rscript run.R
```

This writes `Figure5.pdf` to this folder.

## Layout

| File | Role |
|------|------|
| `Figure5.R` | Loads all inputs and builds every panel (a–d). |
| `run.R` | Driver: decompresses the inputs under `data/` and runs the analysis. |
| `data/` | Inputs (see below). |
| `interpretation.md` | Panel-by-panel narrative, model formulas, coefficient tables. |

`run.R` is the entry point; run it rather than the analysis script directly.

## Data

`data/` holds: per-cell-type and per-donor LongAllele tables from the hippocampus
samples (`humanbrain/`), the GWAS Catalog associations and trait mappings
(`gwas/`), GTEx v10 Brain-Hippocampus eQTL/sQTL gene lists (`qtl/`), GeneBayes
s_het scores (`shet/`), a gnomAD annotation table, an AD gene list, and the
rare-variant burden coefficients.

Inputs are stored gzipped and decompressed on first run by `run.R` (the QTL
`.txt.gz` tables are read directly while compressed). The GWAS Catalog
associations file is reduced to the columns the analysis uses. Decompressed
copies are regenerated as needed and are not tracked.

## Requirements

R (>= 4.0) with CRAN packages `data.table`, `dplyr`, `tidyr`, `stringr`,
`ggplot2`, `ggpubr`, `scales`, and the Bioconductor annotation package
`SNPlocs.Hsapiens.dbSNP150.GRCh38`.
