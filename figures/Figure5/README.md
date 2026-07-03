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

## Requirements

R (>= 4.0) with CRAN packages `data.table`, `dplyr`, `tidyr`, `stringr`,
`ggplot2`, `ggpubr`, `scales`, and the Bioconductor annotation package
`SNPlocs.Hsapiens.dbSNP150.GRCh38`.
