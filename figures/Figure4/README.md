# Figure 4 — PBMC case study

Reproduces Figure 4: application of LongAllele to two PBMC long-read samples,
including allelic-imbalance and isoform-switching summaries, cell-type views,
and a DYRK4 haplotype-resolved sashimi panel.

## Reproduce

```bash
Rscript run.R
```

This writes `Figure4.pdf` to this folder.

The two sashimi scripts are standalone panel generators (they share helper
functions with the main figure). To rebuild one on its own:

```bash
Rscript dyrk4_sashimi.R    # -> dyrk4_sashimi.pdf
Rscript clu_sashimi.R      # -> clu_sashimi.pdf
```

## Requirements

R (>= 4.0) with CRAN packages `data.table`, `dplyr`, `tidyr`, `stringr`,
`ggplot2`, `ggpubr`, `scales`, and Bioconductor packages `ComplexHeatmap`,
`Rsamtools`, `GenomicRanges`, `GenomicAlignments`. The GTF loader shells out to
`rg` (ripgrep).
