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

## Layout

| File | Role |
|------|------|
| `setup.R` | Loads the per-sample tables, coordinates, and GTF; shared config. |
| `Figure4.R` | Builds every panel and assembles the figure. |
| `clu_sashimi.R`, `dyrk4_sashimi.R` | Haplotype-split sashimi panels (also provide helper functions reused by `Figure4.R`). |
| `run.R` | Driver: decompresses the inputs under `data/` and runs the analysis. |
| `data/` | PBMC inputs (see below). |

`run.R` is the entry point; run it rather than the analysis scripts directly.

## Data

`data/pbmc/` holds the two samples' downstream tables (SNV, event, isoform, and
summary statistics), the case-study haplotype-split BAMs, and the SCOTCH GTF
annotation. `data/coordinates/` holds the SCOTCH UMAP coordinates, and
`data/ct_direction_gene_deltas_pbmc.csv` holds the per-cell-type direction
summary.

Inputs are stored gzipped and decompressed on first run by `run.R`. The GTF is
subset to the case-study genes (DYRK4, CLU) that the figure queries. Decompressed
copies are regenerated as needed and are not tracked.

## Requirements

R (>= 4.0) with CRAN packages `data.table`, `dplyr`, `tidyr`, `stringr`,
`ggplot2`, `ggpubr`, `scales`, and Bioconductor packages `ComplexHeatmap`,
`Rsamtools`, `GenomicRanges`, `GenomicAlignments`. The GTF loader shells out to
`rg` (ripgrep).
