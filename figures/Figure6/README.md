# Figure 6 — Alzheimer's disease case study (folder: Figure6)

Reproduces Figure 6: LongAllele applied to an Alzheimer's disease cohort
(Discovery long-read donors plus ENCODE PacBio/ONT samples), with a CTSH
allele-specific-expression case study and an RBM23 isoform-switching case study.

- **Panel a** — cohort cascade (candidate-gene funnel, AD vs control).
- **Panel b** — ASE-vs-ASTU divergence forest.
- **Panels c–d** — CTSH gene ASE and per-SNV positional view.
- **Panel e** — RBM23 aggregate haplotype coverage with the cassette exon.

## Reproduce

```bash
Rscript run.R
```

This writes `figure6_main.pdf` to this folder.

## Requirements

R (>= 4.0) with CRAN packages `data.table`, `dplyr`, `tidyr`, `readr`,
`ggplot2`, `stringr`, `ggtext`, `scales`, `cowplot`, and Bioconductor
`ComplexHeatmap` where used. The coverage panel shells out to `samtools`, and
the GTF loader to `rg`/`awk`.
