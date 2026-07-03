# Figure 3 — GTEx multi-tissue analysis

Reproduces Figure 3: application of LongAllele to GTEx long-read RNA-seq across
7 donors and 9 tissues, benchmarked against matched WGS genotypes, with a PFKP
case study.

- **Panel a** — variant-calling precision/recall against WGS truth (LongAllele,
  LongAllele genotyped, longcallR).
- **Panels b–c** — allelic-imbalance concordance and housekeeping-gene behaviour.
- **Panels d–e** — longcallR ASE genes and tissue-specific allelic regulation.
- **Panels f–h** — PFKP case study: ASE, isoform usage, and the genotype track.

## Reproduce

```bash
Rscript run.R
```

This writes `figure3.pdf` to this folder. Note the figure includes jittered
points and repelled labels without a fixed seed, so their exact placement varies
slightly between runs; panel content is unchanged.

## Requirements

R (>= 4.0) with CRAN packages: `dplyr`, `tidyr`, `stringr`, `data.table`,
`ggplot2`, `ggpubr`, `scales`, `viridis`, `ggforce`, `ggnewscale`.
