# Figure 2 — Simulation benchmarking

Reproduces Figure 2: a simulation benchmark of LongAllele against existing
long-read haplotyping methods (isoLASER, longcallR, HAPCUT2) across minor
haplotype fractions alpha = 0.1, 0.3, 0.5.

- **Panel a** — distribution of the estimated minor haplotype proportion.
- **Panel b** — variant-calling precision/recall (fully phasable set).
- **Panel c** — allelic-imbalance and isoform-usage detection (fully phasable).
- **Panel d** — allelic-imbalance and isoform-usage detection (partially phasable).

## Reproduce

```bash
Rscript run.R
```

This writes `panel_abcd.pdf` to this folder.

## Requirements

R (>= 4.0) with CRAN packages: `data.table`, `dplyr`, `ggplot2`, `ggpubr`,
`ggrepel`, `ggnewscale`, `purrr`, `scales`, `stringr`, `tibble`, `tidyr`,
`rlang`.
