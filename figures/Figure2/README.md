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

## Layout

| File | Role |
|------|------|
| `setup.R` | Loads inputs and computes all panel data objects and metrics. |
| `Figure2.R` | Builds the panels and assembles the figure. |
| `run.R` | Driver: decompresses the inputs under `data/` and runs the two scripts. |
| `data/` | Benchmark inputs (see below). |

`run.R` is the entry point; run it rather than the analysis scripts directly.

## Data

Inputs live under `data/`, mirroring the two source trees the analysis reads:

- `data/simulation/` — per-method outputs (LongAllele, isoLASER, longcallR,
  HAPCUT2) for the phasable and partially-phasable gene sets at each alpha,
  plus simulation truth tables.
- `data/legacy/` — simulation truth tables and HAPCUT2 phased-read tables.

Large per-read tables are stored gzipped (`*.gz`) and are decompressed on first
run by `run.R`; the decompressed copies are regenerated as needed and are not
tracked. For the HAPCUT2 per-read tables, columns not used by the analysis (the
raw read identifier and read base) are omitted to keep the files small; every
column the analysis reads is retained.

## Requirements

R (>= 4.0) with CRAN packages: `data.table`, `dplyr`, `ggplot2`, `ggpubr`,
`ggrepel`, `ggnewscale`, `purrr`, `scales`, `stringr`, `tibble`, `tidyr`,
`rlang`.
