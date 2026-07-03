# Figure 6 — Alzheimer's disease case study (folder: Figure_ad)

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

This writes `figure_ad_main.pdf` to this folder.

## Layout

| File | Role |
|------|------|
| `setup.R` | Shared data layer: loads per-donor tables, GTF, and BAMs; the only file each panel sources. |
| `assemble_figure_ad.R` | Runs each panel script and assembles the final figure. |
| `panel_*.R` | Individual panels (also runnable standalone). |
| `run.R` | Driver: decompresses the inputs under `data/` and runs the assembler. |
| `data/` | Inputs (see below). |

`run.R` is the entry point; run it rather than the analysis scripts directly.
`setup.R` caches intermediate results under `data/figures/Figure_ad/.setup_cache/`
on first run (delete it to force a rebuild).

## Data

`data/` holds per-donor LongAllele tables for the Discovery and ENCODE cohorts
(`ad/`, `encode_ad/`), the case-study scan tables and RBM23 haplotype-split BAMs
(`research/.../tier5_case_study_scan/`), the SCOTCH GTF annotations
(`research/.../scotch_reference/`), and the ENCODE cohort metadata.

Inputs are stored gzipped and decompressed on first run by `run.R` (the GTF is
read while compressed). To keep the repo small, per-donor event tables are subset
to RBM23, the Discovery GTF to CTSH/RBM23, and the sQTL LD-bridge table to RBM23;
all other tables are shipped whole. Decompressed copies are not tracked.

## Requirements

R (>= 4.0) with CRAN packages `data.table`, `dplyr`, `tidyr`, `readr`,
`ggplot2`, `stringr`, `ggtext`, `scales`, `cowplot`, and Bioconductor
`ComplexHeatmap` where used. The coverage panel shells out to `samtools`, and
the GTF loader to `rg`/`awk`.
