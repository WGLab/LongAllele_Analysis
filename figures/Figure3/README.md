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

## Layout

| File | Role |
|------|------|
| `setup.R` | Loads all GTEx inputs and defines shared helpers/config. |
| `figure3.r` | Builds every panel and assembles the figure. |
| `run.R` | Driver: decompresses the inputs under `data/` and runs the analysis. |
| `data/` | GTEx inputs (see below). |

`run.R` is the entry point; run it rather than the analysis scripts directly.

## Data

`data/gtex/` mirrors the GTEx output tree the analysis walks: per donor and
tissue, the genotyped and classifier LongAllele calls, longcallR calls, and
isoform tables, plus WGS-based truth pileups, a phasability lookup, LORALS
results, and the SCOTCH GTF annotation. `data/hrt_atlas_housekeeping_genes.csv`
is the HRT Atlas housekeeping-gene list (Hounkpe et al. 2021).

Inputs are stored gzipped and decompressed on first run by `run.R` (the GTF is
read directly while compressed). The whole-genome genotype table is subset to
the PFKP locus the figure actually plots. Decompressed copies are regenerated as
needed and are not tracked.

## Requirements

R (>= 4.0) with CRAN packages: `dplyr`, `tidyr`, `stringr`, `data.table`,
`ggplot2`, `ggpubr`, `scales`, `viridis`, `ggforce`, `ggnewscale`.
