# LongAllele_Analysis

Reproducible analysis code for **LongAllele** (Xu et al., Nature Methods).
This repository contains the scripts that reproduce the figures and quantitative
results in the paper, together with the processed inputs (or pointers to them)
each script needs.

- **Method / pipeline code** lives in the main package: [WGLab/LongAllele](https://github.com/WGLab/LongAllele).
- **This repo** is the analysis/figure-reproduction layer only.

## Structure

```
LongAllele_Analysis/
├── figures/            # one folder per main figure — script(s) + inputs to reproduce it
│   ├── Figure1/
│   ├── Figure2/
│   └── ...
├── supplementary/      # supplementary figure/table reproduction (optional)
├── data/               # processed inputs the scripts read (or a MANIFEST pointing to them)
└── env/                # R sessionInfo() / package versions for reproducibility
```

> _Scaffold — folders are populated as each figure's code is cleaned and ported
> from the working repo (`sc_ase/figures/FigureN/`). Status tracked in
> `sc_ase/OFFICE_MAP.md` §Revision._

## Reproducing a figure

Each `figures/FigureN/` folder is self-contained: a README naming the panels,
the script(s) to run, and the input files (or a pointer to where to fetch them).

```bash
cd figures/Figure2
Rscript reproduce_figure2.R      # example — see per-figure README
```

## Dependencies

R (see `env/` for exact package versions). Install listed CRAN/Bioconductor
packages before running.

## Citation

If you use this code, please cite the LongAllele paper (see the main repository).
