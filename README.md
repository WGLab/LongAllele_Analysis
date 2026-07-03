# LongAllele_Analysis

Code to reproduce the analyses and figures of **LongAllele**:

> Xu Z, Wang K. *LongAllele: a joint inference framework for allele-specific analysis on long-read bulk and single-cell RNA sequencing.* bioRxiv 2026. <https://www.biorxiv.org/content/10.64898/2026.05.05.722992v2>

Method / pipeline code lives in the main package: [WGLab/LongAllele](https://github.com/WGLab/LongAllele).

## Reproducing

Each `figures/FigureN/` folder is self-contained — its `data/` holds the inputs
and `run.R` regenerates the figure:

```bash
cd figures/Figure2
Rscript run.R
```

See each folder's `README.md` for the panels it produces and the required R packages.

## Citation

If you use this code, please cite:

> Xu Z, Wang K. LongAllele: a joint inference framework for allele-specific analysis on long-read bulk and single-cell RNA sequencing. *bioRxiv* 2026. https://doi.org/10.64898/2026.05.05.722992

```bibtex
@article{longallele2026,
  title   = {LongAllele: a joint inference framework for allele-specific
             analysis on long-read bulk and single-cell RNA sequencing},
  author  = {Xu, Zhuoran and Wang, Kai},
  journal = {bioRxiv},
  year    = {2026},
  doi     = {10.64898/2026.05.05.722992},
  url     = {https://www.biorxiv.org/content/10.64898/2026.05.05.722992v2}
}
```
