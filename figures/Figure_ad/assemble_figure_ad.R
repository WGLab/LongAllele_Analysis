## Figure_ad — assemble_figure_ad.R   (master assembly, 2026-06-01)
##
## One composite AD allele-specific-QTL figure:
##   ┌────────────┬─────────────────────────┐
##   │ a ASE-ASTU │  c  CTSH ASE             │
##   │  forest    ├─────────────────────────┤
##   ├────────────┤  d  CTSH SNV positional  │
##   │ b cascade  ├─────────────────────────┤
##   │ (forest)   │  shared CTSH legend      │
##   ├────────────┴─────────────────────────┤
##   │ e  RBM23 agg coverage (full width)    │
##   └───────────────────────────────────────┘
## Left column = the genome-wide landscape (a ASE-vs-ASTU divergence forest + b cohort
## cascade); right column = CTSH case study (c ASE + d SNV); bottom = RBM23 (e).
## Each panel script runs in an ISOLATED env (sources setup.R itself — cached, fast);
## CTSH c/d are stripped of their baked-in legends and given ONE shared CTSH legend.

suppressPackageStartupMessages({ library(ggplot2); library(cowplot); library(patchwork) })
DIR <- normalizePath(".")
OUT <- file.path(DIR, "figure_ad_main.pdf")

.env <- function(script) {
  e <- new.env(parent = globalenv())
  sys.source(file.path(DIR, script), envir = e)
  e
}
cat("[assemble] a cohort cascade...\n");      ea <- .env("panel_cohort_cascade.R")
cat("[assemble] b ASE-vs-ASTU forest...\n");  ef <- .env("panel_ase_astu_forest.R")
cat("[assemble] c CTSH ASE...\n");            ec_ase <- .env("panel_ctsh_ase.R")
cat("[assemble] d CTSH SNV positional...\n"); ec_snv <- .env("panel_ctsh_snv.R")
cat("[assemble] e RBM23 agg coverage...\n");  er <- .env("panel_rbm23_coverage_agg.R")

p_cascade <- ea$p
p_forest  <- ef$p
p_ctsh_a  <- ec_ase$panel_ase                                # CTSH ASE, no baked-in legend
p_ctsh_s  <- ec_snv$panel_c & theme(legend.position = "none")  # CTSH SNV, strip its legend
p_rbm23   <- er$final

# ---- shared CTSH legend. 2026-06-04: drop "Estimated Hap A proportion",
# put the panel-d LD-status legend there; eQTL-direction legend stays in row 2.
leg_direction <- cowplot::get_legend(ec_snv$leg_direction)
leg_ld        <- cowplot::get_legend(ec_snv$leg_ld)
shared_leg <- cowplot::plot_grid(
  cowplot::plot_grid(ec_ase$g_hap,  leg_ld,        nrow = 1, rel_widths = c(1.3, 1.05)),
  cowplot::plot_grid(ec_ase$g_call, leg_direction, nrow = 1, rel_widths = c(1.3, 1.05)),
  ncol = 1)

# ---- arrange ------------------------------------------------------------------
LBL <- 15
# 2026-06-06: swap a<->b. ASE-vs-ASTU forest is now a (top), cohort cascade
# is now b (bottom). Heights follow each panel's content (forest small, cascade big).
left   <- cowplot::plot_grid(p_forest, p_cascade, ncol = 1, rel_heights = c(0.85, 2.0),
                             labels = c("a", "b"), label_size = LBL)
cd     <- cowplot::plot_grid(p_ctsh_a, p_ctsh_s, ncol = 1, rel_heights = c(1.0, 0.9),
                             labels = c("c", "d"), label_size = LBL)
cd_leg <- cowplot::plot_grid(cd, shared_leg, ncol = 1, rel_heights = c(1.0, 0.17))
top    <- cowplot::plot_grid(left, cd_leg, ncol = 2, rel_widths = c(0.38, 0.62))
fig    <- cowplot::plot_grid(top, p_rbm23, ncol = 1, rel_heights = c(1.2, 0.8),
                             labels = c("", "e"), label_size = LBL)

ggsave(OUT, fig, width = 13, height = 13, device = cairo_pdf, limitsize = FALSE)
cat("Wrote:", OUT, "\n")
