## Figure_ad — panel_cohort_cascade.R  (panel a: cohort-level enrichment)
##                                                  2026-05-29
##
## Sources ONLY setup.R. Forest plot of AD/C gene-count ratio along the
## coverage cascade at AD-GWAS-anchored loci. Rows = QTL axis (eQTL ASE /
## sQTL ASTU+event), y = cascade step (funnel top->down), x = AD/C ratio.
## Discovery / ENCODE dodged by colour. McNemar BH-sig (AD>C) marked *.
##   eQTL steps: egene phased -> eqtl phased -> ase sig
##   sQTL steps: sgene phased -> sqtl phased -> astu sig -> both sig
## CI = count-ratio log-normal approx exp(log r +/- 1.96*sqrt(1/nAD+1/nC));
## direction-consistent with the McNemar test used for the stars.

source("setup.R")

OUT_PDF <- file.path(OUT_DIR, "panel_cohort_cascade.pdf")

COHORT_COLORS <- c(Discovery = "#E07B39", ENCODE = "#888888")

step_levels <- c("eGene Phased", "eQTL Linked", "Significant ASE",
                 "sGene Phased", "sQTL Linked", "Significant ASTU",
                 "Significant Local Event")

# Funnel-style cumulative two-line y labels (2026-06-01: 漏斗式 + 两行).
# Each deeper step = [immediate upstream condition] &\n[this step's condition],
# making the AND-on-top-of-previous nesting explicit. e.g. "eQTL linked &\nASE sig".
step_funnel <- c(
  "eGene Phased"            = "eGene phased",
  "eQTL Linked"            = "eGene phased &\nSNV linked",
  "Significant ASE"        = "SNV linked &\nASE sig",
  "sGene Phased"            = "sGene phased",
  "sQTL Linked"            = "sGene phased &\nSNV linked",
  "Significant ASTU"       = "SNV linked &\nASTU sig",
  "Significant Local Event" = "SNV linked &\nevent sig")

fdf <- cohort_cascade %>%
  mutate(
    # y axis: funnel top->down within each axis facet (reverse funnel factor)
    step_label = factor(unname(step_funnel[as.character(step_label)]),
                        levels = rev(unname(step_funnel))),
    # dodge order: Discovery on top, ENCODE below (2nd level dodges up)
    cohort  = factor(cohort, levels = c("ENCODE", "Discovery")),
    star    = ifelse(sig, "*", ""))

p <- ggplot(fdf, aes(x = or, y = step_label, color = cohort)) +
  geom_vline(xintercept = 1, linetype = "dashed",
             color = "grey55", linewidth = 0.4) +
  geom_pointrange(aes(xmin = or_lo, xmax = or_hi),
                  position = position_dodge(width = 0.55),
                  size = 0.22, linewidth = 0.6) +
  geom_text(aes(label = star), position = position_dodge(width = 0.55),
            hjust = 0.5, vjust = 0.35, size = 4.4, show.legend = FALSE) +
  facet_grid(axis ~ ., scales = "free_y", space = "free_y") +
  scale_color_manual(values = COHORT_COLORS, name = "Cohort",
                     labels = c(Discovery = "Aguzzoli-Heberle et al.",
                                ENCODE    = "ENCODE"),
                     guide = guide_legend(reverse = TRUE)) +
  # axis widened to fit the full CI whiskers (max or_hi ~10.2; 2026-06-05:
  # show all lines, no truncation). coord (not scale) limits so nothing drops.
  scale_x_continuous(breaks = c(0.5, 1, 2, 3, 4, 5, 6, 8, 10),
                     expand = expansion(mult = c(0.01, 0.02))) +
  coord_cartesian(xlim = c(0.4, 10.5)) +
  labs(x = "Odds ratio (AD / Control)", y = NULL,
       title = "Allelic regulation at AD risk loci") +
  theme_bw(base_size = 10) +
  theme(panel.grid.minor   = element_blank(),
        panel.grid.major.y = element_blank(),
        strip.background    = element_rect(fill = "grey92", color = NA),
        strip.text.y        = element_text(face = "bold", size = 9.5, angle = -90),
        axis.text.y         = element_text(size = 8, lineheight = 0.82),
        axis.title.x        = element_text(size = 9),
        plot.title          = element_text(face = "bold", size = 11),
        legend.position     = "bottom")

ggsave(OUT_PDF, p, width = 8.5, height = 5.2, device = cairo_pdf)
cat("Wrote:", OUT_PDF, "\n")
