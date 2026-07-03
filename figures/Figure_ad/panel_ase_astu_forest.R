## Figure_ad — panel_ase_astu_forest.R  (Panel b, 2026-06-01)
##
## ASE-vs-ASTU cohort-divergence odds ratio + 95% CI per cohort, drawn in the SAME
## forest language as panel a (cohort_cascade): COHORT_COLORS, geom_pointrange,
## vline at OR=1, McNemar/Fisher significance marked "*". OR > 1 = ASE allelic
## effects more often cohort-divergent (only-AD or only-Control) than ASTU.
## Two-floor (k_def=3 ≥half donors phased, k_sig=2 ≥2 donors significant).
## Shares the "Cohort" colour legend with panel a (for common.legend in ggarrange).

suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(stringr) })
GRID <- "data/research/ad_differential_allelic/tier5_case_study_scan/ase_astu_divergence_rate_floored_grid_2026-06-01.csv"
OUT  <- "panel_ase_astu_forest.pdf"
COHORT_COLORS <- c(Discovery = "#E07B39", ENCODE = "#888888")   # same as panel a

g <- fread(GRID)[k_def == 3 & k_sig == 2]
res <- rbindlist(lapply(c("Discovery", "ENCODE"), function(ch) {
  a <- g[cohort == ch & axis == "ASE"]; s <- g[cohort == ch & axis == "ASTU"]
  ft <- fisher.test(matrix(c(a$divergent, a$both_pos, s$divergent, s$both_pos), nrow = 2, byrow = TRUE))
  data.table(cohort = ch, or = unname(ft$estimate), lo = ft$conf.int[1], hi = ft$conf.int[2], p = ft$p.value)
}))
res[, cohort := factor(cohort, levels = c("ENCODE", "Discovery"))]   # Discovery on top
res[, star := ifelse(p < 0.05, "*", "")]
res[, lab  := sprintf("%.2f [%.2f–%.2f]", or, lo, hi)]
# right-side facet strip (same look as panel a's eQTL/sQTL strips)
res[, grp := "ASE vs ASTU"]

p <- ggplot(res, aes(x = or, y = cohort, color = cohort)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey55", linewidth = 0.4) +
  geom_pointrange(aes(xmin = lo, xmax = hi), size = 0.22, linewidth = 0.6) +
  geom_text(aes(label = star), hjust = 0.5, vjust = 0.35, size = 4.4, show.legend = FALSE) +
  facet_grid(grp ~ .) +
  scale_color_manual(values = COHORT_COLORS, guide = "none") +
  scale_y_discrete(labels = c(Discovery = "Aguzzoli-Heberle\net al.", ENCODE = "ENCODE")) +
  scale_x_continuous(breaks = c(0.5, 1, 2, 3, 5, 8, 11), limits = c(0.4, 12.3),
                     expand = expansion(mult = c(0.01, 0.02))) +
  labs(x = "Odds ratio (disease-context dependence)", y = NULL,
       title = "Disease-context dependence of allelic regulation") +
  theme_bw(base_size = 10) +
  theme(panel.grid.minor   = element_blank(),
        panel.grid.major.y = element_blank(),
        strip.background    = element_rect(fill = "grey92", color = NA),
        strip.text.y        = element_text(face = "bold", size = 9.5, angle = -90),
        axis.text.y         = element_text(size = 9, lineheight = 0.85),
        axis.title.x        = element_text(size = 9),
        plot.title          = element_text(face = "bold", size = 11),
        legend.position     = "none")

ggsave(OUT, p, width = 8.5, height = 2.8, device = cairo_pdf)
cat("Wrote:", OUT, "\n")
