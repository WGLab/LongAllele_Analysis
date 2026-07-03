## Figure_ad — panel_ctsh_ase.R  (PANEL B: CTSH gene-level ASE, eQTL showcase)
##                                                  2026-05-29
##
## Sources ONLY setup.R. All data manipulation lives there; this script
## only displays. Visual = Figure 6 panel a convention (CLU brain port):
##   Haplotype A (major) = orange #E69C4CFF (bottom)  | Uncertain = white (CI)
##   Haplotype B (minor) = grey   #555555   (top)     | Diamond = alpha estimate
##   Border by ASE_call: -1 darkgrey / 0 grey50 dashed / 1 red
## Sister 5-30: AD / Control split into 2 facets (nrow=1); x-axis donor labels
## colored by cohort (panel a palette: Discovery orange / ENCODE grey).

source("setup.R")

suppressPackageStartupMessages({ library(ggnewscale); library(cowplot) })

OUT_PDF <- file.path(OUT_DIR, "panel_ctsh_ase.pdf")
GENE_NAME <- "CTSH"

# ---- Display frame from setup's ctsh_gene_ase (already ordered AD|C) ----
df_gene_ase <- ctsh_gene_ase %>%
  transmute(Sample, group, cohort,
            gene_alpha_hat_a, gene_alpha_hat_low_a, gene_alpha_hat_high_a,
            ASE_call = factor(as.character(ASE_call), levels = c("-1", "0", "1")))
DONOR_ORDER <- ctsh_gene_ase$Sample
df_gene_ase$Sample <- factor(df_gene_ase$Sample, levels = DONOR_ORDER)
# facet strip: AD | Control
df_gene_ase$group  <- factor(ifelse(df_gene_ase$group == "AD", "AD", "Control"),
                             levels = c("AD", "Control"))

# ---- Cohort-colored x-axis labels (panel a palette: Discovery orange / ENCODE grey) ----
COHORT_COLORS <- c(Discovery = "#E07B39", ENCODE = "black")  # ENCODE grey->black
donor_label_html <- setNames(
  sprintf("<span style='color:%s'>%s</span>",
          COHORT_COLORS[as.character(ctsh_gene_ase$cohort)], DONOR_ORDER),
  DONOR_ORDER)

# ============================================================
# Plot — Figure 6 panel_a style (3-layer bar + diamond + ASE border)
# ============================================================
panel_ase <- ggplot(data = df_gene_ase, aes(x = Sample)) +
  ylim(0, 1) + theme_bw() +
  geom_col(aes(y = 1, group = Sample, fill = "Haplotype B"),
           width = 0.6, alpha = 0.8, linewidth = 0,
           position = position_dodge(width = 0.6)) +
  scale_fill_manual(values = c("Haplotype B" = "#555555"),
                    name = "Haplotype\norigin",
                    guide = guide_legend(order = 3, nrow = 1)) +
  ggnewscale::new_scale_fill() +
  geom_col(aes(y = gene_alpha_hat_high_a, group = Sample, fill = "Uncertain"),
           color = "grey70", linewidth = 0,
           width = 0.6, alpha = 1, position = position_dodge(width = 0.6)) +
  scale_fill_manual(
    values = c("Uncertain" = "white"), name = "Haplotype\norigin",
    guide = guide_legend(order = 3, nrow = 1,
                         override.aes = list(color = "grey70", linewidth = 0.5))
  ) +
  ggnewscale::new_scale_fill() +
  geom_col(aes(y = gene_alpha_hat_low_a, group = Sample, fill = "Haplotype A"),
           width = 0.6, alpha = 1, linewidth = 0,
           position = position_dodge(width = 0.6)) +
  scale_fill_manual(values = c("Haplotype A" = "#E69C4CFF"),
                    name = "Haplotype\norigin",
                    guide = guide_legend(order = 2, nrow = 1)) +
  geom_point(aes(y = gene_alpha_hat_a, group = Sample,
                 shape = "Estimate Haplotype A\nproportion"),
             size = 1.6, stroke = 0.7, fill = "darkgrey", color = "black",
             position = position_dodge(width = 0.6)) +
  scale_shape_manual(values = c("Estimate Haplotype A\nproportion" = 23),
                     name = "",
                     guide = guide_legend(order = 4, nrow = 1)) +
  geom_col(aes(y = 1, group = Sample, color = ASE_call, linetype = ASE_call),
           fill = NA, width = 0.6, linewidth = 0.6,
           position = position_dodge(width = 0.86)) +
  scale_color_manual(
    values = c("-1" = "darkgrey", "0" = "grey50", "1" = "red"),
    breaks = c("-1", "0", "1"),
    labels = c("-1" = "Not significant", "0" = "Non-conclusive", "1" = "Significant"),
    guide  = guide_legend(override.aes = list(fill = NA, linewidth = 1.1, alpha = 1),
                          nrow = 1),
    drop = FALSE, name = "ASE call"
  ) +
  scale_linetype_manual(
    values = c("-1" = "solid", "0" = "dashed", "1" = "solid"),
    breaks = c("-1", "0", "1"),
    labels = c("-1" = "Not significant", "0" = "Non-conclusive", "1" = "Significant"),
    drop = FALSE, name = "ASE call"
  ) +
  geom_hline(yintercept = 0.5, linetype = "dashed",
             color = "darkred", linewidth = 0.8, alpha = 0.6) +
  scale_x_discrete(labels = donor_label_html) +
  facet_grid(. ~ group, scales = "free_x", space = "free_x") +
  labs(x = NULL,
       y = "Estimated haplotype proportions",
       title = paste0("Allele specific expression of ", GENE_NAME)) +
  theme(legend.position  = "none",
        plot.title       = element_text(face = "bold", size = 11),
        strip.background  = element_rect(fill = "grey92", color = NA),
        strip.text        = element_text(face = "bold", size = 10),
        panel.spacing.x   = unit(0.8, "lines"),
        axis.text.x       = ggtext::element_markdown(angle = 45, hjust = 1,
                                                     size = 8, face = "bold"))

# ============================================================
# Separate legend assembly (Figure 6 panel a pattern)
# ============================================================
hap_fill_legend_df <- data.frame(
  x = 1:3, y = 1,
  hap = factor(c("Haplotype A", "Uncertain", "Haplotype B"),
               levels = c("Haplotype A", "Uncertain", "Haplotype B")))
call_legend_df <- data.frame(
  xmin = 1:3, xmax = 2:4, ymin = 0, ymax = 1,
  call = factor(c("-1", "0", "1"), levels = c("-1", "0", "1")))
diamond_df <- data.frame(
  x = 4, y = 4,
  hap = factor("Estimated Haplotype A\nproportion",
               levels = "Estimated Haplotype A\nproportion"))

leg_hap_plot <- ggplot() +
  geom_tile(data = hap_fill_legend_df, aes(x = x, y = y, fill = hap),
            width = 0.5, color = NA) +
  scale_fill_manual(
    values = c("Haplotype A" = "#E69C4CFF", "Uncertain" = "white", "Haplotype B" = "#555555"),
    name = "Haplotype origin",
    guide = guide_legend(nrow = 1, byrow = TRUE,
                         override.aes = list(color = c(NA, "grey70", NA),
                                             linewidth = c(0, 0.5, 0)))) +
  theme_void() +
  theme(legend.position = "bottom", legend.justification = "left",
        legend.margin = margin(0,0,0,0), legend.box.margin = margin(0,0,0,12))

leg_prop_plot <- ggplot() +
  geom_point(data = diamond_df, aes(x = x, y = y, shape = hap),
             size = 2, fill = "darkgrey", color = "black", na.rm = TRUE) +
  scale_shape_manual(
    values = c("Estimated Haplotype A\nproportion" = 23),
    labels = c("Estimated Haplotype A\nproportion" = ""),
    name = "Estimated Haplotype A proportion",
    guide = guide_legend(title.position = "left", title.vjust = 0.5,
                         nrow = 1, byrow = TRUE)) +
  theme_void() +
  theme(legend.position = "bottom", legend.justification = "left",
        legend.title = element_text(size = 11),
        legend.margin = margin(0,0,0,0), legend.box.margin = margin(0,0,0,0))

leg_call_plot <- ggplot() +
  geom_rect(data = call_legend_df,
            aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax,
                color = call, linetype = call), fill = NA, linewidth = 0.8) +
  scale_color_manual(
    values = c("-1" = "darkgrey", "0" = "grey50", "1" = "red"),
    breaks = c("-1", "0", "1"),
    labels = c("-1" = "Not significant", "0" = "Non-conclusive", "1" = "Significant"),
    name = "ASE call", drop = FALSE,
    guide = guide_legend(nrow = 1, byrow = TRUE,
                         override.aes = list(fill = NA, linewidth = 1.1))) +
  scale_linetype_manual(
    values = c("-1" = "solid", "0" = "dashed", "1" = "solid"),
    breaks = c("-1", "0", "1"),
    labels = c("-1" = "Not significant", "0" = "Non-conclusive", "1" = "Significant"),
    name = "ASE call", drop = FALSE, guide = guide_legend(nrow = 1, byrow = TRUE)) +
  theme_void() +
  theme(legend.position = "bottom", legend.justification = "left",
        legend.margin = margin(0,0,0,0), legend.box.margin = margin(0,0,0,0))

# All three legends on a single row; trailing spacer absorbs slack so the
# three sit compactly left-aligned (12 and 23 gaps even, not 3 pushed right)
# Measure each legend grob's true width (inches) so each cell == its content;
# uniform GAP spacers between, trailing remainder cell absorbs slack. This makes
# the inter-legend gaps even and guarantees no overlap/clipping regardless of
# legend text length.
g_hap  <- cowplot::get_legend(leg_hap_plot)
g_call <- cowplot::get_legend(leg_call_plot)
g_prop <- cowplot::get_legend(leg_prop_plot)
grob_w_in <- function(g) grid::convertWidth(sum(g$widths), "in", valueOnly = TRUE)
ws  <- vapply(list(g_hap, g_call, g_prop), grob_w_in, numeric(1))
GAP <- 0.45
PANEL_W <- 11
REM <- max(0.1, PANEL_W - (sum(ws) + 2 * GAP))
panel_ase_legend <- cowplot::plot_grid(
  g_hap, NULL, g_call, NULL, g_prop, NULL,
  nrow = 1, rel_widths = c(ws[1], GAP, ws[2], GAP, ws[3], REM))

panel_full <- cowplot::plot_grid(
  panel_ase, panel_ase_legend, ncol = 1, rel_heights = c(1, 0.20))

ggsave(OUT_PDF, panel_full, width = 11, height = 5.8, device = cairo_pdf)
cat("Wrote:", OUT_PDF, "\n")
