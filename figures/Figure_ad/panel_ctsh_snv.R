## Figure_ad — panel_ctsh_snv.R  (PANEL C: CTSH per-donor SNV positional)
##                                                  2026-05-30
##
## Sources ONLY setup.R. Migrated from ctsh/ctsh_panel_b_snv.R v8.
##   Top: CTSH merged-canonical gene model (green); GWAS-lead red dashed line
##        labeled "rs12592898 (GWAS SNV)" beside it
##   Donor rows: AD / Control as right-strip facets (AD top, Control bottom)
##   ONLY eQTL / LD-bridge anchor SNVs drawn (non-candidate het SNVs dropped).
##   Shape + color = eQTL ALT-allele regulation direction (donor-INDEPENDENT, so
##     each SNV is the same triangle in every donor — no per-donor hap flip):
##     up red (24) = ALT raises expr | down blue (25) = ALT lowers expr
##   rs2289702 functional carriers: solid deep-grey highlight (shape from QTL dir).
##   Donor labels colored by cohort (Discovery orange / ENCODE grey)

source("setup.R")

suppressPackageStartupMessages({ library(patchwork) })

OUT_PDF <- file.path(OUT_DIR, "panel_ctsh_snv.pdf")

# eQTL ALT-allele regulation direction colors (diverging; donor-independent).
# Avoid panel c amber/grey clash: warm red = ALT raises, cool blue = ALT lowers.
RAISES_COL    <- "#D73027"   # ALT raises CTSH expression — warm red,  up-triangle
LOWERS_COL    <- "#4575B4"   # ALT lowers CTSH expression — cool blue, down-triangle
COHORT_COLORS <- c(Discovery = "#E07B39", ENCODE = "black")  # y-label by cohort (ENCODE grey->black)
FUNC_COLOR    <- "#555555"   # functional causal variant (rs2289702) — deep grey

# Functional causal variant: rs2289702 = chr15:78,944,951 (1-based, C>T), exon-1
# missense Gly11Arg; functionally locked (Neuropsychopharmacology 2023, PMC10516988).
# C = AD risk + raises CTSH expression. Het in AD4(sig)+AD6, both C on high-expr hap.
# Coord double-confirmed vs case_phase3_ctsh_per_donor_snv_2026-05-28.csv (2026-06-03).
CTSH_FUNC_VAR <- list(pos = 78944951L, rsid = "rs2289702")

# ----- Squeeze x (identity within current crop; kept for flank-compress option) -----
CORE_LEFT <- 78890000L; CORE_RIGHT <- 78960000L
SQUEEZE_FACTOR <- 0.70; SQUEEZE_SCALE <- 2000L
squeeze_pos <- function(x, left = CORE_LEFT, right = CORE_RIGHT,
                        factor = SQUEEZE_FACTOR, scale_bp = SQUEEZE_SCALE) {
  y <- x; il <- x < left; ir <- x > right
  y[il] <- left  - factor * scale_bp * log1p((left - x[il]) / scale_bp)
  y[ir] <- right + factor * scale_bp * log1p((x[ir] - right) / scale_bp)
  y
}

# ----- Donor label: colored by cohort (Discovery yellow / ENCODE grey) -----
donor_label_html <- setNames(
  sprintf("<span style='color:%s'>%s</span>",
          COHORT_COLORS[CTSH_DONOR_COHORT[CTSH_DONOR_ORDER]],
          CTSH_DONOR_ORDER),
  CTSH_DONOR_ORDER)

# ----- LD status: a panel-d anchor is "in LD" with the AD GWAS
# lead rs12592898 iff r2>=0.6  [1000G EUR, LDlink LDmatrix; sup/supfig LD heatmap].
# r2>=0.6 (NOT the earlier hybrid r2/D' rule) to stay consistent with panel a's v2r06
# cascade. LD anchors drawn SOLID, non-LD anchors OPEN (no prune).
# Only rs2289702 (chr15:78,944,951; r2=0.78) qualifies; the rest r2<=0.33.
CTSH_LD_POS <- c(78944951L)   # rs2289702 (functional)

# ----- Position-bearing data + squeeze -----
# Only eQTL / LD-bridge anchor SNVs are drawn (non-candidate het SNVs dropped).
# Shape + outline color = eQTL ALT-allele direction; fill (solid/open) = LD status.
snv_df <- ctsh_snv_df %>%
  filter(category != "non_candidate") %>%
  mutate(pos_sq = squeeze_pos(pos),
         qtl_alt_dir = factor(qtl_alt_dir, levels = c("ALT_raises", "ALT_lowers")),
         ld_status = factor(ifelse(pos %in% CTSH_LD_POS, "LD", "nonLD"),
                            levels = c("LD", "nonLD")),
         group2 = factor(ifelse(group == "AD", "AD", "Control"),
                         levels = c("AD", "Control")))
union_exons <- ctsh_union_exons %>%
  mutate(start_sq = squeeze_pos(start), end_sq = squeeze_pos(end))

XLIM_LO <- 78918000L; XLIM_HI <- 78952000L   # trim left/right whitespace ~half
all_breaks    <- c(78920000L, 78930000L, 78940000L, 78950000L)
x_scale <- scale_x_continuous(
  labels = scales::label_comma()(all_breaks), breaks = squeeze_pos(all_breaks),
  limits = squeeze_pos(c(XLIM_LO, XLIM_HI)),
  expand = expansion(mult = c(0.01, 0.01)))

# ----- Gene annotation panel (top) — GWAS line + single GWAS-SNV label -----
CTSH_GREEN <- "#3a8c2d"
gene_tracks <- data.frame(
  gene_name = "CTSH", track_y = 1,
  start_sq  = squeeze_pos(pmax(CTSH_BODY_START, CTSH_REGION_START)),
  end_sq    = squeeze_pos(pmin(CTSH_BODY_END,   CTSH_REGION_END)))

p_gene <- ggplot() +
  geom_vline(xintercept = squeeze_pos(CTSH_GWAS_LEAD$pos),
             linetype = "dashed", color = "#C0392B", linewidth = 0.5) +
  geom_segment(data = gene_tracks,
               aes(x = start_sq, xend = end_sq, y = track_y, yend = track_y),
               color = CTSH_GREEN, linewidth = 0.6) +
  geom_rect(data = union_exons,
            aes(xmin = start_sq, xmax = end_sq, ymin = 1 - 0.28, ymax = 1 + 0.28),
            fill = CTSH_GREEN, color = NA) +
  scale_y_continuous(breaks = gene_tracks$track_y, labels = gene_tracks$gene_name,
                     limits = c(0.5, 1.6), expand = expansion(0)) +
  x_scale +
  labs(x = NULL, y = NULL,
       title = sprintf("CTSH (%s: %s − %s; −)", CTSH_REGION_CHR,
                       format(CTSH_BODY_START, big.mark = ","),
                       format(CTSH_BODY_END,   big.mark = ","))) +
  theme_bw(base_size = 10) +
  theme(panel.grid = element_blank(), axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.text.y = element_text(size = 9, face = "bold"),
        plot.title = element_text(size = 11, face = "bold"),
        plot.margin = margin(8, 8, 0, 8))

# GWAS-lead label — placed in the donor panel (AD facet top), beside the line
gwas_lab_df <- data.frame(
  group2 = factor("AD", levels = c("AD", "Control")),
  pos_sq = squeeze_pos(CTSH_GWAS_LEAD$pos),
  donor  = factor(CTSH_DONOR_ORDER[1], levels = rev(CTSH_DONOR_ORDER)),
  label  = "rs12592898\n(GWAS SNV)")

# Functional causal variant: solid purple triangles on AD4/AD6 carriers + label beside.
func_carrier_df <- snv_df %>% filter(pos == CTSH_FUNC_VAR$pos)   # AD4, AD6
func_lab_df <- data.frame(
  group2 = factor("AD", levels = c("AD", "Control")),
  pos_sq = squeeze_pos(CTSH_FUNC_VAR$pos),
  donor  = factor("AD6", levels = rev(CTSH_DONOR_ORDER)),
  label  = "rs2289702 (C>T)")

# ----- Donor panel: AD / Control as right-strip facets -----
p_donor <- ggplot(snv_df, aes(x = pos_sq, y = donor, shape = qtl_alt_dir,
                              color = qtl_alt_dir, fill = ld_status)) +
  geom_vline(xintercept = squeeze_pos(CTSH_GWAS_LEAD$pos),
             linetype = "dashed", color = "#C0392B", linewidth = 0.5) +
  # shape/outline = eQTL direction; fill = LD status (solid = in LD, open = not)
  geom_point(size = 2.3, stroke = 0.6) +
  geom_text(data = func_lab_df, aes(x = pos_sq, y = donor, label = label),
            inherit.aes = FALSE, color = FUNC_COLOR, size = 3, fontface = "bold",
            hjust = -0.1, vjust = -0.3, lineheight = 0.85) +
  geom_text(data = gwas_lab_df, aes(x = pos_sq, y = donor, label = label),
            inherit.aes = FALSE, color = "#C0392B", size = 3, fontface = "bold",
            hjust = -0.03, vjust = 1.55, lineheight = 0.85) +
  scale_shape_manual(name = "eQTL regulation\n(ALT allele)",
    breaks = c("ALT_raises", "ALT_lowers"),
    labels = c(ALT_raises = "raise expr.",
               ALT_lowers = "lower expr."),
    values = c("ALT_raises" = 24, "ALT_lowers" = 25),
    guide = guide_legend(title.position = "left", title.vjust = 0.5, nrow = 1, order = 1,
                         override.aes = list(size = 3.4))) +
  scale_color_manual(name = "eQTL regulation\n(ALT allele)",
    breaks = c("ALT_raises", "ALT_lowers"),
    labels = c(ALT_raises = "raise expr.",
               ALT_lowers = "lower expr."),
    values = c("ALT_raises" = RAISES_COL, "ALT_lowers" = LOWERS_COL),
    guide = guide_legend(title.position = "left", title.vjust = 0.5, nrow = 1, order = 1,
                         override.aes = list(size = 3.4))) +
  scale_fill_manual(name = "GWAS-SNV LD",
    breaks = c("LD", "nonLD"),
    labels = c(LD = "in LD", nonLD = "not in LD"),
    values = c("LD" = FUNC_COLOR, "nonLD" = NA),
    guide = guide_legend(title.position = "left", title.vjust = 0.5, nrow = 1, order = 2,
                         override.aes = list(shape = 24, color = "grey40", size = 3.4))) +
  facet_grid(group2 ~ ., scales = "free_y", space = "free_y") +
  coord_cartesian(clip = "off") +
  scale_y_discrete(labels = function(x) donor_label_html[as.character(x)]) +
  x_scale +
  labs(x = NULL, y = NULL) +
  theme_bw(base_size = 10) +
  theme(panel.grid = element_blank(),
        axis.text.y = ggtext::element_markdown(size = 8),
        axis.text.x = element_text(size = 8),
        strip.background = element_rect(fill = "grey92", color = NA),
        strip.text.y = element_text(face = "bold", size = 10, angle = -90),
        legend.position = "bottom", legend.box = "vertical",
        legend.justification = "left", legend.box.just = "left",
        legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(0, 0, 0, 0),
        legend.text = element_text(size = 10),
        legend.title = element_text(size = 11),
        plot.margin = margin(2, 8, 6, 8))

# ----- Separate legend plots (for the composite: direction + LD placed apart) -----
.leg_theme <- theme_void() +
  theme(legend.position = "bottom", legend.justification = "left",
        legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(0, 0, 0, 0),
        legend.title = element_text(size = 11), legend.text = element_text(size = 10))
leg_direction <- ggplot(snv_df, aes(pos_sq, donor, shape = qtl_alt_dir, color = qtl_alt_dir)) +
  geom_point(size = 3.4) +
  scale_shape_manual(name = "eQTL regulation\n(ALT allele)", breaks = c("ALT_raises", "ALT_lowers"),
    labels = c(ALT_raises = "raise expr.", ALT_lowers = "lower expr."),
    values = c("ALT_raises" = 24, "ALT_lowers" = 25),
    guide = guide_legend(title.position = "left", title.vjust = 0.5, nrow = 1,
                         override.aes = list(size = 3.4))) +
  scale_color_manual(name = "eQTL regulation\n(ALT allele)", breaks = c("ALT_raises", "ALT_lowers"),
    labels = c(ALT_raises = "raise expr.", ALT_lowers = "lower expr."),
    values = c("ALT_raises" = RAISES_COL, "ALT_lowers" = LOWERS_COL),
    guide = guide_legend(title.position = "left", title.vjust = 0.5, nrow = 1,
                         override.aes = list(size = 3.4))) +
  .leg_theme
leg_ld <- ggplot(snv_df, aes(pos_sq, donor, fill = ld_status)) +
  geom_point(shape = 24, color = "grey40", size = 3.4) +
  scale_fill_manual(name = "GWAS-SNV LD", breaks = c("LD", "nonLD"),
    labels = c(LD = "in LD", nonLD = "not in LD"),
    values = c("LD" = FUNC_COLOR, "nonLD" = NA),
    guide = guide_legend(title.position = "left", title.vjust = 0.5, nrow = 1,
                         override.aes = list(shape = 24, color = "grey40", size = 3.4))) +
  .leg_theme

panel_c <- p_gene / p_donor +
  plot_layout(heights = c(2.5, 16))

ggsave(OUT_PDF, panel_c, width = 13, height = 8.0, device = cairo_pdf)
cat("Wrote:", OUT_PDF, "\n")
