## Figure_ad — panel_rbm23_astu_isoform.R  (RBM23 ASTU, ISOFORM-level stack)
##                                                  2026-05-30
##
## Sources ONLY setup.R. Visual = Figure 7 panel b convention (APIP ASTU stack):
##   per-donor 2-bar (Hap A / Hap B), stacked by isoform proportion within hap,
##   border by gene-level ASTU_call. Isoforms colored by CASSETTE family so the
##   shared event still reads through (warm = included carriers, cool = excluded).
## Sister 5-30: ALL RBM23-callable donors (17, no filter), laid out as COHORT
##   ROWS (Discovery / ENCODE); platform (PacBio / ONT) marked inside each panel
##   via strip colour + label. Legends built as dedicated mini-plots (every level
##   present -> all swatches + the dashed Non-conclusive key render) at BOTTOM.
## (The cassette-status sup panel was removed 2026-05-31 — its bar pct was not
##  self-consistent with the hap-event / obs tests; see git history.)

source("setup.R")

suppressPackageStartupMessages({ library(ggtext); library(patchwork); library(cowplot) })

OUT_PDF <- file.path(OUT_DIR, "panel_rbm23_astu_isoform.pdf")

# ---- Palettes -------------------------------------------------------------
# Data-driven palette: warm gradient for cassette-included featured isoforms,
# cool gradient for excluded; grey for the minority bucket. Display names (incl
# the major novel) come from setup's RBM23_INCL_DISP / RBM23_EXCL_DISP.
.warm <- grDevices::colorRampPalette(c("#E67E22", "#FAD7A0"))(max(1, length(RBM23_INCL_DISP)))
.cool <- grDevices::colorRampPalette(c("#21618C", "#AED6F1"))(max(1, length(RBM23_EXCL_DISP)))
ISO_PALETTE <- c(setNames(.warm, RBM23_INCL_DISP),
                 setNames(.cool, RBM23_EXCL_DISP),
                 "Other (minor isoforms)" = "grey80")
ISO_LABELS <- setNames(names(ISO_PALETTE), names(ISO_PALETTE))   # labels already readable
DISEASE_COLORS <- c("AD" = "#E07B39", "C" = "#888888")   # title colour by disease (as before)
HAP_LABELS <- c("Hap A\n(cassette+)" = "Hap A", "Hap B\n(cassette−)" = "Hap B")
ASTU_COL  <- c("-1" = "darkgrey", "0" = "grey50", "1" = "red")
ASTU_LTY  <- c("-1" = "solid", "0" = "dashed", "1" = "solid")
ASTU_LAB  <- c("-1" = "Not significant", "0" = "Non-conclusive", "1" = "Significant")

# ---- Per-donor cohort / platform helpers ----------------------------------
# Platforms: Discovery cohort = ONT (Aguzzoli-Heberle 2024 Nanopore); ENCODE =
# PacBio (6) + ONT (ENCSR111GJE). Only ENCODE PacBio donors are PacBio.
plat_of   <- function(d) ifelse(RBM23_DONOR_DATASET[d] == "ENCODE PacBio", "PacBio", "ONT")
cohort_of <- function(d) ifelse(RBM23_DONOR_DATASET[d] == "Discovery", "Discovery", "ENCODE")

# Donor strip: name coloured by DISEASE (AD orange / Control grey). Subtitle =
# platform; ENCODE donors (opaque ENCSR ids) also get the disease spelled out
# (Discovery names AD#/C# are already self-evident, so platform only there).
.strip_sub <- ifelse(cohort_of(RBM23_DONOR_ORDER) == "Discovery",
  plat_of(RBM23_DONOR_ORDER),
  paste0(plat_of(RBM23_DONOR_ORDER), " · ",
         ifelse(RBM23_DONOR_GROUP[RBM23_DONOR_ORDER] == "AD", "AD", "Control")))
strip_html <- setNames(
  sprintf("<span style='color:%s'>**%s**<br><span style='font-size:7pt'>%s</span></span>",
          DISEASE_COLORS[RBM23_DONOR_GROUP[RBM23_DONOR_ORDER]], RBM23_DONOR_ORDER, .strip_sub),
  RBM23_DONOR_ORDER)

# ============================================================
# One cohort-row sub-plot (no legend; legends assembled separately)
# ============================================================
build_row <- function(coh, y_title = NULL) {
  donors <- RBM23_DONOR_ORDER[cohort_of(RBM23_DONOR_ORDER) == coh]
  df <- rbm23_iso_stack[Sample %in% donors]
  df[, Sample := droplevels(factor(Sample, levels = donors))]
  border <- unique(df[, .(Sample, hap_xlabel, astu_call)])
  ggplot(df, aes(x = hap_xlabel, y = proportion, fill = transcript_plot)) +
    geom_col(width = 0.55, colour = "grey20", linewidth = 0.16, alpha = 0.85,
             position = position_stack(reverse = TRUE)) +
    geom_col(data = border,
             aes(x = hap_xlabel, y = 1, color = astu_call, linetype = astu_call),
             fill = NA, width = 0.55, linewidth = 0.9, inherit.aes = FALSE) +
    scale_fill_manual(values = ISO_PALETTE, limits = names(ISO_PALETTE),
                      drop = FALSE, na.translate = FALSE, guide = "none") +
    scale_color_manual(values = ASTU_COL, drop = FALSE, guide = "none") +
    scale_linetype_manual(values = ASTU_LTY, drop = FALSE, guide = "none") +
    scale_x_discrete(labels = HAP_LABELS) +
    scale_y_continuous(limits = c(0, 1.02), breaks = c(0, 0.5, 1),
                       expand = expansion(mult = c(0.02, 0.02))) +
    facet_grid(. ~ Sample, scales = "free_x", space = "free_x",
               labeller = labeller(Sample = strip_html)) +
    labs(x = NULL, y = y_title) +
    theme_bw(base_size = 10) +
    theme(panel.grid.minor   = element_blank(),
          panel.grid.major.x = element_blank(),
          legend.position    = "none",
          strip.background    = element_rect(fill = "grey95", colour = "grey80"),
          strip.text.x        = ggtext::element_markdown(size = 7.5, lineheight = 1.05),
          axis.text.x         = element_text(size = 7, colour = "grey25"),
          plot.margin         = margin(2, 6, 2, 6))
}

# ============================================================
# Dedicated legends (every level present -> all keys render)
# ============================================================
leg_fill <- cowplot::get_legend(
  ggplot(data.frame(x = seq_along(ISO_PALETTE),
                    iso = factor(names(ISO_PALETTE), levels = names(ISO_PALETTE))),
         aes(x, 1, fill = iso)) +
    geom_tile() +
    scale_fill_manual(values = ISO_PALETTE, name = "Isoform", labels = ISO_LABELS,
                      guide = guide_legend(nrow = 2, byrow = TRUE,
                                           title.position = "left", title.vjust = 0.5)) +
    theme_void() +
    theme(legend.position = "bottom", legend.title = element_text(face = "bold")))

leg_astu <- cowplot::get_legend(
  ggplot(data.frame(xmin = 1:3, xmax = 2:4, ymin = 0, ymax = 1,
                    call = factor(c("-1","0","1"), levels = c("-1","0","1")))) +
    geom_rect(aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax,
                  color = call, linetype = call), fill = NA, linewidth = 0.8) +
    scale_color_manual(values = ASTU_COL, labels = ASTU_LAB, name = "ASTU call",
                       guide = guide_legend(nrow = 2, title.position = "left",
                                            override.aes = list(fill = NA))) +
    scale_linetype_manual(values = ASTU_LTY, labels = ASTU_LAB, name = "ASTU call",
                          guide = guide_legend(nrow = 2, title.position = "left")) +
    theme_void() +
    theme(legend.position = "bottom", legend.key.width = unit(0.65, "cm")))

legend_row <- cowplot::plot_grid(leg_fill, leg_astu, nrow = 1, rel_widths = c(1.9, 1))

# ============================================================
# Assemble cohort rows (Discovery 10 | ENCODE 7) + bottom legend
# ============================================================
DISC_DONORS <- RBM23_DONOR_ORDER[cohort_of(RBM23_DONOR_ORDER) == "Discovery"]
ENC_DONORS  <- RBM23_DONOR_ORDER[cohort_of(RBM23_DONOR_ORDER) == "ENCODE"]
MAXN <- max(length(DISC_DONORS), length(ENC_DONORS))
mk_row <- function(letter, n) paste0(strrep(letter, n), strrep("#", MAXN - n))
design <- paste(mk_row("A", length(DISC_DONORS)), mk_row("B", length(ENC_DONORS)), sep = "\n")

p_disc <- build_row("Discovery", y_title = "Transcript usage")
p_enc  <- build_row("ENCODE",    y_title = "Transcript usage")

body <- patchwork::wrap_plots(A = p_disc, B = p_enc, design = design) +
  patchwork::plot_annotation(
    title = "Allele specific transcript usage of RBM23",
    theme = theme(plot.title = element_text(face = "bold", size = 12)))

final <- cowplot::plot_grid(body, legend_row, ncol = 1, rel_heights = c(1, 0.15))

ggsave(OUT_PDF, final, width = 10, height = 7.4, device = cairo_pdf)
cat("Wrote:", OUT_PDF, "\n")
