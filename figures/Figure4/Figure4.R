## Figure 4: PBMC single-cell ASE/ASTU analysis
## Panels a-d: summary panels
## Sources setup.R for data
setwd(".")
source("setup.R")
library(ComplexHeatmap)
library(grid)

# ============================================================
# Panel a: UpSet plot — ASE gene intersections across cell types
# (genes significant in BOTH samples per cell type)
# ============================================================

build_ase_geneset <- function(df_s7, df_s8, ct) {
  g7 <- df_s7[CellType == ct & ASE_call == "1", unique(geneName)]
  g8 <- df_s8[CellType == ct & ASE_call == "1", unique(geneName)]
  intersect(g7, g8)
}

gene_list_ase <- lapply(CELL_TYPE_LEVELS, function(ct) build_ase_geneset(df7, df8, ct))
names(gene_list_ase) <- CELL_TYPE_LEVELS

message("ASE gene counts (both-sample intersection per CT):")
for (ct in names(gene_list_ase)) {
  message(sprintf("  %s: %d", ct, length(gene_list_ase[[ct]])))
}

m <- make_comb_mat(gene_list_ase)
ss <- set_size(m)
cs <- comb_size(m)

# Determine which combinations include Bulk — red = no Bulk (cell-type-specific)
comb_names <- comb_name(m)
# Bulk position in the binary encoding = position of "Bulk" in set_name(m)
bulk_pos <- which(set_name(m) == "Bulk")
has_bulk <- substr(comb_names, bulk_pos, bulk_pos) == "1"
# Bar colors: black if includes Bulk, red if cell-type-specific only
bar_colors <- ifelse(has_bulk, "black", "red")
# Dot colors follow the same rule
comb_col <- ifelse(has_bulk, "black", "red")

# Order: first black (Bulk-included) by degree then -count, then red by degree then -count
black_idx <- which(has_bulk)
red_idx <- which(!has_bulk)
black_order <- black_idx[order(comb_degree(m)[black_idx], -cs[black_idx])]
red_order <- red_idx[order(comb_degree(m)[red_idx], -cs[red_idx])]
comb_order_vec <- c(black_order, red_order)

panel_a_draw <- function() {
  # Fixed set order: Bulk at bottom, rest by set size ascending
  set_names <- set_name(m)
  bulk_idx <- which(set_names == "Bulk")
  other_idx <- setdiff(seq_along(set_names), bulk_idx)
  fixed_set_order <- c(other_idx[order(ss[other_idx])], bulk_idx)

  ht <- UpSet(m,
    set_order = fixed_set_order,
    comb_order = comb_order_vec,
    comb_col = comb_col,
    pt_size = unit(2, "mm"),
    top_annotation = HeatmapAnnotation(
      annotation_name_gp = gpar(fontsize = 9),
      "Intersections of\nASE genes" = anno_barplot(
        cs, ylim = c(0, max(cs) * 1.1),
        border = FALSE,
        gp = gpar(fill = bar_colors),
        height = unit(4, "cm")
      ),
      annotation_name_side = "left",
      annotation_name_rot = 90
    ),
    right_annotation = rowAnnotation(
      annotation_name_gp = gpar(fontsize = 9),
      "ASE genes" = anno_barplot(
        ss, baseline = 0, ylim = c(0, max(ss) * 1.5),
        border = FALSE,
        gp = gpar(fill = "black"),
        width = unit(4, "cm")
      ),
      set_name = NULL
    ),
    left_annotation = NULL,
    row_names_gp = gpar(fontsize = 9),
    show_row_names = TRUE
  )
  ht <- draw(ht)
  od <- column_order(ht)
  sod <- row_order(ht)
  decorate_annotation("Intersections of\nASE genes", {
    grid.text(cs[od], x = seq_along(cs),
              y = unit(cs[od], "native") + unit(2, "pt"),
              default.units = "native",
              just = c("left", "bottom"),
              gp = gpar(fontsize = 5.5, col = "#404040"), rot = 45)
  })
  decorate_annotation("ASE genes", {
    grid.text(rev(ss[sod]), y = seq_along(ss),
              x = unit(rev(ss[sod]), "native") + unit(10, "pt"),
              default.units = "native",
              gp = gpar(fontsize = 5.5, col = "#404040"))
  })
}

# ============================================================
# Helper: prepare case-study gene data for panels b/c
# ============================================================

prep_gene_data <- function(gene_name) {
  prep_one <- function(df, sname) {
    df[geneName == gene_name][, `:=`(
      sample = sname,
      alpha_hat_a = fifelse(major_hap == "A", 1 - alpha_hat, alpha_hat),
      alpha_hat_low_a = fifelse(major_hap == "A", 1 - alpha_hat_high, alpha_hat_low),
      alpha_hat_high_a = fifelse(major_hap == "A", 1 - alpha_hat_low, alpha_hat_high),
      hapA_fill = fifelse(sname == "sample7", "#004C4CFF", "#8B3058FF")
    )]
  }
  out <- rbindlist(list(prep_one(df7, "sample7"), prep_one(df8, "sample8")))
  out <- out[!is.na(alpha_hat)]
  out[is.na(ASE_call), ASE_call := "0"]

  # Ensure all CellType × sample combos present for dodging
  all_combos <- CJ(CellType = CELL_TYPE_LEVELS, sample = c("sample7", "sample8"))
  missing <- fsetdiff(all_combos, out[, .(CellType, sample)])
  if (nrow(missing) > 0) {
    for (i in seq_len(nrow(missing))) {
      existing <- out[CellType == missing$CellType[i]]
      if (nrow(existing) > 0) {
        dummy <- copy(existing[1])
        dummy[, sample := missing$sample[i]]
        dummy[, c("n_reads", "n_reads_phasable", "alpha_hat", "alpha_hat_a",
                   "alpha_hat_low_a", "alpha_hat_high_a") := NA]
        out <- rbindlist(list(out, dummy), fill = TRUE)
      }
    }
  }
  out
}

# (Old panel b — PTGDS read coverage — moved to supplementary)

df_ptgds <- prep_gene_data("PTGDS")
df_ptgds <- df_ptgds[CellType != "T cells CD8+"]

# ============================================================
# Panel b: Haplotype-aware gene expression of PTGDS (was panel c)
# ============================================================

# Custom key glyph: filled rect with diamond overlay (for Hap A legend)
draw_key_rect_diamond <- function(data, params, size) {
  grid::grobTree(
    grid::rectGrob(
      width = grid::unit(0.8, "npc"), height = grid::unit(0.8, "npc"),
      gp = grid::gpar(fill = data$fill, col = NA)
    ),
    grid::pointsGrob(
      x = 0.5, y = 0.5, pch = 23, size = grid::unit(0.4, "npc"),
      gp = grid::gpar(fill = "black", col = "black")
    )
  )
}

panel_c <- ggplot(df_ptgds, aes(x = CellType, group = sample)) +
  # HapB (full bar to 1)
  geom_col(aes(y = 1, fill = paste0("hapB_", sample)),
           position = position_dodge(width = 0.55), width = 0.4) +
  # White mask to alpha_hat_high
  geom_col(aes(y = alpha_hat_high_a), fill = "white",
           position = position_dodge(width = 0.55), width = 0.4) +
  # HapA (up to alpha_hat_low)
  geom_col(aes(y = alpha_hat_low_a, fill = paste0("hapA_", sample)),
           position = position_dodge(width = 0.55), width = 0.4) +
  # Significance border
  geom_col(aes(y = 1, color = ASE_call, linetype = ASE_call),
           fill = NA, position = position_dodge(width = 0.55),
           width = 0.4, linewidth = 0.6) +
  # Alpha point estimate
  geom_point(aes(y = alpha_hat_a, shape = sample, fill = I(hapA_fill)),
             position = position_dodge(width = 0.55), size = 2, color = "black") +
  geom_hline(yintercept = 0.5, linetype = "dashed", color = "darkred",
             linewidth = 0.8, alpha = 0.5) +
  scale_y_continuous(name = "Haplotype Proportions", limits = c(0, 1)) +
  scale_fill_manual(values = HAP_COLORS, guide = "none") +
  scale_color_manual(
    values = c("-1" = "darkgrey", "0" = "grey50", "1" = "red"),
    guide = "none"
  ) +
  scale_linetype_manual(
    values = c("-1" = "solid", "0" = "dashed", "1" = "solid"),
    guide = "none"
  ) +
  scale_shape_manual(values = c("sample7" = 23, "sample8" = 23), guide = "none") +
  labs(x = NULL, title = "Haplotype-aware gene expression of PTGDS") +
  theme_bw() +
  theme(legend.position = "none",
        axis.text.x = element_text(angle = 60, vjust = 1, hjust = 1));panel_c

# --- Separate legend dummy plots (following old code pattern) ---
call_legend_df <- data.frame(
  xmin = 1:2, xmax = 2:3, ymin = 0, ymax = 1,
  call = factor(c("-1", "1"), levels = c("-1", "1"))
)
leg_sample_plot <- ggplot(data.frame(x = 1:2, y = 1:2,
                                     sample = factor(c("sample7", "sample8")))) +
  geom_col(aes(x = x, y = y, fill = sample)) +
  scale_fill_manual(values = c("sample7" = "#337F7F", "sample8" = "#BF6A80"),
                    name = "Sample", guide = guide_legend(nrow = 2)) +
  theme_void() + theme(legend.position = "bottom",
    legend.text = element_text(size = 10), legend.title = element_text(size = 11))

leg_ase_plot <- ggplot() +
  geom_rect(data = call_legend_df,
            aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax,
                color = call, linetype = call),
            fill = NA, linewidth = 0.8) +
  scale_color_manual(
    values = c("-1" = "darkgrey", "1" = "red"),
    breaks = c("-1", "1"),
    labels = c("Not significant", "Significant"),
    name = "ASE call", drop = FALSE,
    guide = guide_legend(nrow = 1, override.aes = list(fill = NA, linewidth = 1.1))
  ) +
  scale_linetype_manual(
    values = c("-1" = "solid", "1" = "solid"),
    breaks = c("-1", "1"),
    labels = c("Not significant", "Significant"),
    name = "ASE call", drop = FALSE,
    guide = guide_legend(nrow = 1)
  ) +
  theme_void() + theme(legend.position = "bottom",
    legend.text = element_text(size = 10), legend.title = element_text(size = 11))

leg_hapA_plot <- ggplot(data.frame(x = 1:2, y = 1:2,
                                   sample = factor(c("sample7", "sample8")))) +
  geom_tile(aes(x = x, y = y, fill = sample),
            width = 0.5, height = 0.5,
            key_glyph = draw_key_rect_diamond) +
  scale_fill_manual(values = c("sample7" = "#004C4CFF", "sample8" = "#8B3058FF"),
                    name = "Haplotype A proportion",
                    guide = guide_legend(nrow = 1)) +
  theme_void() + theme(legend.position = "bottom",
    legend.text = element_text(size = 10), legend.title = element_text(size = 11))

leg_hapB_plot <- ggplot() +
  geom_tile(data = data.frame(x = 1:2, y = 1:2,
                              sample = factor(c("sample7", "sample8"))),
            aes(x = x, y = y, fill = sample), width = 0.5, height = 0.5) +
  scale_fill_manual(values = c("sample7" = "#66B2B2FF", "sample8" = "#F4A3A8FF"),
                    name = "Haplotype B proportion",
                    guide = guide_legend(nrow = 1)) +
  theme_void() + theme(legend.position = "bottom",
    legend.text = element_text(size = 10), legend.title = element_text(size = 11))

panel_bc_legend <- cowplot::plot_grid(
  cowplot::get_legend(leg_ase_plot),
  cowplot::get_legend(leg_hapA_plot),
  cowplot::get_legend(leg_hapB_plot),
  nrow = 1
)

# ============================================================
# Panel c: ACTV scatter plot (PBMC)
# (ASTU reproducibility stacked bars moved to supplementary)
# ============================================================

actv <- fread("data/ct_direction_gene_deltas_pbmc.csv")

COL_ASE  <- "#D5695D"
COL_ASTU <- "#5D8CA8"
COL_BOTH <- "#D3BA68"
COL_GREY <- "#AAAAAA"
ACTV_CUTOFF <- 0.5

actv[, category := fifelse(
  ase_actv >= ACTV_CUTOFF & astu_actv < ACTV_CUTOFF, "ASE only",
  fifelse(astu_actv >= ACTV_CUTOFF & ase_actv < ACTV_CUTOFF, "ASTU only",
  fifelse(ase_actv >= ACTV_CUTOFF & astu_actv >= ACTV_CUTOFF, "ASE and ASTU", "Neither"))
)]
actv[, category := factor(category, levels = c("Neither", "ASE only", "ASTU only", "ASE and ASTU"))]

cat_colors <- c("ASE only" = COL_ASE, "ASTU only" = COL_ASTU,
                "ASE and ASTU" = COL_BOTH, "Neither" = COL_GREY)

n_ase_actv  <- sum(actv$category == "ASE only")
n_astu_actv <- sum(actv$category == "ASTU only")
n_both_actv <- sum(actv$category == "ASE and ASTU")
actv_axis_max <- max(actv$ase_actv, actv$astu_actv) * 1.05

p_actv_main <- ggplot(actv[order(category)], aes(x = ase_actv, y = astu_actv, color = category)) +
  geom_point(size = 0.8, alpha = 0.7) +
  scale_color_manual(values = cat_colors, guide = "none") +
  geom_hline(yintercept = ACTV_CUTOFF, linetype = "dashed", color = "grey50", linewidth = 0.4) +
  geom_vline(xintercept = ACTV_CUTOFF, linetype = "dashed", color = "grey50", linewidth = 0.4) +
  geom_abline(slope = 1, intercept = 0, linetype = "solid", color = "grey80", linewidth = 0.3) +
  annotate("text", x = actv_axis_max * 0.75, y = actv_axis_max * 0.15,
           label = sprintf("ASE only\nn=%d", n_ase_actv),
           color = COL_ASE, size = 3.2, fontface = "bold") +
  annotate("text", x = actv_axis_max * 0.15, y = actv_axis_max * 0.85,
           label = sprintf("ASTU only\nn=%d", n_astu_actv),
           color = COL_ASTU, size = 3.2, fontface = "bold") +
  annotate("text", x = actv_axis_max * 0.75, y = actv_axis_max * 0.85,
           label = sprintf("ASE and ASTU\nn=%d", n_both_actv),
           color = COL_BOTH, size = 3.2, fontface = "bold") +
  scale_x_sqrt(limits = c(0, actv_axis_max), expand = c(0, 0),
               breaks = c(0, 0.1, 0.2, 0.5, 1.0, 1.5)) +
  scale_y_sqrt(limits = c(0, actv_axis_max), expand = c(0, 0),
               breaks = c(0, 0.1, 0.2, 0.5, 1.0, 1.5)) +
  labs(x = "Allelic cell-type variability (ASE)",
       y = "Allelic cell-type variability (ASTU)") +
  theme_bw(base_size = 10) +
  theme(panel.grid = element_blank(), plot.margin = margin(0, 0, 5, 5))

p_actv_top <- ggplot(actv, aes(x = ase_actv)) +
  geom_density(fill = COL_ASE, color = NA, alpha = 0.7) +
  scale_x_sqrt(limits = c(0, actv_axis_max), expand = c(0, 0)) +
  scale_y_continuous(trans = "log1p") +
  theme_void() + theme(plot.margin = margin(5, 0, 0, 5))

p_actv_right <- ggplot(actv, aes(x = astu_actv)) +
  geom_density(fill = COL_ASTU, color = NA, alpha = 0.7) +
  scale_x_sqrt(limits = c(0, actv_axis_max), expand = c(0, 0)) +
  scale_y_continuous(trans = "log1p") +
  coord_flip() +
  theme_void() + theme(plot.margin = margin(0, 5, 0, 0))

panel_d <- p_actv_top + plot_spacer() +
  p_actv_main + p_actv_right +
  plot_layout(ncol = 2, nrow = 2, widths = c(5, 1), heights = c(1, 5))

# ============================================================
# Assemble panels a-d (panel a is ComplexHeatmap, b-d are ggplot)
# ============================================================

output_dir <- FIGURE4_DIR

# (Old panel e — DYRK4 read coverage — moved to supplementary)

df_dyrk4 <- prep_gene_data("DYRK4")
df_dyrk4 <- df_dyrk4[CellType != "T cells CD8+"]

# ============================================================
# Panel d: Haplotype-aware gene expression of DYRK4 (was panel f)
# ============================================================

panel_f <- ggplot(df_dyrk4, aes(x = CellType, group = sample)) +
  geom_col(aes(y = 1, fill = paste0("hapB_", sample)),
           position = position_dodge(width = 0.55), width = 0.4) +
  geom_col(aes(y = alpha_hat_high_a), fill = "white",
           position = position_dodge(width = 0.55), width = 0.4) +
  geom_col(aes(y = alpha_hat_low_a, fill = paste0("hapA_", sample)),
           position = position_dodge(width = 0.55), width = 0.4) +
  geom_col(aes(y = 1, color = ASE_call, linetype = ASE_call),
           fill = NA, position = position_dodge(width = 0.55),
           width = 0.4, linewidth = 0.6) +
  geom_point(aes(y = alpha_hat_a, shape = sample, fill = I(hapA_fill)),
             position = position_dodge(width = 0.55), size = 2, color = "black") +
  geom_hline(yintercept = 0.5, linetype = "dashed", color = "darkred",
             linewidth = 0.8, alpha = 0.5) +
  scale_y_continuous(name = "Haplotype Proportions", limits = c(0, 1)) +
  scale_fill_manual(values = HAP_COLORS, guide = "none") +
  scale_color_manual(values = c("-1" = "darkgrey", "0" = "grey50", "1" = "red"), guide = "none") +
  scale_linetype_manual(values = c("-1" = "solid", "0" = "dashed", "1" = "solid"), guide = "none") +
  scale_shape_manual(values = c("sample7" = 23, "sample8" = 23), guide = "none") +
  labs(x = NULL, title = "Haplotype-aware gene expression of DYRK4") +
  theme_bw() +
  theme(legend.position = "none",
        axis.text.x = element_text(angle = 60, vjust = 1, hjust = 1));panel_f

# ============================================================
# Panel g: Transcript usage of DYRK4 in Bulk (isoform stacked bar)
# ============================================================

dyrk4_iso <- iso_bulk[geneName == "DYRK4"]
dyrk4_iso_long <- melt(dyrk4_iso,
  id.vars = c("geneName", "transcript"),
  measure.vars = c("hapA_sample7", "hapB_sample7", "hapA_sample8", "hapB_sample8"),
  variable.name = "hap_sample", value.name = "count"
)
dyrk4_iso_long[, c("hap", "sample_name") := tstrsplit(hap_sample, "_", fixed = TRUE, keep = 1:2)]
# Fix: hapA_sample7 → hap=hapA, sample=sample7
dyrk4_iso_long[, hap := sub("(hap[AB]).*", "\\1", hap_sample)]
dyrk4_iso_long[, sample_name := sub("hap[AB]_", "", hap_sample)]

# Calculate proportions within each hap×sample
dyrk4_iso_long[, total := sum(count), by = .(hap, sample_name)]
dyrk4_iso_long[, frac := count / total]

# Color: main 2 isoforms colored, rest grey
iso_colors <- c("ENST00000010132" = "#2ca02c", "ENST00000545571" = "#d4810a", "Other" = "grey70")

panel_g <- ggplot(dyrk4_iso_long,
                  aes(x = interaction(hap, sample_name, sep = "\n"),
                      y = frac, fill = transcript)) +
  geom_col(width = 0.35, color='black') +
  scale_fill_manual(values = iso_colors, name = "Transcript",
                    guide = guide_legend(nrow = 2)) +
  scale_y_continuous(labels = scales::percent_format(), limits = c(0, 1)) +
  facet_grid(~ sample_name, scales = "free_x", space = "free_x") +
  labs(x = NULL, y = "Transcript Usage",
       title = "Transcript usage of DYRK4 in Bulk") +
  theme_bw() +
  theme(legend.position = "bottom",
        axis.text.x = element_text(size = 8));panel_g

# ============================================================
# Panel h: DYRK4 sashimi (Bulk, haplotype-split BAMs)
# Source sashimi helper functions from standalone script
# ============================================================

suppressPackageStartupMessages({
  library(GenomicAlignments)
  library(Rsamtools)
  library(GenomicRanges)
  library(IRanges)
  library(ggrepel)
})

# Source sashimi helpers (extract_coverage, extract_junctions, etc.)
# These are defined in dyrk4_sashimi.R lines 56-425
# Instead of sourcing the whole file, define the needed functions inline:
source_env <- new.env()
# Parse just the function definitions from dyrk4_sashimi.R
sashimi_code <- readLines("dyrk4_sashimi.R")
# Functions are between line 56 and 425
func_lines <- sashimi_code[56:430]
eval(parse(text = func_lines), envir = source_env)
# Import into current environment
for (fn in ls(source_env)) assign(fn, get(fn, envir = source_env))

# --- DYRK4 sashimi data ---
gene_h <- "DYRK4"
gene_gtf_h <- load_gene_gtf(GTF_PATH, gene_h)
gtf_gene_h <- gene_gtf_h %>% dplyr::filter(feature %in% c("exon", "gene"))
gtf_annotation_h <- gtf_gene_h %>% dplyr::filter(feature == "exon", !is.na(transcript_id))
chrom_h <- unique(gtf_annotation_h$seqname)[1]
gene_start_h <- min(gtf_gene_h$start, na.rm = TRUE)
gene_end_h <- max(gtf_gene_h$end, na.rm = TRUE)

# Coordinate compression (5' region sparse)
COMPRESS_BREAK <- 4604000
COMPRESS_RATIO <- 15
transform_x <- function(x) {
  ifelse(x <= COMPRESS_BREAK,
         (x - gene_start_h) / COMPRESS_RATIO + gene_start_h,
         (COMPRESS_BREAK - gene_start_h) / COMPRESS_RATIO + gene_start_h + (x - COMPRESS_BREAK))
}

# Isoforms (display only main 2)
all_tx_h <- unique(gtf_annotation_h$transcript_id[!is.na(gtf_annotation_h$transcript_id)])
enst_ids_h <- sort(all_tx_h[grepl("^ENST", all_tx_h)])
main_iso_h <- c("ENST00000010132", "ENST00000545571")
display_iso_h <- main_iso_h
tx_colors_h <- c("ENST00000010132" = "#2ca02c", "ENST00000545571" = "#d4810a")
gtf_display_h <- gtf_annotation_h %>% dplyr::filter(transcript_id %in% display_iso_h)
gtf_display_h$start <- transform_x(gtf_display_h$start)
gtf_display_h$end <- transform_x(gtf_display_h$end)

# Junction ground truth (all ENST introns)
introns_10132 <- get_intron_pairs(gtf_annotation_h, "ENST00000010132")
introns_545571 <- get_intron_pairs(gtf_annotation_h, "ENST00000545571")
all_introns_h <- do.call(rbind, lapply(enst_ids_h, function(tx) get_intron_pairs(gtf_annotation_h, tx))) %>% distinct()
unique_10132 <- anti_join(introns_10132, introns_545571, by = c("start", "end"))
rightmost_unique_h <- if (nrow(unique_10132) > 0) unique_10132[which.max(unique_10132$start), ] else NULL

# SNVs (0-based → 1-based, transform)
snv7_h <- filter_confident_snvs(snv7, gene_h)
snv8_h <- filter_confident_snvs(snv8, gene_h)
common_h <- intersect(snv7_h$snv_id, snv8_h$snv_id)
snv_df_h <- snv8_h %>% dplyr::filter(snv_id %in% common_h)
snv_pos_raw_h <- snv_df_h$pos + 1L
snv_pos_h <- transform_x(snv_pos_raw_h)
snv_labels_h <- sprintf("chr%s:%s\n%s>%s", gsub("chr", "", snv_df_h$chrom),
                        format(snv_pos_raw_h, big.mark = ","), snv_df_h$ref, snv_df_h$alt)

# BAM paths
bam_subdir_h <- file.path(CASESTUDY_PATH, "bam", "subbams")
bam_files_h <- list(
  s7a = file.path(bam_subdir_h, "DYRK4_sample7_Bulk_hapA.bam"),
  s7b = file.path(bam_subdir_h, "DYRK4_sample7_Bulk_hapB.bam"),
  s8a = file.path(bam_subdir_h, "DYRK4_sample8_Bulk_hapA.bam"),
  s8b = file.path(bam_subdir_h, "DYRK4_sample8_Bulk_hapB.bam")
)
fill_colors_h <- c(s7a = "orange", s7b = "#555555", s8a = "orange", s8b = "#555555")
labels_h <- c(s7a = "Sample7\nHap A", s7b = "Sample7\nHap B",
              s8a = "Sample8\nHap A", s8b = "Sample8\nHap B")

xlims_raw_h <- c(gene_start_h - 5500, gene_end_h - 500)
xlims_h <- transform_x(xlims_raw_h)

# Extract coverage + junctions
message("Panel h: Extracting DYRK4 sashimi data...")
cov_h <- list(); junc_h <- list(); junc_col_h <- list()
for (key in names(bam_files_h)) {
  message(sprintf("  %s ...", key))
  cov_df <- extract_coverage(bam_files_h[[key]], chrom_h, xlims_raw_h[1], xlims_raw_h[2])
  junc_df <- extract_junctions(bam_files_h[[key]], chrom_h, gene_start_h, gene_end_h)
  junc_df <- filter_junctions_to_isoforms(junc_df, all_introns_h, tolerance = 100)
  junc_df <- merge_nearby_junctions(junc_df, tolerance = 100)
  jc <- classify_junction_colors(junc_df, introns_10132, introns_545571, rightmost_unique_h, tolerance = 100)
  cov_df$pos <- transform_x(cov_df$pos)
  junc_df$junc_start <- transform_x(junc_df$junc_start)
  junc_df$junc_end <- transform_x(junc_df$junc_end)
  cov_h[[key]] <- cov_df; junc_h[[key]] <- junc_df; junc_col_h[[key]] <- jc
}

global_max_h <- max(sapply(cov_h, function(df) max(df$depth, na.rm = TRUE))) * 1.05
# SNV on HapA only
snv_per_h <- list(s7a = snv_pos_h, s7b = numeric(0), s8a = snv_pos_h, s8b = numeric(0))

sash_panels <- list()
for (key in names(bam_files_h)) {
  sash_panels[[key]] <- build_sashimi_panel(
    cov_h[[key]], junc_h[[key]], junc_col_h[[key]],
    fill_color = fill_colors_h[[key]], label = labels_h[[key]],
    snv_positions = snv_per_h[[key]], xlims = xlims_h,
    global_max_depth = global_max_h, min_junc_count = 10, show_x_axis = FALSE
  )
}

tx_panel_h <- build_transcript_panel(
  gtf_display_h, display_iso_h, tx_colors_h,
  snv_pos_h, snv_labels_h, xlims_h,
  label_isoforms = display_iso_h
)

panel_h <- sash_panels$s7a / sash_panels$s7b / sash_panels$s8a / sash_panels$s8b / tx_panel_h +
  plot_layout(heights = c(1, 1, 1, 1, 1)) +
  plot_annotation(
    title = sprintf("DYRK4 (%s:%s\u2013%s, +)", chrom_h, gene_start_h, gene_end_h),
    theme = theme(plot.title = element_text(hjust = 0.5, size = 11, face = "bold"))
  );panel_h

message("Panel h (DYRK4 sashimi) built")

# ============================================================
# Assemble all panels with ggarrange
# ============================================================

library(ggpubr)
library(ggplotify)

# Convert ComplexHeatmap panel a to ggplot object
panel_a_gg <- as.ggplot(function() panel_a_draw())

# New layout (b,e moved to sup):
# Row 1: a (UpSet) + c (ASTU repro) → labels a, c
# Row 2: b (PTGDS hap) + d (DYRK4 hap) → labels b, d  + legend
# Row 3: e (DYRK4 isoform) + f (DYRK4 sashimi) → labels e, f

# Row 1: a + c
row1 <- ggarrange(panel_a_gg, panel_d, ncol = 2, widths = c(0.75, 0.4), labels = c("a", "c"))

# Row 2: b + d with shared legend
row2_plots <- ggarrange(panel_c, panel_f, ncol = 2, widths = c(0.5, 0.5), labels = c("b", "d"))
row2 <- ggarrange(row2_plots, panel_bc_legend, nrow = 2, heights = c(1, 0.2))

# Row 3: e + f
row3 <- ggarrange(panel_g, panel_h, ncol = 2, widths = c(0.4, 0.6), labels = c("e", "f"))

# Full figure
full_fig <- ggarrange(row1, row2, row3,
                      nrow = 3, heights = c(0.75, 1.1, 0.95))

# Use cairo_pdf() instead of base pdf() — base R pdf() on R 4.5.2 has
# intermittently produced corrupted xref tables for this figure,
# making the file unreadable
# by pdflatex (segfault on include). Cairo backend is more stable for
# complex ggarrange layouts with many embedded plots.
cairo_pdf(file.path(output_dir, "Figure4.pdf"), width = 13.5, height = 14,
          onefile = TRUE, fallback_resolution = 300)
print(full_fig)
dev.off()
message("Wrote Figure4.pdf")

message("--- Figure 4 complete ---")
