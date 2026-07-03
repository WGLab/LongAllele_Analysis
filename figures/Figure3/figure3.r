# ============================================================
# Figure 3: GTEx bulk long-read RNA-seq validation
# Sources setup.R for shared data loading and configuration
# ============================================================
setwd(".")
source("setup.R")

# ============================================================
# Panel a: SNV F1 + ASE concordance bar chart
# ============================================================
cat("Computing panel a...\n")

# --- SNV F1 benchmark ---
bench_results <- list()
for (donor_full in sort(donors)) {
  donor <- sub("GTEX-", "", donor_full)
  for (td in sort(list.dirs(file.path(cfg$gtex_base, donor_full), recursive = FALSE, full.names = FALSE))) {
    tm <- tissue_map[tissue_map$dir_name == td, ]
    if (nrow(tm) == 0) next
    truth <- load_truth(donor, tm$tissue_long)
    if (is.null(truth)) next
    for (m in list(list(n="LA-g", fn=function() load_la_called(donor, td, "genotype")),
                   list(n="LA+clf", fn=function() load_la_called(donor, td, "hard05_clfinit_v2")),
                   list(n="longcallR", fn=function() load_lcr_called(donor, td)))) {
      called <- m$fn()
      if (is.null(called)) next
      snv_prf <- compute_prf(called$snvs, truth$snvs)
      bench_results[[length(bench_results)+1]] <- data.frame(
        sample_tissue = paste0(donor, "-", tm$tissue_disp), method = m$n, snv_f1 = snv_prf$f1)
    }
  }
}
bench_df <- bind_rows(bench_results)

# --- ASE concordance ---
conc_geneID <- function(mdf, lor, mn) {
  m <- merge(mdf, lor[, .(geneID, sample, tissue_rename, ase_lorals)], by = c("geneID","sample","tissue_rename"))
  bc <- m[ase_call %in% c(1,-1) & ase_lorals %in% c(1,-1)]
  bc[, .(concordance = mean(ase_call == ase_lorals)), by = .(sample, tissue_rename)][, method := mn]
}
conc_geneName <- function(mdf, lor, mn) {
  m <- merge(mdf, lor[, .(geneName, sample, tissue_rename, ase_lorals)],
             by.x = c("Gene_name","sample","tissue_rename"), by.y = c("geneName","sample","tissue_rename"))
  bc <- m[ase_call %in% c(1,-1) & ase_lorals %in% c(1,-1)]
  bc[, .(concordance = mean(ase_call == ase_lorals)), by = .(sample, tissue_rename)][, method := mn]
}

conc_df <- rbind(conc_geneID(lag_ase, lorals_data, "LA-g"),
                 conc_geneID(laclf_ase, lorals_data, "LA+clf"),
                 conc_geneName(lcr_ase, lorals_data, "longcallR"))

snv_summary <- bench_df %>% group_by(method) %>%
  dplyr::summarise(mean = mean(snv_f1), sd = sd(snv_f1), .groups = "drop") %>% mutate(metric = "SNV F1")
conc_summary <- conc_df %>% group_by(method) %>%
  dplyr::summarise(mean = mean(concordance), sd = sd(concordance), .groups = "drop") %>% mutate(metric = "ASE concordance")

metric_labels <- c("SNV F1" = "Variant calling (F1)", "ASE concordance" = "ASE concordance (%)")
plot_a_df <- bind_rows(snv_summary, conc_summary) %>%
  mutate(method = factor(method, levels = method_order),
         metric = factor(metric, levels = c("SNV F1", "ASE concordance")))

panel_a <- ggplot(plot_a_df, aes(x = metric, y = mean, fill = method)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.65),
           width = 0.5, linewidth = 0, alpha = 0.85) +
  geom_errorbar(aes(ymin = mean - sd, ymax = mean + sd),
                position = position_dodge(width = 0.65), width = 0.15, linewidth = 0.4) +
  geom_text(aes(label = sprintf("%.2f", mean), y = mean + sd + 0.02),
            position = position_dodge(width = 0.65), size = 2.5, vjust = 0) +
  scale_fill_manual(values = method_colors, labels = method_labels, name = NULL) +
  scale_x_discrete(labels = metric_labels) +
  scale_y_continuous(limits = c(0, 1.08), labels = percent_format(accuracy = 1), breaks = seq(0, 1, 0.2)) +
  theme_bw(base_size = 12) +
  theme(legend.position = "bottom", legend.margin = margin(t = -5),
        axis.text.x = element_text(size = 9, hjust = 0.5),
        panel.grid.minor = element_blank(), panel.grid.major.x = element_blank()) +
  labs(x = NULL, y = NULL, title = "Variant and ASE calls");panel_a
cat("=== Panel a done ===\n")

# ============================================================
# Shared gene set: genes tested by BOTH LA+clf and LCR, with phasability
# Used by panels b, c, d
# ============================================================
cat("Building shared gene set...\n")
la_phas <- merge(laclf_ase, phas_all[, .(geneID, geneName, sample, tissue_rename, phas_frac_ex, n_reads_gene)],
                 by = c("geneID", "sample", "tissue_rename"))
lcr_phas <- merge(lcr_ase, phas_all[, .(geneName, sample, tissue_rename, phas_frac_ex, n_reads_gene)],
                  by.x = c("Gene_name", "sample", "tissue_rename"),
                  by.y = c("geneName", "sample", "tissue_rename"))
shared <- merge(la_phas[, .(geneID, geneName, sample, tissue_rename, ase_call_la = ase_call, phas_frac_ex, n_reads_gene)],
                lcr_phas[, .(Gene_name, sample, tissue_rename, ase_call_lcr = ase_call)],
                by.x = c("geneName", "sample", "tissue_rename"),
                by.y = c("Gene_name", "sample", "tissue_rename"))
cat(sprintf("  Shared genes: %d gene-tissue pairs\n", nrow(shared)))

bin_breaks <- c(seq(0, 0.9, 0.1), 1.001)
bin_labels <- paste0(seq(0, 90, 10), "-", seq(10, 100, 10), "%")
shared[, phas_bin := cut(phas_frac_ex, breaks = bin_breaks, include.lowest = TRUE, labels = bin_labels)]

# ============================================================
# Panel b: ASE sig rate vs phasability (per-tissue mean ± SD)
# ============================================================
cat("Building panel b...\n")

# Per tissue × bin: compute sig rate
panelb_per_st <- shared[, .(
  n_genes = .N,
  la_sig_rate = mean(ase_call_la == 1),
  lcr_sig_rate = mean(ase_call_lcr == 1)
), by = .(sample, tissue_rename, phas_bin)]

# Reshape to long
panelb_long_st <- rbind(
  panelb_per_st[, .(sample, tissue_rename, phas_bin, n_genes, rate = la_sig_rate, method = "LongAllele")],
  panelb_per_st[, .(sample, tissue_rename, phas_bin, n_genes, rate = lcr_sig_rate, method = "longcallR")]
)

# Mean ± SD across tissues per bin
panelb_summary <- panelb_long_st[, .(mean_rate = mean(rate), sd_rate = sd(rate),
                                      mean_n = mean(n_genes)), by = .(phas_bin, method)]

# Gene count annotation (mean across tissues), positioned above LCR error bar
panelb_n_labels <- panelb_per_st[, .(mean_n = round(mean(n_genes))), by = phas_bin]
lcr_ymax <- panelb_summary[method == "longcallR", .(phas_bin, ypos = mean_rate + sd_rate + 0.015)]
panelb_n_labels <- merge(panelb_n_labels, lcr_ymax, by = "phas_bin")

panel_b <- ggplot(panelb_summary, aes(x = phas_bin, y = mean_rate, group = method, color = method)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1.2) +
  geom_errorbar(aes(ymin = pmax(mean_rate - sd_rate, 0), ymax = mean_rate + sd_rate),
                width = 0.2, linewidth = 0.3, alpha = 1) +
  geom_text(data = panelb_n_labels,
            aes(x = phas_bin, y = ypos, label = scales::comma(mean_n), group = NULL),
            size = 2.3, color = "grey40", inherit.aes = FALSE) +
  scale_color_manual(values = c("LongAllele" = "#D5695DFF", "longcallR" = "#5D8CA8FF"), name = NULL) +
  scale_y_continuous(labels = percent_format(accuracy = 1), limits = c(0, 0.25)) +
  theme_bw(base_size = 12) +
  theme(legend.position = "bottom", legend.margin = margin(t = -5),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
        panel.grid.minor = element_blank()) +
  labs(x = "Read phasable fraction", y = "% ASE genes", title = "ASE call rate by phasability"); panel_b
cat("=== Panel b done ===\n")

# ============================================================
# Panel c: HK gene ASE call rates (per-tissue mean ± SD)
# ============================================================
cat("Building panel c (HK gene bars)...\n")

shared_hk <- shared[geneName %in% hk_gene_names]
cat(sprintf("  Shared HK gene-tissue pairs: %d\n", nrow(shared_hk)))

compute_hk_per_st <- function(dt, cat_label) {
  per_st <- dt[, .(n_genes = .N,
                    la_sig_pct = mean(ase_call_la == 1),
                    lcr_sig_pct = mean(ase_call_lcr == 1)),
               by = .(sample, tissue_rename)]
  la_rows <- per_st[, .(sample, tissue_rename, n_genes, sig_rate = la_sig_pct, method = "LongAllele")]
  lcr_rows <- per_st[, .(sample, tissue_rename, n_genes, sig_rate = lcr_sig_pct, method = "longcallR")]
  out <- rbind(la_rows, lcr_rows)
  out[, category := cat_label]
  list(per_st = per_st, long = out)
}

hk_low_res <- compute_hk_per_st(shared_hk[phas_frac_ex < 0.1], "Low phasable\nhousekeeping genes")
hk_all_res <- compute_hk_per_st(shared_hk, "All housekeeping\ngenes")

hk_facet_data <- rbind(hk_low_res$long, hk_all_res$long)
hk_facet_data[, category := factor(category, levels = c("Low phasable\nhousekeeping genes", "All housekeeping\ngenes"))]

hk_facet_summary <- hk_facet_data[, .(mean_sig = mean(sig_rate), sd_sig = sd(sig_rate)),
                                    by = .(method, category)]

# Gene count labels — positioned above LCR error bar
lcr_hk_ymax <- hk_facet_summary[method == "longcallR"]
hk_n_labels <- data.frame(
  category = factor(c("Low phasable\nhousekeeping genes", "All housekeeping\ngenes"),
                    levels = c("Low phasable\nhousekeeping genes", "All housekeeping\ngenes")),
  label = c(sprintf("%s \u00B1 %s",
                     scales::comma(round(mean(hk_low_res$per_st$n_genes))),
                     round(sd(hk_low_res$per_st$n_genes))),
            sprintf("%s \u00B1 %s",
                     scales::comma(round(mean(hk_all_res$per_st$n_genes))),
                     round(sd(hk_all_res$per_st$n_genes)))),
  ypos = lcr_hk_ymax$mean_sig + lcr_hk_ymax$sd_sig + 0.01
)

hk_colors <- c("LongAllele" = "#D5695DFF", "longcallR" = "#5D8CA8FF")

panel_c <- ggplot(hk_facet_summary, aes(x = category, y = mean_sig, fill = method)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.6),
           width = 0.5, linewidth = 0, alpha = 0.85) +
  geom_errorbar(aes(ymin = pmax(mean_sig - sd_sig, 0), ymax = mean_sig + sd_sig),
                position = position_dodge(width = 0.6), width = 0.15, linewidth = 0.4) +
  geom_point(data = hk_facet_data, aes(x = category, y = sig_rate),
             position = position_jitterdodge(jitter.width = 0.1, dodge.width = 0.6),
             size = 1.2, alpha = 0.4, color = "grey30", shape = 16) +
  #geom_text(aes(label = sprintf("%.1f%%", mean_sig * 100), y = mean_sig + sd_sig + 0.005),
  #          position = position_dodge(width = 0.6), size = 3, vjust = 0) +
  geom_text(data = hk_n_labels, aes(x = category, y = ypos+0.008, label = label),
            size = 2.8, color = "grey40", vjust = 0, inherit.aes = FALSE) +
  scale_fill_manual(values = hk_colors, name = NULL) +
  scale_y_continuous(labels = percent_format(accuracy = 1), limits = c(0, 0.30)) +
  theme_bw(base_size = 12) +
  theme(legend.position = "bottom", legend.margin = margin(t = -5),
        panel.grid.minor = element_blank(),, panel.grid.major.x = element_blank())+
  labs(x = NULL, y = "% ASE gene calls", title = "Housekeeping gene ASE call rates")
panel_c
cat("=== Panel c done ===\n")

# ============================================================
# Panel d (was b2): Among LCR ASE=1 genes, LA call composition
# ============================================================
cat("Building panel d (LCR ASE genes)...\n")
lcr_sig <- shared[ase_call_lcr == 1]
lcr_sig[, phas_bin := cut(phas_frac_ex, breaks = bin_breaks, include.lowest = TRUE, labels = bin_labels)]

b2_summary <- lcr_sig[, .(n = .N, la_agree = sum(ase_call_la == 1),
                           la_disagree = sum(ase_call_la == -1),
                           la_inconclusive = sum(ase_call_la == 0)), by = phas_bin]
b2_long <- b2_summary %>%
  pivot_longer(cols = c(la_agree, la_disagree, la_inconclusive),
               names_to = "la_response", values_to = "count") %>%
  mutate(pct = count / n,
         la_response = factor(la_response,
           levels = c("la_inconclusive", "la_disagree", "la_agree"),
           labels = c("Inconclusive", "Not ASE", "ASE")))
b2_colors <- c("ASE" = "red", "Not ASE" = "#5785C1FF", "Inconclusive" = "grey75")

panel_d <- ggplot(b2_long, aes(x = phas_bin, y = pct, fill = la_response)) +
  geom_bar(stat = "identity", width = 0.5, linewidth = 0) +
  geom_text(data = b2_summary, aes(x = phas_bin, y = 1.03, label = n),
            inherit.aes = FALSE, size = 2.2, color = "grey40") +
  scale_fill_manual(values = b2_colors, name = "LongAllele call") +
  scale_y_continuous(labels = percent_format(accuracy = 1), limits = c(0, 1.05)) +
  theme_bw(base_size = 12) +
  theme(legend.position = "bottom", legend.margin = margin(t = -5),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
        panel.grid.minor = element_blank(), panel.grid.major.x = element_blank()) +
  labs(x = "Read phasable fraction", y = "% LongAllele gene calls", title = "longcallR ASE genes"); panel_d
cat("=== Panel d done ===\n")

# ============================================================
# Panel e (was d): Tissue-specific allelic regulation
# ============================================================
cat("Building panel e (tissue specificity)...\n")

donors_with_two_tissues <- gene_level_new %>%
  distinct(sample, tissue_rename) %>%
  group_by(sample) %>%
  filter(n() >= 2) %>%
  ungroup()

gene_tissue_calls <- gene_level_new %>%
  semi_join(donors_with_two_tissues, by = c("sample", "tissue_rename")) %>%
  dplyr::select(sample, tissue_rename, geneID, ase_longallele, astu_longallele, n_reads_phasable)

tissue_specific_new <- gene_tissue_calls %>%
  group_by(sample, geneID) %>%
  filter(n() >= 2, min(n_reads_phasable, na.rm = TRUE) >= 50) %>%
  dplyr::summarise(
    n_tissues = n_distinct(tissue_rename),
    ase_calls = list(ase_longallele),
    astu_calls = list(astu_longallele),
    .groups = "drop"
  ) %>%
  filter(n_tissues >= 2) %>%
  dplyr::rowwise() %>%
  mutate(
    ase_tissue_specific = as.integer(1 %in% ase_calls & any(ase_calls != 1)),
    astu_tissue_specific = as.integer(1 %in% astu_calls & any(astu_calls != 1))
  ) %>%
  ungroup()

tissue_specific_summary <- tissue_specific_new %>%
  group_by(sample) %>%
  dplyr::summarise(
    total_genes = n(),
    ase1_astu1 = sum(ase_tissue_specific == 1 & astu_tissue_specific == 1),
    ase1_astu0 = sum(ase_tissue_specific == 1 & astu_tissue_specific == 0),
    ase0_astu1 = sum(ase_tissue_specific == 0 & astu_tissue_specific == 1),
    ase0_astu0 = sum(ase_tissue_specific == 0 & astu_tissue_specific == 0),
    ase1_astu1_pct = ase1_astu1 / total_genes,
    ase1_astu0_pct = ase1_astu0 / total_genes,
    ase0_astu1_pct = ase0_astu1 / total_genes,
    ase0_astu0_pct = ase0_astu0 / total_genes,
    .groups = "drop"
  )

tissue_specific_plot <- tissue_specific_summary %>%
  pivot_longer(
    cols = c(ase1_astu1_pct, ase1_astu0_pct, ase0_astu1_pct, ase0_astu0_pct),
    names_to = "category", values_to = "count"
  ) %>%
  mutate(category = factor(category,
    levels = c("ase0_astu0_pct", "ase0_astu1_pct", "ase1_astu0_pct", "ase1_astu1_pct"),
    labels = c("No tissue specificity", "ASTU only", "ASE only", "ASE and ASTU")
  ))

panel_e <- ggplot(tissue_specific_plot, aes(x = sample, y = count, fill = category)) +
  geom_bar(stat = "identity", width = 0.5, color = "black", alpha = 0.8) +
  labs(x = "", y = "% Genes (phasable reads >= 50)", fill = "Tissue-specific\nallelic regulation") +
  theme_bw(base_size = 14) +
  geom_text(data = tissue_specific_summary,
            aes(x = sample, y = 1.05, label = total_genes),
            inherit.aes = FALSE, size = 3) +
  scale_y_continuous(limits = c(0, 1.1), labels = percent_format(accuracy = 1)) +
  scale_fill_manual(values = c("white", "#3690c0", "#feb24c", "#a50026")) +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE)) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
    axis.text.y = element_text(size = 9),
    legend.position = "bottom",
    legend.margin = margin(t = -8),
    legend.box.margin = margin(t = -8),
    axis.title.y = element_text(size = 11)
  ) +
  facet_zoom(ylim = c(0, 0.11), zoom.size = 1, show.area = TRUE);panel_e
cat("=== Panel e done ===\n")

# ============================================================
# Panel h (was g): PFKP candidate variants (genotype track)
# ============================================================
cat("Building panel h (PFKP genotype track)...\n")

g_cfg <- list(
  gene_name   = "PFKP",
  gene_chr    = "chr10",
  gene_strand = "+",
  gene_start  = 3066332,
  gene_end    = 3137718,
  transcripts = c("ENST00000381125", "ENST00000381072"),
  boundary_exon_start = 3136793L,
  boundary_exon_end   = 3136802L,
  candidate_snv_pos_1based = c(3130503L, 3135411L, 3135444L, 3135538L, 3136022L, 3136794L, 3136795L),
  ld_snv_pos_1based = c(3136191L, 3136250L, 3136716L, 3136887L, 3136997L, 3137511L, 3137516L, 3138497L, 3139821L, 3139834L),
  core_left  = 3130250L,
  core_right = 3136850L,
  squeeze_factor   = 0.40,
  squeeze_scale_bp = 1000,
  plot_start = 3064800L,
  plot_end   = 3140000L,
  gtf_path = file.path(cfg$gtex_base, "GTEX-T5JC", "SCOTCH_updated_annotation.gtf.gz"),
  genotype_path = cfg$genotype_path
)
g_donor_order <- c("15ER7", "1I6K7", "T5JC", "WY7C", "1IDJD", "1KXAM")

squeeze_pos <- function(x, left, right, factor, scale_bp) {
  y <- x
  idx_l <- x < left; idx_r <- x > right
  y[idx_l] <- left  - factor * scale_bp * log1p((left  - x[idx_l]) / scale_bp)
  y[idx_r] <- right + factor * scale_bp * log1p((x[idx_r] - right) / scale_bp)
  y
}
g_sq <- function(x) squeeze_pos(x, g_cfg$core_left, g_cfg$core_right, g_cfg$squeeze_factor, g_cfg$squeeze_scale_bp)

g_extract_attr <- function(attr_str, key) {
  m <- regmatches(attr_str, regexpr(paste0(key, ' "([^"]+)"'), attr_str))
  if (length(m) == 0 || m == "") return(NA_character_)
  sub(paste0(key, ' "'), "", sub('"$', "", m))
}

# Parse GTF for PFKP
g_gtf_raw <- fread(g_cfg$gtf_path, sep = "\t", header = FALSE, quote = "",
                   col.names = c("seqname","source","feature","start","end","score","strand","frame","attribute"))
g_gene_rows <- g_gtf_raw[grepl(paste0('gene_name "', g_cfg$gene_name, '"'), attribute)]
g_gene_rows$transcript_id <- vapply(g_gene_rows$attribute, g_extract_attr, key = "transcript_id", FUN.VALUE = character(1))

g_gene_exons <- g_gene_rows %>%
  filter(feature == "exon", transcript_id %in% g_cfg$transcripts) %>%
  dplyr::select(start, end, transcript_id) %>%
  mutate(start = as.integer(start), end = as.integer(end),
         y_label = factor(transcript_id, levels = rev(g_cfg$transcripts))) %>%
  arrange(match(transcript_id, g_cfg$transcripts), start)

g_intron_segs <- g_gene_exons %>%
  arrange(transcript_id, start) %>%
  group_by(transcript_id) %>%
  mutate(intron_start = end, intron_end = lead(start)) %>%
  filter(!is.na(intron_end)) %>%
  ungroup()

g_gene_exons  <- g_gene_exons  %>% mutate(start_plot = g_sq(start), end_plot = g_sq(end))
g_intron_segs <- g_intron_segs %>% mutate(intron_start_plot = g_sq(intron_start), intron_end_plot = g_sq(intron_end))

g_exon_hl <- tidyr::crossing(
  data.frame(ev_start = g_cfg$boundary_exon_start, ev_end = g_cfg$boundary_exon_end),
  g_gene_exons %>% dplyr::select(transcript_id, ex_start = start, ex_end = end, y_label)
) %>%
  filter(ev_start < ex_end & ev_end > ex_start) %>%
  mutate(hl_start = pmax(ev_start, ex_start), hl_end = pmin(ev_end, ex_end),
         hl_start_plot = g_sq(hl_start), hl_end_plot = g_sq(hl_end))

# Load genotype data
g_geno_raw <- fread(g_cfg$genotype_path)
g_geno_region <- g_geno_raw %>%
  filter(chrom == g_cfg$gene_chr,
         pos >= g_cfg$plot_start, pos <= g_cfg$plot_end) %>%
  mutate(is_candidate = pos %in% g_cfg$candidate_snv_pos_1based,
         is_ld_candidate = pos %in% g_cfg$ld_snv_pos_1based) %>%
  filter(is_candidate | is_ld_candidate | (nchar(ref) == 1 & nchar(alt) == 1))

g_geno_long <- g_geno_region %>%
  tidyr::pivot_longer(cols = starts_with("GTEX-"), names_to = "donor_full", values_to = "gt_code") %>%
  mutate(donor = sub("GTEX-", "", donor_full)) %>%
  filter(donor %in% g_donor_order, gt_code %in% c(1, 2, 3)) %>%
  mutate(gt_type = ifelse(gt_code == 3, "hom_alt", "het"),
         is_candidate = pos %in% g_cfg$candidate_snv_pos_1based,
         is_ld_candidate = pos %in% g_cfg$ld_snv_pos_1based,
         pos_plot = g_sq(pos),
         y_label = factor(donor, levels = rev(g_donor_order)))

g_panel_levels <- c("Donor\nGenotypes", "Isoform\nAnnotations")
g_gene_exons$panel  <- factor("Isoform\nAnnotations", levels = g_panel_levels)
g_intron_segs$panel <- factor("Isoform\nAnnotations", levels = g_panel_levels)
g_exon_hl$panel     <- factor("Isoform\nAnnotations", levels = g_panel_levels)
g_geno_long$panel   <- factor("Donor\nGenotypes", levels = g_panel_levels)

g_sq_left  <- g_sq(g_cfg$core_left)
g_sq_right <- g_sq(g_cfg$core_right)
g_sq_vline_df <- tidyr::crossing(
  data.frame(x = c(g_sq_left, g_sq_right)),
  data.frame(panel = factor(g_panel_levels, levels = g_panel_levels))
)
g_x_min <- g_sq(g_cfg$plot_start); g_x_max <- g_sq(g_cfg$plot_end)
g_core_breaks <- pretty(c(g_cfg$core_left, g_cfg$core_right), n = 4)
g_core_breaks <- g_core_breaks[g_core_breaks >= g_cfg$core_left & g_core_breaks <= g_cfg$core_right]

panel_h <- ggplot() +
  geom_vline(data = g_sq_vline_df, aes(xintercept = x),
    linetype = "dashed", color = "grey55", linewidth = 0.3) +
  geom_segment(data = g_intron_segs,
    aes(x = intron_start_plot, xend = intron_end_plot, y = y_label, yend = y_label),
    linewidth = 0.25, color = "grey55") +
  geom_segment(data = g_gene_exons,
    aes(x = start_plot, xend = end_plot, y = y_label, yend = y_label),
    linewidth = 0.8, color = "grey55") +
  geom_segment(data = g_gene_exons %>%
    mutate(cds_end_plot = ifelse(transcript_id == "ENST00000381125" & end > 3136576L,
                                 g_sq(pmin(end, 3136577L)), end_plot)) %>%
    filter(start < 3136577L | transcript_id != "ENST00000381125"),
    aes(x = start_plot, xend = cds_end_plot, y = y_label, yend = y_label),
    linewidth = 6, color = "grey55") +
  geom_segment(data = g_gene_exons %>%
    filter(transcript_id == "ENST00000381125", end > 3136576L) %>%
    mutate(utr_start_plot = g_sq(pmax(start, 3136577L))),
    aes(x = utr_start_plot, xend = end_plot, y = y_label, yend = y_label),
    linewidth = 3, color = "grey55") +
  geom_segment(data = g_exon_hl,
    aes(x = hl_start_plot, xend = hl_end_plot, y = y_label, yend = y_label),
    linewidth = 3, color = "#e31a1c", alpha = 0.7) +
  ggrepel::geom_text_repel(data = data.frame(
      x = g_sq(c(3130503, 3135411, 3135444, 3135538, 3136022, 3136794, 3136795)),
      label = c("rs7923989", "rs1839134828", "rs114579463", "rs2306315", "rs9423491", "rs3816712", "rs2388564"),
      panel = factor("Isoform\nAnnotations", levels = g_panel_levels),
      y_label = factor(g_cfg$transcripts[1], levels = rev(g_cfg$transcripts))
    ),
    aes(x = x, y = y_label, label = label),
    nudge_y = 0.4, size = 2.2, fontface = "bold", color = "#b30000",
    segment.size = 0.2, segment.color = "#b30000",
    min.segment.length = 0, max.overlaps = Inf, direction = "x") +
  geom_point(data = g_geno_long %>% filter(!is_candidate, !is_ld_candidate, gt_type == "het"),
    aes(x = pos_plot, y = y_label), shape = 24, fill = NA, color = "grey50", size = 1.8, stroke = 0.4) +
  geom_point(data = g_geno_long %>% filter(!is_candidate, !is_ld_candidate, gt_type == "hom_alt"),
    aes(x = pos_plot, y = y_label), shape = 17, color = "grey50", size = 1.8) +
  geom_point(data = g_geno_long %>% filter(is_ld_candidate, gt_type == "het"),
    aes(x = pos_plot, y = y_label), shape = 24, fill = NA, color = "#2166ac", size = 2.8, stroke = 0.5) +
  geom_point(data = g_geno_long %>% filter(is_ld_candidate, gt_type == "hom_alt"),
    aes(x = pos_plot, y = y_label), shape = 17, color = "#2166ac", size = 2.8) +
  geom_point(data = g_geno_long %>% filter(is_candidate, gt_type == "het"),
    aes(x = pos_plot, y = y_label), shape = 24, fill = NA, color = "#e31a1c", size = 2.8, stroke = 0.5) +
  geom_point(data = g_geno_long %>% filter(is_candidate, gt_type == "hom_alt"),
    aes(x = pos_plot, y = y_label), shape = 17, color = "#e31a1c", size = 2.8) +
  geom_point(data = data.frame(
      x = rep(-Inf, 6),
      y_label = factor(rep(g_donor_order[1], 6), levels = rev(g_donor_order)),
      panel = factor(rep("Donor\nGenotypes", 6), levels = g_panel_levels),
      lbl = c("Candidate (het)", "Candidate (hom alt)", "LD-linked (het)", "LD-linked (hom alt)", "Non-candidate (het)", "Non-candidate (hom alt)")
    ),
    aes(x = x, y = y_label, color = lbl, shape = lbl, fill = lbl), size = 2, stroke = 0.4) +
  scale_color_manual(name = "Donor genotype SNV",
    values = c("Candidate (het)" = "#e31a1c", "Candidate (hom alt)" = "#e31a1c",
               "LD-linked (het)" = "#2166ac", "LD-linked (hom alt)" = "#2166ac",
               "Non-candidate (het)" = "grey50", "Non-candidate (hom alt)" = "grey50")) +
  scale_shape_manual(name = "Donor genotype SNV",
    values = c("Candidate (het)" = 24, "Candidate (hom alt)" = 17,
               "LD-linked (het)" = 24, "LD-linked (hom alt)" = 17,
               "Non-candidate (het)" = 24, "Non-candidate (hom alt)" = 17)) +
  scale_fill_manual(name = "Donor genotype SNV",
    values = c("Candidate (het)" = NA, "Candidate (hom alt)" = "#e31a1c",
               "LD-linked (het)" = NA, "LD-linked (hom alt)" = "#2166ac",
               "Non-candidate (het)" = NA, "Non-candidate (hom alt)" = "grey50")) +
  guides(color = guide_legend(nrow = 2), shape = guide_legend(nrow = 2), fill = guide_legend(nrow = 2)) +
  facet_grid(panel ~ ., scales = "free_y", space = "free_y", as.table = FALSE) +
  scale_x_continuous(breaks = g_sq(g_core_breaks), labels = scales::label_comma()(g_core_breaks),
    expand = expansion(mult = c(0.01, 0.01))) +
  coord_cartesian(xlim = c(g_x_min, g_x_max)) +
  labs(y = NULL, x = NULL,
    title = paste0(g_cfg$gene_name, " (", g_cfg$gene_chr, ": ",
                   format(g_cfg$gene_start, big.mark = ","), " - ",
                   format(g_cfg$gene_end, big.mark = ","), "; ", g_cfg$gene_strand, ")")) +
  theme_bw(base_size = 11) +
  theme(panel.grid = element_blank(),
        axis.text.y = element_text(size = 9),
        axis.title.y = element_blank(),
        strip.text.y = element_text(angle = 270, size = 9, face = "bold"),
        plot.title = element_text(size = 11, face = "bold"),
        legend.position = "bottom",
        legend.box = "horizontal",
        legend.text = element_text(size = 9),
        legend.title = element_text(size = 10, face = "bold"),
        plot.margin = margin(6, 5, 6, 5));panel_h
cat("=== Panel h done ===\n")

# ============================================================
# Panel f (was e): PFKP allele-specific expression
# ============================================================
cat("Building panel f (PFKP ASE)...\n")

ef_donor_order <- c("15ER7", "1I6K7", "1IDJD", "1KXAM", "T5JC", "WY7C")
ef_tissue_display <- c(
  "Brain-Caudate" = "Brain-\nCaudate", "Brain-Putamen" = "Brain-\nPutamen",
  "Brain-CH" = "Brain-\nCH", "Heart-LV" = "Heart-\nLV", "Heart-AA" = "Heart-\nAA",
  "Lung" = "Lung", "Muscle" = "Muscle", "Liver" = "Liver", "Adipose-SC" = "Adipose-\nSC"
)
ef_flip <- c("1KXAM|Muscle", "T5JC|Brain-Putamen", "WY7C|Liver", "1I6K7|Heart-LV", "1I6K7|Lung")

pfkp_snv <- gene_snv_new %>% filter(geneName == "PFKP", CellType == "Bulk")
pfkp_gl <- pfkp_snv %>%
  group_by(donor = sample, tissue = tissue_rename) %>%
  summarise(
    alpha_minor = first(gene_alpha_hat), alpha_minor_low = first(gene_alpha_hat_low),
    alpha_minor_high = first(gene_alpha_hat_high), major_hap_orig = first(gene_major_hap),
    ASE_call = first(ASE_call), ASTU_call = first(ASTU_call),
    n_reads_phasable = first(n_reads_phasable), .groups = "drop"
  ) %>%
  mutate(
    alpha_a     = ifelse(major_hap_orig == "A", 1 - alpha_minor,      alpha_minor),
    alpha_a_low = ifelse(major_hap_orig == "A", 1 - alpha_minor_high, alpha_minor_low),
    alpha_a_high= ifelse(major_hap_orig == "A", 1 - alpha_minor_low,  alpha_minor_high),
    flip_key = paste0(donor, "|", tissue),
    needs_flip = flip_key %in% ef_flip
  ) %>%
  mutate(
    aa_pre = alpha_a, al_pre = alpha_a_low,
    alpha_a      = ifelse(needs_flip, 1 - aa_pre,    alpha_a),
    alpha_a_low  = ifelse(needs_flip, 1 - alpha_a_high, alpha_a_low),
    alpha_a_high = ifelse(needs_flip, 1 - al_pre,    alpha_a_high)
  ) %>%
  dplyr::select(-aa_pre, -al_pre, -flip_key, -needs_flip) %>%
  filter(donor %in% ef_donor_order) %>%
  mutate(
    donor = factor(donor, levels = ef_donor_order),
    tissue_d = factor(ifelse(tissue %in% names(ef_tissue_display), ef_tissue_display[tissue], tissue),
                      levels = ef_tissue_display),
    ASE_f = factor(ifelse(is.na(ASE_call), NA_character_, as.character(as.integer(ASE_call))),
                   levels = c("-1","0","1"))
  )

panel_f <- ggplot(pfkp_gl, aes(x = tissue_d)) + ylim(0, 1) + theme_bw() +
  geom_col(aes(y = 1, fill = "Haplotype B"), width = 0.5, alpha = 0.8, linewidth = 0) +
  scale_fill_manual(values = c("Haplotype B" = "#555555"), name = "Haplotype\norigin",
                    guide = guide_legend(order = 1, nrow = 1)) +
  ggnewscale::new_scale_fill() +
  geom_col(aes(y = alpha_a_high, fill = "Uncertain"), width = 0.5, alpha = 1, linewidth = 0) +
  scale_fill_manual(values = c("Uncertain" = "white"), name = "Haplotype\norigin",
                    guide = guide_legend(order = 1, nrow = 1,
                                         override.aes = list(color = "grey70", linewidth = 0.5))) +
  ggnewscale::new_scale_fill() +
  geom_col(aes(y = alpha_a_low, fill = "Haplotype A"), width = 0.5, alpha = 1, linewidth = 0) +
  scale_fill_manual(values = c("Haplotype A" = "#E69C4CFF"), name = "Haplotype\norigin",
                    guide = guide_legend(order = 1, nrow = 1)) +
  geom_point(aes(y = alpha_a, shape = "Estimated Hap A\nproportion"),
             size = 1.5, stroke = 0.7, fill = "darkgrey", color = "black") +
  scale_shape_manual(values = c("Estimated Hap A\nproportion" = 23), name = "",
                     guide = guide_legend(order = 3, nrow = 1)) +
  geom_col(aes(y = 1, color = ASE_f, linetype = ASE_f), fill = NA, width = 0.5, linewidth = 0.6) +
  scale_color_manual(values = c("-1" = "darkgrey", "0" = "grey50", "1" = "red"),
    breaks = c("-1","0","1"), labels = c("Not significant","Inconclusive","Significant"),
    na.value = NA, drop = FALSE, name = "ASE/ASTU call",
    guide = guide_legend(order = 2, nrow = 1, override.aes = list(fill = NA, linewidth = 1.1))) +
  scale_linetype_manual(values = c("-1" = "solid", "0" = "dashed", "1" = "solid"),
    breaks = c("-1","0","1"), labels = c("Not significant","Inconclusive","Significant"),
    na.value = "blank", drop = FALSE, name = "ASE/ASTU call") +
  geom_hline(yintercept = 0.5, linetype = "dashed", color = "darkred", linewidth = 0.6, alpha = 0.6) +
  coord_flip() +
  facet_wrap(~ donor, nrow = 1, scales = "free_y") +
  scale_y_continuous(labels = scales::label_percent(accuracy = 1)) +
  labs(y = "Estimated haplotype proportions", x = NULL,
       title = "Allele-specific expression of PFKP") +
  theme(legend.position = "bottom", legend.box = "horizontal",
        panel.spacing.x = unit(0.4, "lines"),
        strip.background = element_rect(fill = "grey95", color = "grey85"),
        axis.text.y = element_text(size = 8), plot.margin = margin(5, 15, 5, 5));panel_f
cat("=== Panel f done ===\n")

# ============================================================
# Panel g (was f): PFKP allele-specific transcript usage
# ============================================================
cat("Building panel g (PFKP ASTU)...\n")

ef_iso_frames <- list()
for (dd in list.dirs(cfg$gtex_base, recursive = FALSE, full.names = TRUE)) {
  did <- gsub("GTEX-", "", basename(dd))
  if (!did %in% ef_donor_order) next
  for (td in list.dirs(dd, recursive = FALSE, full.names = TRUE)) {
    tk <- basename(td)
    if (!tk %in% names(tissue_dir_map)) next
    tl <- tissue_dir_map[tk]
    # Load from genotype/ first, fall back to truesnv/
    ip <- file.path(td, "genotype", "isoform_agg.csv")
    if (!file.exists(ip)) ip <- file.path(td, "genotype", "isoform_agg.csv.gz")
    if (!file.exists(ip)) ip <- file.path(td, "truesnv", "isoform_agg.csv.gz")
    if (!file.exists(ip)) ip <- file.path(td, "truesnv", "isoform_agg.csv")
    if (!file.exists(ip)) next
    idf <- tryCatch(fread(ip, data.table = FALSE), error = function(e) NULL)
    if (is.null(idf) || nrow(idf) == 0) next
    colnames(idf)[1] <- "row_label"
    pr <- idf[grepl("^PFKP_", idf$row_label), , drop = FALSE]
    if (nrow(pr) == 0) next
    pr$transcript <- sub("^PFKP_", "", pr$row_label)
    pr$donor <- did; pr$tissue <- tl
    ef_iso_frames[[length(ef_iso_frames) + 1]] <- pr
  }
}

ef_iso_all <- bind_rows(ef_iso_frames) %>%
  dplyr::select(donor, tissue, transcript, hapA, hapB) %>%
  mutate(hapA = as.numeric(hapA), hapB = as.numeric(hapB),
         flip_key = paste0(donor, "|", tissue),
         needs_flip = flip_key %in% ef_flip,
         hA = ifelse(needs_flip, hapB, hapA),
         hB = ifelse(needs_flip, hapA, hapB)) %>%
  dplyr::select(donor, tissue, transcript, hapA = hA, hapB = hB)

ef_iso_long <- ef_iso_all %>%
  pivot_longer(c(hapA, hapB), names_to = "haplotype", values_to = "counts") %>%
  mutate(haplotype = ifelse(haplotype == "hapA", "Hap A", "Hap B")) %>%
  group_by(donor, tissue, haplotype) %>%
  mutate(total = sum(counts, na.rm = TRUE), proportion = ifelse(total > 0, counts / total, 0)) %>%
  ungroup()

ef_major_tx <- ef_iso_long %>%
  group_by(transcript) %>% summarise(mx = max(proportion), .groups = "drop") %>%
  filter(mx >= 0.10) %>% pull(transcript)

ef_iso_long <- ef_iso_long %>%
  mutate(tx = ifelse(transcript %in% ef_major_tx, transcript, "Other"),
         tx = ifelse(grepl("^novelIsoform_", tx), "Novel Isoform", tx)) %>%
  group_by(donor, tissue, haplotype, tx) %>%
  summarise(counts = sum(counts), proportion = sum(proportion), .groups = "drop") %>%
  filter(donor %in% ef_donor_order)

ef_tx_names <- sort(setdiff(unique(ef_iso_long$tx), "Other"))
ef_tx_pal <- setNames(
  c("#768048FF","#023743FF","#9EC8FFFF","#D6BB3BFF","#AF4E24FF","#BA6E1DFF","#774762FF","#9AA582FF")[seq_along(ef_tx_names)],
  ef_tx_names
)
ef_tx_pal <- c(ef_tx_pal, "Other" = "grey80")

ef_astu <- pfkp_gl %>% dplyr::select(donor, tissue, ASTU_call) %>%
  mutate(astu_f = factor(ifelse(is.na(ASTU_call), NA_character_, as.character(as.integer(ASTU_call))),
                         levels = c("-1","0","1")))

ef_tissue_order <- c("Brain-Caudate","Brain-Putamen","Brain-CH","Heart-LV","Heart-AA",
                     "Lung","Muscle","Liver","Adipose-SC")
ef_facet_order <- ef_iso_long %>%
  distinct(donor, tissue) %>%
  arrange(donor, match(tissue, ef_tissue_order)) %>%
  mutate(td = ifelse(tissue %in% names(ef_tissue_display), ef_tissue_display[tissue], tissue),
         fl = paste0(donor, "\n", td),
         ri = rep(c(1, 2), length.out = n())) %>%
  arrange(ri, donor)

ef_iso_long <- ef_iso_long %>%
  mutate(td = ifelse(tissue %in% names(ef_tissue_display), ef_tissue_display[tissue], tissue),
         fl = factor(paste0(donor, "\n", td), levels = ef_facet_order$fl),
         haplotype = factor(haplotype, levels = c("Hap B", "Hap A")))

ef_outline <- ef_astu %>%
  semi_join(ef_iso_long %>% distinct(donor, tissue), by = c("donor", "tissue")) %>%
  tidyr::crossing(haplotype = factor(c("Hap A","Hap B"), levels = c("Hap B","Hap A"))) %>%
  mutate(td = ifelse(tissue %in% names(ef_tissue_display), ef_tissue_display[tissue], tissue),
         fl = factor(paste0(donor, "\n", td), levels = ef_facet_order$fl))

panel_g <- ggplot(ef_iso_long, aes(x = proportion, y = haplotype, fill = tx)) +
  geom_col(width = 0.5, color = "white", linewidth = 0.15, position = "stack") +
  geom_tile(data = ef_outline, aes(x = 0.5, y = haplotype, color = astu_f, linetype = astu_f),
            width = 1, height = 0.5, fill = NA, linewidth = 0.6, inherit.aes = FALSE) +
  facet_wrap(~ fl, nrow = 2, scales = "free_y") +
  scale_x_continuous(labels = scales::label_percent(accuracy = 1)) +
  scale_y_discrete(drop = FALSE) +
  scale_fill_manual(values = ef_tx_pal, name = "Transcript", drop = TRUE) +
  scale_color_manual(values = c("-1" = "darkgrey", "0" = "grey50", "1" = "red"),
    breaks = c("-1","0","1"), labels = c("Not significant","Inconclusive","Significant"),
    na.value = NA, drop = FALSE, name = "ASTU call") +
  scale_linetype_manual(values = c("-1" = "solid", "0" = "dashed", "1" = "solid"),
    breaks = c("-1","0","1"), labels = c("Not significant","Inconclusive","Significant"),
    na.value = "blank", drop = FALSE, name = "ASTU call") +
  guides(fill = guide_legend(nrow = 2, order = 1),
         color = guide_legend(nrow = 1, order = 2, override.aes = list(fill = NA, linewidth = 1.1)),
         linetype = guide_legend(nrow = 1, order = 2)) +
  labs(x = "Haplotype-aware transcript usage", y = NULL,
       title = "Allele-specific transcript usage of PFKP") +
  theme_bw() +
  theme(legend.position = "bottom", legend.box = "vertical",
        panel.spacing = unit(0.4, "lines"),
        strip.background = element_rect(fill = "grey95", color = "grey85"),
        strip.text = element_text(size = 8), axis.text.y = element_text(size = 8),
        plot.margin = margin(5, 15, 5, 5));panel_g
cat("=== Panel g done ===\n")

# ============================================================
# Unified legend for panels f+g
# ============================================================
leg_hap <- cowplot::get_legend(
  ggplot() + geom_tile(data = data.frame(x=1:3, y=1,
    h=factor(c("Haplotype A","Uncertain","Haplotype B"), levels=c("Haplotype A","Uncertain","Haplotype B"))),
    aes(x=x,y=y,fill=h), width=0.5, color=NA) +
  scale_fill_manual(values=c("Haplotype A"="#E69C4CFF","Uncertain"="white","Haplotype B"="#555555"),
    name="Haplotype origin", guide=guide_legend(nrow=1, override.aes=list(color=c(NA,"grey70",NA)))) +
  theme_void() + theme(legend.position="bottom", legend.title=element_text(size=10, face="bold"), legend.text=element_text(size=9))
)
leg_diamond <- cowplot::get_legend(
  ggplot() + geom_point(data=data.frame(x=1,y=1,s="Estimated Haplotype A proportion"),
    aes(x=x,y=y,shape=s), size=2, fill="darkgrey", color="black") +
  scale_shape_manual(values=c("Estimated Haplotype A proportion"=23), name="") +
  theme_void() + theme(legend.position="bottom", legend.text=element_text(size=9))
)
leg_call <- cowplot::get_legend(
  ggplot() + geom_rect(data=data.frame(x=1:3,xe=2:4,y=0,ye=1,
    c=factor(c("-1","0","1"),levels=c("-1","0","1"))),
    aes(xmin=x,xmax=xe,ymin=y,ymax=ye,color=c,linetype=c), fill=NA, linewidth=0.8) +
  scale_color_manual(values=c("-1"="darkgrey","0"="grey50","1"="red"),
    breaks=c("-1","0","1"), labels=c("Not significant","Inconclusive","Significant"),
    name="ASE/ASTU call", guide=guide_legend(nrow=1, override.aes=list(fill=NA,linewidth=1.1))) +
  scale_linetype_manual(values=c("-1"="solid","0"="dashed","1"="solid"),
    breaks=c("-1","0","1"), labels=c("Not significant","Inconclusive","Significant"),
    name="ASE/ASTU call") +
  theme_void() + theme(legend.position="bottom", legend.title=element_text(size=10, face="bold"), legend.text=element_text(size=9))
)
leg_iso <- cowplot::get_legend(
  ggplot() + geom_tile(data=data.frame(x=seq_along(names(ef_tx_pal)),y=1,
    i=factor(names(ef_tx_pal),levels=names(ef_tx_pal))),
    aes(x=x,y=y,fill=i), width=0.5) +
  scale_fill_manual(values=ef_tx_pal, name="Transcript", guide=guide_legend(nrow=2)) +
  theme_void() + theme(legend.position="bottom", legend.title=element_text(size=10, face="bold"), legend.text=element_text(size=9))
)

panel_fg_legend <- cowplot::plot_grid(
  cowplot::plot_grid(leg_hap, leg_call, nrow = 2),
  leg_diamond, leg_iso,
  ncol = 3, rel_widths = c(0.9, 0.25, 1.25)
)

# ============================================================
# Assemble full figure
# ============================================================
cat("Assembling figure...\n")

# Row 1: panels a, b, c (HK), d (LCR ASE genes)
panel_r1 <- ggarrange(panel_a, panel_b, panel_c, panel_d, ncol = 4, align = 'h',
                       widths = c(0.3, 0.35, 0.30, 0.35), labels = c("a","b", "c", "d"))

# Row 2: panel e (tissue spec) + panel h (PFKP genotype)
panel_e_h <- ggarrange(panel_e, panel_h, ncol = 2, widths = c(0.4, 0.6), labels = c("e", "h"))

# Row 3-4: panels f + g + legend
panel_f_noleg <- panel_f + theme(legend.position = "none")
panel_g_noleg <- panel_g + theme(legend.position = "none")
panel_fg <- ggarrange(panel_f_noleg, panel_g_noleg, align = "v", nrow = 2,
                      heights = c(0.7, 1.3), labels = c("f", "g"))
panel_fgleg <- ggarrange(panel_fg, panel_fg_legend, nrow = 2, heights = c(2, 0.4))

figure3 <- ggarrange(
  panel_r1,
  panel_e_h,
  panel_fgleg,
  nrow = 3,
  labels = c("", "", ""),
  heights = c(0.28, 0.32, 0.40)
)

cat("=== Full figure assembled ===\n")
ggsave('figure3.pdf', figure3, width = 18, height = 15)
