suppressPackageStartupMessages({
  library(stringr)
  library(SNPlocs.Hsapiens.dbSNP150.GRCh38)
  library(GenomicRanges)
  library(Matrix)
  library(doParallel)
  library(foreach)
  library(dplyr)
  library(tidyr)
  library(reticulate)
  library(data.table)
  library(ComplexHeatmap)
  library(circlize)
  library(broom)
  library(ggplot2)
  library(forcats)
  library(paletteer)
  library(lme4)
  library(broom.mixed)
  library(ggExtra)
  library(patchwork)
  library(scales)
  library(ggpubr)
  library(grid)
})

options(dplyr.summarise.inform = FALSE)

output_pdf <- file.path(FIG5_DIR, "Figure5.pdf")
dir.create(dirname(output_pdf), recursive = TRUE, showWarnings = FALSE)

#--------------preprocessing--------------------#
#--read in cell type
setwd(file.path(FIG5_DIR, "data/humanbrain/celltype"))
ct_f1 = read.csv("celltype_f1.csv")[, -1]
ct_f2 = read.csv("celltype_f2.csv")[, -1]
ct_f3 = read.csv("celltype_f3.csv")[, -1]
ct_m1 = read.csv("celltype_m1.csv")[, -1]
ct_m2 = read.csv("celltype_m2.csv")[, -1]
ct_m3 = read.csv("celltype_m3.csv")[, -1]
ct_total = rbind(ct_f1, ct_f2, ct_f3, ct_m1, ct_m2, ct_m3)
ct_plot = ct_total %>%
  group_by(Sample, CellType) %>%
  dplyr::summarise(n = n()) %>% ungroup() %>%
  group_by(Sample) %>%
  mutate(sample_n = sum(n), celltype_pct = n / sample_n) %>%
  ungroup()

sample_ids = c("f1", "f2", "f3", "m1", "m2", "m3")
gene_snv_list = list()
event_snv_list = list()
for (i in 1:length(sample_ids)) {
  sample_id = sample_ids[i]
  gene_snv_file_path = paste0(file.path(FIG5_DIR, "data/humanbrain/longallele/"),
                              sample_id, "_v3/gene_snv.csv")
  event_snv_file_path = paste0(file.path(FIG5_DIR, "data/humanbrain/longallele/"),
                               sample_id, "_v3/event_snv_switching.csv")
  gene_snv = read.csv(gene_snv_file_path);print(nrow(gene_snv))
  event_snv = read.csv(event_snv_file_path)
  gene_snv_list[[i]] = gene_snv
  event_snv_list[[i]] = event_snv
}
gene_snv_la = do.call(rbind, gene_snv_list)
event_snv_la = do.call(rbind, event_snv_list)

# ASTU shrinkage fix (commit 9097bdb in src/downstream.py).
# The original es_astu used a k × n_isoforms shrinkage prior which
# over-compresses multi-isoform genes at low per-celltype coverage and
# flipped the Fig-5 vs Fig-7 ASTU × constraint sign relative to the bulk
# analysis. Fix: k × sqrt(n_isoforms). Sidecar CSVs (gene_snv_astu_sqrt.csv,
# one per donor) carry the corrected es_astu_sqrt column. We join and
# overwrite es_astu globally here so every downstream panel (b heatmap,
# c/d constraint regression, etc.) uses the sqrt-shrunk values. Rows
# without a sidecar entry keep the original es_astu via coalesce.
sidecar_list = list()
for (i in seq_along(sample_ids)) {
  sc_path = paste0(file.path(FIG5_DIR, "data/humanbrain/longallele/"),
                   sample_ids[i], "_v3/gene_snv_astu_sqrt.csv")
  sidecar_list[[i]] = read.csv(sc_path)
}
sidecar_astu = do.call(rbind, sidecar_list) %>%
  dplyr::select(Sample, CellType, geneID, es_astu_sqrt)
gene_snv_la = gene_snv_la %>%
  dplyr::left_join(sidecar_astu, by = c("Sample", "CellType", "geneID")) %>%
  dplyr::mutate(es_astu = dplyr::coalesce(es_astu_sqrt, es_astu)) %>%
  dplyr::select(-es_astu_sqrt)
cat("ASTU shrinkage fix applied: ", nrow(sidecar_astu),
    " sidecar rows joined.\n", sep = "")

#--------------external preprocessing----------------#
#autism genes
autism_genes = c("ADNP", "ANK2", "ARID1B", "ASH1L", "ASXL3", "BCL11A", "CACNA1E", "CACNA2D3", "CHD2",
                 "CHD8", "CTNNB1", "DDX3X", "DIP2A", "DNMT3A", "DSCAM", "DYRK1A", "EHMT1", "FOXP1", "GABRB3",
                 "GIGYF1", "GRIN2B", "HNRNPH2", "KDM5B", "KDM6B", "KMT2C", "KMT2E", "MBD5", "MED13L", "MYT1L",
                 "NR3C2", "NRXN1", "PHF2", "POGZ", "PPP2R5D", "PTEN", "PTK7", "RAI1", "SATB2", "SCN1A", "SCN2A",
                 "SETD5", "SHANK2", "SHANK3", "SLC6A1", "SLC9A6", "SPAST", "STXBP1", "SYNGAP1", "TBL1XR1",
                 "TBR1", "TCF4", "TLK2", "TRIP12", "WAC", "WDFY3")

ad_genes = read.csv(file.path(FIG5_DIR, "data/ad_gene_id_map.csv"))$gene_symbol

#---- gwas genes----#
setwd(file.path(FIG5_DIR, "data/gwas"))
gwas_trait = fread("gwas_catalog_trait-mappings_r2025-12-22.tsv", quote = "")
colnames(gwas_trait) = c("trait", "EFO", "EFO_uri", "trait_parent_term", "trait_parent_uri")
df_gwas <- fread("gwas-catalog-download-associations-alt-full.tsv", quote = "") %>%
  mutate(chrom = paste0("chr", CHR_ID), pos = as.numeric(CHR_POS)) %>%
  dplyr::select(chrom, pos, `REPORTED GENE(S)`, MAPPED_GENE, SNP_GENE_IDS, SNPS, CONTEXT,
                `DISEASE/TRAIT`, MAPPED_TRAIT) %>% unique() %>%
  filter(is.na(pos) == FALSE)
colnames(df_gwas) = c("chrom", "pos", "reported_genes", "mapped_gene", "geneIDs",
                      "snps", "contex", "trait", "mapped_trait")
df_gwas = left_join(df_gwas, gwas_trait)
df_gwas = df_gwas %>%
  mutate(gene_all = paste(reported_genes, mapped_gene, sep = ", "),
         gene_mapped = mapped_gene) %>%
  separate_rows(gene_mapped, sep = ", |- ") %>%
  mutate(gene = trimws(gene_mapped)) %>%
  dplyr::select(-gene_mapped, -contains("uri")) %>% unique()

df_gwas_neuro = df_gwas %>% filter(trait_parent_term == "Neurological disorder") %>%
  arrange(gene, chrom, pos)
genenames_neuro = unique(df_gwas_neuro$gene)
genenames_neuro = genenames_neuro[genenames_neuro %in% unique(gene_snv_la$geneName)]
invisible(length(genenames_neuro))

#---- eqtl/sqtl genes----#
setwd(file.path(FIG5_DIR, "data/qtl/eqtl"))
eqtl_df = fread("Brain_Hippocampus.v10.eGenes.txt.gz")
eqtl_neuro = eqtl_df %>%
  filter(qval <= 0.05 & gene_name %in% unique(gene_snv_la$geneName)) %>%
  pull(gene_name) %>% unique()

setwd(file.path(FIG5_DIR, "data/qtl/sqtl"))
sqtl_df = fread("Brain_Hippocampus.v10.sGenes.txt.gz")
sqtl_neuro = sqtl_df %>%
  filter(qval <= 0.05 & gene_name %in% unique(gene_snv_la$geneName)) %>%
  pull(gene_name) %>% unique()

#--------------figures ----------------#
celltype_colors = paletteer_d("MoMAColors::Abbott", 7)
celltype_colors[5] = "#FF9898FF"  # override Progenitor color
sample_colors = paletteer_d("ghibli::PonyoMedium")

#----cell type composition-----#
panel_a = ggplot(ct_plot, aes(x = Sample, y = celltype_pct, fill = CellType)) +
  geom_bar(stat = "identity", width = 0.6, alpha = 0.8) +
  theme_classic() +
  labs(x = "", y = "Cell Type Compositions") +
  scale_fill_manual(values = celltype_colors)

#----genotype dominancy-----#
#--only keep genes with n_reads_phasable >=100 for all samples
geneID_highcov_allsamples = gene_snv_la %>% filter(CellType == "Bulk" & n_reads_phasable >= 100) %>%
  dplyr::select(Sample, geneID, geneName) %>% unique() %>%
  group_by(geneID, geneName) %>% tally() %>% filter(n == 6) %>%
  pull(geneID)

ase_es_df = gene_snv_la %>%
  dplyr::select(Sample, CellType, geneID, geneName, es_ase) %>%
  unique() %>%
  mutate(Sample_CellType = paste0(Sample, "_", CellType)) %>%
  dplyr::select(-Sample, -CellType) %>%
  pivot_wider(names_from = Sample_CellType, values_from = es_ase,
              id_cols = c(geneID, geneName)) %>%
  replace(is.na(.), 0)

astu_es_df = gene_snv_la %>%
  dplyr::select(Sample, CellType, geneID, geneName, es_astu) %>%
  unique() %>%
  mutate(Sample_CellType = paste0(Sample, "_", CellType)) %>%
  dplyr::select(-Sample, -CellType) %>%
  pivot_wider(names_from = Sample_CellType, values_from = es_astu,
              id_cols = c(geneID, geneName)) %>%
  replace(is.na(.), 0)

ase_es_df_var = ase_es_df %>% filter(geneID %in% geneID_highcov_allsamples) %>%
  dplyr::select(-contains("Bulk"))
astu_es_df_var = astu_es_df %>% filter(geneID %in% geneID_highcov_allsamples) %>%
  dplyr::select(-contains("Bulk"))

ase_mat = as.matrix(ase_es_df_var[, -c(1:2)])
ase_mat = (ase_mat - mean(ase_mat)) / sd(ase_mat)
rownames(ase_mat) = ase_es_df_var$geneID

astu_mat = as.matrix(astu_es_df_var[, -c(1:2)])
astu_mat = (astu_mat - mean(astu_mat)) / sd(astu_mat)
rownames(astu_mat) = astu_es_df_var$geneID

var_genes_ase <- apply(ase_mat, 1, var)
names(var_genes_ase) = ase_es_df_var$geneID
var_genes_astu <- apply(astu_mat, 1, var)
names(var_genes_astu) = astu_es_df_var$geneID

top1000_ase = names(sort(var_genes_ase, decreasing = TRUE))[1:1000]
top1000_astu = names(sort(var_genes_astu, decreasing = TRUE))[1:1000]

col_anno_df = data.frame(Donor = str_split_i(colnames(ase_es_df_var[, -c(1:2)]), "_", 1),
                         Celltype1 = str_split_i(colnames(ase_es_df_var[, -c(1:2)]), "_", 2),
                         Celltype2 = str_split_i(colnames(ase_es_df_var[, -c(1:2)]), "_", 3))

column_ha = HeatmapAnnotation(df = col_anno_df, simple_anno_size = unit(0.3, "cm"),
                              show_legend = FALSE, annotation_name_side = "left",
                              annotation_name_gp = gpar(fontsize = 8),
                              col = list(Donor = c("f1" = sample_colors[1], "f2" = sample_colors[2],
                                                   "f3" = sample_colors[3], "m1" = sample_colors[4],
                                                   "m2" = sample_colors[6], "m3" = sample_colors[7]),
                                         Celltype1 = c("Glia" = "#BB2816FF",
                                                       "Neuron" = "#897A40FF", "Supportive" = "#086959FF"),
                                         Celltype2 = c("Astro" = celltype_colors[1],
                                                       "Oligo" = celltype_colors[2],
                                                       "ExciteNeuron" = celltype_colors[3],
                                                       "InhibNeuron" = celltype_colors[4],
                                                       "Progenitor" = celltype_colors[5],
                                                       "Immune" = celltype_colors[6],
                                                       "Vasc" = celltype_colors[7])))
col_fun_ase = colorRamp2(c(-2, -1, 0, 1, 2),
                         paletteer_d("khroma::BuRd")[c(1, 3, 5, 7, 9)])
col_fun_astu = colorRamp2(c(-2, -1, 0, 1, 2),
                          paletteer_d("khroma::BuRd")[c(1, 3, 5, 7, 9)])

ht1 = Heatmap(name = "ASE", ase_mat[top1000_ase, ],
              column_title = "ASE Effect Size",
              show_row_names = FALSE, show_row_dend = FALSE,
              column_names_gp = gpar(fontsize = 8),
              top_annotation = column_ha,
              col = col_fun_ase, show_heatmap_legend = FALSE)
ht2 = Heatmap(name = "ASTU", astu_mat[top1000_astu, ],
              column_title = "ASTU Effect Size",
              show_row_names = FALSE, show_row_dend = FALSE,
              column_names_gp = gpar(fontsize = 8),
              top_annotation = column_ha,
              col = col_fun_astu, show_heatmap_legend = FALSE)
ht_list = ht1 + ht2

lgd_es <- Legend(title = "Effect Size", col_fun = col_fun_ase, labels_gp = gpar(fontsize = 8))
lgd_donor <- Legend(title = "Donor", labels = c("f1", "f2", "f3", "m1", "m2", "m3"),
                    labels_gp = gpar(fontsize = 8),
                    legend_gp = gpar(fill = sample_colors[-5]))

lgd_ct1 <- Legend(title = "Celltype1", labels = c("Glia", "Neuron", "Supportive"),
                  labels_gp = gpar(fontsize = 8),
                  legend_gp = gpar(fill = c("#BB2816FF", "#897A40FF", "#086959FF")))

lgd_ct2 <- Legend(title = "Celltype2", labels_gp = gpar(fontsize = 8),
                  labels = c("Astro", "Oligo", "ExciteNeuron", "InhibNeuron", "Progenitor", "Immune", "Vasc"),
                  legend_gp = gpar(fill = celltype_colors))
lgd_all <- packLegend(lgd_es, lgd_donor, lgd_ct1, lgd_ct2, direction = "vertical")

#1.4--panel c,d: GeneBayes s_het regression (PRIMARY metric)---#
# Universe policy (main vs sup, star directive 2026-04-17):
#   - MAIN Figure 5 Panel c (here): gene universe = brain phasability filter
#     ∩ GeneBayes s_het coverage. Keeps all short/novel genes that the
#     LOEUF or Przeworski tables happen to miss. Use this universe for
#     the PRIMARY coefficients reported in main text.
#   - SUP robustness (research/brain_constraint_allelic/panel_c_constraint_regression/,
#     Table S6 in supplementary_material.tex): gene universe = LOEUF ∩
#     GeneBayes ∩ Przeworski (3-metric intersection). Shared N across
#     metrics so the 3 sets of coefficients are apples-to-apples comparable.
# Direction + sign of all ASE/ASTU/diff coefficients are preserved across
# the two universes (verified by research/brain_constraint_allelic/
# panel_c_constraint_regression/panel_cd_shet_primary_refit.R); the
# main-figure fit gains ~1.2 k genes
# vs the intersection.
#
# Committee (2026-04-16) previously asked for LOEUF -> GeneBayes s_het as
# primary metric; 2026-04-17 ruling extends that to also drop the LOEUF +
# Przeworski complete-case filter in the main figure.
#
# Orientation: log10(post_mean) is used as-is (higher = more constrained).
# Expected signs: ASE coefficient NEGATIVE, ASTU coefficient POSITIVE.
shet_gb = fread(file.path(FIG5_DIR, "data/shet/genebayes_shet.tsv")) %>%
  dplyr::select(ensg, post_mean) %>%
  dplyr::filter(!is.na(post_mean) & post_mean > 0) %>%
  dplyr::mutate(log10_shet_gb = log10(post_mean)) %>%
  dplyr::select(ensg, log10_shet_gb) %>%
  as.data.frame()

# All genes — no GWAS/eQTL/sQTL exclusion (Option A).
# The constraint effect we estimate is the total effect of selection on allelic
# imbalance (direct + indirect via eQTL status); that is the estimand for the
# question "does purifying selection shape allelic regulation?"
results_summary_neuro = gene_snv_la %>%
  dplyr::select(Sample, CellType, geneID, geneName, n_reads, n_reads_phasable,
                es_ase, es_astu) %>% distinct() %>%
  left_join(shet_gb, by = c("geneID" = "ensg")) %>%
  filter(CellType != "Bulk") %>%
  mutate(n_reads_1000 = n_reads / 1000,
         ct = ifelse(str_detect(CellType, "Glia|Neuron"), "Neuron", "Supportive"))

# mf_main = main-figure modeling frame (s_het-only universe).
# IMPORTANT: z-score es_ase / es_astu AFTER filtering to the s_het universe
# so mixed-model coefficients and any quintile / residual plots share the
# same (subset) mean/SD. Using a wider pre-filter mean/SD would uniformly
# shift quintile means relative to the regression slope.
mf_main = results_summary_neuro %>%
  dplyr::select(Sample, CellType, geneID, geneName, es_ase, es_astu,
                ct, n_reads_1000, log10_shet_gb) %>%
  # s_het-only universe: keep every observation whose gene has a
  # GeneBayes s_het posterior + complete covariates. Short/novel genes
  # dropped by LOEUF or Przeworski remain in this universe.
  filter(complete.cases(.)) %>%
  mutate(Sample = droplevels(factor(Sample)),
         ct = droplevels(factor(ct)),
         # z-score on the s_het-only universe
         es_ase_z         = as.numeric(scale(es_ase)),
         es_astu_z        = as.numeric(scale(es_astu)),
         # z-score s_het so coefficient is "per +1 SD of constraint"
         log10_shet_gb_z  = as.numeric(scale(log10_shet_gb)),
         # Pointwise difference for the ASE-ASTU two-layer model.
         # Fitting a mixed model with diff_z as the outcome estimates the
         # s_het effect on (ASE - ASTU) directly, with a smaller SE than
         # post-hoc (β_ASE − β_ASTU) because it accounts for residual
         # correlation between ASE and ASTU within the same gene × cell type.
         diff_z           = es_ase_z - es_astu_z)

# Keep df_shet alias so downstream panel d / quintile code below (which
# references df_shet) does not need renaming.
df_shet = mf_main

cat("Panel c/d (main, s_het-only universe): N obs =", nrow(mf_main),
    ", N genes =", n_distinct(mf_main$geneName), "\n")

# Mixed-effect models. Quadratic expression term captures non-linear saturation
# of effect size at high coverage; leaving it out re-introduces residual
# confounding in the most-constrained quintile.
df_shet$n_reads_1000_sq = df_shet$n_reads_1000^2

mod_ase  = lmer(es_ase_z  ~ ct + n_reads_1000 + n_reads_1000_sq + log10_shet_gb_z + (1 | Sample),
                data = df_shet, REML = TRUE, na.action = na.fail)
mod_astu = lmer(es_astu_z ~ ct + n_reads_1000 + n_reads_1000_sq + log10_shet_gb_z + (1 | Sample),
                data = df_shet, REML = TRUE, na.action = na.fail)
mod_diff = lmer(diff_z    ~ ct + n_reads_1000 + n_reads_1000_sq + log10_shet_gb_z + (1 | Sample),
                data = df_shet, REML = TRUE, na.action = na.fail)

# Partial residuals for panel d: take residuals from the FULL model (with
# s_het) and add back the s_het fixed-effect contribution β × s_het_z. This
# is the classical added-variable / partial-regression construction:
# the resulting quantity, when binned by s_het, has quintile means equal to
# β × mean(s_het_z per quintile) + mean(noise), so the bars faithfully
# visualize the mixed-model slope after removing ct + expression + sample
# confounds. Residuals from a null (no-s_het) model retain residual
# nonlinearity in the covariates and produce visually noisy quintile bars.
df_shet$es_ase_resid  = as.numeric(residuals(mod_ase))  +
                         lme4::fixef(mod_ase)["log10_shet_gb_z"]  * df_shet$log10_shet_gb_z
df_shet$es_astu_resid = as.numeric(residuals(mod_astu)) +
                         lme4::fixef(mod_astu)["log10_shet_gb_z"] * df_shet$log10_shet_gb_z

tidy_ase  <- broom.mixed::tidy(mod_ase,  effects = "fixed", conf.int = TRUE) %>%
  filter(!str_detect(term, "Intercept")) %>%
  mutate(lrt_term = case_when(term == "ctSupportive" ~ "ct", TRUE ~ term))
tidy_astu <- broom.mixed::tidy(mod_astu, effects = "fixed", conf.int = TRUE) %>%
  filter(!str_detect(term, "Intercept")) %>%
  mutate(lrt_term = case_when(term == "ctSupportive" ~ "ct", TRUE ~ term))
tidy_diff <- broom.mixed::tidy(mod_diff, effects = "fixed", conf.int = TRUE) %>%
  filter(!str_detect(term, "Intercept")) %>%
  mutate(lrt_term = case_when(term == "ctSupportive" ~ "ct", TRUE ~ term))

lrt_pvals <- function(full_model) {
  full_ml <- update(full_model, REML = FALSE)
  drop1(full_ml, test = "Chisq") %>%
    as.data.frame() %>%
    tibble::rownames_to_column("lrt_term") %>%
    dplyr::filter(lrt_term != "<none>") %>%
    dplyr::transmute(
      lrt_term = as.character(lrt_term),
      lrt_p = `Pr(Chi)`
    )
}

tidy_ase  <- left_join(tidy_ase,  lrt_pvals(mod_ase),  by = "lrt_term"); tidy_ase$model  <- "ASE"
tidy_astu <- left_join(tidy_astu, lrt_pvals(mod_astu), by = "lrt_term"); tidy_astu$model <- "ASTU"
tidy_diff <- left_join(tidy_diff, lrt_pvals(mod_diff), by = "lrt_term"); tidy_diff$model <- "ASE − ASTU"

cat("\n=== ASE Mixed Model (GeneBayes s_het): LRT Results ===\n")
print(tidy_ase  %>% dplyr::select(term, estimate, conf.low, conf.high, lrt_p) %>%
        as.data.frame(), row.names = FALSE)
cat("\n=== ASTU Mixed Model (GeneBayes s_het): LRT Results ===\n")
print(tidy_astu %>% dplyr::select(term, estimate, conf.low, conf.high, lrt_p) %>%
        as.data.frame(), row.names = FALSE)
cat("\n=== ASE − ASTU Diff Model (GeneBayes s_het): LRT Results ===\n")
print(tidy_diff %>% dplyr::select(term, estimate, conf.low, conf.high, lrt_p) %>%
        as.data.frame(), row.names = FALSE)

# Panel c: 3-row forest plot — s_het coefficient for three outcomes.
# Per 2026-04-18 layout: rare-variant density per kb
# joins ASE and ASTU as the third parallel readout of constraint on
# gene regulation. Rare-burden coefficient sourced from
# research/brain_constraint_allelic/panel_e_rare_variant_prep/
# subB1_burden_coefs.csv (rare-only NB regression, rate-ratio scale).
# ASE + ASTU coefficients from the mixed models above (z-scored SD).
# Scale caveat: ASE/ASTU rows are z-scored effect sizes (LMM), rare
# burden row is log rate ratio (NB). Figure caption must disclose the
# mixed x-axis units. Per 2026-04-17 manuscript policy, ASE and ASTU
# are independent readouts (non-comparable scales), so no cross-row
# magnitude interpretation is drawn — rows are co-plotted for parallel
# direction-of-effect reading.
rare_burden_csv = file.path(FIG5_DIR, "data/subB1_burden_coefs.csv")
rare_burden_row = read.csv(rare_burden_csv) %>%
  dplyr::filter(model == "rare-only" & term == "s_het_z") %>%
  dplyr::transmute(
    term       = "log10_shet_gb_z",
    estimate   = estimate,
    conf.low   = conf.low,
    conf.high  = conf.high,
    lrt_p      = p_wald,
    model      = "Rare variant\ndensity"
  )

results_forest_shet = bind_rows(
    tidy_ase  %>% dplyr::filter(term == "log10_shet_gb_z") %>%
      dplyr::select(term, estimate, conf.low, conf.high, lrt_p, model),
    tidy_astu %>% dplyr::filter(term == "log10_shet_gb_z") %>%
      dplyr::select(term, estimate, conf.low, conf.high, lrt_p, model),
    rare_burden_row
  ) %>%
  mutate(sig_star = case_when(
           lrt_p < 0.001 ~ "***",
           lrt_p < 0.01  ~ "**",
           lrt_p < 0.05  ~ "*",
           TRUE          ~ ""
         ),
         model = factor(model,
           levels = c("Rare variant\ndensity", "ASTU", "ASE")))

# Single neutral colour for all three rows. Row identity is carried by
# the y-axis label; each row's position + whisker span communicate that
# outcome's constraint effect independently. Mixed x-axis scales
# (LMM z-SD for ASE/ASTU vs NB log-rate-ratio for rare burden) are
# disclosed in the figure caption.
p_forest = ggplot(results_forest_shet,
                  aes(x = estimate, y = model,
                      xmin = conf.low, xmax = conf.high)) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_errorbar(width = 0.12, linewidth = 0.8, colour = "grey25") +
  geom_point(size = 2, colour = "grey25") +
  geom_text(aes(label = sig_star), vjust = -0.8, hjust = 0.5, size = 3.5,
            colour = "grey25", show.legend = FALSE) +
  labs(x = expression(paste("Effect size of ", italic(s[het]))), y = "",
       title = "Allelic regulation of constrained genes") +
  theme_bw() +
  theme(legend.position = "n",
        panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold", size = 10))

# --- Residualised s_het quintile bars (moved to Supplementary) ---
# The quintile bar plot of residualised es_ase / es_astu across s_het
# quintiles lived here as Panel d in earlier drafts. It is being moved to
# a Supplementary multi-metric quintile figure (GeneBayes + LOEUF +
# Przeworski side-by-side). Standalone script lives in
# research/brain_constraint_allelic/sanity_checks/panel_cd_shet_sanity_checks.R
# (sanity3_magnitude).

# Panel d: rare-vs-common |es| violin on single-SNV (gene × donor)
# Bulk pairs. Tests the Glassberg / Mohammadi prediction that rare
# variants carry larger allelic effects than common variants. ASE and
# ASTU shown side-by-side with a single shared y axis. Sidecar sqrt
# es_astu has already been applied to gene_snv_la at the top of this
# script.
#
# Universe: single-SNV gene×donor pairs (each such pair's gene-level
# EM effect size is cleanly attributable to one variant). gnomAD v4.1
# MAF classifies rare (max AF < 0.01, or absent from gnomAD) vs common.
BRAIN_BASE_D   <- file.path(FIG5_DIR, "data/humanbrain/longallele")
GNOMAD_TSV_D   <- file.path(FIG5_DIR, "data/brain_snv_gnomad_annotated.tsv")

snv_d <- rbindlist(lapply(sample_ids, function(d) {
  df <- fread(file.path(BRAIN_BASE_D, paste0(d, "_v3"), "snv_hap_map.csv"))
  df[, donor := d]
  df
}), fill = TRUE)
per_gd_d <- snv_d[, .(n_snv_in_gene = .N), by = .(donor, geneID)]
snv_d <- snv_d[per_gd_d, on = c("donor", "geneID")]
single_d <- snv_d[n_snv_in_gene == 1]

gnomad_d <- fread(GNOMAD_TSV_D, colClasses = c(chrom = "character"))
gnomad_d[, gnomADg_AF := suppressWarnings(as.numeric(gnomADg_AF))]
gnomad_d[, gnomADe_AF := suppressWarnings(as.numeric(gnomADe_AF))]
gnomad_d[, max_AF := pmax(gnomADg_AF, gnomADe_AF, na.rm = TRUE)]
gnomad_d[is.infinite(max_AF), max_AF := NA_real_]

single_d[, pos1 := pos + 1L]
single_maf <- merge(
  single_d[, .(donor, geneID, geneName, chrom, pos, ref, alt, pos1)],
  gnomad_d[, .(chrom, pos, ref, alt, max_AF)],
  by.x = c("chrom", "pos1", "ref", "alt"),
  by.y = c("chrom", "pos",  "ref", "alt"),
  all.x = TRUE
)
single_maf[, is_rare := is.na(max_AF) | max_AF < 0.01]

# Pull Bulk es_ase / es_astu from gene_snv_la (sqrt sidecar already applied).
gs_bulk <- as.data.table(gene_snv_la)[
  CellType == "Bulk", .(donor = Sample, geneID, es_ase, es_astu)
] |> unique()

rare_common <- merge(single_maf, gs_bulk,
                     by = c("donor", "geneID"), all.x = TRUE)
rare_common <- rare_common[!is.na(es_ase) & !is.na(es_astu)]
rare_common[, abs_es_ase  := abs(es_ase)]
rare_common[, abs_es_astu := abs(es_astu)]

cat(sprintf("Panel d single-SNV (gene, donor) pairs: %s (rare: %s, common: %s)\n",
            format(nrow(rare_common), big.mark = ","),
            format(sum(rare_common$is_rare),  big.mark = ","),
            format(sum(!rare_common$is_rare), big.mark = ",")))

violin_df <- rbind(
  data.table(maf_class = ifelse(rare_common$is_rare, "rare", "common"),
             outcome = "ASE",  value = rare_common$abs_es_ase),
  data.table(maf_class = ifelse(rare_common$is_rare, "rare", "common"),
             outcome = "ASTU", value = rare_common$abs_es_astu)
)
violin_df$maf_class <- factor(violin_df$maf_class, levels = c("common","rare"))
violin_df$outcome   <- factor(violin_df$outcome,   levels = c("ASE","ASTU"))

n_labels_d <- violin_df[, .(n = .N), by = .(outcome, maf_class)]
n_labels_d[, label := paste0("n = ", format(n, big.mark = ","))]
y_cap_data_d <- as.numeric(quantile(violin_df$value, 0.97, na.rm = TRUE))
y_cap_plot_d <- y_cap_data_d * 1.18
n_labels_d[, y := y_cap_data_d * 1.08]

p_violin <- ggplot(violin_df, aes(x = maf_class, y = value, fill = maf_class)) +
  geom_violin(alpha = 0.7, trim = TRUE, scale = "area", linewidth = 0.3,
              colour = "grey25") +
  geom_boxplot(width = 0.12, outlier.shape = NA, alpha = 0.9,
               colour = "grey25", linewidth = 0.3) +
  geom_text(data = n_labels_d,
            aes(x = maf_class, y = y, label = label),
            inherit.aes = FALSE, size = 2.7, colour = "grey25",
            nudge_x = 0.08, hjust = 0) +
  facet_grid(. ~ outcome) +
  scale_x_discrete(labels = c(common = "common SNVs", rare = "rare SNVs"),
                   expand = expansion(add = c(0.5, 0.5))) +
  scale_fill_manual(values = c(common = "#9dbfd1", rare = "#d48b8b"),
                    guide = "none") +
  coord_cartesian(ylim = c(0, y_cap_plot_d)) +
  labs(x = NULL, y = "Absolute effect size",
       title = "Allelic effect size by SNV") +
  theme_bw(base_size = 10) +
  theme(strip.background = element_rect(fill = "grey92", colour = NA),
        strip.text       = element_text(face = "bold", size = 10),
        plot.title       = element_text(face = "bold", size = 10),
        panel.grid.minor = element_blank())

panel_cd = ggarrange(p_forest, p_violin, widths = c(0.40, 0.60),
                     labels = c('c', 'd'))
panel_acd = ggarrange(panel_a, panel_cd, ncol = 2, widths = c(0.33, 0.57), labels = c("a", ""))
ht_grob = grid.grabExpr(
  draw(ht_list, ht_gap = unit(2, "cm"), heatmap_legend_list = lgd_all,
       heatmap_legend_side = "right", newpage = FALSE)
)

pdf(output_pdf, width = 14, height = 12, onefile = TRUE)
suppressMessages({
  grid.newpage()
  pushViewport(viewport(layout = grid.layout(2, 1, heights = unit(c(0.24, 0.76), "npc"))))

  print(panel_acd, vp = viewport(layout.pos.row = 1, layout.pos.col = 1))

  pushViewport(viewport(layout.pos.row = 2, layout.pos.col = 1))
  grid.draw(ht_grob)
  grid.text("b", x = unit(0.01, "npc"), y = unit(0.98, "npc"),
            just = c("left", "top"), gp = gpar(fontsize = 16, fontface = "bold"))
  popViewport()

  popViewport()
})
invisible(dev.off())
