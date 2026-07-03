# ============================================================
# Figure 3 Setup: shared data loading and configuration
# Sourced by figure3.R — do not run standalone
# ============================================================
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(data.table)
  library(ggplot2)
  library(ggpubr)
  library(scales)
  library(viridis)
  library(ggforce)
  library(ggnewscale)
})
setwd(".")

# ============================================================
# Configuration
# ============================================================
cfg <- list(
  gtex_base   = path.expand("data/gtex"),
  truth_dir   = path.expand("data/gtex/genotype/pileup_truth"),
  gtf_path    = path.expand("data/gtex/GTEX-T5JC/SCOTCH_updated_annotation.gtf.gz"),
  lorals_csv  = path.expand("data/gtex/lorals_results.csv"),
  phas_dir    = path.expand("data/gtex/genotype/phasability_lookup"),
  genotype_path = path.expand("data/gtex/genotype/wgs/genotypes_final_wgs.csv"),
  min_depth   = 20,
  min_lcr_dp  = 20,
  min_lcr_alt = 10
)

tissue_map <- data.frame(
  dir_name    = c("brainCaudate","brainPt","heartLV","lung","adipose","heartAA","muscle","brainCerebHemi","liver"),
  tissue_long = c("Brain-Caudatebasalganglia","Brain-Putamenbasalganglia","Heart-LeftVentricle",
                   "Lung","Adipose-Subcutaneous","Heart-AtrialAppendage","Muscle-Skeletal",
                   "Brain-CerebellarHemisphere","Liver"),
  tissue_disp = c("Brain-Caudate","Brain-Putamen","Heart-LV","Lung","Adipose-SC",
                   "Heart-AA","Muscle","Brain-CH","Liver"),
  stringsAsFactors = FALSE
)

# Also keep the named vector form (used by old figure3 code)
tissue_dir_map <- setNames(tissue_map$tissue_disp, tissue_map$dir_name)

method_order  <- c("LA-g", "LA+clf", "longcallR")
method_labels <- c("LA-g" = "LongAllele\n(genotyped)", "LA+clf" = "LongAllele", "longcallR" = "longcallR")
method_colors <- c("LA-g" = "#D3BA68FF", "LA+clf" = "#D5695DFF", "longcallR" = "#5D8CA8FF")

tissue_raw_map <- c(
  "Brain-Caudatebasalganglia" = "Brain-Caudate", "Brain-Putamenbasalganglia" = "Brain-Putamen",
  "Heart-LeftVentricle" = "Heart-LV", "Lung" = "Lung",
  "Adipose-Subcutaneous" = "Adipose-SC", "Heart-AtrialAppendage" = "Heart-AA",
  "Muscle-Skeletal" = "Muscle", "Brain-CerebellarHemisphere" = "Brain-CH", "Liver" = "Liver"
)

# ============================================================
# Helpers
# ============================================================
read_drop_index <- function(path) {
  df <- read.csv(path, check.names = FALSE)
  if (ncol(df) > 1 && (names(df)[1] %in% c("", "X", "...1"))) df <- df[, -1, drop = FALSE]
  df
}

# ============================================================
# 1. GTF exonic intervals (ENST only) — for benchmark filtering
# ============================================================
cat("Building GTF exonic intervals...\n")
gtf_raw <- fread(cmd = paste("gzip -dc", shQuote(cfg$gtf_path)),
                 sep = "\t", header = FALSE, quote = "",
                 col.names = c("seqname","source","feature","start","end","score","strand","frame","attribute"))
gtf_exons <- gtf_raw[feature == "exon" & grepl('transcript_id "ENST', attribute)]
gtf_exons[, gene_id := sub('.*gene_id "([^"]+)".*', '\\1', attribute)]
gtf_exons[, `:=`(start0 = as.integer(start) - 1L, end0 = as.integer(end))]

gene_intervals <- gtf_exons[, .(chrom = seqname, start0, end0, gene_id)]
setkey(gene_intervals, chrom, start0)

merge_intervals_fn <- function(dt) {
  dt <- dt[order(start0)]
  if (nrow(dt) == 0) return(data.table(start0 = integer(0), end0 = integer(0)))
  cs <- dt$start0[1]; ce <- dt$end0[1]; out_s <- integer(); out_e <- integer()
  if (nrow(dt) > 1) {
    for (i in 2:nrow(dt)) {
      if (dt$start0[i] <= ce) { ce <- max(ce, dt$end0[i])
      } else { out_s <- c(out_s, cs); out_e <- c(out_e, ce); cs <- dt$start0[i]; ce <- dt$end0[i] }
    }
  }
  out_s <- c(out_s, cs); out_e <- c(out_e, ce)
  data.table(start0 = out_s, end0 = out_e)
}
merged_by_chrom <- gene_intervals[, merge_intervals_fn(.SD), by = chrom]
setkey(merged_by_chrom, chrom, start0)

is_exonic <- function(chroms, positions) {
  result <- logical(length(chroms))
  for (ch in unique(chroms)) {
    idx <- which(chroms == ch)
    iv <- merged_by_chrom[chrom == ch]
    if (nrow(iv) == 0) next
    ins <- findInterval(positions[idx], iv$start0)
    valid <- ins > 0
    result[idx[valid]] <- positions[idx[valid]] < iv$end0[ins[valid]]
  }
  result
}

pos_to_gene <- function(chroms, positions) {
  genes <- rep(NA_character_, length(chroms))
  for (ch in unique(chroms)) {
    idx <- which(chroms == ch)
    iv <- gene_intervals[chrom == ch]
    if (nrow(iv) == 0) next
    ins <- findInterval(positions[idx], iv$start0)
    for (j in seq_along(idx)) {
      ii <- ins[j]
      for (k in max(1, ii-1):min(nrow(iv), ii+1)) {
        if (iv$start0[k] <= positions[idx[j]] && positions[idx[j]] < iv$end0[k]) {
          genes[idx[j]] <- iv$gene_id[k]; break
        }
      }
    }
  }
  genes
}
cat(sprintf("  %d merged exonic intervals\n", nrow(merged_by_chrom)))

# ============================================================
# 2. Load gene_snv.csv from genotype/ (all sample-tissues)
# ============================================================
load_gene_snv <- function(base_dir, subdir = "genotype") {
  donors <- list.dirs(base_dir, recursive = FALSE, full.names = TRUE)
  frames <- list()
  for (donor_dir in donors) {
    donor_id <- gsub("GTEX-", "", basename(donor_dir))
    tissue_dirs <- list.dirs(donor_dir, recursive = FALSE, full.names = TRUE)
    for (td in tissue_dirs) {
      tissue_name <- basename(td)
      if (!tissue_name %in% names(tissue_dir_map)) next
      csv_path <- file.path(td, subdir, "gene_snv.csv")
      if (!file.exists(csv_path)) next
      df <- fread(csv_path, data.table = FALSE)
      df$sample <- donor_id
      df$tissue <- tissue_name
      df$tissue_rename <- tissue_dir_map[tissue_name]
      df$sample_tissue <- paste0(donor_id, "-", df$tissue_rename)
      frames[[length(frames) + 1]] <- df
    }
  }
  bind_rows(frames)
}

cat("Loading gene_snv (genotype)...\n")
gene_snv_new <- load_gene_snv(cfg$gtex_base, subdir = "genotype") %>% filter(!is.na(n_reads))
cat(sprintf("  %d rows, %d genes, %d sample-tissues\n",
            nrow(gene_snv_new), n_distinct(gene_snv_new$geneID), n_distinct(gene_snv_new$sample_tissue)))

# Derive gene-level summary (Bulk)
gene_level_new <- gene_snv_new %>%
  filter(CellType == "Bulk") %>%
  group_by(geneID, geneName, sample, tissue_rename, sample_tissue) %>%
  dplyr::summarise(
    n_reads = dplyr::first(n_reads), n_reads_phasable = dplyr::first(n_reads_phasable),
    alpha_hat = dplyr::first(gene_alpha_hat), alpha_hat_low = dplyr::first(gene_alpha_hat_low),
    alpha_hat_high = dplyr::first(gene_alpha_hat_high), major_hap = dplyr::first(gene_major_hap),
    p_value_gene_adj = dplyr::first(gene_p_value_adj),
    ase_longallele = dplyr::first(ASE_call), astu_longallele = dplyr::first(ASTU_call),
    es_ase = dplyr::first(es_ase), es_astu = dplyr::first(es_astu),
    .groups = "drop"
  ) %>% ungroup()

# ============================================================
# 3. Load LORALS
# ============================================================
cat("Loading LORALS...\n")
lorals <- fread(cfg$lorals_csv)
lorals_data <- lorals[!is.na(ase_lorals)]

# ============================================================
# 4. Load ASE calls: LA-g (from gene_level_new), LA+clf, longcallR
# ============================================================
cat("Loading ASE calls...\n")
donors <- list.dirs(cfg$gtex_base, recursive = FALSE, full.names = FALSE)
donors <- donors[grepl("^GTEX-", donors)]

# LA-g: derive from gene_level_new (already loaded)
lag_ase <- gene_level_new %>%
  transmute(geneID, geneName, sample, tissue_rename,
            ase_call = as.integer(ase_longallele)) %>%
  distinct(geneID, sample, tissue_rename, .keep_all = TRUE) %>%
  as.data.table()

# LA+clf: load from hard05_clfinit_v2 summary_statistics
load_la_ase_from_ss <- function(subdir) {
  frames <- list()
  for (donor_full in sort(donors)) {
    donor <- sub("GTEX-", "", donor_full)
    for (td in sort(list.dirs(file.path(cfg$gtex_base, donor_full), recursive=FALSE, full.names=FALSE))) {
      tm <- tissue_map[tissue_map$dir_name == td, ]
      if (nrow(tm) == 0) next
      csv <- file.path(cfg$gtex_base, donor_full, td, subdir, "summary_statistics.csv")
      if (!file.exists(csv)) next
      df <- fread(csv)
      if (!"geneID" %in% names(df)) next
      if ("CellType" %in% names(df)) df <- df[CellType == "Bulk"]
      df <- df[!is.na(n_reads)]
      df[, ase_call := fcase(
        !is.na(p_value_gene_adj) & p_value_gene_adj <= 0.05 & alpha_hat_high < 0.5, 1L,
        !is.na(p_value_gene_adj) & p_value_gene_adj > 0.05, -1L, default = 0L)]
      df[, `:=`(sample = donor, tissue_rename = tm$tissue_disp)]
      frames[[length(frames)+1]] <- df[, .(geneID, sample, tissue_rename, ase_call)]
    }
  }
  unique(rbindlist(frames), by = c("geneID","sample","tissue_rename"))
}

laclf_ase <- load_la_ase_from_ss("hard05_clfinit_v2")

# longcallR ASE
load_lcr_ase <- function() {
  frames <- list()
  for (donor_full in sort(donors)) {
    donor <- sub("GTEX-", "", donor_full)
    for (td in sort(list.dirs(file.path(cfg$gtex_base, donor_full), recursive=FALSE, full.names=FALSE))) {
      tm <- tissue_map[tissue_map$dir_name == td, ]
      if (nrow(tm) == 0) next
      tsv <- file.path(cfg$gtex_base, donor_full, td, "longcallr", "lcr.ase.tsv")
      if (!file.exists(tsv)) next
      df <- fread(tsv); setnames(df, names(df)[1], "Gene_name")
      if (nrow(df) == 0) next
      df[, ase_call := fifelse(P_value <= 0.05, 1L, -1L)]
      df[, `:=`(sample = donor, tissue_rename = tm$tissue_disp)]
      frames[[length(frames)+1]] <- df[, .(Gene_name, sample, tissue_rename, ase_call)]
    }
  }
  rbindlist(frames)
}
lcr_ase <- load_lcr_ase()

# ============================================================
# 5. Phasability lookup
# ============================================================
cat("Loading phasability lookup...\n")
phas_files <- list.files(cfg$phas_dir, pattern = "phasability_.*\\.csv$", full.names = TRUE)
phas_all <- rbindlist(lapply(phas_files, fread))
phas_all[, phas_frac_ex := n_reads_phasable_exonic / pmax(n_reads_gene, 1)]
phas_all[, c("sample_raw", "tissue_raw") := tstrsplit(sample_tissue, "_", fixed = TRUE, keep = 1:2)]
phas_all[, sample := sub("GTEX-", "", sample_raw)]
phas_all[, tissue_rename := tissue_raw_map[tissue_raw]]

# ============================================================
# 6. Benchmark helpers (for panel a)
# ============================================================
load_truth <- function(donor, tissue_long) {
  path <- file.path(cfg$truth_dir, paste0("pileup_truth_GTEX-", donor, "_", tissue_long, ".tsv"))
  if (!file.exists(path)) return(NULL)
  df <- fread(path)[depth >= cfg$min_depth]
  list(snvs = paste(df$chrom, df$pos, sep = ":"), genes = unique(na.omit(df$geneID)))
}

load_la_called <- function(donor, tissue_dir, subdir) {
  path <- file.path(cfg$gtex_base, paste0("GTEX-", donor), tissue_dir, subdir, "snv_hap_map.csv")
  if (!file.exists(path)) return(NULL)
  df <- fread(path)
  h_A <- pmax(pmin(df$h_A, 1 - 1e-15), 1e-15)
  entropy <- ifelse(df$h_A <= 0 | df$h_A >= 1, 0,
                    -(h_A * log2(h_A) + (1 - h_A) * log2(1 - h_A)))
  hat_Z_revised <- round(df$h_m * (1 - entropy), 2)
  called <- df[hat_Z_revised >= 0.5]
  ex <- is_exonic(called$chrom, called$pos)
  called <- called[ex]
  list(snvs = paste(called$chrom, called$pos, sep = ":"), genes = unique(na.omit(called$geneID)))
}

load_lcr_called <- function(donor, tissue_dir) {
  path <- file.path(cfg$gtex_base, paste0("GTEX-", donor), tissue_dir, "longcallr", "lcr.vcf")
  if (!file.exists(path)) return(NULL)
  lines <- readLines(path, warn = FALSE)
  lines <- lines[!startsWith(lines, "#")]
  if (length(lines) == 0) return(NULL)
  chroms <- character(length(lines)); positions <- integer(length(lines)); keep <- logical(length(lines))
  for (i in seq_along(lines)) {
    fields <- strsplit(lines[i], "\t", fixed = TRUE)[[1]]
    if (length(fields) < 10 || fields[7] != "PASS" || nchar(fields[4]) != 1 || nchar(fields[5]) != 1) next
    fmt <- strsplit(fields[9], ":", fixed = TRUE)[[1]]
    samp <- strsplit(fields[10], ":", fixed = TRUE)[[1]]
    gt_i <- match("GT", fmt); if (is.na(gt_i)) next
    if (!samp[gt_i] %in% c("0/1","1/0","0|1","1|0")) next
    dp_i <- match("DP", fmt); af_i <- match("AF", fmt)
    if (is.na(dp_i) || is.na(af_i)) next
    dp <- as.integer(samp[dp_i]); if (dp < cfg$min_lcr_dp) next
    if (round(dp * as.numeric(samp[af_i])) < cfg$min_lcr_alt) next
    chroms[i] <- fields[1]; positions[i] <- as.integer(fields[2]) - 1L; keep[i] <- TRUE
  }
  chroms <- chroms[keep]; positions <- positions[keep]
  ex <- is_exonic(chroms, positions)
  chroms <- chroms[ex]; positions <- positions[ex]
  genes <- pos_to_gene(chroms, positions)
  list(snvs = paste(chroms, positions, sep = ":"), genes = unique(na.omit(genes)))
}

compute_prf <- function(called, truth) {
  tp <- length(intersect(called, truth)); fp <- length(setdiff(called, truth)); fn <- length(setdiff(truth, called))
  prec <- ifelse(tp+fp > 0, tp/(tp+fp), 0); rec <- ifelse(tp+fn > 0, tp/(tp+fn), 0)
  f1 <- ifelse(prec+rec > 0, 2*prec*rec/(prec+rec), 0)
  data.frame(precision = prec, recall = rec, f1 = f1)
}

# ============================================================
# 7. Housekeeping gene list
# ============================================================
cat("Loading HK gene list (HRT Atlas v1.0, Hounkpe et al. 2021)...\n")
hk_gene_path <- path.expand("data/hrt_atlas_housekeeping_genes.csv")
hk_df <- fread(hk_gene_path)
hk_gene_names <- unique(hk_df$Gene.name)
cat(sprintf("  %d housekeeping genes (HRT Atlas)\n", length(hk_gene_names)))

cat("=== Setup complete ===\n")

