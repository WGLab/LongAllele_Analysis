## Figure 4 setup: PBMC single-cell ASE/ASTU analysis
## Load data from sample7_v3 / sample8_v3 (hard05_clfinit with cell types)
## No plotting here — only data loading and shared utilities

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(stringr)
  library(tidyr)
  library(scales)
})

# ============================================================
# Paths
# ============================================================

FIGURE4_DIR <- normalizePath(".")
PBMC_ROOT <- "data/pbmc"
CASESTUDY_PATH <- file.path(PBMC_ROOT, "casestudy")

S7_DIR <- file.path(PBMC_ROOT, "sample7_v3")
S8_DIR <- file.path(PBMC_ROOT, "sample8_v3")

# UMAP coordinates (from SCOTCH)
COORD_DIR <- normalizePath("data/coordinates")

# GTF for transcript structure
GTF_PATH <- file.path(CASESTUDY_PATH, "SCOTCH_updated_annotation_filtered_20_0.gtf")

# ============================================================
# Constants
# ============================================================

CELL_TYPE_LEVELS <- c("Bulk", "Monocytes", "B cells", "NK cells",
                      "T cells CD4+", "T cells CD8+")
CELL_TYPE_RAW_LEVELS <- c("Bulk", "Monocytes", "B cells", "NK cells",
                          "T cells, CD4+", "T cells, CD8+")

SAMPLE_COLORS <- c(sample7 = "#2166ac", sample8 = "#4daf4a")

# Haplotype colors (per sample)
HAP_COLORS <- c(
  "hapA_sample7" = "#004C4CFF",
  "hapB_sample7" = "#66B2B2FF",
  "hapA_sample8" = "#8B3058FF",
  "hapB_sample8" = "#F4A3A8FF"
)

# ============================================================
# Cell type label standardization
# ============================================================

standardize_celltype <- function(ct) {
  factor(ct,
         levels = CELL_TYPE_RAW_LEVELS,
         labels = CELL_TYPE_LEVELS)
}

# ============================================================
# ASE / ASTU call logic (3-category, from memory)
# ============================================================

compute_ase_call <- function(p_adj, alpha_hat_high) {
  factor(case_when(
    is.na(p_adj) | is.na(alpha_hat_high) ~ NA_character_,
    p_adj <= 0.05 & alpha_hat_high < 0.5 ~ "1",
    p_adj > 0.05 ~ "-1",
    TRUE ~ "0"
  ), levels = c("-1", "0", "1"))
}

compute_astu_call <- function(p_adj_low, p_adj_high) {
  factor(case_when(
    is.na(p_adj_low) | is.na(p_adj_high) ~ NA_character_,
    p_adj_high <= 0.05 ~ "1",
    p_adj_low > 0.05 ~ "-1",
    TRUE ~ "0"
  ), levels = c("-1", "0", "1"))
}

# ============================================================
# Load summary statistics
# ============================================================

load_summary_stats <- function(path, sample_name) {
  df <- fread(file.path(path, "summary_statistics.csv"), drop = 1)
  df[, CellType := standardize_celltype(CellType)]
  df[, sample := sample_name]

  # ASE / ASTU calls (using pipeline-computed FDR-adjusted p-values)
  df[, ASE_call := compute_ase_call(p_value_gene_adj, alpha_hat_high)]
  df[, ASTU_call := compute_astu_call(p_value_isoform_adj_low, p_value_isoform_adj_high)]

  df[]
}

message("Loading summary statistics...")
df7 <- load_summary_stats(S7_DIR, "sample7")
df8 <- load_summary_stats(S8_DIR, "sample8")
df_all <- rbindlist(list(df7, df8))

message(sprintf("  sample7: %d genes, sample8: %d genes, combined: %d unique genes",
                uniqueN(df7$geneID), uniqueN(df8$geneID), uniqueN(df_all$geneID)))

# Adequate expression filter: gene must have n_reads_phasable >= 20
# in at least 2 cell types, in BOTH samples
MIN_PHASABLE_READS <- 20
MIN_CELLTYPES <- 2

adequate7 <- df7[n_reads_phasable >= MIN_PHASABLE_READS,
                 .(n_ct = uniqueN(CellType)), by = geneID][n_ct >= MIN_CELLTYPES, geneID]
adequate8 <- df8[n_reads_phasable >= MIN_PHASABLE_READS,
                 .(n_ct = uniqueN(CellType)), by = geneID][n_ct >= MIN_CELLTYPES, geneID]
ADEQUATE_GENES <- intersect(adequate7, adequate8)

df7 <- df7[geneID %in% ADEQUATE_GENES]
df8 <- df8[geneID %in% ADEQUATE_GENES]
df_all <- df_all[geneID %in% ADEQUATE_GENES]

message(sprintf("  After adequate-expression filter (phasable>=%d in >=%d CTs): %d genes",
                MIN_PHASABLE_READS, MIN_CELLTYPES, length(ADEQUATE_GENES)))

# ============================================================
# Load isoform aggregation tables
# ============================================================

load_isoform_agg <- function(path, sample_name, cell_type = "Bulk") {
  if (cell_type == "Bulk") {
    f <- file.path(path, "isoform_agg.csv")
  } else {
    # Cell-type-specific files: ct_{CellType}_isoform_agg.csv.gz
    ct_clean <- cell_type  # already matches file naming
    f <- file.path(path, sprintf("ct_%s_isoform_agg.csv.gz", ct_clean))
  }
  if (!file.exists(f)) {
    warning(sprintf("Isoform agg file not found: %s", f))
    return(data.table())
  }
  df <- fread(f)
  # Parse X column: geneName_transcript
  df[, c("geneName", "transcript") := tstrsplit(V1, "_", fixed = TRUE, keep = 1:2)]
  setnames(df, c("hapA", "hapB"),
           paste0(c("hapA_", "hapB_"), sample_name))
  df[, V1 := NULL]
  if (!"geneID" %in% names(df)) df[, geneID := NA_character_]
  df[]
}

message("Loading isoform aggregation (Bulk)...")
iso7_bulk <- load_isoform_agg(S7_DIR, "sample7", "Bulk")
iso8_bulk <- load_isoform_agg(S8_DIR, "sample8", "Bulk")
iso_bulk <- merge(iso7_bulk, iso8_bulk, by = c("geneName", "transcript"), all = FALSE)
# Keep only genes with >1 isoform
iso_bulk <- iso_bulk[geneName %in% iso_bulk[, .N, by = geneName][N > 1, geneName]]

message(sprintf("  Bulk isoform table: %d genes, %d rows",
                uniqueN(iso_bulk$geneName), nrow(iso_bulk)))

# ============================================================
# Load downstream outputs (gene_snv, event_snv)
# ============================================================

load_downstream <- function(path, sample_name) {
  gene_snv_f <- file.path(path, "gene_snv.csv")
  event_snv_f <- file.path(path, "event_snv_switching.csv")

  gene_snv <- if (file.exists(gene_snv_f)) {
    dt <- fread(gene_snv_f)
    dt[, sample := sample_name]
    dt
  } else {
    warning(sprintf("gene_snv.csv not found: %s", gene_snv_f))
    data.table()
  }

  event_snv <- if (file.exists(event_snv_f)) {
    dt <- fread(event_snv_f)
    dt[, sample := sample_name]
    dt
  } else {
    warning(sprintf("event_snv_switching.csv not found: %s", event_snv_f))
    data.table()
  }

  list(gene_snv = gene_snv, event_snv = event_snv)
}

message("Loading downstream outputs...")
ds7 <- load_downstream(S7_DIR, "sample7")
ds8 <- load_downstream(S8_DIR, "sample8")
gene_snv_all <- rbindlist(list(ds7$gene_snv, ds8$gene_snv), fill = TRUE)
event_snv_all <- rbindlist(list(ds7$event_snv, ds8$event_snv), fill = TRUE)

message(sprintf("  gene_snv: %d rows, event_snv: %d rows",
                nrow(gene_snv_all), nrow(event_snv_all)))

# ============================================================
# Load SNV hap map
# ============================================================

message("Loading SNV hap maps...")
snv7 <- fread(file.path(S7_DIR, "snv_hap_map.csv"))
snv8 <- fread(file.path(S8_DIR, "snv_hap_map.csv"))
snv7[, sample := "sample7"]
snv8[, sample := "sample8"]

message(sprintf("  sample7: %d SNVs, sample8: %d SNVs", nrow(snv7), nrow(snv8)))

# ============================================================
# Load UMAP coordinates
# ============================================================

message("Loading UMAP coordinates...")
coords7 <- fread(file.path(COORD_DIR, "n7_10x_ont_wf_scotch_R10ED1.csv"))
coords8 <- fread(file.path(COORD_DIR, "n8_10x_ont_wf_scotch_R10ED1.csv"))
setnames(coords7, c("cell", "UMAP1", "UMAP2", "CellType"))
setnames(coords8, c("cell", "UMAP1", "UMAP2", "CellType"))

# ============================================================
# GTF loader (reused from VPS29 sashimi code)
# ============================================================

load_gene_gtf <- function(gtf_path, gene_name) {
  cmd <- sprintf("rg --no-heading %s %s",
                 shQuote(sprintf('gene_name "%s"', gene_name)),
                 shQuote(gtf_path))
  gene_gtf <- fread(cmd = cmd, sep = "\t", header = FALSE,
                    showProgress = FALSE, quote = "")
  if (nrow(gene_gtf) == 0) stop(sprintf("No GTF rows for %s", gene_name))
  setnames(gene_gtf, c("seqname", "source", "feature", "start", "end",
                        "score", "strand", "frame", "attribute"))
  extract_attr <- function(attr_col, key) {
    str_match(attr_col, sprintf('%s "([^"]+)"', key))[, 2]
  }
  gene_gtf[, gene_id := extract_attr(attribute, "gene_id")]
  gene_gtf[, transcript_id := extract_attr(attribute, "transcript_id")]
  gene_gtf[, gene_name := extract_attr(attribute, "gene_name")]
  gene_gtf[]
}

# ============================================================
# SNV confidence filter (reused from VPS29 code)
# ============================================================

safe_entropy <- function(prob) {
  clipped <- pmin(pmax(prob, 1e-9), 1 - 1e-9)
  -(clipped * log2(clipped) + (1 - clipped) * log2(1 - clipped))
}

filter_confident_snvs <- function(snv_df, gene_name) {
  snv_df %>%
    dplyr::filter(geneName == gene_name) %>%
    dplyr::mutate(
      entropy = safe_entropy(h_A),
      hat_Z_binary_revised = round(h_m * (1 - entropy)),
      snv_id = paste(chrom, pos, ref, alt, sep = "_")
    ) %>%
    dplyr::filter(hat_Z_binary_revised == 1)
}

# ============================================================
# Helper: load cell-type-specific isoform agg on demand
# ============================================================

load_ct_isoform_agg <- function(cell_type) {
  iso7 <- load_isoform_agg(S7_DIR, "sample7", cell_type)
  iso8 <- load_isoform_agg(S8_DIR, "sample8", cell_type)
  if (nrow(iso7) == 0 || nrow(iso8) == 0) return(data.table())
  merge(iso7, iso8, by = c("geneName", "transcript"), all = FALSE)
}

# ============================================================
# Summary
# ============================================================

message("--- Figure 4 setup complete ---")
message(sprintf("  Samples: sample7, sample8"))
message(sprintf("  Cell types: %s", paste(CELL_TYPE_LEVELS, collapse = ", ")))
message(sprintf("  Data: sample7_v3 / sample8_v3 (hard05_clfinit + cell types)"))
message(sprintf("  Case study genes: PTGDS (ASE), DYRK4 (ASTU), CLU (sup)"))
