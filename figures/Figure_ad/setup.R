## Figure_ad — setup.R  (shared data-manipulation layer)
##                                                  2026-05-29
##
## RULE (sister 5-29): the AD-section figure is ONE multi-panel figure.
##   - This file is the ONLY thing each panel script may source().
##   - NO reliance on external intermediate CSVs (case_phase3_*, candidate_scan_*,
##     master_table_*, analysis1_cascade_*). Every value is recomputed here
##     directly from raw LongAllele step4/step5 output.
##   - Panels do data *display*; setup does data *manipulation*.
##
## ⚠️ major-hap caveat (verified 2026-05-29): the raw `major_hap` column in
## summary_statistics is NOT self-consistent with `alpha_hat` for ~half the
## donors (e.g. AD5 labelled major_hap=B but hap-A fraction 0.643 > 0.5).
## Do NOT flip on major_hap. Major-hap fraction = max(alpha_hat, 1-alpha_hat),
## CI flipped to match. This reproduces the plan's per-donor alpha exactly.

suppressPackageStartupMessages({
  library(data.table); library(dplyr); library(tidyr); library(readr)
  library(ggplot2);    library(stringr); library(ggtext); library(scales)
})

ROOT     <- "data"
OUT_DIR  <- file.path(ROOT, "figures/Figure_ad")
SCAN_DIR <- file.path(ROOT, "research/ad_differential_allelic/tier5_case_study_scan")

# ----- Raw LongAllele output roots -----
GDIR     <- "data/ad"             # Discovery (12 donor, _haf suffix)
ENC_PB   <- "data/encode_ad/pacbio"
ENC_ONT  <- "data/encode_ad/ont"

# ============================================================
# Donor universe — CTSH case-study cohort (11 AD + 5 C)
# This is an ANALYSIS SPEC (which donors / phenotype / platform), not a
# precomputed intermediate. Values (alpha, CI, calls) are computed from raw output.
# ============================================================
donor_meta <- tibble::tribble(
  ~Sample,        ~group, ~platform,
  "AD1",          "AD",   "disc",
  "AD2",          "AD",   "disc",
  "AD3",          "AD",   "disc",
  "AD4",          "AD",   "disc",
  "AD5",          "AD",   "disc",
  "AD6",          "AD",   "disc",
  "C1",           "C",    "disc",
  "C3",           "C",    "disc",
  "C4",           "C",    "disc",
  "ENCSR316ZTD",  "AD",   "enc_pb",
  "ENCSR462COR",  "AD",   "enc_pb",
  "ENCSR690QHM",  "AD",   "enc_pb",
  "ENCSR543NWW",  "AD",   "enc_ont",
  "ENCSR872GND",  "AD",   "enc_ont",
  "ENCSR697ASE",  "C",    "enc_pb",
  "ENCSR111GJE",  "C",    "enc_ont"
) %>% mutate(group = factor(group, levels = c("AD", "C")))

# ----- Path resolver: per-donor summary_statistics (gene-level) -----
summary_path <- function(sample, platform) {
  if (platform == "disc") {
    file.path(GDIR, sample, "summary_statistics_haf.csv")
  } else if (platform == "enc_pb") {
    file.path(ENC_PB, sample, "downstream_hard05_clfinit_haf", "summary_statistics.csv")
  } else {
    file.path(ENC_ONT, sample, "downstream_hard05_clfinit_haf", "summary_statistics.csv")
  }
}

# ----- Intermediate-state cache (skip re-reading the slow external inputs and -----
# re-running samtools on every source()). Bundles live in THIS folder under
# .setup_cache/; each .rds stores {value, stamp, built}: `built` = file build
# timestamp, `stamp` = input fingerprint (sorted path:mtime over the sources it
# was computed from). On load, if the current inputs' fingerprint matches, the
# cached value is reused; any input edit (mtime change) or donor-set change forces
# a recompute + rewrite. Delete .setup_cache/ to force a full rebuild.
.FIG_AD_CACHE <- file.path(ROOT, "figures/Figure_ad/.setup_cache")
dir.create(.FIG_AD_CACHE, showWarnings = FALSE, recursive = TRUE)
.input_stamp <- function(paths) {
  paths <- paths[!is.na(paths) & file.exists(paths)]
  if (!length(paths)) return("")
  paste(sort(sprintf("%s:%d", paths, as.integer(file.mtime(paths)))), collapse = "|")
}
.cached <- function(key, input_paths, compute) {
  f     <- file.path(.FIG_AD_CACHE, paste0(key, ".rds"))
  stamp <- .input_stamp(input_paths)
  if (file.exists(f)) {
    obj <- tryCatch(readRDS(f), error = function(e) NULL)
    if (!is.null(obj) && identical(obj$stamp, stamp)) {
      cat(sprintf("[cache] hit   %-22s (built %s)\n", key,
                  format(obj$built, "%Y-%m-%d %H:%M:%S")))
      return(obj$value)
    }
  }
  val <- compute()
  saveRDS(list(value = val, stamp = stamp, built = Sys.time()), f)
  cat(sprintf("[cache] build %-22s (%d input files)\n", key,
              sum(!is.na(input_paths) & file.exists(input_paths))))
  val
}

# ----- ASE_call (feedback_ase_categories rule, symmetric CI guard) -----
#   1  : p_value_gene_adj <= 0.05 AND CI excludes 0.5  (significant)
#  -1  : p_value_gene_adj > 0.05                       (not significant)
#   0  : otherwise (p sig but CI overlaps 0.5)         (inconclusive)
ase_call <- function(p_adj, ci_low, ci_high) {
  ci_excludes_half <- (ci_high < 0.5) | (ci_low > 0.5)
  dplyr::case_when(
    p_adj <= 0.05 & ci_excludes_half ~ 1L,
    p_adj > 0.05                     ~ -1L,
    TRUE                             ~ 0L
  )
}

# ============================================================
# Loader: per-donor gene-level ASE for one gene, major-hap aligned.
# Returns one row per donor in donor_meta (NA row dropped with warning).
# ============================================================
load_gene_ase <- function(gene_name, meta = donor_meta) {
  rows <- lapply(seq_len(nrow(meta)), function(i) {
    s <- meta$Sample[i]; p <- meta$platform[i]; g <- as.character(meta$group[i])
    fp <- summary_path(s, p)
    if (!file.exists(fp)) { cat(sprintf("  [warn] missing summary: %s\n", fp)); return(NULL) }
    dt <- data.table::fread(fp, showProgress = FALSE)
    r  <- dt[geneName == gene_name & CellType == "Bulk"]
    if (nrow(r) == 0) { cat(sprintf("  [warn] no %s/Bulk row: %s\n", gene_name, s)); return(NULL) }
    r <- r[1]
    a <- r$alpha_hat; lo <- r$alpha_hat_low; hi <- r$alpha_hat_high
    # major-hap fraction = the side >= 0.5 (DO NOT trust major_hap column)
    if (a >= 0.5) { maj <- a;     mlo <- lo;     mhi <- hi }
    else          { maj <- 1 - a; mlo <- 1 - hi; mhi <- 1 - lo }
    tibble::tibble(
      Sample   = s, group = g, platform = p,
      cohort   = if (p == "disc") "Discovery" else "ENCODE",
      gene_alpha_hat_a      = maj,
      gene_alpha_hat_low_a  = mlo,
      gene_alpha_hat_high_a = mhi,
      # flip flag: panel c relabels Haplotype A = major hap. EM hap A is the
      # major hap only when raw alpha_hat >= 0.5; else EM hap A is minor (flip).
      # Threaded into ctsh_snv_df so SNV hap labels align with panel c.
      hapA_is_major         = (a >= 0.5),
      p_value_gene_adj      = r$p_value_gene_adj,
      n_reads               = r$n_reads,
      n_reads_phasable      = r$n_reads_phasable,
      ASE_call              = ase_call(r$p_value_gene_adj, mlo, mhi)
    )
  })
  out <- dplyr::bind_rows(rows) %>%
    mutate(group = factor(group, levels = c("AD", "C")))
  out
}

# ----- Donor ordering helper: AD block then C block, |alpha-0.5| desc within -----
order_by_block <- function(df) {
  df %>%
    mutate(abs_dev = abs(gene_alpha_hat_a - 0.5)) %>%
    arrange(group, desc(abs_dev))
}

# ============================================================
# CTSH case-study data — gene-level ASE (16 donor)
# ============================================================
.ctsh_summary_files <- vapply(seq_len(nrow(donor_meta)),
  function(i) summary_path(donor_meta$Sample[i], donor_meta$platform[i]), character(1))
ctsh_gene_ase <- .cached("ctsh_gene_ase", .ctsh_summary_files,
  function() load_gene_ase("CTSH") %>% order_by_block())

cat(sprintf("[setup] CTSH gene ASE: %d donors (%d AD + %d C)\n",
            nrow(ctsh_gene_ase),
            sum(ctsh_gene_ase$group == "AD"),
            sum(ctsh_gene_ase$group == "C")))

# ============================================================
# Cohort coverage cascade (eQTL + sQTL gene-level) — panel a data
#
# Source = analysis1_coverage_cascade pipeline outputs (anchor x cohort rows).
# These are pipeline products (not ad-hoc intermediate CSVs); setup collapses
# them to gene-level the same way analysis1_tables*.py does:
#   per (axis, cohort, step): n_AD_gene = # genes with >=1 anchor hitting in AD
#   (groupby gene, max>0), same for C; McNemar one-sided (H1: AD>C) on the
#   anchor_het testable universe; BH within (axis, cohort) over displayed steps.
#
# Sister 5-29 cascade spec:
#   eQTL: covered -> anchor_het -> ase_sig
#         (drop es_astu `phased` = multi-isoform filter, irrelevant to ASE)
#   sQTL: covered -> anchor_het -> astu_sig -> both_sig
#   display names: covered=*gene phased, anchor_het=*qtl phased.
#   both_sig = event-level (HAEU/HAJU): event clears event_p_adj AND obs_p_adj.
# ============================================================
# v2 true-LD anchors, r2>=0.6 cutoff (2026-06-05; v1 was anchor-polluted).
CASCADE_EQTL <- file.path(SCAN_DIR, "analysis1_coverage_cascade_eqtl_hafobs_v2r06.csv")
CASCADE_SQTL <- file.path(SCAN_DIR, "analysis1_coverage_cascade_hafobs_v2r06.csv")

# One-sided McNemar (H1: b>c, i.e. AD-only > C-only discordant), mirrors
# analysis1_tables.py: exact binomial when b+c<25 else chi2 w/ continuity.
mcnemar_one_sided <- function(b, cc) {
  n <- b + cc
  if (n == 0) return(1.0)
  if (n < 25) return(stats::binom.test(b, n, 0.5, alternative = "greater")$p.value)
  stat  <- (abs(b - cc) - 1)^2 / n
  p_two <- stats::pchisq(stat, df = 1, lower.tail = FALSE)
  if (b >= cc) p_two / 2 else 1 - p_two / 2
}

build_cohort_cascade <- function(csv_path, gene_col, steps, axis_label) {
  df <- data.table::fread(csv_path)
  df <- df[track == "L1"]   # L1 only (mirror analysis1_tables.py); sQTL csv has L2/L3
  out <- list()
  for (ch in c("Discovery", "ENCODE")) {
    sub <- df[cohort == ch]
    # McNemar 2x2 over the FULL candidate-gene list at each step.
    # A gene counts as "AD" at a step if >=1 AD donor reaches it (max(n_AD_*)>0),
    # likewise C; b = AD-only genes, c = C-only. No testable-subset restriction —
    # the first (covered) bar must reflect all n genes, not only those reaching
    # anchor_het. (anchor_het / sig bars are unchanged: their genes are all
    # covered in both cohorts anyway.)
    raw_ps <- numeric(0); recs <- list()
    for (k in names(steps)) {
      adc <- paste0("n_AD_", k); ccc <- paste0("n_C_", k)
      hit <- sub[, .(ad = max(get(adc)) > 0, cc = max(get(ccc)) > 0), by = gene_col]
      n_ad <- sum(hit$ad); n_c <- sum(hit$cc)
      b  <- sum(hit$ad & !hit$cc); cv <- sum(!hit$ad & hit$cc)
      p  <- mcnemar_one_sided(b, cv)
      raw_ps <- c(raw_ps, p)
      recs[[k]] <- data.frame(
        axis = axis_label, cohort = ch, step = k, step_label = steps[[k]],
        n_AD_gene = n_ad, n_C_gene = n_c,
        ratio = ifelse(n_c > 0, n_ad / n_c, NA_real_),
        mcnemar_p = p, b = b, c = cv, stringsAsFactors = FALSE)
    }
    bh <- p.adjust(raw_ps, method = "BH")
    for (i in seq_along(recs)) recs[[i]]$bh_p <- bh[i]
    out[[ch]] <- dplyr::bind_rows(recs)
  }
  dplyr::bind_rows(out)
}

EQTL_STEPS <- list(covered = "eGene Phased", anchor_het = "eQTL Linked",
                   ase_sig = "Significant ASE")
SQTL_STEPS <- list(covered = "sGene Phased", anchor_het = "sQTL Linked",
                   astu_sig = "Significant ASTU", both_sig = "Significant Local Event")

cohort_cascade <- dplyr::bind_rows(
  build_cohort_cascade(CASCADE_EQTL, "egene_ensg", EQTL_STEPS, "eQTL"),
  build_cohort_cascade(CASCADE_SQTL, "sgene_ensg", SQTL_STEPS, "sQTL")
) %>%
  mutate(sig    = bh_p < 0.05,
         axis   = factor(axis, levels = c("eQTL", "sQTL")),
         cohort = factor(cohort, levels = c("Discovery", "ENCODE")))

# ----- Effect size = McNemar discordant odds ratio (b/c) + exact CI -----
# Consistent framework with the stars: 90% two-sided Clopper-Pearson CI on
# b/(b+c) maps to OR; a 90% two-sided interval matches the one-sided alpha=0.05
# McNemar test, so the CI excludes 1 <=> the (unadjusted) test is significant.
.or_ci <- function(b, cc, conf = 0.90) {
  n <- b + cc
  if (n == 0) return(c(NA_real_, NA_real_, NA_real_))
  or <- if (cc == 0) Inf else b / cc
  ci <- stats::binom.test(b, n, 0.5, conf.level = conf)$conf.int
  lo <- if (ci[1] <= 0) 0   else ci[1] / (1 - ci[1])
  hi <- if (ci[2] >= 1) Inf else ci[2] / (1 - ci[2])
  c(or, lo, hi)
}
.orm <- t(mapply(.or_ci, cohort_cascade$b, cohort_cascade$c))
cohort_cascade$or    <- .orm[, 1]
cohort_cascade$or_lo <- .orm[, 2]
cohort_cascade$or_hi <- .orm[, 3]

cat(sprintf("[setup] cohort cascade: %d (axis x cohort x step) rows\n",
            nrow(cohort_cascade)))

# ============================================================
# CTSH SNV positional (panel c) data layer
#
# Per-donor het SNV positions in the CTSH window + NIAGADS LD-bridge anchor
# membership + merged-canonical gene annotation. Donor order/group/cohort/
# ASE_call all come from ctsh_gene_ase (NO external case_phase3 CSV). SNV positions
# from raw snv_hap_map; anchor SNV list from NIAGADS LD-bridge ship.
# ============================================================
CTSH_REGION_CHR   <- "chr15"
CTSH_REGION_START <- 78915000L   # crop tight to CTSH body +/- a little
CTSH_REGION_END   <- 78955000L
CTSH_BODY_START   <- 78921057L
CTSH_BODY_END     <- 78949501L
# NOTE: rsid "rs3129" for position 78921873 is unverified and may be incorrect.
#    It is not displayed in the figure (only used for marker classification); left as-is pending confirmation.
CTSH_EQTL_INDEX   <- list(pos = 78921873L, rsid = "rs3129")       # eQTL index (rsid 待核实, 见上)
CTSH_GWAS_LEAD    <- list(pos = 78936857L, rsid = "rs12592898")   # Bellenguez GWAS lead
ANCH_DIR          <- file.path(SCAN_DIR, "ctsh_anchors_2026-05-28")

# Donor order = ctsh_gene_ase (already AD|C, |alpha-0.5| desc; no intermediate CSV)
CTSH_DONOR_ORDER  <- ctsh_gene_ase$Sample
CTSH_DONOR_GROUP  <- setNames(as.character(ctsh_gene_ase$group),    ctsh_gene_ase$Sample)
CTSH_DONOR_COHORT <- setNames(as.character(ctsh_gene_ase$cohort),   ctsh_gene_ase$Sample)
CTSH_DONOR_ASE    <- setNames(as.character(ctsh_gene_ase$ASE_call), ctsh_gene_ase$Sample)

# ----- NIAGADS LD-bridge anchor SNV list (analysis anchor reference) -----
ctsh_ld_bridge <- readr::read_csv(
  file.path(ANCH_DIR, "ctsh_niagads_unique_snvs.csv"), show_col_types = FALSE) %>%
  dplyr::rename(pos = pos_1based) %>%
  mutate(category = dplyr::case_when(
    pos == CTSH_EQTL_INDEX$pos ~ "eqtl_index",
    pos == CTSH_GWAS_LEAD$pos  ~ "gwas_lead",
    TRUE                       ~ "ld_linked"))

# ----- eQTL ALT-allele regulation direction (donor-independent) -----
# Per-anchor sign(mean(eqtl_beta)) from the NIAGADS LD-bridge: beta > 0 => ALT
# raises CTSH expression (ALT_raises), beta < 0 => ALT lowers (ALT_lowers).
# Sign-consistent across study/context (0 mixed-sign anchors, 2026-06-03;
# src: ctsh_niagads_ld_bridge.csv eqtl_beta). Panel d shape/color reads this
# (NOT per-donor major-hap), so each SNV is the same triangle across all donors.
ctsh_qtl_dir <- readr::read_csv(
  file.path(ANCH_DIR, "ctsh_niagads_ld_bridge.csv"), show_col_types = FALSE) %>%
  dplyr::group_by(pos) %>%
  dplyr::summarise(mean_beta = mean(eqtl_beta, na.rm = TRUE),
                   n_pos = sum(eqtl_beta > 0, na.rm = TRUE),
                   n_neg = sum(eqtl_beta < 0, na.rm = TRUE), .groups = "drop") %>%
  mutate(qtl_alt_dir = ifelse(mean_beta > 0, "ALT_raises", "ALT_lowers"))
.qtl_mixed <- ctsh_qtl_dir %>% filter(n_pos > 0 & n_neg > 0)
if (nrow(.qtl_mixed)) warning(sprintf(
  "[setup] CTSH QTL dir: %d mixed-sign anchor(s) -> mean-sign may mislead: %s",
  nrow(.qtl_mixed), paste(.qtl_mixed$pos, collapse = ", ")))

# ----- Per-donor het SNV loader (snv_hap_map, 0-based pos -> +1) -----
snv_hap_path <- function(sample, platform) {
  if (platform == "disc") {
    file.path(GDIR, sample, "snv_hap_map_haf.csv")
  } else if (platform == "enc_pb") {
    file.path(ENC_PB, sample, "downstream_hard05_clfinit_haf", "snv_hap_map.csv")
  } else {
    file.path(ENC_ONT, sample, "downstream_hard05_clfinit_haf", "snv_hap_map.csv")
  }
}

.load_donor_snv <- function(sample, platform) {
  p <- snv_hap_path(sample, platform)
  if (!file.exists(p)) { cat(sprintf("  [warn] missing snv: %s\n", p)); return(NULL) }
  readr::read_csv(p, show_col_types = FALSE,
                  col_types = readr::cols(.default = readr::col_character())) %>%
    filter(chrom == CTSH_REGION_CHR) %>%
    mutate(pos          = as.integer(pos) + 1L,   # 0-based -> 1-based
           h_A          = suppressWarnings(as.numeric(h_A)),
           hat_Z_binary = suppressWarnings(as.integer(hat_Z_binary))) %>%
    filter(pos >= CTSH_REGION_START, pos <= CTSH_REGION_END,
           hat_Z_binary == 1L, !is.na(h_A)) %>%
    transmute(donor = sample, pos, ref, alt, h_A, geneName)
}

.ctsh_snv_files <- vapply(seq_len(nrow(ctsh_gene_ase)),
  function(i) snv_hap_path(ctsh_gene_ase$Sample[i], ctsh_gene_ase$platform[i]), character(1))
.ctsh_snv_raw <- .cached("ctsh_snv_raw", .ctsh_snv_files, function()
  dplyr::bind_rows(lapply(seq_len(nrow(ctsh_gene_ase)), function(i)
    .load_donor_snv(ctsh_gene_ase$Sample[i], ctsh_gene_ase$platform[i]))))
ctsh_snv_df <- .ctsh_snv_raw %>%
  left_join(ctsh_ld_bridge %>% dplyr::select(pos, rsid, category), by = "pos") %>%
  mutate(category = ifelse(is.na(category), "non_candidate", category)) %>%
  # Filter A: drop non-candidate SNVs from neighbor genes; keep all anchors
  filter(category != "non_candidate" | geneName == "CTSH") %>%
  # ----- SNV haplotype origin, aligned to panel c (Haplotype A = major hap) -----
  # h_A = freq of the ALT allele on EM hap A; h_A > 0.5 => ALT sits on EM hap A.
  # EM hap A is the major hap iff donor's raw alpha_hat >= 0.5 (hapA_is_major).
  # So ALT sits on the MAJOR hap (= panel c "Haplotype A") iff
  #   (ALT on EM hapA) == (EM hapA is major). Verified vs rs2289702 ground truth
  #   (ALT T on minor hap in AD4/AD6 -> "Haplotype B"), 2026-06-03.
  left_join(ctsh_gene_ase %>% dplyr::select(Sample, hapA_is_major),
            by = c("donor" = "Sample")) %>%
  # donor-independent eQTL ALT-allele direction (panel d shape/color source)
  left_join(ctsh_qtl_dir %>% dplyr::select(pos, qtl_alt_dir), by = "pos") %>%
  mutate(alt_on_hapA = h_A > 0.5,
         snv_hap = ifelse(alt_on_hapA == hapA_is_major,
                          "Haplotype A", "Haplotype B"),
         group  = factor(CTSH_DONOR_GROUP[donor],  levels = c("AD", "C")),
         cohort = CTSH_DONOR_COHORT[donor],
         donor  = factor(donor, levels = rev(CTSH_DONOR_ORDER)))

# ----- Gene annotation: merged-canonical union exons from SCOTCH GTF -----
.gtf_path <- file.path(ROOT,
  "research/ad_differential_allelic/scotch_reference/SCOTCH_updated_annotation.gtf.gz")
.extract_attr <- function(attr_str, key) {
  m <- regmatches(attr_str, regexpr(paste0(key, ' "([^"]+)"'), attr_str))
  if (length(m) == 0) return(NA_character_)
  sub(paste0(key, ' "'), "", sub('"$', "", m))
}
.merge_overlaps <- function(df) {
  if (nrow(df) == 0) return(df)
  os <- df$start[1]; oe <- df$end[1]; res <- list()
  for (i in seq_len(nrow(df))[-1]) {
    if (df$start[i] <= oe + 1L) { oe <- max(oe, df$end[i]) }
    else { res[[length(res) + 1L]] <- data.frame(start = os, end = oe)
           os <- df$start[i]; oe <- df$end[i] }
  }
  res[[length(res) + 1L]] <- data.frame(start = os, end = oe)
  dplyr::bind_rows(res)
}
ctsh_union_exons <- .cached("ctsh_union_exons", .gtf_path, function() {
  gtf_raw <- data.table::fread(
    cmd = sprintf("gunzip -c %s | awk -F'\\t' '$9 ~ /gene_name \"CTSH\"/'", shQuote(.gtf_path)),
    sep = "\t", header = FALSE, quote = "",
    col.names = c("seqname","source","feature","start","end","score","strand","frame","attribute"),
    showProgress = FALSE)
  gtf_raw[, transcript_id := vapply(attribute, .extract_attr, key = "transcript_id",
                                    FUN.VALUE = character(1))]
  canon_tx <- gtf_raw[feature == "transcript" & grepl("^ENST", transcript_id), transcript_id]
  .merge_overlaps(
    gtf_raw[feature == "exon" & transcript_id %in% canon_tx] %>%
      as_tibble() %>% dplyr::select(start, end) %>%
      mutate(start = as.integer(start), end = as.integer(end)) %>% arrange(start))
})

cat(sprintf("[setup] CTSH SNV: %d donor-SNV rows (%s), %d merged exons\n",
            nrow(ctsh_snv_df),
            paste(sprintf("%s=%d", names(table(ctsh_snv_df$category)),
                          table(ctsh_snv_df$category)), collapse = " "),
            nrow(ctsh_union_exons)))

# ============================================================
# RBM23 case study — sQTL / ASTU cross-platform METHOD showcase
#
# Story (plan 5-29): the SAME local cassette-exon allelic splicing event
#   (chr14 exon:22905605-22905659) is detected at single-donor resolution
#   across 3 datasets / 2 sequencing platforms:
#     Discovery     : AD1 (AD), C6 (Control)            [PacBio lineage]
#     ENCODE PacBio : ENCSR257YUB (AD), ENCSR169YNI (C)
#     ENCODE ONT    : ENCSR111GJE (Control)
#   Common cis-sQTL imbalanced in BOTH AD and Control (honest method demo,
#   NOT an AD-differential claim — consistent with Q2 "ASTU constitutive").
#
# Raw inputs (NO external intermediate): per-donor isoform_agg(_haf).csv (step4 EM
#   expected isoform read count per hap) + summary_statistics for ASTU call.
# Cassette membership: SCOTCH GTF exon overlap with the cassette interval.
# Two stacks produced (sister 5-30: "都画出来看看"):
#   rbm23_iso_stack  -- isoform-level fill (Fig7 panel-b visual; MAIN candidate)
#   rbm23_cass_stack -- cassette-status fill (cross-platform event; SUP candidate)
#
# ⚠️ ENCODE novel isoforms (RBM23_novelIsoform_*) carry RUN-SPECIFIC IDs absent
# from the Discovery SCOTCH GTF, so they fall to "Other" for now. Named ENST IDs
# (the cassette signal carriers ENST399922/359890 = incl, ENST346528/555209 =
# excl) ARE universal and map correctly. TODO: re-map ENCODE novels once the
# ENCODE SCOTCH GTF is transferred (provided separately).
# ============================================================
RBM23_GENE_ID    <- "ENSG00000100461"
RBM23_CHR        <- "chr14"
RBM23_CASS_START <- 22905605L
RBM23_CASS_END   <- 22905659L

# ----- Donor UNIVERSE (no curation): Discovery 12 + all ENCODE (metadata) -----
# Sister 5-30 directive: show EVERY RBM23-callable donor, not a hand-picked set,
# so the cross-platform reproducibility can't be read as cherry-picked. Callable
# = has >=1 mappable (Included/Excluded) RBM23 isoform; determined AFTER load.
.rbm23_disc_universe <- tibble::tibble(
  Sample   = c(paste0("AD", 1:6), paste0("C", 1:6)),
  group    = c(rep("AD", 6), rep("C", 6)),
  platform = "disc", dataset = "Discovery")
.enc_meta <- data.table::fread(
  file.path(ROOT, "research/external_cohorts/encode_ad_dlpfc/metadata.tsv"),
  select = c("experiment","pheno","platform"), showProgress = FALSE)
.rbm23_enc_universe <- tibble::tibble(
  Sample   = .enc_meta$experiment,
  group    = ifelse(.enc_meta$pheno == "AD", "AD", "C"),
  platform = ifelse(.enc_meta$platform == "PacBio", "enc_pb", "enc_ont"),
  dataset  = ifelse(.enc_meta$platform == "PacBio", "ENCODE PacBio", "ENCODE ONT"))
rbm23_universe <- dplyr::bind_rows(.rbm23_disc_universe, .rbm23_enc_universe)

# ----- isoform_agg path resolver (disc has _haf suffix; ENCODE downstream dir) -----
isoform_agg_path <- function(sample, platform) {
  if (platform == "disc")        file.path(GDIR, sample, "isoform_agg_haf.csv")
  else if (platform == "enc_pb") file.path(ENC_PB, sample, "downstream_hard05_clfinit_haf", "isoform_agg.csv")
  else                           file.path(ENC_ONT, sample, "downstream_hard05_clfinit_haf", "isoform_agg.csv")
}

# ----- Cassette-exon membership per RBM23 transcript (SCOTCH GTF exon overlap) -----
# Three platform-specific maps: named ENST IDs are universal (GENCODE-derived,
# identical membership), but novelIsoform_* IDs are SCOTCH-RUN-specific, so each
# platform's novels must be resolved against its own SCOTCH GTF:
#   disc    -> Discovery GTF (gz, all genes)
#   enc_pb  -> ENCODE PacBio RBM23 mini-GTF
#   enc_ont -> ENCODE ONT    RBM23 mini-GTF
.SCOTCH_REF <- file.path(ROOT, "research/ad_differential_allelic/scotch_reference")
.build_cass_map <- function(gtf_path, gzipped) {
  read_cmd <- if (gzipped)
    sprintf("gunzip -c %s | awk -F'\\t' '$9 ~ /gene_name \"RBM23\"/ && $3==\"exon\"'",
            shQuote(gtf_path))
  else
    sprintf("awk -F'\\t' '$3==\"exon\"' %s", shQuote(gtf_path))   # mini-GTF already RBM23-only
  g <- data.table::fread(cmd = read_cmd, sep = "\t", header = FALSE, quote = "",
    col.names = c("seqname","source","feature","start","end","score","strand","frame","attribute"),
    showProgress = FALSE)
  g[, transcript_id := vapply(attribute, .extract_attr, key = "transcript_id",
                              FUN.VALUE = character(1))]
  m <- g[, .(incl = any(start <= RBM23_CASS_END & end >= RBM23_CASS_START)),
         by = transcript_id]
  setNames(ifelse(m$incl, "Included", "Excluded"), m$transcript_id)
}
.gtf_encpb  <- file.path(.SCOTCH_REF, "SCOTCH_updated_annotation_encode_pacbio_RBM23.gtf")
.gtf_encont <- file.path(.SCOTCH_REF, "SCOTCH_updated_annotation_encode_ont_RBM23.gtf")
.rbm23_cass_maps <- .cached("rbm23_cass_maps", c(.gtf_path, .gtf_encpb, .gtf_encont),
  function() list(
    disc   = .build_cass_map(.gtf_path,   gzipped = TRUE),
    encpb  = .build_cass_map(.gtf_encpb,  gzipped = FALSE),
    encont = .build_cass_map(.gtf_encont, gzipped = FALSE)))
rbm23_cass_map        <- .rbm23_cass_maps$disc
rbm23_cass_map_encpb  <- .rbm23_cass_maps$encpb
rbm23_cass_map_encont <- .rbm23_cass_maps$encont

# ----- gene_snv path resolver (disc has _haf suffix; ENCODE downstream dir) -----
gene_snv_path <- function(sample, platform) {
  if (platform == "disc")        file.path(GDIR, sample, "gene_snv_haf.csv")
  else if (platform == "enc_pb") file.path(ENC_PB, sample, "downstream_hard05_clfinit_haf", "gene_snv.csv")
  else                           file.path(ENC_ONT, sample, "downstream_hard05_clfinit_haf", "gene_snv.csv")
}

# ----- ASTU call per donor: READ the pipeline's final ASTU_call (3-category) -----
# DO NOT recompute significance here. The pipeline already emits ASTU_call in
# gene_snv.csv as the CI-bound 3-category (1 sig / -1 not-sig / 0 non-conclusive,
# see README gene_snv dict). Reading the point-estimate p_value_isoform_adj and
# thresholding at 0.05 (the old code) collapsed to binary and HID the non-
# conclusive donors (e.g. AD2 over-called SIG; AD3/AD6/C2 mislabelled not-sig).
.load_rbm23_astu_call <- function(sample, platform) {
  fp <- gene_snv_path(sample, platform)
  if (!file.exists(fp)) return(NA_integer_)
  dt <- data.table::fread(fp, showProgress = FALSE)
  r  <- dt[geneName == "RBM23" & CellType == "Bulk"]
  if (nrow(r) == 0) return(NA_integer_)
  call <- suppressWarnings(as.integer(round(as.numeric(r[1]$ASTU_call))))
  if (is.na(call)) return(NA_integer_)
  call
}

# ----- Load per-donor RBM23 isoform_agg -> long (hapA/hapB -> A/B) over UNIVERSE -----
.rbm23_iso_files <- vapply(seq_len(nrow(rbm23_universe)),
  function(i) isoform_agg_path(rbm23_universe$Sample[i], rbm23_universe$platform[i]),
  character(1))
.rbm23_long <- .cached("rbm23_long", .rbm23_iso_files, function()
  data.table::rbindlist(lapply(seq_len(nrow(rbm23_universe)), function(i) {
    s <- rbm23_universe$Sample[i]; p <- rbm23_universe$platform[i]
    fp <- isoform_agg_path(s, p)
    if (!file.exists(fp)) return(NULL)
    df <- data.table::fread(fp, col.names = c("isoform","hapA","hapB","geneID"),
                            showProgress = FALSE)
    df <- df[geneID == RBM23_GENE_ID]
    if (nrow(df) == 0) return(NULL)
    rbind(df[, .(Sample = s, platform = p, isoform, hap_raw = "A", counts = hapA)],
          df[, .(Sample = s, platform = p, isoform, hap_raw = "B", counts = hapB)])
  })))

.rbm23_long[, tx_id := sub("^RBM23_", "", isoform)]
# Cassette membership — platform-aware (novel IDs are SCOTCH-run-specific)
.rbm23_long[, cassette := data.table::fcase(
  tx_id == "Other",                                                       "Other",
  platform == "disc"    & tx_id %in% names(rbm23_cass_map),        unname(rbm23_cass_map[tx_id]),
  platform == "enc_pb"  & tx_id %in% names(rbm23_cass_map_encpb),  unname(rbm23_cass_map_encpb[tx_id]),
  platform == "enc_ont" & tx_id %in% names(rbm23_cass_map_encont), unname(rbm23_cass_map_encont[tx_id]),
  default = "Other")]

# ----- Callable filter: real RBM23 isoform distribution at the cassette event -----
# Require BOTH (a) >=1 mappable Included/Excluded isoform AND (b) >=2 distinct
# isoforms (so a real usage distribution exists). Drops 0-coverage donors and
# degenerate single-isoform donors (e.g. Discovery C1, 1 isoform, no cassette
# variation, ASTU untestable). NO hand curation beyond callability.
.rbm23_nis      <- .rbm23_long[, .(nis = data.table::uniqueN(isoform)), by = Sample]
.rbm23_callable <- intersect(
  .rbm23_long[cassette %in% c("Included","Excluded"), unique(Sample)],
  .rbm23_nis[nis >= 2, Sample])
.rbm23_long <- .rbm23_long[Sample %in% .rbm23_callable]

# ----- Hard minor-hap read filter (from hap-split BAMs = hat_I>0.5 assignment) -----
# The hap-split BAMs ARE the hard phasable read count. Donors with a tiny minor
# hap (AD5 4/338, C2 19/6, AD4 32/8) give unreliable per-hap ASTU/coverage and
# are dropped. Clean natural gap at minor=8 vs 33 -> threshold 10 keeps 14/17.
# (The earlier EM soft mass missed AD5=75; the hard BAM count = 4 catches it.)
RBM23_MIN_MINOR_HARD <- 10L
.rbm23_bam_dir <- file.path(ROOT,
  "research/ad_differential_allelic/tier5_case_study_scan/rbm23_hap_bams/RBM23")
.rbm23_hard_minor <- function(donor) {
  fa <- file.path(.rbm23_bam_dir, sprintf("%s_RBM23_hapA.bam", donor))
  fb <- file.path(.rbm23_bam_dir, sprintf("%s_RBM23_hapB.bam", donor))
  if (!file.exists(fa) || !file.exists(fb)) return(NA_integer_)
  cnt <- function(f) suppressWarnings(as.integer(
    tryCatch(system2("samtools", c("view","-c", shQuote(f)), stdout = TRUE),
             error = function(e) NA)))
  na <- cnt(fa); nb <- cnt(fb)
  if (is.na(na) || is.na(nb)) return(NA_integer_)
  min(na, nb)
}
.rbm23_bam_files <- c(
  file.path(.rbm23_bam_dir, sprintf("%s_RBM23_hapA.bam", .rbm23_callable)),
  file.path(.rbm23_bam_dir, sprintf("%s_RBM23_hapB.bam", .rbm23_callable)))
rbm23_minor_hap_hard <- .cached("rbm23_minor_hap_hard", .rbm23_bam_files,
  function() vapply(.rbm23_callable, .rbm23_hard_minor, integer(1)))
# keep donors passing the hard threshold; if BAM/samtools unavailable (NA) keep
.rbm23_hard_pass <- names(rbm23_minor_hap_hard)[
  is.na(rbm23_minor_hap_hard) | rbm23_minor_hap_hard >= RBM23_MIN_MINOR_HARD]
.rbm23_long <- .rbm23_long[Sample %in% .rbm23_hard_pass]

# rbm23_donor_meta = callable + hard-pass subset of the universe, ordered
#   dataset (Discovery -> ENCODE PacBio -> ENCODE ONT), then group (AD -> C), then name
rbm23_donor_meta <- rbm23_universe %>%
  dplyr::filter(Sample %in% .rbm23_hard_pass) %>%
  mutate(group   = factor(group, levels = c("AD","C")),
         dataset = factor(dataset, levels = c("Discovery","ENCODE PacBio","ENCODE ONT"))) %>%
  arrange(dataset, group, Sample)

# ----- Hap alignment: flip so display hap A = the cassette-INCLUDED-biased hap -----
# Cross-donor direction-align on the focal event so the reproducible pattern
# ("one hap preferentially includes the cassette exon") reads consistently.
.rbm23_flip <- .rbm23_long[, {
  totA <- sum(counts[hap_raw == "A"]); totB <- sum(counts[hap_raw == "B"])
  incA <- sum(counts[hap_raw == "A" & cassette == "Included"])
  incB <- sum(counts[hap_raw == "B" & cassette == "Included"])
  fa <- if (totA > 0) incA / totA else 0
  fb <- if (totB > 0) incB / totB else 0
  .(flip = fb > fa)
}, by = Sample]
.rbm23_flip_samples <- .rbm23_flip[flip == TRUE, Sample]
# Manual between-donor alignment override (sister 5-31): toggle AD3/AD6 so their
# hap A/B match the cross-donor direction (consistent with the coverage panel).
# These are non-conclusive donors (ASTU_call=0) where the inclusion-fraction flip
# is weakly determined, so the visual alignment is a deliberate curation call.
RBM23_FLIP_OVERRIDE <- c("AD3", "AD6")
.rbm23_flip_samples <- union(setdiff(.rbm23_flip_samples, RBM23_FLIP_OVERRIDE),
                             setdiff(RBM23_FLIP_OVERRIDE, .rbm23_flip_samples))
.rbm23_long[, hap := ifelse(Sample %in% .rbm23_flip_samples,
                            ifelse(hap_raw == "A", "B", "A"), hap_raw)]
.rbm23_long[, total_counts := sum(counts), by = .(Sample, hap)]

# ----- Per-donor MINOR-hap read mass (for extreme-skew filtering in panels) -----
# minor_hap_reads = min(sum hapA EM counts, sum hapB EM counts). Donors with a
# tiny minor hap (e.g. AD5 ~4 reads, 99% one hap) give unreliable ASTU estimates
# -> panels filter on this (threshold tuned visually by sister).
.rbm23_hap_tot        <- unique(.rbm23_long[, .(Sample, hap, total_counts)])
.rbm23_minor          <- .rbm23_hap_tot[, .(m = min(total_counts)), by = Sample]
rbm23_minor_hap_reads <- setNames(round(.rbm23_minor$m), .rbm23_minor$Sample)

# ----- Per-donor meta (group / dataset / ASTU call) -----
.rbm23_genesnv_files <- vapply(seq_len(nrow(rbm23_donor_meta)),
  function(i) gene_snv_path(rbm23_donor_meta$Sample[i], rbm23_donor_meta$platform[i]),
  character(1))
rbm23_astu_call <- .cached("rbm23_astu_call", .rbm23_genesnv_files, function() {
  v <- vapply(seq_len(nrow(rbm23_donor_meta)),
    function(i) .load_rbm23_astu_call(rbm23_donor_meta$Sample[i],
                                      rbm23_donor_meta$platform[i]), integer(1))
  setNames(v, rbm23_donor_meta$Sample)
})
RBM23_DONOR_ORDER   <- rbm23_donor_meta$Sample
RBM23_DONOR_GROUP   <- setNames(as.character(rbm23_donor_meta$group),   rbm23_donor_meta$Sample)
RBM23_DONOR_DATASET <- setNames(as.character(rbm23_donor_meta$dataset), rbm23_donor_meta$Sample)

# ----- hap x-label (post-flip A = cassette+, B = cassette-) -----
.rbm23_long[, hap_xlabel := ifelse(hap == "A", "Hap A\n(cassette+)", "Hap B\n(cassette−)")]

# ----- Aggregate (A) isoform-level stack -----
# DATA-DRIVEN featuring (sister 5-30): show every isoform whose TOTAL expression
# across donors is >= RBM23_FEATURE_MIN reads INDIVIDUALLY — named ENSTs AND
# novels alike (the 100-read novelIsoform...630 is major and must show on its
# own, not be hidden). Everything below threshold + the LongAllele "_Other"
# minority bucket (already a sum of <10% isoforms, utils.py min_frac=0.10) goes
# to a single "Other (minor isoforms)". Novels get a clean display label.
RBM23_FEATURE_MIN <- 40L
.iso_tot <- .rbm23_long[tx_id != "Other",
                        .(tot = sum(counts), cass = cassette[1]), by = tx_id][order(-tot)]
.feat <- .iso_tot[tot >= RBM23_FEATURE_MIN]
.feat[, tag := ifelse(cass == "Included", "incl", "excl")]
.feat[, base := ifelse(grepl("^ENST", tx_id), sub("ENST0+", "ENST", tx_id), "Novel")]
# number novels within each cassette tag if more than one
.feat[base == "Novel", base := if (.N > 1) sprintf("Novel %d", seq_len(.N)) else "Novel", by = tag]
.feat[, disp := sprintf("%s (%s)", base, tag)]
RBM23_DISP_MAP  <- setNames(.feat$disp, .feat$tx_id)
RBM23_INCL_DISP <- .feat[cass == "Included", disp]   # expr-desc order within tag
RBM23_EXCL_DISP <- .feat[cass == "Excluded", disp]
.rbm23_long[, transcript_plot := ifelse(tx_id %in% .feat$tx_id,
                                        RBM23_DISP_MAP[tx_id], "Other (minor isoforms)")]
rbm23_iso_stack <- .rbm23_long[, .(counts = sum(counts), total = total_counts[1]),
                               by = .(Sample, hap, hap_xlabel, transcript_plot)]
rbm23_iso_stack[, proportion := ifelse(total > 0, counts / total, 0)]

# (The cassette-status stack rbm23_cass_stack was removed 2026-05-31: its bar pct
#  — loose region-overlap membership + step4 EM count + dropped-Other renorm — was
#  not self-consistent with the hap-event / obs tests. Panel deleted.)

# ----- Attach donor meta + ASTU call + display factors to the isoform stack -----
.rbm23_decorate <- function(dt) {
  dt[, group     := factor(RBM23_DONOR_GROUP[Sample],   levels = c("AD","C"))]
  dt[, dataset   := factor(RBM23_DONOR_DATASET[Sample],
                           levels = c("Discovery","ENCODE PacBio","ENCODE ONT"))]
  dt[, astu_call := factor(as.character(rbm23_astu_call[Sample]), levels = c("-1","0","1"))]
  dt[, Sample    := factor(Sample, levels = RBM23_DONOR_ORDER)]
  dt[, hap       := factor(hap, levels = c("A","B"))]
  dt[, hap_xlabel := factor(hap_xlabel,
        levels = c("Hap A\n(cassette+)", "Hap B\n(cassette−)"))]
  dt[]
}
RBM23_TX_LEVELS <- c(RBM23_INCL_DISP, RBM23_EXCL_DISP, "Other (minor isoforms)")
rbm23_iso_stack <- .rbm23_decorate(rbm23_iso_stack)
rbm23_iso_stack[, transcript_plot := factor(transcript_plot, levels = RBM23_TX_LEVELS)]

data.table::setorder(rbm23_iso_stack,  Sample, hap, transcript_plot)

cat(sprintf("[setup] RBM23 ASTU: %d donors (flip=%s); ASTU sig calls: %s\n",
            length(RBM23_DONOR_ORDER),
            paste(.rbm23_flip_samples, collapse = ","),
            paste(sprintf("%s=%s", names(rbm23_astu_call), rbm23_astu_call), collapse = " ")))
