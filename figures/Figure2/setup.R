suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(ggpubr)
  library(ggrepel)
  library(purrr)
  library(scales)
  library(stringr)
  library(tibble)
  library(tidyr)
})

setwd(".")
get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- "--file="
  path <- sub(file_arg, "", args[grepl(file_arg, args)])
  if (length(path) > 0) {
    return(dirname(normalizePath(path[1])))
  }
  normalizePath(getwd())
}

SCRIPT_DIR <- get_script_dir()
FIGURE2_DIR <- SCRIPT_DIR

# Data root: simulation benchmark inputs bundled under this folder
PROJECT_ROOT <- file.path(SCRIPT_DIR, "data", "simulation")

# Output dirs: local Figure2 folder
FIGURE_DIR <- FIGURE2_DIR
FIGURE_S_DIR <- FIGURE2_DIR
TABLE_DIR <- FIGURE2_DIR
LEGACY_ROOT <- file.path(SCRIPT_DIR, "data", "legacy")
LEGACY_DATA_DIR <- file.path(LEGACY_ROOT, "data")
LEGACY_HAPCUT2_DIR <- file.path(LEGACY_ROOT, "hapcut2")

LOCAL_LONGALLELE_PHASABLE_DIR <- file.path(PROJECT_ROOT, "longallele", "phasable")
LOCAL_ISOLASER_PHASABLE_DIR <- file.path(PROJECT_ROOT, "isolaser", "phasable")
LOCAL_LONGCALLR_PHASABLE_DIR <- file.path(PROJECT_ROOT, "longcallr", "phasable")
LOCAL_LONGALLELE_PARTIAL_DIR <- file.path(PROJECT_ROOT, "longallele", "partial_phasable")
LOCAL_ISOLASER_PARTIAL_DIR <- file.path(PROJECT_ROOT, "isolaser", "partial_phasable")
LOCAL_LONGCALLR_PARTIAL_DIR <- file.path(PROJECT_ROOT, "longcallr", "partial_phasable")
LOCAL_HAPCUT2_PARTIAL_DIR <- file.path(PROJECT_ROOT, "hapcut2", "partial_phasable")

ALPHA_LEVELS <- c("0.1", "0.3", "0.5")
ALPHA_COLORS <- c("0.1" = "#6baed6", "0.3" = "#2171b5", "0.5" = "#08306b")
METHOD_COLORS <- c(
  "isoLASER" = "#293757FF",
  "longcallR" = "#568D4BFF",
  "Clair3-RNA" = "#AE56DEFF",
  "HAPCUT2\n(genotyped)" = "#D5BB56FF",
  "LongAllele\n(genotyped)" = "#D26A1BFF",
  "LongAllele" = "#A41D1AFF"
)
VARIANT_METHOD_COLORS <- METHOD_COLORS[c("LongAllele", "isoLASER", "longcallR")]
PANEL_E_METHOD_LEVELS <- c(
  "isoLASER",
  "HAPCUT2\n(genotyped)",
  "longcallR",
  "LongAllele_not_account",
  "LongAllele_genotyped_not_account",
  "LongAllele_account",
  "LongAllele_genotyped_account"
)
PANEL_E_METHOD_COLORS <- c(
  "isoLASER" = unname(METHOD_COLORS["isoLASER"]),
  "HAPCUT2\n(genotyped)" = unname(METHOD_COLORS["HAPCUT2\n(genotyped)"]),
  "longcallR" = unname(METHOD_COLORS["longcallR"]),
  "LongAllele_not_account" = unname(METHOD_COLORS["LongAllele"]),
  "LongAllele_genotyped_not_account" = unname(METHOD_COLORS["LongAllele\n(genotyped)"]),
  "LongAllele_account" = "#67000d",
  "LongAllele_genotyped_account" = "#d94801"
)
PANEL_E_METHOD_LABELS <- c(
  "isoLASER" = "isoLASER",
  "HAPCUT2\n(genotyped)" = "HAPCUT2\n(genotyped)",
  "longcallR" = "longcallR",
  "LongAllele_not_account" = "LongAllele",
  "LongAllele_genotyped_not_account" = "LongAllele\n(genotyped)",
  "LongAllele_account" = "LongAllele",
  "LongAllele_genotyped_account" = "LongAllele\n(genotyped)"
)
COVERAGE_LEVELS <- c("<=20", "21-60", ">60")
SNV_BIN_LEVELS <- c("1-2", "3-5", "6+")
COVERAGE_SIZE_MAP <- c("<=20" = 1.8, "21-60" = 3.0, ">60" = 4.2)
SNV_SHAPE_MAP <- c("1-2" = 0, "3-5" = 17, "6+" = 18)
PANEL_D_MODEL_LEVELS <- c("LongAllele", "LongAllele\n(genotyped)", "longcallR", "HAPCUT2\n(genotyped)", "isoLASER")
PANEL_D_MODEL_COLORS <- METHOD_COLORS[c("LongAllele", "LongAllele\n(genotyped)", "longcallR", "HAPCUT2\n(genotyped)", "isoLASER")]
PANEL_D_MODEL_SHAPES <- c(
  "LongAllele" = 16,
  "LongAllele\n(genotyped)" = 17,
  "longcallR" = 15,
  "HAPCUT2\n(genotyped)" = 18,
  "isoLASER" = 8
)
TABLE_MODEL_LABELS <- c(
  "LongAllele" = "LongAllele",
  "LongAllele\n(genotyped)" = "LongAllele (genotyped)",
  "isoLASER" = "isoLASER",
  "longcallR" = "longcallR",
  "HAPCUT2\n(genotyped)" = "HAPCUT2 (genotyped)"
)

dir.create(FIGURE_DIR, recursive = TRUE, showWarnings = FALSE)
#dir.create(FIGURE_S_DIR, recursive = TRUE, showWarnings = FALSE)
#dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)

parse_hapcut2 <- function(file) {
  lines <- readLines(file)
  result <- list()
  out_idx <- 1

  for (line in lines) {
    if (nchar(line) == 0 || grepl("\\*{5,}", line)) {
      next
    }

    fields <- strsplit(line, "\\s+")[[1]]
    if (
      length(fields) >= 12 &&
      grepl("^[0-9]+$", fields[1]) &&
      grepl("^-?[0-9]+$", fields[2]) &&
      grepl("^-?[0-9]+$", fields[3])
    ) {
      result[[out_idx]] <- data.frame(
        varID = as.integer(fields[1]),
        hap1 = as.integer(fields[2]),
        hap2 = as.integer(fields[3]),
        ID = paste(fields[4], fields[5], fields[6], sep = "_"),
        cov = fields[12],
        stringsAsFactors = FALSE
      )
      out_idx <- out_idx + 1
    }
  }

  dplyr::bind_rows(result)
}

load_truth_tables <- function() {
  true_snv <- read.delim(file.path(LEGACY_DATA_DIR, "variants_truth.tsv"))[, -1] %>%
    mutate(ID = paste(chrom, pos, ref, sep = "_")) %>%
    dplyr::select(geneID, ID, hap)

  truth_cov_tables <- lapply(ALPHA_LEVELS, function(alpha) {
    suffix <- str_remove(alpha, "\\.")
    read.csv(file.path(LEGACY_DATA_DIR, paste0("snv_hap_map_true", suffix, ".csv"))) %>%
      dplyr::select(ID, depth, alt_count) %>%
      arrange(ID, desc(depth)) %>%
      group_by(ID) %>%
      slice_max(depth, n = 1, with_ties = FALSE) %>%
      ungroup() %>%
      dplyr::rename(
        !!paste0("depth", suffix) := depth,
        !!paste0("alt_count", suffix) := alt_count
      )
  })

  names(truth_cov_tables) <- ALPHA_LEVELS

  for (alpha in ALPHA_LEVELS) {
    true_snv <- true_snv %>% left_join(truth_cov_tables[[alpha]], by = "ID")
  }

  snv_per_gene <- true_snv %>%
    distinct(geneID, ID) %>%
    dplyr::count(geneID, name = "n_snv")

  gene_name_map <- bind_rows(lapply(ALPHA_LEVELS, function(alpha) {
    read.csv(file.path(LOCAL_LONGALLELE_PHASABLE_DIR, alpha, "sim_noclf", "summary_statistics.csv"))[, -1] %>%
      dplyr::select(geneID, geneName)
  })) %>%
    distinct(geneID, geneName) %>%
    filter(!is.na(geneID), !is.na(geneName))

  list(true_snv = true_snv, snv_per_gene = snv_per_gene, gene_name_map = gene_name_map)
}

build_panel_a_data <- function(truth_tables) {
  true_snv <- truth_tables$true_snv

  load_longallele_alpha_hat <- function(model_name) {
    bind_rows(lapply(ALPHA_LEVELS, function(alpha) {
      read.csv(file.path(LOCAL_LONGALLELE_PHASABLE_DIR, alpha, model_name, "summary_statistics.csv"))[, -1] %>%
        dplyr::select(geneID, geneName, alpha_hat) %>%
        mutate(alpha = alpha)
    }))
  }

  summary_df_la <- load_longallele_alpha_hat("sim_noclf")
  summary_df_la_snv <- load_longallele_alpha_hat("sim_genotype")

  summary_df_isolaser <- bind_rows(lapply(ALPHA_LEVELS, function(alpha) {
    read.delim(file.path(LOCAL_ISOLASER_PHASABLE_DIR, alpha, "isolaser_out.haplotagged_reads.tab")) %>%
      separate(Gene_name, into = c("geneID", "geneName"), sep = "_", extra = "merge") %>%
      group_by(geneID, geneName, phasing_group) %>%
      dplyr::summarise(
        hap0 = sum(haplotype == 0),
        hap1 = sum(haplotype == 1),
        total_reads = n(),
        .groups = "drop"
      ) %>%
      group_by(geneID, geneName) %>%
      filter(hap0 > 0 & hap1 > 0) %>%
      slice_max(order_by = total_reads, n = 1, with_ties = FALSE) %>%
      mutate(alpha_hat = pmin(hap0, hap1) / total_reads, alpha = alpha) %>%
      ungroup() %>%
      dplyr::select(geneID, geneName, alpha_hat, alpha)
  }))

  summary_df_longcallr <- bind_rows(lapply(ALPHA_LEVELS, function(alpha) {
    read.delim(file.path(LOCAL_LONGCALLR_PHASABLE_DIR, alpha, "longcallr.ase.tsv")) %>%
      dplyr::rename(geneName = X.Gene_name) %>%
      left_join(truth_tables$gene_name_map, by = "geneName") %>%
      mutate(
        total_reads = H1 + H2,
        alpha_hat = pmin(H1, H2) / total_reads,
        alpha = alpha
      ) %>%
      filter(!is.na(geneID), total_reads > 0) %>%
      dplyr::select(geneID, geneName, alpha_hat, alpha)
  }))

  summary_df_hapcut2 <- bind_rows(lapply(ALPHA_LEVELS, function(alpha) {
    read_cov <- read.csv(file.path(LEGACY_DATA_DIR, paste0("snv_hap_map_phasable_", alpha, ".csv"))) %>%
      dplyr::select(ID, geneID, geneName, depth, alt_count) %>%
      mutate(ref_count = depth - alt_count)

    parse_hapcut2(file.path(LEGACY_HAPCUT2_DIR, paste0("haplotype_hapcut2_", alpha, "_phasable"))) %>%
      filter(!is.na(varID), !is.na(hap1)) %>%
      full_join(read_cov, by = "ID") %>%
      filter(!is.na(hap1)) %>%
      mutate(
        hap1_support = ifelse(hap1 == 1, alt_count, ref_count),
        hap2_support = ifelse(hap1 == 1, ref_count, alt_count)
      ) %>%
      group_by(geneID, geneName) %>%
      dplyr::summarise(
        hap1_reads = sum(hap1_support),
        hap2_reads = sum(hap2_support),
        .groups = "drop"
      ) %>%
      rowwise() %>%
      mutate(
        alpha_hat0 = hap1_reads / (hap1_reads + hap2_reads),
        alpha_hat = min(alpha_hat0, 1 - alpha_hat0),
        alpha = alpha
      ) %>%
      ungroup() %>%
      dplyr::select(geneID, geneName, alpha_hat, alpha)
  }))

  summary_df <- bind_rows(
    summary_df_la %>% mutate(model = "LongAllele"),
    summary_df_la_snv %>% mutate(model = "LongAllele\n(genotyped)"),
    summary_df_isolaser %>% mutate(model = "isoLASER"),
    summary_df_longcallr %>% mutate(model = "longcallR"),
    summary_df_hapcut2 %>% mutate(model = "HAPCUT2\n(genotyped)")
  ) %>%
    mutate(
      alpha = factor(alpha, levels = ALPHA_LEVELS),
      model = factor(
        model,
        levels = c("LongAllele", "LongAllele\n(genotyped)", "isoLASER", "longcallR", "HAPCUT2\n(genotyped)")
      )
    )

  summary_df_median <- summary_df %>%
    group_by(model, alpha) %>%
    dplyr::summarise(mu = median(alpha_hat, na.rm = TRUE), .groups = "drop")

  truth_gene_counts <- bind_rows(lapply(ALPHA_LEVELS, function(alpha) {
    read.csv(file.path(LOCAL_LONGALLELE_PHASABLE_DIR, alpha, "sim_noclf", "summary_statistics.csv"))[, -1] %>%
      distinct(geneID) %>%
      dplyr::summarise(truth_gene_n = n()) %>%
      mutate(alpha = alpha)
  }))

  gene_number_table <- summary_df %>%
    group_by(model, alpha) %>%
    dplyr::summarise(reported_gene_n = n_distinct(geneID), .groups = "drop") %>%
    left_join(truth_gene_counts, by = "alpha") %>%
    mutate(
      alpha = factor(alpha, levels = ALPHA_LEVELS),
      model = factor(
        model,
        levels = c("LongAllele", "LongAllele\n(genotyped)", "isoLASER", "longcallR", "HAPCUT2\n(genotyped)")
      )
    ) %>%
    arrange(alpha, model)

  list(
    summary_df = summary_df,
    summary_df_median = summary_df_median,
    gene_number_table = gene_number_table,
    true_snv = true_snv
  )
}

safe_rate <- function(num, den) {
  ifelse(den > 0, num / den, NA_real_)
}

summarise_variant_metrics <- function(df, group_col) {
  group_sym <- rlang::sym(group_col)

  df %>%
    filter(!is.na(!!group_sym)) %>%
    group_by(!!group_sym) %>%
    dplyr::summarise(
      TP = sum(snv_true == 1 & snv_pred == 1, na.rm = TRUE),
      TN = sum(snv_true == 0 & snv_pred == 0, na.rm = TRUE),
      FP = sum(snv_true == 0 & snv_pred == 1, na.rm = TRUE),
      FN = sum(snv_true == 1 & snv_pred == 0, na.rm = TRUE),
      precision = safe_rate(TP, TP + FP),
      recall = safe_rate(TP, TP + FN),
      .groups = "drop"
    ) %>%
    dplyr::rename(stratum = !!group_sym)
}

build_longallele_variant_metrics <- function(truth_tables) {
  true_snv <- truth_tables$true_snv
  snv_per_gene <- truth_tables$snv_per_gene

  bind_rows(lapply(ALPHA_LEVELS, function(alpha) {
    suffix <- str_remove(alpha, "\\.")
    truth_subset <- true_snv %>%
      dplyr::select(ID, geneID, all_of(c(paste0("depth", suffix), paste0("alt_count", suffix))))
    names(truth_subset)[3:4] <- c("depth_truth", "alt_count_truth")

    snv_map <- read.csv(file.path(LOCAL_LONGALLELE_PHASABLE_DIR, alpha, "sim_noclf", "snv_hap_map.csv"))[, -1] %>%
      dplyr::select(geneID, geneName, ID, h_A, h_m, hat_Z_binary, depth, alt_count) %>%
      full_join(truth_subset, by = "ID", suffix = c(".obs", ".truth")) %>%
      mutate(
        geneID = coalesce(geneID.truth, geneID.obs),
        depth = coalesce(depth_truth, depth, 0),
        alt_count = coalesce(alt_count_truth, alt_count, 0),
        snv_true = ifelse(is.na(geneID.truth), 0, 1),
        entropy = ifelse(
          is.na(h_A) | h_A == 0 | h_A == 1,
          0,
          -(h_A * log2(h_A) + (1 - h_A) * log2(1 - h_A))
        ),
        snv_pred = ifelse(is.na(round(h_m * (1 - entropy))), 0, round(h_m * (1 - entropy))),
        coverage_bin = cut(
          alt_count,
          breaks = c(-Inf, 20, 60, Inf),
          labels = COVERAGE_LEVELS,
          right = TRUE
        )
      ) %>%
      group_by(ID) %>%
      slice_max(depth, n = 1, with_ties = FALSE) %>%
      ungroup() %>%
      left_join(snv_per_gene, by = "geneID") %>%
      mutate(
        snv_bin = cut(
          n_snv,
          breaks = c(0, 2, 5, Inf),
          labels = SNV_BIN_LEVELS,
          right = TRUE
        )
      )

    bind_rows(
      summarise_variant_metrics(snv_map, "coverage_bin") %>%
        mutate(stratification = "Coverage"),
      summarise_variant_metrics(snv_map, "snv_bin") %>%
        mutate(stratification = "SNV number")
    ) %>%
      mutate(alpha = alpha, model = "LongAllele")
  }))
}

build_isolaser_variant_metrics <- function(truth_tables) {
  true_snv <- truth_tables$true_snv
  snv_per_gene <- truth_tables$snv_per_gene

  get_info <- function(info, key) {
    match_obj <- regexec(paste0("(^|;)", key, "=([^;]+)"), info)
    matched <- regmatches(info, match_obj)
    vapply(matched, function(x) if (length(x) >= 3) x[3] else NA_character_, "")
  }

  bind_rows(lapply(ALPHA_LEVELS, function(alpha) {
    suffix <- str_remove(alpha, "\\.")
    truth_subset <- true_snv %>%
      dplyr::select(ID, geneID, all_of(c(paste0("depth", suffix), paste0("alt_count", suffix))))
    names(truth_subset)[3:4] <- c("depth_truth", "alt_count_truth")

    dt <- fread(file.path(LOCAL_ISOLASER_PHASABLE_DIR, alpha, "isolaser_out.gvcf"), sep = "\t", skip = "#CHROM")
    dt[, geneID := str_extract(as.character(dt[[10]]), "ENSG\\d+(?=_)")]
    if ("#CHROM" %in% names(dt)) {
      setnames(dt, "#CHROM", "CHROM")
    }

    end_str <- get_info(dt$INFO, "END")
    end_col <- as.integer(ifelse(!is.na(end_str) & nzchar(end_str), end_str, dt$POS))
    dt[, depth := sapply(strsplit(as.character(dt[[10]]), ":"), function(x) if (length(x) >= 4) as.integer(x[4]) else NA_integer_)]
    dt[, alt_count := sapply(strsplit(as.character(dt[[10]]), ":"), function(x) if (length(x) >= 6) as.integer(x[6]) else NA_integer_)]

    res <- dt[, .(
      chrom = CHROM,
      pos = as.integer(POS),
      ref = REF,
      alt = ALT,
      end = end_col,
      depth = depth,
      alt_count = alt_count,
      filter = FILTER,
      geneID = geneID
    )]

    snv_map <- res %>%
      filter(filter == "PASS") %>%
      mutate(
        alt = str_split_i(alt, ",", 1),
        ID = paste(chrom, pos - 1, ref, sep = "_")
      ) %>%
      filter(ref %in% c("A", "C", "G", "T"), nchar(alt) == 1) %>%
      dplyr::select(-filter) %>%
      group_by(ID) %>%
      slice_max(depth, n = 1, with_ties = FALSE) %>%
      ungroup() %>%
      full_join(truth_subset, by = "ID", suffix = c(".obs", ".truth")) %>%
      mutate(
        depth = coalesce(depth_truth, depth, 0),
        alt_count = coalesce(alt_count_truth, alt_count, 0),
        geneID = coalesce(geneID.truth, geneID.obs),
        snv_true = ifelse(is.na(geneID.truth), 0, 1),
        snv_pred = ifelse(is.na(geneID.obs), 0, 1),
        coverage_bin = cut(
          alt_count,
          breaks = c(-Inf, 20, 60, Inf),
          labels = COVERAGE_LEVELS,
          right = TRUE
        )
      ) %>%
      left_join(snv_per_gene, by = "geneID") %>%
      mutate(
        snv_bin = cut(
          n_snv,
          breaks = c(0, 2, 5, Inf),
          labels = SNV_BIN_LEVELS,
          right = TRUE
        )
      )

    bind_rows(
      summarise_variant_metrics(snv_map, "coverage_bin") %>%
        mutate(stratification = "Coverage"),
      summarise_variant_metrics(snv_map, "snv_bin") %>%
        mutate(stratification = "SNV number")
    ) %>%
      mutate(alpha = alpha, model = "isoLASER")
  }))
}

build_longcallr_variant_metrics <- function(truth_tables) {
  true_snv <- truth_tables$true_snv
  snv_per_gene <- truth_tables$snv_per_gene
  gene_name_map <- truth_tables$gene_name_map

  longcallr_gene_ranges <- bind_rows(lapply(ALPHA_LEVELS, function(alpha) {
    fread(file.path(LOCAL_LONGCALLR_PHASABLE_DIR, alpha, "longcallr.gene_coverage.tsv")) %>%
      as_tibble() %>%
      dplyr::rename(geneName = `#Gene_name`, chrom = Chr, start = Start, end = End) %>%
      dplyr::select(geneName, chrom, start, end) %>%
      distinct()
  })) %>%
    distinct() %>%
    inner_join(gene_name_map, by = "geneName") %>%
    mutate(start = as.integer(start), end = as.integer(end))

  bind_rows(lapply(ALPHA_LEVELS, function(alpha) {
    suffix <- str_remove(alpha, "\\.")
    truth_subset <- true_snv %>%
      dplyr::select(ID, geneID, all_of(c(paste0("depth", suffix), paste0("alt_count", suffix))))
    names(truth_subset)[3:4] <- c("depth_truth", "alt_count_truth")

    vcf_dt <- fread(file.path(LOCAL_LONGCALLR_PHASABLE_DIR, alpha, "longcallr.vcf"), skip = "#CHROM")
    get_sample_value <- function(field_name) {
      idx <- vapply(
        strsplit(vcf_dt$FORMAT, ":", fixed = TRUE),
        function(x) match(field_name, x),
        integer(1)
      )
      vals <- strsplit(vcf_dt$Sample, ":", fixed = TRUE)
      vapply(
        seq_along(vals),
        function(i) {
          pos <- idx[i]
          if (is.na(pos) || length(vals[[i]]) < pos) {
            return(NA_character_)
          }
          vals[[i]][pos]
        },
        character(1)
      )
    }

    depth_obs <- suppressWarnings(as.numeric(na_if(get_sample_value("DP"), ".")))
    af <- suppressWarnings(as.numeric(na_if(get_sample_value("AF"), ".")))

    build_call_map <- function(accepted_filters, model_label) {
      snv_map <- tibble(
        chrom = as.character(vcf_dt$`#CHROM`),
        pos = as.integer(vcf_dt$POS),
        ref = as.character(vcf_dt$REF),
        filter = as.character(vcf_dt$FILTER),
        depth_obs = depth_obs,
        alt_count_obs = round(depth_obs * af)
      ) %>%
        mutate(ID = paste(chrom, pos - 1, ref, sep = "_")) %>%
        filter(filter %in% accepted_filters) %>%
        group_by(ID) %>%
        slice_max(depth_obs, n = 1, with_ties = FALSE) %>%
        ungroup()

      calls_dt <- snv_map %>%
        mutate(start = pos, end = pos) %>%
        as.data.table()
      ranges_dt <- as.data.table(longcallr_gene_ranges)
      setkey(ranges_dt, chrom, start, end)
      setkey(calls_dt, chrom, start, end)
      calls_annotated <- foverlaps(calls_dt, ranges_dt, nomatch = NA) %>%
        as_tibble() %>%
        group_by(ID) %>%
        slice_head(n = 1) %>%
        ungroup() %>%
        dplyr::select(ID, geneID_call = geneID)

      snv_eval <- snv_map %>%
        left_join(calls_annotated, by = "ID") %>%
        full_join(truth_subset, by = "ID") %>%
        mutate(
          geneID = coalesce(geneID, geneID_call),
          depth = coalesce(depth_truth, depth_obs, 0),
          alt_count = coalesce(alt_count_truth, alt_count_obs, 0),
          snv_true = ifelse(is.na(depth_truth), 0, 1),
          snv_pred = ifelse(is.na(depth_obs), 0, 1),
          coverage_bin = cut(
            alt_count,
            breaks = c(-Inf, 20, 60, Inf),
            labels = COVERAGE_LEVELS,
            right = TRUE
          )
        ) %>%
        left_join(snv_per_gene, by = "geneID") %>%
        mutate(
          snv_bin = cut(
            n_snv,
            breaks = c(0, 2, 5, Inf),
            labels = SNV_BIN_LEVELS,
            right = TRUE
          )
        )

      bind_rows(
        summarise_variant_metrics(snv_eval, "coverage_bin") %>%
          mutate(stratification = "Coverage"),
        summarise_variant_metrics(snv_eval, "snv_bin") %>%
          mutate(stratification = "SNV number")
      ) %>%
        mutate(alpha = alpha, model = model_label)
    }

    build_call_map("PASS", "longcallR")
  }))
}

build_panel_b_data <- function(truth_tables) {
  bind_rows(
    build_longallele_variant_metrics(truth_tables),
    build_isolaser_variant_metrics(truth_tables),
    build_longcallr_variant_metrics(truth_tables)
  ) %>%
    mutate(
      alpha = factor(alpha, levels = ALPHA_LEVELS),
      stratification = factor(
        stratification,
        levels = c("Coverage", "SNV number"),
        labels = c("# Reads (alt allele)", "# Heterozygous SNVs (per gene)")
      ),
      model = factor(model, levels = names(VARIANT_METHOD_COLORS)),
      stratum = case_when(
        as.character(stratification) == "# Reads (alt allele)" ~ factor(as.character(stratum), levels = COVERAGE_LEVELS),
        as.character(stratification) == "# Heterozygous SNVs (per gene)" ~ factor(as.character(stratum), levels = SNV_BIN_LEVELS)
      ),
      size_group = ifelse(as.character(stratification) == "# Reads (alt allele)", as.character(stratum), NA_character_),
      shape_group = ifelse(as.character(stratification) == "# Heterozygous SNVs (per gene)", "# Heterozygous SNVs", "Reads panel"),
      size_group = factor(size_group, levels = COVERAGE_LEVELS),
      snv_size_group = ifelse(as.character(stratification) == "# Heterozygous SNVs (per gene)", as.character(stratum), NA_character_),
      snv_size_group = factor(snv_size_group, levels = SNV_BIN_LEVELS),
      shape_group = factor(shape_group, levels = c("Reads panel", "# Heterozygous SNVs"))
    ) %>%
    arrange(stratification, alpha, model, stratum)
}

build_panel_c_summary_df <- function(truth_tables) {
  true_snv <- truth_tables$true_snv
  snv_per_gene <- truth_tables$snv_per_gene
  gene_name_map <- truth_tables$gene_name_map

  geneid_dtu <- NULL
  load(file.path(LEGACY_DATA_DIR, "geneid_dtu_phasable.RData"))

  load_longallele_event_data <- function(model_name, model_label) {
    bind_rows(lapply(ALPHA_LEVELS, function(alpha) {
      read.csv(file.path(LOCAL_LONGALLELE_PHASABLE_DIR, alpha, model_name, "summary_statistics.csv"))[, -1] %>%
        mutate(
          imbalanced_gene_pred = factor(ifelse(p_value_gene_adj <= 0.05, 1, 0), levels = c(0, 1)),
          imbalanced_tu_pred = factor(ifelse(p_value_isoform_adj <= 0.05, 1, 0), levels = c(0, 1)),
          n_reads = n_reads_phasable
        ) %>%
        dplyr::select(geneID, geneName, imbalanced_gene_pred, imbalanced_tu_pred, n_reads) %>%
        mutate(
          alpha = alpha,
          imbalanced_gene_truth = factor(ifelse(alpha == 0.5, 0, 1), levels = c(0, 1)),
          imbalanced_tu_truth = factor(ifelse(geneID %in% geneid_dtu, 1, 0), levels = c(0, 1)),
          model = model_label
        )
    }))
  }

  summary_df_la <- load_longallele_event_data("sim_noclf", "LongAllele")
  summary_df_la_snv <- load_longallele_event_data("sim_genotype", "LongAllele\n(genotyped)")

  summary_df_isolaser <- bind_rows(lapply(ALPHA_LEVELS, function(alpha) {
    mi_filtered <- read.delim(file.path(LOCAL_ISOLASER_PHASABLE_DIR, alpha, "isolaser_out.mi_summary_filtered.tab")) %>%
      mutate(
        geneID = str_split_i(Gene_name, pattern = "_", i = 1),
        geneName = str_split_i(Gene_name, pattern = "_", i = 2)
      )

    hap_summary <- read.delim(file.path(LOCAL_ISOLASER_PHASABLE_DIR, alpha, "isolaser_out.haplotagged_reads.tab")) %>%
      separate(Gene_name, into = c("geneID", "geneName"), sep = "_", extra = "merge") %>%
      group_by(geneID, geneName, phasing_group) %>%
      dplyr::summarise(
        hap0 = sum(haplotype == 0),
        hap1 = sum(haplotype == 1),
        n_reads = n(),
        .groups = "drop"
      ) %>%
      group_by(geneID, geneName) %>%
      filter(hap0 > 0 & hap1 > 0) %>%
      slice_max(order_by = n_reads, n = 1, with_ties = FALSE) %>%
      mutate(selected_pg = paste0("HAP-", phasing_group)) %>%
      ungroup() %>%
      left_join(
        mi_filtered %>%
          distinct(geneID, PG) %>%
          mutate(astu_proxy = 1),
        by = c("geneID", "selected_pg" = "PG")
      ) %>%
      mutate(
        p_binom = 2 * pbinom(pmin(hap0, hap1), n_reads, 0.5),
        p_binom_adj = p.adjust(p_binom, method = "BH"),
        imbalanced_gene_pred = factor(ifelse(p_binom_adj <= 0.05, 1, 0), levels = c(0, 1)),
        imbalanced_tu_pred = factor(ifelse(is.na(astu_proxy), 0, 1), levels = c(0, 1)),
        alpha = alpha,
        imbalanced_gene_truth = factor(ifelse(alpha == 0.5, 0, 1), levels = c(0, 1)),
        imbalanced_tu_truth = factor(ifelse(geneID %in% geneid_dtu, 1, 0), levels = c(0, 1)),
        model = "isoLASER"
      ) %>%
      dplyr::select(geneID, geneName, imbalanced_gene_pred, imbalanced_tu_pred, n_reads, alpha, imbalanced_gene_truth, imbalanced_tu_truth, model)
  }))

  summary_df_longcallr <- bind_rows(lapply(ALPHA_LEVELS, function(alpha) {
    gene_cov <- fread(file.path(LOCAL_LONGCALLR_PHASABLE_DIR, alpha, "longcallr.gene_coverage.tsv")) %>%
      as_tibble() %>%
      dplyr::rename(geneName = `#Gene_name`, n_reads = Num_reads) %>%
      left_join(gene_name_map, by = "geneName") %>%
      distinct(geneID, geneName, n_reads)

    ase_pred <- read.delim(file.path(LOCAL_LONGCALLR_PHASABLE_DIR, alpha, "longcallr.ase.tsv")) %>%
      dplyr::rename(geneName = X.Gene_name) %>%
      left_join(gene_name_map, by = "geneName") %>%
      mutate(
        P_value_adj = p.adjust(P_value, method = "BH"),
        imbalanced_gene_pred = ifelse(P_value_adj <= 0.05, 1, 0)
      ) %>%
      dplyr::select(geneID, geneName, imbalanced_gene_pred) %>%
      distinct()

    asj_gene_pred <- read.delim(file.path(LOCAL_LONGCALLR_PHASABLE_DIR, alpha, "longcallr.asj_gene.tsv")) %>%
      dplyr::rename(geneName = X.Gene_name) %>%
      left_join(gene_name_map, by = "geneName") %>%
      mutate(
        P_value_adj = p.adjust(P_value, method = "BH"),
        imbalanced_tu_pred = ifelse(P_value_adj <= 0.05, 1, 0)
      ) %>%
      dplyr::select(geneID, geneName, imbalanced_tu_pred) %>%
      distinct()

    gene_cov %>%
      left_join(ase_pred, by = c("geneID", "geneName")) %>%
      left_join(asj_gene_pred, by = c("geneID", "geneName")) %>%
      mutate(
        imbalanced_gene_pred = factor(ifelse(is.na(imbalanced_gene_pred), 0, imbalanced_gene_pred), levels = c(0, 1)),
        imbalanced_tu_pred = factor(ifelse(is.na(imbalanced_tu_pred), 0, imbalanced_tu_pred), levels = c(0, 1)),
        alpha = alpha,
        imbalanced_gene_truth = factor(ifelse(alpha == 0.5, 0, 1), levels = c(0, 1)),
        imbalanced_tu_truth = factor(ifelse(geneID %in% geneid_dtu, 1, 0), levels = c(0, 1)),
        model = "longcallR"
      ) %>%
      dplyr::select(geneID, geneName, imbalanced_gene_pred, imbalanced_tu_pred, n_reads, alpha, imbalanced_gene_truth, imbalanced_tu_truth, model)
  }))

  summary_df_hapcut2 <- bind_rows(lapply(ALPHA_LEVELS, function(alpha) {
    df <- read.csv(file.path(LEGACY_HAPCUT2_DIR, paste0("hapcut2_reads_", alpha, "_phasable.csv")))[, -1] %>%
      group_by(geneID, geneName, Isoform, ID, hap1, hap2) %>%
      dplyr::summarise(
        n_ref = sum(isRef == 1),
        n_alt = sum(isRef == 0),
        total_reads = n(),
        .groups = "drop"
      )

    df_gene0 <- df %>%
      group_by(geneID, geneName, ID, hap1, hap2) %>%
      dplyr::summarise(
        n_ref = sum(n_ref),
        n_alt = sum(n_alt),
        total_reads = sum(total_reads),
        .groups = "drop"
      ) %>%
      mutate(
        hap1_reads = ifelse(hap1 == 1, n_ref, n_alt),
        hap2_reads = ifelse(hap1 == 1, n_alt, n_ref)
      ) %>%
      group_by(geneID, geneName) %>%
      dplyr::summarise(
        hap1_total = sum(hap1_reads),
        hap2_total = sum(hap2_reads),
        n_reads = hap1_total + hap2_total,
        .groups = "drop"
      ) %>%
      dplyr::rowwise() %>%
      mutate(p_value = binom.test(hap1_total, n_reads, p = 0.5)$p.value) %>%
      ungroup() %>%
      mutate(
        alpha = alpha,
        p_value_adj = p.adjust(p_value, "fdr"),
        imbalanced_gene_pred = factor(ifelse(p_value_adj <= 0.05, 1, 0), levels = c(0, 1)),
        imbalanced_gene_truth = factor(ifelse(alpha == 0.5, 0, 1), levels = c(0, 1))
      ) %>%
      dplyr::select(geneID, geneName, n_reads, alpha, imbalanced_gene_pred, imbalanced_gene_truth)

    df_gene_groups <- df %>%
      mutate(
        hap1_reads = ifelse(hap1 == 1, n_ref, n_alt),
        hap2_reads = ifelse(hap1 == 1, n_alt, n_ref)
      ) %>%
      group_by(geneID, geneName) %>%
      group_split()

    df_gene1 <- purrr::map_dfr(df_gene_groups, function(g) {
      gene_id <- unique(g$geneID)
      gene_name <- unique(g$geneName)
      mat <- g %>%
        group_by(Isoform) %>%
        dplyr::summarise(hap1_total = sum(hap1_reads), hap2_total = sum(hap2_reads), .groups = "drop") %>%
        tibble::column_to_rownames("Isoform") %>%
        as.matrix()
      mat <- mat[rowSums(mat) > 0, colSums(mat) > 0, drop = FALSE]
      p_val <- if (nrow(mat) >= 2 && ncol(mat) == 2) suppressWarnings(chisq.test(mat)$p.value) else NA_real_
      tibble(geneID = gene_id, geneName = gene_name, p_value = p_val)
    }) %>%
      filter(!is.na(p_value)) %>%
      mutate(
        p_adj = p.adjust(p_value, method = "fdr"),
        imbalanced_tu_pred = factor(ifelse(p_adj <= 0.05, 1, 0), levels = c(0, 1))
      )

    df_gene0 %>%
      left_join(df_gene1, by = c("geneID", "geneName")) %>%
      mutate(
        imbalanced_tu_truth = factor(ifelse(geneID %in% geneid_dtu, 1, 0), levels = c(0, 1)),
        model = "HAPCUT2\n(genotyped)"
      ) %>%
      dplyr::select(geneID, geneName, imbalanced_gene_pred, imbalanced_tu_pred, n_reads, alpha, imbalanced_gene_truth, imbalanced_tu_truth, model)
  }))

  summary_df <- bind_rows(summary_df_la, summary_df_la_snv, summary_df_isolaser, summary_df_hapcut2, summary_df_longcallr) %>%
    left_join(snv_per_gene, by = "geneID") %>%
    mutate(
      alpha = factor(alpha, levels = ALPHA_LEVELS),
      model = factor(model, levels = c("LongAllele", "LongAllele\n(genotyped)", "isoLASER", "HAPCUT2\n(genotyped)", "longcallR")),
      coverage = cut(
        n_reads,
        breaks = c(-Inf, 100, 200, Inf),
        labels = c("<=100", "101-200", ">200"),
        right = TRUE
      ),
      n_snv_bin = cut(
        n_snv,
        breaks = c(0, 2, 5, Inf),
        labels = SNV_BIN_LEVELS,
        right = TRUE
      ),
      imbalanced_tu_pred = factor(ifelse(is.na(imbalanced_tu_pred), 0, as.numeric(as.character(imbalanced_tu_pred))), levels = c(0, 1))
    )

  summary_df
}

summarise_panel_source <- function(df, group_cols, truth_col, pred_col) {
  truth_sym <- rlang::sym(truth_col)
  pred_sym <- rlang::sym(pred_col)

  df %>%
    group_by(across(all_of(group_cols))) %>%
    dplyr::summarise(
      method_gene_n = dplyr::n(),
      truth_positive_gene_n = sum(as.numeric(as.character(!!truth_sym)) == 1, na.rm = TRUE),
      truth_negative_gene_n = sum(as.numeric(as.character(!!truth_sym)) == 0, na.rm = TRUE),
      predicted_positive_gene_n = sum(as.numeric(as.character(!!pred_sym)) == 1, na.rm = TRUE),
      predicted_negative_gene_n = sum(as.numeric(as.character(!!pred_sym)) == 0, na.rm = TRUE),
      TP = sum(as.numeric(as.character(!!pred_sym)) == 1 & as.numeric(as.character(!!truth_sym)) == 1, na.rm = TRUE),
      TN = sum(as.numeric(as.character(!!pred_sym)) == 0 & as.numeric(as.character(!!truth_sym)) == 0, na.rm = TRUE),
      FP = sum(as.numeric(as.character(!!pred_sym)) == 1 & as.numeric(as.character(!!truth_sym)) == 0, na.rm = TRUE),
      FN = sum(as.numeric(as.character(!!pred_sym)) == 0 & as.numeric(as.character(!!truth_sym)) == 1, na.rm = TRUE),
      precision = safe_rate(TP, TP + FP),
      recall = safe_rate(TP, TP + FN),
      F1 = safe_rate(2 * TP, 2 * TP + FP + FN),
      .groups = "drop"
    )
}

build_panel_c_data <- function(summary_df) {

  metrics_reads_gene <- summary_df %>%
    group_by(model, coverage) %>%
    dplyr::summarise(
      TP = sum(imbalanced_gene_pred == 1 & imbalanced_gene_truth == 1, na.rm = TRUE),
      FP = sum(imbalanced_gene_pred == 1 & imbalanced_gene_truth == 0, na.rm = TRUE),
      FN = sum(imbalanced_gene_pred == 0 & imbalanced_gene_truth == 1, na.rm = TRUE),
      precision = safe_rate(TP, TP + FP),
      recall = safe_rate(TP, TP + FN),
      .groups = "drop"
    ) %>%
    transmute(model, panel = "ASE\n# Reads", stratum = coverage, precision, recall)

  metrics_reads_tu <- summary_df %>%
    group_by(model, coverage) %>%
    dplyr::summarise(
      TP = sum(imbalanced_tu_pred == 1 & imbalanced_tu_truth == 1, na.rm = TRUE),
      FP = sum(imbalanced_tu_pred == 1 & imbalanced_tu_truth == 0, na.rm = TRUE),
      FN = sum(imbalanced_tu_pred == 0 & imbalanced_tu_truth == 1, na.rm = TRUE),
      precision = safe_rate(TP, TP + FP),
      recall = safe_rate(TP, TP + FN),
      .groups = "drop"
    ) %>%
    transmute(model, panel = "ASTU\n# Reads", stratum = coverage, precision, recall)

  metrics_snv_gene <- summary_df %>%
    filter(!is.na(n_snv_bin)) %>%
    group_by(model, n_snv_bin) %>%
    dplyr::summarise(
      TP = sum(imbalanced_gene_pred == 1 & imbalanced_gene_truth == 1, na.rm = TRUE),
      FP = sum(imbalanced_gene_pred == 1 & imbalanced_gene_truth == 0, na.rm = TRUE),
      FN = sum(imbalanced_gene_pred == 0 & imbalanced_gene_truth == 1, na.rm = TRUE),
      precision = safe_rate(TP, TP + FP),
      recall = safe_rate(TP, TP + FN),
      .groups = "drop"
    ) %>%
    transmute(model, panel = "ASE\n# Heterozygous SNVs", stratum = n_snv_bin, precision, recall)

  metrics_snv_tu <- summary_df %>%
    filter(!is.na(n_snv_bin)) %>%
    group_by(model, n_snv_bin) %>%
    dplyr::summarise(
      TP = sum(imbalanced_tu_pred == 1 & imbalanced_tu_truth == 1, na.rm = TRUE),
      FP = sum(imbalanced_tu_pred == 1 & imbalanced_tu_truth == 0, na.rm = TRUE),
      FN = sum(imbalanced_tu_pred == 0 & imbalanced_tu_truth == 1, na.rm = TRUE),
      precision = safe_rate(TP, TP + FP),
      recall = safe_rate(TP, TP + FN),
      .groups = "drop"
    ) %>%
    transmute(model, panel = "ASTU\n# Heterozygous SNVs", stratum = n_snv_bin, precision, recall)

  bind_rows(metrics_reads_gene, metrics_reads_tu, metrics_snv_gene, metrics_snv_tu) %>%
    mutate(
      assay = ifelse(grepl("^ASE", panel), "ASE", "ASTU"),
      stratification = ifelse(grepl("Reads$", panel), "# Reads (gene)", "# Heterozygous SNVs"),
      assay = factor(assay, levels = c("ASE", "ASTU")),
      stratification = factor(stratification, levels = c("# Reads (gene)", "# Heterozygous SNVs")),
      panel = factor(panel, levels = c("ASE\n# Reads", "ASTU\n# Reads", "ASE\n# Heterozygous SNVs", "ASTU\n# Heterozygous SNVs")),
      read_size_group = ifelse(grepl("# Reads$", as.character(panel)), as.character(stratum), NA_character_),
      snv_size_group = ifelse(grepl("SNVs$", as.character(panel)), as.character(stratum), NA_character_),
      read_size_group = factor(read_size_group, levels = c("<=100", "101-200", ">200")),
      snv_size_group = factor(snv_size_group, levels = SNV_BIN_LEVELS),
      point_shape = ifelse(grepl("SNVs$", as.character(panel)), "SNV", "Reads")
    )
}

build_panel_c_source_data <- function(summary_df) {
  source_reads_gene <- summarise_panel_source(
    summary_df %>% filter(!is.na(coverage)),
    c("model", "coverage"),
    "imbalanced_gene_truth",
    "imbalanced_gene_pred"
  ) %>%
    transmute(
      model,
      assay = "ASE",
      stratification = "# Reads (gene)",
      stratum = as.character(coverage),
      method_gene_n,
      truth_positive_gene_n,
      truth_negative_gene_n,
      predicted_positive_gene_n,
      predicted_negative_gene_n,
      TP, TN, FP, FN, precision, recall, F1
    )

  source_reads_tu <- summarise_panel_source(
    summary_df %>% filter(!is.na(coverage)),
    c("model", "coverage"),
    "imbalanced_tu_truth",
    "imbalanced_tu_pred"
  ) %>%
    transmute(
      model,
      assay = "ASTU",
      stratification = "# Reads (gene)",
      stratum = as.character(coverage),
      method_gene_n,
      truth_positive_gene_n,
      truth_negative_gene_n,
      predicted_positive_gene_n,
      predicted_negative_gene_n,
      TP, TN, FP, FN, precision, recall, F1
    )

  source_snv_gene <- summarise_panel_source(
    summary_df %>% filter(!is.na(n_snv_bin)),
    c("model", "n_snv_bin"),
    "imbalanced_gene_truth",
    "imbalanced_gene_pred"
  ) %>%
    transmute(
      model,
      assay = "ASE",
      stratification = "# Heterozygous SNVs",
      stratum = as.character(n_snv_bin),
      method_gene_n,
      truth_positive_gene_n,
      truth_negative_gene_n,
      predicted_positive_gene_n,
      predicted_negative_gene_n,
      TP, TN, FP, FN, precision, recall, F1
    )

  source_snv_tu <- summarise_panel_source(
    summary_df %>% filter(!is.na(n_snv_bin)),
    c("model", "n_snv_bin"),
    "imbalanced_tu_truth",
    "imbalanced_tu_pred"
  ) %>%
    transmute(
      model,
      assay = "ASTU",
      stratification = "# Heterozygous SNVs",
      stratum = as.character(n_snv_bin),
      method_gene_n,
      truth_positive_gene_n,
      truth_negative_gene_n,
      predicted_positive_gene_n,
      predicted_negative_gene_n,
      TP, TN, FP, FN, precision, recall, F1
    )

  bind_rows(source_reads_gene, source_reads_tu, source_snv_gene, source_snv_tu) %>%
    mutate(
      assay = factor(assay, levels = c("ASE", "ASTU")),
      stratification = factor(stratification, levels = c("# Reads (gene)", "# Heterozygous SNVs")),
      stratum = factor(
        stratum,
        levels = c("<=100", "101-200", ">200", SNV_BIN_LEVELS)
      ),
      model = factor(model, levels = c("LongAllele", "LongAllele\n(genotyped)", "isoLASER", "HAPCUT2\n(genotyped)", "longcallR"))
    ) %>%
    arrange(assay, stratification, stratum, model)
}

build_panel_d_data <- function() {
  safe_rate <- function(num, den) ifelse(den > 0, num / den, NA_real_)
  metric_summary <- function(df, truth_col, pred_col, assay, model, mode) {
    tp <- sum(df[[pred_col]] == 1 & df[[truth_col]] == 1, na.rm = TRUE)
    fp <- sum(df[[pred_col]] == 1 & df[[truth_col]] == 0, na.rm = TRUE)
    fn <- sum(df[[pred_col]] == 0 & df[[truth_col]] == 1, na.rm = TRUE)

    tibble(
      assay = assay,
      model = model,
      mode = mode,
      TP = tp,
      FP = fp,
      FN = fn,
      precision = safe_rate(tp, tp + fp),
      recall = safe_rate(tp, tp + fn),
      F1 = safe_rate(2 * tp, 2 * tp + fp + fn)
    )
  }

  local_data_dir <- file.path(PROJECT_ROOT, "data")
  snv_per_gene <- read.delim(file.path(LEGACY_DATA_DIR, "variants_truth.tsv")) %>%
    dplyr::count(geneID, name = "n_snv")
  geneid_dtu <- NULL
  load(file.path(local_data_dir, "geneid_dtu_partial_phasable.RData"))

  results_phasability_df <- read.csv(file.path(local_data_dir, "results_phasability_df_partial_phasable_truth.csv")) %>%
    mutate(
      alpha = as.character(alpha),
      total_reads_log = log10(total_reads + 1)
    ) %>%
    group_by(alpha) %>%
    mutate(
      m_total_reads_log = median(total_reads_log),
      m_phasable_reads_pct = median(phasable_reads_pct)
    ) %>%
    ungroup() %>%
    mutate(
      gene_type = case_when(
        phasable_reads_pct >= m_phasable_reads_pct & total_reads_log >= m_total_reads_log ~ "HighPct_HighCov",
        phasable_reads_pct >= m_phasable_reads_pct & total_reads_log < m_total_reads_log ~ "HighPct_LowCov",
        phasable_reads_pct < m_phasable_reads_pct & total_reads_log >= m_total_reads_log ~ "LowPct_HighCov",
        TRUE ~ "LowPct_LowCov"
      )
    )

  load_longallele_partial <- function(model_name, model_label) {
    bind_rows(lapply(ALPHA_LEVELS, function(alpha) {
      results_phasability_subdf <- results_phasability_df %>%
        filter(alpha == !!alpha) %>%
        transmute(geneID = gene_id, geneName = gene_name)

      read.csv(file.path(LOCAL_LONGALLELE_PARTIAL_DIR, alpha, model_name, "summary_statistics.csv"))[, -1] %>%
        mutate(
          alpha = alpha,
          imbalanced_gene_pred_account0 = as.numeric(p_value_gene_adj <= 0.05),
          imbalanced_gene_pred_account1 = case_when(
            p_value_gene_adj <= 0.05 & alpha_hat_high < 0.5 ~ 1,
            p_value_gene_adj > 0.05 ~ 0,
            TRUE ~ NA_real_
          ),
          imbalanced_tu_pred_account0 = as.numeric(p_value_isoform_adj <= 0.05),
          imbalanced_tu_pred_account1 = case_when(
            p_value_isoform_adj_high <= 0.05 ~ 1,
            p_value_isoform_adj_low > 0.05 ~ 0,
            TRUE ~ NA_real_
          ),
          imbalanced_gene_truth = as.numeric(alpha != "0.5"),
          imbalanced_tu_truth = as.numeric(geneID %in% geneid_dtu),
          model = model_label
        ) %>%
        dplyr::select(geneID, geneName, model, alpha, n_reads, n_snvs, starts_with("imbalanced_")) %>%
        left_join(results_phasability_subdf, by = c("geneID", "geneName"))
    }))
  }

  la <- load_longallele_partial("sim_noclf", "LongAllele")
  la_genotyped <- load_longallele_partial("sim_genotype", "LongAllele\n(genotyped)")
  la_all <- bind_rows(la, la_genotyped)

  la_metrics <- bind_rows(
    metric_summary(la_all %>% filter(model == "LongAllele", !is.na(imbalanced_gene_pred_account0)), "imbalanced_gene_truth", "imbalanced_gene_pred_account0", "ASE", "LongAllele", "Not account"),
    metric_summary(la_all %>% filter(model == "LongAllele", !is.na(imbalanced_gene_pred_account1)), "imbalanced_gene_truth", "imbalanced_gene_pred_account1", "ASE", "LongAllele", "Account"),
    metric_summary(la_all %>% filter(model == "LongAllele\n(genotyped)", !is.na(imbalanced_gene_pred_account0)), "imbalanced_gene_truth", "imbalanced_gene_pred_account0", "ASE", "LongAllele\n(genotyped)", "Not account"),
    metric_summary(la_all %>% filter(model == "LongAllele\n(genotyped)", !is.na(imbalanced_gene_pred_account1)), "imbalanced_gene_truth", "imbalanced_gene_pred_account1", "ASE", "LongAllele\n(genotyped)", "Account"),
    metric_summary(la_all %>% filter(model == "LongAllele", !is.na(imbalanced_tu_pred_account0)), "imbalanced_tu_truth", "imbalanced_tu_pred_account0", "ASTU", "LongAllele", "Not account"),
    metric_summary(la_all %>% filter(model == "LongAllele", !is.na(imbalanced_tu_pred_account1)), "imbalanced_tu_truth", "imbalanced_tu_pred_account1", "ASTU", "LongAllele", "Account"),
    metric_summary(la_all %>% filter(model == "LongAllele\n(genotyped)", !is.na(imbalanced_tu_pred_account0)), "imbalanced_tu_truth", "imbalanced_tu_pred_account0", "ASTU", "LongAllele\n(genotyped)", "Not account"),
    metric_summary(la_all %>% filter(model == "LongAllele\n(genotyped)", !is.na(imbalanced_tu_pred_account1)), "imbalanced_tu_truth", "imbalanced_tu_pred_account1", "ASTU", "LongAllele\n(genotyped)", "Account")
  )

  name_map <- read.table(file.path(local_data_dir, "chr6_gene_isoform_var_partial_phasable.txt"))
  colnames(name_map) <- c("transcript_id", "geneID", "geneName", "isoform_name", "phasable")
  name_map <- distinct(name_map, geneID, geneName)

  longcallr_df <- bind_rows(lapply(ALPHA_LEVELS, function(alpha) {
    gene_cov <- fread(file.path(LOCAL_LONGCALLR_PARTIAL_DIR, alpha, "longcallr.gene_coverage.tsv")) %>%
      as_tibble() %>%
      dplyr::rename(geneName = `#Gene_name`, n_reads = Num_reads) %>%
      left_join(name_map, by = "geneName") %>%
      distinct(geneID, geneName, n_reads)

    ase_pred <- read.delim(file.path(LOCAL_LONGCALLR_PARTIAL_DIR, alpha, "longcallr.ase.tsv")) %>%
      dplyr::rename(geneName = X.Gene_name) %>%
      left_join(name_map, by = "geneName") %>%
      mutate(P_value_adj = p.adjust(P_value, method = "BH")) %>%
      transmute(geneID, geneName, imbalanced_gene_pred = as.numeric(P_value_adj <= 0.05)) %>%
      distinct()

    asj_pred <- read.delim(file.path(LOCAL_LONGCALLR_PARTIAL_DIR, alpha, "longcallr.asj_gene.tsv")) %>%
      dplyr::rename(geneName = X.Gene_name) %>%
      left_join(name_map, by = "geneName") %>%
      mutate(P_value_adj = p.adjust(P_value, method = "BH")) %>%
      transmute(geneID, geneName, imbalanced_tu_pred = as.numeric(P_value_adj <= 0.05)) %>%
      distinct()

    gene_cov %>%
      left_join(ase_pred, by = c("geneID", "geneName")) %>%
      left_join(asj_pred, by = c("geneID", "geneName")) %>%
      left_join(snv_per_gene, by = "geneID") %>%
      mutate(
        alpha = alpha,
        imbalanced_gene_pred = ifelse(is.na(imbalanced_gene_pred), 0, imbalanced_gene_pred),
        imbalanced_tu_pred = ifelse(is.na(imbalanced_tu_pred), 0, imbalanced_tu_pred),
        imbalanced_gene_truth = as.numeric(alpha != "0.5"),
        imbalanced_tu_truth = as.numeric(geneID %in% geneid_dtu)
      )
  }))

  longcallr_metrics <- bind_rows(
    metric_summary(longcallr_df, "imbalanced_gene_truth", "imbalanced_gene_pred", "ASE", "longcallR", "Not account"),
    metric_summary(longcallr_df, "imbalanced_tu_truth", "imbalanced_tu_pred", "ASTU", "longcallR", "Not account")
  )

  hapcut2_df <- bind_rows(lapply(ALPHA_LEVELS, function(alpha) {
    df <- read.csv(file.path(LOCAL_HAPCUT2_PARTIAL_DIR, alpha, paste0("hapcut2_reads_", alpha, "_partial_phasable.csv")))[, -1]

    df_gene0 <- df %>%
      group_by(geneID, geneName, ID, hap1, hap2) %>%
      dplyr::summarise(
        n_ref = sum(isRef == 1),
        n_alt = sum(isRef == 0),
        total_reads = n(),
        .groups = "drop"
      ) %>%
      mutate(
        hap1_reads = ifelse(hap1 == 1, n_ref, n_alt),
        hap2_reads = ifelse(hap1 == 1, n_alt, n_ref)
      ) %>%
      group_by(geneID, geneName) %>%
      dplyr::summarise(
        hap1_total = sum(hap1_reads),
        hap2_total = sum(hap2_reads),
        n_reads = hap1_total + hap2_total,
        .groups = "drop"
      ) %>%
      rowwise() %>%
      mutate(p_value = binom.test(hap1_total, n_reads, p = 0.5)$p.value) %>%
      ungroup() %>%
      mutate(
        alpha = alpha,
        imbalanced_gene_pred = as.numeric(p.adjust(p_value, "fdr") <= 0.05),
        imbalanced_gene_truth = as.numeric(alpha != "0.5")
      )

    df_gene1 <- df %>%
      group_by(geneID, geneName) %>%
      group_split() %>%
      purrr::map_dfr(function(g) {
        mat <- g %>%
          mutate(
            hap1_reads = ifelse(hap1 == 1, isRef == 1, isRef == 0),
            hap2_reads = ifelse(hap1 == 1, isRef == 0, isRef == 1)
          ) %>%
          group_by(Isoform) %>%
          dplyr::summarise(hap1_total = sum(hap1_reads), hap2_total = sum(hap2_reads), .groups = "drop") %>%
          tibble::column_to_rownames("Isoform") %>%
          as.matrix()
        mat <- mat[rowSums(mat) > 0, colSums(mat) > 0, drop = FALSE]
        p_val <- if (nrow(mat) >= 2 && ncol(mat) == 2) suppressWarnings(chisq.test(mat)$p.value) else NA_real_
        tibble(geneID = unique(g$geneID), geneName = unique(g$geneName), p_value = p_val)
      }) %>%
      filter(!is.na(p_value)) %>%
      mutate(imbalanced_tu_pred = as.numeric(p.adjust(p_value, "fdr") <= 0.05))

    df_gene0 %>%
      left_join(df_gene1, by = c("geneID", "geneName")) %>%
      left_join(snv_per_gene, by = "geneID") %>%
      mutate(
        imbalanced_tu_pred = ifelse(is.na(imbalanced_tu_pred), 0, imbalanced_tu_pred),
        imbalanced_tu_truth = as.numeric(geneID %in% geneid_dtu)
      )
  }))

  hapcut2_metrics <- bind_rows(
    metric_summary(hapcut2_df, "imbalanced_gene_truth", "imbalanced_gene_pred", "ASE", "HAPCUT2\n(genotyped)", "Not account"),
    metric_summary(hapcut2_df, "imbalanced_tu_truth", "imbalanced_tu_pred", "ASTU", "HAPCUT2\n(genotyped)", "Not account")
  )

  raw_counts <- bind_rows(la_metrics, longcallr_metrics, hapcut2_metrics) %>%
    mutate(
      assay = factor(assay, levels = c("ASE", "ASTU")),
      model = factor(model, levels = PANEL_D_MODEL_LEVELS),
      mode = factor(mode, levels = c("Not account", "Account"))
    ) %>%
    arrange(assay, model, mode)

  arrows <- raw_counts %>%
    filter(model %in% c("LongAllele", "LongAllele\n(genotyped)"), mode == "Not account") %>%
    dplyr::select(assay, model, recall_start = recall, precision_start = precision) %>%
    inner_join(
      raw_counts %>%
        filter(model %in% c("LongAllele", "LongAllele\n(genotyped)"), mode == "Account") %>%
        dplyr::select(assay, model, recall_end = recall, precision_end = precision),
      by = c("assay", "model")
    )

  plot_df <- raw_counts %>%
    mutate(
      model = factor(as.character(model), levels = PANEL_D_MODEL_LEVELS),
      assay = factor(assay, levels = c("ASE", "ASTU")),
      mode = factor(mode, levels = c("Not account", "Account"))
    )

  list(
    plot_df = plot_df,
    arrows = arrows,
    raw_counts = raw_counts,
    results_phasability_df = results_phasability_df,
    la_all = la_all,
    longcallr_df = longcallr_df,
    hapcut2_df = hapcut2_df
  )
}

build_panel_d_source_data <- function(panel_d_data) {
  la_source <- bind_rows(
    panel_d_data$la_all %>%
      filter(model == "LongAllele", !is.na(imbalanced_gene_pred_account0)) %>%
      transmute(assay = "ASE", model = "LongAllele", mode = "Not account", truth = imbalanced_gene_truth, pred = imbalanced_gene_pred_account0),
    panel_d_data$la_all %>%
      filter(model == "LongAllele", !is.na(imbalanced_gene_pred_account1)) %>%
      transmute(assay = "ASE", model = "LongAllele", mode = "Account", truth = imbalanced_gene_truth, pred = imbalanced_gene_pred_account1),
    panel_d_data$la_all %>%
      filter(model == "LongAllele\n(genotyped)", !is.na(imbalanced_gene_pred_account0)) %>%
      transmute(assay = "ASE", model = "LongAllele\n(genotyped)", mode = "Not account", truth = imbalanced_gene_truth, pred = imbalanced_gene_pred_account0),
    panel_d_data$la_all %>%
      filter(model == "LongAllele\n(genotyped)", !is.na(imbalanced_gene_pred_account1)) %>%
      transmute(assay = "ASE", model = "LongAllele\n(genotyped)", mode = "Account", truth = imbalanced_gene_truth, pred = imbalanced_gene_pred_account1),
    panel_d_data$la_all %>%
      filter(model == "LongAllele", !is.na(imbalanced_tu_pred_account0)) %>%
      transmute(assay = "ASTU", model = "LongAllele", mode = "Not account", truth = imbalanced_tu_truth, pred = imbalanced_tu_pred_account0),
    panel_d_data$la_all %>%
      filter(model == "LongAllele", !is.na(imbalanced_tu_pred_account1)) %>%
      transmute(assay = "ASTU", model = "LongAllele", mode = "Account", truth = imbalanced_tu_truth, pred = imbalanced_tu_pred_account1),
    panel_d_data$la_all %>%
      filter(model == "LongAllele\n(genotyped)", !is.na(imbalanced_tu_pred_account0)) %>%
      transmute(assay = "ASTU", model = "LongAllele\n(genotyped)", mode = "Not account", truth = imbalanced_tu_truth, pred = imbalanced_tu_pred_account0),
    panel_d_data$la_all %>%
      filter(model == "LongAllele\n(genotyped)", !is.na(imbalanced_tu_pred_account1)) %>%
      transmute(assay = "ASTU", model = "LongAllele\n(genotyped)", mode = "Account", truth = imbalanced_tu_truth, pred = imbalanced_tu_pred_account1)
  )

  longcallr_source <- bind_rows(
    panel_d_data$longcallr_df %>%
      transmute(assay = "ASE", model = "longcallR", mode = "Not account", truth = imbalanced_gene_truth, pred = imbalanced_gene_pred),
    panel_d_data$longcallr_df %>%
      transmute(assay = "ASTU", model = "longcallR", mode = "Not account", truth = imbalanced_tu_truth, pred = imbalanced_tu_pred)
  )

  hapcut2_source <- bind_rows(
    panel_d_data$hapcut2_df %>%
      transmute(assay = "ASE", model = "HAPCUT2\n(genotyped)", mode = "Not account", truth = imbalanced_gene_truth, pred = imbalanced_gene_pred),
    panel_d_data$hapcut2_df %>%
      transmute(assay = "ASTU", model = "HAPCUT2\n(genotyped)", mode = "Not account", truth = imbalanced_tu_truth, pred = imbalanced_tu_pred)
  )

  bind_rows(la_source, longcallr_source, hapcut2_source) %>%
    mutate(
      truth = as.numeric(truth),
      pred = as.numeric(pred)
    ) %>%
    group_by(assay, model, mode) %>%
    dplyr::summarise(
      method_gene_n = dplyr::n(),
      truth_positive_gene_n = sum(truth == 1, na.rm = TRUE),
      truth_negative_gene_n = sum(truth == 0, na.rm = TRUE),
      predicted_positive_gene_n = sum(pred == 1, na.rm = TRUE),
      predicted_negative_gene_n = sum(pred == 0, na.rm = TRUE),
      TP = sum(pred == 1 & truth == 1, na.rm = TRUE),
      TN = sum(pred == 0 & truth == 0, na.rm = TRUE),
      FP = sum(pred == 1 & truth == 0, na.rm = TRUE),
      FN = sum(pred == 0 & truth == 1, na.rm = TRUE),
      precision = safe_rate(TP, TP + FP),
      recall = safe_rate(TP, TP + FN),
      F1 = safe_rate(2 * TP, 2 * TP + FP + FN),
      .groups = "drop"
    ) %>%
    mutate(
      assay = factor(assay, levels = c("ASE", "ASTU")),
      model = factor(model, levels = PANEL_D_MODEL_LEVELS),
      mode = factor(mode, levels = c("Not account", "Account"))
    ) %>%
    arrange(assay, model, mode)
}

build_panel_d_stratified_source_data <- function(panel_d_data) {
  add_bins <- function(df, n_snv_col = "n_snv") {
    df %>%
      mutate(
        coverage = cut(
          n_reads,
          breaks = c(-Inf, 100, 200, Inf),
          labels = c("<=100", "101-200", ">200"),
          right = TRUE
        ),
        n_snv_bin = cut(
          .data[[n_snv_col]],
          breaks = c(0, 2, 5, Inf),
          labels = SNV_BIN_LEVELS,
          right = TRUE
        )
      )
  }

  la_df <- add_bins(panel_d_data$la_all, "n_snvs")
  longcallr_df <- add_bins(panel_d_data$longcallr_df, "n_snv")
  hapcut2_df <- add_bins(panel_d_data$hapcut2_df, "n_snv")

  bind_and_label <- function(df, assay, model, mode, truth_col, pred_col) {
    df %>%
      transmute(
        assay = assay,
        model = model,
        mode = mode,
        coverage,
        n_snv_bin,
        truth = .data[[truth_col]],
        pred = .data[[pred_col]]
      )
  }

  combined <- bind_rows(
    bind_and_label(la_df %>% filter(model == "LongAllele", !is.na(imbalanced_gene_pred_account0)), "ASE", "LongAllele", "Not account", "imbalanced_gene_truth", "imbalanced_gene_pred_account0"),
    bind_and_label(la_df %>% filter(model == "LongAllele", !is.na(imbalanced_gene_pred_account1)), "ASE", "LongAllele", "Account", "imbalanced_gene_truth", "imbalanced_gene_pred_account1"),
    bind_and_label(la_df %>% filter(model == "LongAllele\n(genotyped)", !is.na(imbalanced_gene_pred_account0)), "ASE", "LongAllele\n(genotyped)", "Not account", "imbalanced_gene_truth", "imbalanced_gene_pred_account0"),
    bind_and_label(la_df %>% filter(model == "LongAllele\n(genotyped)", !is.na(imbalanced_gene_pred_account1)), "ASE", "LongAllele\n(genotyped)", "Account", "imbalanced_gene_truth", "imbalanced_gene_pred_account1"),
    bind_and_label(la_df %>% filter(model == "LongAllele", !is.na(imbalanced_tu_pred_account0)), "ASTU", "LongAllele", "Not account", "imbalanced_tu_truth", "imbalanced_tu_pred_account0"),
    bind_and_label(la_df %>% filter(model == "LongAllele", !is.na(imbalanced_tu_pred_account1)), "ASTU", "LongAllele", "Account", "imbalanced_tu_truth", "imbalanced_tu_pred_account1"),
    bind_and_label(la_df %>% filter(model == "LongAllele\n(genotyped)", !is.na(imbalanced_tu_pred_account0)), "ASTU", "LongAllele\n(genotyped)", "Not account", "imbalanced_tu_truth", "imbalanced_tu_pred_account0"),
    bind_and_label(la_df %>% filter(model == "LongAllele\n(genotyped)", !is.na(imbalanced_tu_pred_account1)), "ASTU", "LongAllele\n(genotyped)", "Account", "imbalanced_tu_truth", "imbalanced_tu_pred_account1"),
    bind_and_label(longcallr_df, "ASE", "longcallR", "Not account", "imbalanced_gene_truth", "imbalanced_gene_pred"),
    bind_and_label(longcallr_df, "ASTU", "longcallR", "Not account", "imbalanced_tu_truth", "imbalanced_tu_pred"),
    bind_and_label(hapcut2_df, "ASE", "HAPCUT2\n(genotyped)", "Not account", "imbalanced_gene_truth", "imbalanced_gene_pred"),
    bind_and_label(hapcut2_df, "ASTU", "HAPCUT2\n(genotyped)", "Not account", "imbalanced_tu_truth", "imbalanced_tu_pred")
  ) %>%
    mutate(
      truth = as.numeric(truth),
      pred = as.numeric(pred)
    )

  summarise_strata <- function(df, strata_col, strat_label) {
    df %>%
      filter(!is.na(.data[[strata_col]])) %>%
      group_by(assay, model, mode, stratum = .data[[strata_col]]) %>%
      dplyr::summarise(
        method_gene_n = dplyr::n(),
        truth_positive_gene_n = sum(truth == 1, na.rm = TRUE),
        truth_negative_gene_n = sum(truth == 0, na.rm = TRUE),
        predicted_positive_gene_n = sum(pred == 1, na.rm = TRUE),
        predicted_negative_gene_n = sum(pred == 0, na.rm = TRUE),
        TP = sum(pred == 1 & truth == 1, na.rm = TRUE),
        TN = sum(pred == 0 & truth == 0, na.rm = TRUE),
        FP = sum(pred == 1 & truth == 0, na.rm = TRUE),
        FN = sum(pred == 0 & truth == 1, na.rm = TRUE),
        precision = safe_rate(TP, TP + FP),
        recall = safe_rate(TP, TP + FN),
        F1 = safe_rate(2 * TP, 2 * TP + FP + FN),
        .groups = "drop"
      ) %>%
      mutate(stratification = strat_label)
  }

  bind_rows(
    summarise_strata(combined, "coverage", "# Reads (gene)"),
    summarise_strata(combined, "n_snv_bin", "# Heterozygous SNVs")
  ) %>%
    mutate(
      assay = factor(assay, levels = c("ASE", "ASTU")),
      model = factor(model, levels = PANEL_D_MODEL_LEVELS),
      mode = factor(mode, levels = c("Not account", "Account")),
      stratification = factor(stratification, levels = c("# Reads (gene)", "# Heterozygous SNVs")),
      stratum = factor(stratum, levels = c("<=100", "101-200", ">200", SNV_BIN_LEVELS))
    ) %>%
    arrange(assay, stratification, stratum, model, mode)
}

build_panel_e_data <- function(truth_tables) {
  gene_name_map <- truth_tables$gene_name_map
  geneid_dtu <- NULL
  load(file.path(LEGACY_DATA_DIR, "geneid_dtu_partial_phasable.RData"))

  gene_type_df <- read.csv(file.path(LEGACY_DATA_DIR, "results_phasability_df_partial_phasable_truth.csv")) %>%
    mutate(
      total_reads_log = log10(total_reads + 1),
      alpha = as.character(alpha)
    ) %>%
    group_by(alpha) %>%
    mutate(
      m_total_reads_log = median(total_reads_log),
      m_phasable_reads_pct = median(phasable_reads_pct)
    ) %>%
    ungroup() %>%
    mutate(
      gene_type = case_when(
        phasable_reads_pct >= m_phasable_reads_pct & total_reads_log >= m_total_reads_log ~ "HighPct_HighCov",
        phasable_reads_pct >= m_phasable_reads_pct & total_reads_log < m_total_reads_log ~ "HighPct_LowCov",
        phasable_reads_pct < m_phasable_reads_pct & total_reads_log >= m_total_reads_log ~ "LowPct_HighCov",
        TRUE ~ "LowPct_LowCov"
      )
    ) %>%
    filter(alpha == "0.5") %>%
    transmute(
      geneID = gene_id,
      geneName = gene_name,
      gene_type = factor(
        gene_type,
        levels = c("LowPct_LowCov", "HighPct_LowCov", "LowPct_HighCov", "HighPct_HighCov")
      )
    )

  summarise_fpr <- function(df, method_key, phasability_account, assay, truth_col, pred_col) {
    df %>%
      left_join(gene_type_df, by = c("geneID", "geneName")) %>%
      filter(!is.na(gene_type), !is.na(.data[[pred_col]]), .data[[truth_col]] == 0) %>%
      group_by(gene_type) %>%
      dplyr::summarise(
        fpr = mean(.data[[pred_col]] == 1),
        n_eval = n(),
        .groups = "drop"
      ) %>%
      mutate(
        method_key = method_key,
        phasability_account = phasability_account,
        assay = assay
      )
  }

  la_snvfilter <- read.csv(file.path(LOCAL_LONGALLELE_PARTIAL_DIR, "0.5", "sim_noclf", "summary_statistics.csv"))[, -1] %>%
    transmute(
      geneID,
      geneName,
      ase_pred_not_account = ifelse(p_value_gene_adj <= 0.05, 1, 0),
      ase_pred_account = case_when(
        p_value_gene_adj <= 0.05 & alpha_hat_high < 0.5 ~ 1,
        p_value_gene_adj > 0.05 ~ 0,
        TRUE ~ NA_real_
      ),
      astu_pred_not_account = ifelse(p_value_isoform_adj <= 0.05, 1, 0),
      astu_pred_account = case_when(
        p_value_isoform_adj_high <= 0.05 ~ 1,
        p_value_isoform_adj_low > 0.05 ~ 0,
        TRUE ~ NA_real_
      ),
      ase_truth = 0,
      astu_truth = ifelse(geneID %in% geneid_dtu, 1, 0)
    )

  la_truesnv <- read.csv(file.path(LOCAL_LONGALLELE_PARTIAL_DIR, "0.5", "sim_genotype", "summary_statistics.csv"))[, -1] %>%
    transmute(
      geneID,
      geneName,
      ase_pred_not_account = ifelse(p_value_gene_adj <= 0.05, 1, 0),
      ase_pred_account = case_when(
        p_value_gene_adj <= 0.05 & alpha_hat_high < 0.5 ~ 1,
        p_value_gene_adj > 0.05 ~ 0,
        TRUE ~ NA_real_
      ),
      astu_pred_not_account = ifelse(p_value_isoform_adj <= 0.05, 1, 0),
      astu_pred_account = case_when(
        p_value_isoform_adj_high <= 0.05 ~ 1,
        p_value_isoform_adj_low > 0.05 ~ 0,
        TRUE ~ NA_real_
      ),
      ase_truth = 0,
      astu_truth = ifelse(geneID %in% geneid_dtu, 1, 0)
    )

  longallele_df <- bind_rows(
    summarise_fpr(la_snvfilter, "LongAllele_not_account", "Not account", "ASE", "ase_truth", "ase_pred_not_account"),
    summarise_fpr(la_snvfilter, "LongAllele_account", "Account", "ASE", "ase_truth", "ase_pred_account"),
    summarise_fpr(la_truesnv, "LongAllele_genotyped_not_account", "Not account", "ASE", "ase_truth", "ase_pred_not_account"),
    summarise_fpr(la_truesnv, "LongAllele_genotyped_account", "Account", "ASE", "ase_truth", "ase_pred_account"),
    summarise_fpr(la_snvfilter, "LongAllele_not_account", "Not account", "ASTU", "astu_truth", "astu_pred_not_account"),
    summarise_fpr(la_snvfilter, "LongAllele_account", "Account", "ASTU", "astu_truth", "astu_pred_account"),
    summarise_fpr(la_truesnv, "LongAllele_genotyped_not_account", "Not account", "ASTU", "astu_truth", "astu_pred_not_account"),
    summarise_fpr(la_truesnv, "LongAllele_genotyped_account", "Account", "ASTU", "astu_truth", "astu_pred_account")
  )

  longcallr_df <- fread(file.path(LOCAL_LONGCALLR_PARTIAL_DIR, "0.5", "longcallr.gene_coverage.tsv")) %>%
    as_tibble() %>%
    dplyr::rename(geneName = `#Gene_name`) %>%
    left_join(gene_name_map, by = "geneName") %>%
    distinct(geneID, geneName) %>%
    left_join(
      read.delim(file.path(LOCAL_LONGCALLR_PARTIAL_DIR, "0.5", "longcallr.ase.tsv")) %>%
        dplyr::rename(geneName = X.Gene_name) %>%
        left_join(gene_name_map, by = "geneName") %>%
        transmute(geneID, geneName, ase_pred = ifelse(P_value <= 0.05, 1, 0)) %>%
        distinct(),
      by = c("geneID", "geneName")
    ) %>%
    left_join(
      read.delim(file.path(LOCAL_LONGCALLR_PARTIAL_DIR, "0.5", "longcallr.asj_gene.tsv")) %>%
        dplyr::rename(geneName = X.Gene_name) %>%
        left_join(gene_name_map, by = "geneName") %>%
        transmute(geneID, geneName, astu_pred = ifelse(P_value <= 0.05, 1, 0)) %>%
        distinct(),
      by = c("geneID", "geneName")
    ) %>%
    mutate(
      ase_pred = ifelse(is.na(ase_pred), 0, ase_pred),
      astu_pred = ifelse(is.na(astu_pred), 0, astu_pred),
      ase_truth = 0,
      astu_truth = ifelse(geneID %in% geneid_dtu, 1, 0)
    )

  hapcut2_df <- read.csv(file.path(LOCAL_HAPCUT2_PARTIAL_DIR, "0.5", "snv_gene_0.5_partial_phasable.csv"))[, -1] %>%
    group_by(geneID, geneName, ID, hap1, hap2) %>%
    dplyr::summarise(
      n_ref = sum(ref_count),
      n_alt = sum(alt_count),
      .groups = "drop"
    ) %>%
    mutate(
      hap1_reads = ifelse(hap1 == 1, n_ref, n_alt),
      hap2_reads = ifelse(hap1 == 1, n_alt, n_ref)
    ) %>%
    group_by(geneID, geneName) %>%
    dplyr::summarise(
      hap1_total = sum(hap1_reads),
      hap2_total = sum(hap2_reads),
      n_reads = hap1_total + hap2_total,
      .groups = "drop"
    ) %>%
    filter(!is.na(hap1_total), !is.na(n_reads), n_reads > 0) %>%
    rowwise() %>%
    mutate(p_value = binom.test(hap1_total, n_reads, p = 0.5)$p.value) %>%
    ungroup() %>%
    mutate(
      p_value_adj = p.adjust(p_value, "fdr"),
      ase_pred = ifelse(p_value_adj <= 0.05, 1, 0)
    ) %>%
    dplyr::select(geneID, geneName, ase_pred) %>%
    mutate(
      ase_truth = 0,
      astu_pred = 0,
      astu_truth = ifelse(geneID %in% geneid_dtu, 1, 0)
    )

  hapcut2_astu_df <- tibble(
    geneID = character(),
    geneName = character(),
    ase_pred = numeric(),
    astu_pred = numeric(),
    ase_truth = numeric(),
    astu_truth = numeric()
  )

  isolaser_hap_file <- file.path(LOCAL_ISOLASER_PARTIAL_DIR, "0.5", "isolaser_out.haplotagged_reads.tab")
  isolaser_df <- if (file.exists(isolaser_hap_file)) {
    mi_filtered <- read.delim(file.path(LOCAL_ISOLASER_PARTIAL_DIR, "0.5", "isolaser_out.mi_summary_filtered.tab")) %>%
      mutate(
        geneID = str_split_i(Gene_name, pattern = "_", i = 1),
        PG = as.character(PG)
      )

    read.delim(isolaser_hap_file) %>%
      separate(Gene_name, into = c("geneID", "geneName"), sep = "_", extra = "merge") %>%
      group_by(geneID, geneName, phasing_group) %>%
      dplyr::summarise(
        hap0 = sum(haplotype == 0),
        hap1 = sum(haplotype == 1),
        n_reads = n(),
        .groups = "drop"
      ) %>%
      group_by(geneID, geneName) %>%
      filter(hap0 > 0 & hap1 > 0) %>%
      slice_max(order_by = n_reads, n = 1, with_ties = FALSE) %>%
      ungroup() %>%
      mutate(selected_pg = paste0("HAP-", phasing_group)) %>%
      left_join(
        mi_filtered %>%
          distinct(geneID, PG) %>%
          mutate(astu_pred = 1),
        by = c("geneID", "selected_pg" = "PG")
      ) %>%
      mutate(
        p_binom = 2 * pbinom(pmin(hap0, hap1), n_reads, 0.5),
        p_binom_adj = p.adjust(p_binom, method = "BH"),
        ase_pred = ifelse(p_binom_adj <= 0.05, 1, 0),
        astu_pred = ifelse(is.na(astu_pred), 0, astu_pred),
        ase_truth = 0,
        astu_truth = ifelse(geneID %in% geneid_dtu, 1, 0)
      ) %>%
      dplyr::select(geneID, geneName, ase_pred, astu_pred, ase_truth, astu_truth)
  } else {
    tibble(
      geneID = character(),
      geneName = character(),
      ase_pred = numeric(),
      astu_pred = numeric(),
      ase_truth = numeric(),
      astu_truth = numeric()
    )
  }

  bind_rows(
    summarise_fpr(isolaser_df, "isoLASER", "Not account", "ASE", "ase_truth", "ase_pred"),
    summarise_fpr(isolaser_df, "isoLASER", "Not account", "ASTU", "astu_truth", "astu_pred"),
    summarise_fpr(hapcut2_df, "HAPCUT2\n(genotyped)", "Not account", "ASE", "ase_truth", "ase_pred"),
    summarise_fpr(hapcut2_astu_df, "HAPCUT2\n(genotyped)", "Not account", "ASTU", "astu_truth", "astu_pred"),
    summarise_fpr(longcallr_df, "longcallR", "Not account", "ASE", "ase_truth", "ase_pred"),
    summarise_fpr(longcallr_df, "longcallR", "Not account", "ASTU", "astu_truth", "astu_pred"),
    longallele_df
  ) %>%
    mutate(
      method_key = factor(method_key, levels = PANEL_E_METHOD_LEVELS),
      phasability_account = factor(phasability_account, levels = c("Not account", "Account")),
      assay = factor(assay, levels = c("ASE", "ASTU")),
      gene_type = factor(
        gene_type,
        levels = c("LowPct_LowCov", "HighPct_LowCov", "LowPct_HighCov", "HighPct_HighCov"),
        labels = c("LowPct\nLowCov", "HighPct\nLowCov", "LowPct\nHighCov", "HighPct\nHighCov")
      )
    ) %>%
    arrange(assay, method_key, gene_type)
}

build_f1_reference_grid <- function() {
  precision_vals <- seq(0.01, 1, by = 0.01)
  recall_vals <- seq(0.01, 1, by = 0.01)
  grid <- expand.grid(precision = precision_vals, recall = recall_vals)
  grid$F1 <- 2 * grid$precision * grid$recall / (grid$precision + grid$recall)

  label_df <- tibble(
    F1 = c(0.1, 0.3, 0.5, 0.7, 0.9),
    recall = 0.90,
    precision = (F1 * 0.90) / (2 * 0.90 - F1),
    label = paste0("F1=", number(F1, accuracy = 0.1))
  ) %>%
    filter(is.finite(precision), precision > 0, precision <= 1)

  list(grid = grid, labels = label_df)
}

save_plot_pdf <- function(plot_obj, stem, width, height) {
  ggsave(file.path(FIGURE_DIR, paste0(stem, ".pdf")), plot_obj, width = width, height = height)
}

save_table_csv <- function(table_obj, stem) {
  write.csv(table_obj, file.path(TABLE_DIR, paste0(stem, ".csv")), row.names = FALSE)
}

table_safe_model_labels <- function(df) {
  if (!"model" %in% names(df)) {
    return(df)
  }

  df %>%
    mutate(model = dplyr::recode(as.character(model), !!!TABLE_MODEL_LABELS))
}

save_figure_s_pdf <- function(plot_obj, stem, width, height) {
  ggsave(file.path(FIGURE_S_DIR, paste0(stem, ".pdf")), plot_obj, width = width, height = height)
}

TRUTH_TABLES <- load_truth_tables()
PANEL_A_DATA <- build_panel_a_data(TRUTH_TABLES)
PANEL_B_DATA <- build_panel_b_data(TRUTH_TABLES)
PANEL_C_SUMMARY_DF <- build_panel_c_summary_df(TRUTH_TABLES)
PANEL_C_DATA <- build_panel_c_data(PANEL_C_SUMMARY_DF)
PANEL_C_SOURCE_DATA <- build_panel_c_source_data(PANEL_C_SUMMARY_DF)
PANEL_D_DATA <- build_panel_d_data()
PANEL_D_SOURCE_DATA <- build_panel_d_source_data(PANEL_D_DATA)
PANEL_D_STRATIFIED_SOURCE_DATA <- build_panel_d_stratified_source_data(PANEL_D_DATA)
PANEL_E_DATA <- build_panel_e_data(TRUTH_TABLES)
F1_REFERENCE <- build_f1_reference_grid()
