## DYRK4 sashimi plot — ggplot version
## Adapted from vps29_ggplot.r
## Gene: DYRK4 (chr12:4562204-4615302, + strand)

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(stringr)
  library(ggplot2)
  library(patchwork)
  library(GenomicAlignments)
  library(Rsamtools)
  library(GenomicRanges)
  library(IRanges)
  library(ggrepel)
})

# ============================================================
# Helper functions
# ============================================================

load_gene_gtf <- function(gtf_path, gene_name) {
  cmd <- sprintf("rg --no-heading %s %s",
                 shQuote(sprintf('gene_name "%s"', gene_name)),
                 shQuote(gtf_path))
  gene_gtf <- fread(cmd = cmd, sep = "\t", header = FALSE, showProgress = FALSE,
                    quote = "")
  if (nrow(gene_gtf) == 0) stop(sprintf("No GTF rows for %s", gene_name))
  setnames(gene_gtf, c("seqname","source","feature","start","end",
                        "score","strand","frame","attribute"))
  extract_attr <- function(attr_col, key) {
    str_match(attr_col, sprintf('%s "([^"]+)"', key))[, 2]
  }
  gene_gtf[, gene_id := extract_attr(attribute, "gene_id")]
  gene_gtf[, transcript_id := extract_attr(attribute, "transcript_id")]
  gene_gtf[, gene_name := extract_attr(attribute, "gene_name")]
  gene_gtf[]
}

safe_entropy <- function(prob) {
  clipped <- pmin(pmax(prob, 1e-9), 1 - 1e-9)
  -(clipped * log2(clipped) + (1 - clipped) * log2(1 - clipped))
}

filter_confident_snvs <- function(snv_df, gene_name) {
  snv_df %>%
    dplyr::filter(geneName == gene_name) %>%
    mutate(
      entropy = safe_entropy(h_A),
      hat_Z_binary_revised = round(h_m * (1 - entropy)),
      snv_id = paste(chrom, pos, ref, alt, sep = "_")
    ) %>%
    dplyr::filter(hat_Z_binary_revised == 1)
}

# ============================================================
# Coverage extraction from BAM
# ============================================================

extract_coverage <- function(bam_path, chrom, start, end) {
  param <- ScanBamParam(which = GRanges(chrom, IRanges(start, end)))
  cov <- coverage(BamFile(bam_path), param = param)
  cov_rle <- cov[[chrom]]
  positions <- start:end
  vals <- as.numeric(cov_rle[positions])
  data.frame(pos = positions, depth = vals)
}

# ============================================================
# Junction extraction from BAM (from CIGAR N operations)
# ============================================================

extract_junctions <- function(bam_path, chrom, start, end) {
  param <- ScanBamParam(which = GRanges(chrom, IRanges(start, end)),
                        what = c("rname", "pos", "cigar"))
  reads <- scanBam(BamFile(bam_path), param = param)[[1]]
  if (length(reads$cigar) == 0) return(data.frame(junc_start = integer(),
                                                   junc_end = integer(),
                                                   count = integer()))
  junctions <- list()
  for (i in seq_along(reads$cigar)) {
    cigar <- reads$cigar[i]
    if (is.na(cigar) || !grepl("N", cigar)) next
    ref_pos <- reads$pos[i]
    ops <- strsplit(cigar, "(?<=[0-9])(?=[A-Z])|(?<=[A-Z])(?=[0-9])",
                    perl = TRUE)[[1]]
    k <- 1
    cur <- ref_pos
    while (k <= length(ops)) {
      if (k + 1 > length(ops)) break
      len <- as.integer(ops[k])
      op <- ops[k + 1]
      if (op == "N") {
        junc_s <- cur
        junc_e <- cur + len
        junctions <- c(junctions, list(c(junc_s, junc_e)))
      }
      if (op %in% c("M", "D", "N", "=", "X")) cur <- cur + len
      k <- k + 2
    }
  }
  if (length(junctions) == 0) return(data.frame(junc_start = integer(),
                                                 junc_end = integer(),
                                                 count = integer()))
  junc_df <- do.call(rbind, junctions) %>% as.data.frame()
  colnames(junc_df) <- c("junc_start", "junc_end")
  junc_df %>%
    group_by(junc_start, junc_end) %>%
    dplyr::summarise(count = n(), .groups = "drop") %>%
    as.data.frame()
}

# ============================================================
# Filter junctions to match selected isoform introns
# ============================================================

get_intron_pairs <- function(gtf_annotation, tx) {
  exons <- gtf_annotation %>%
    dplyr::filter(transcript_id == !!tx) %>%
    arrange(start)
  if (nrow(exons) <= 1) return(data.frame(start = integer(), end = integer()))
  data.frame(
    start = exons$end[-nrow(exons)],
    end = exons$start[-1]
  )
}

filter_junctions_to_isoforms <- function(junc_df, intron_pairs, tolerance = 100) {
  if (nrow(junc_df) == 0 || nrow(intron_pairs) == 0) return(junc_df[0, ])
  keep <- logical(nrow(junc_df))
  for (i in seq_len(nrow(junc_df))) {
    for (j in seq_len(nrow(intron_pairs))) {
      if (abs(junc_df$junc_start[i] - intron_pairs$start[j]) <= tolerance &&
          abs(junc_df$junc_end[i] - intron_pairs$end[j]) <= tolerance) {
        keep[i] <- TRUE
        break
      }
    }
  }
  junc_df[keep, , drop = FALSE]
}

merge_nearby_junctions <- function(junc_df, tolerance = 50) {
  if (nrow(junc_df) <= 1) return(junc_df)
  # Greedy merge: assign each junction to the nearest existing cluster
  junc_df <- junc_df[order(-junc_df$count), ]  # process highest-count first
  clusters <- list(junc_df[1, ])
  for (i in 2:nrow(junc_df)) {
    matched <- FALSE
    for (j in seq_along(clusters)) {
      # Compare against the anchor (highest-count member) of each cluster
      if (abs(junc_df$junc_start[i] - clusters[[j]]$junc_start[1]) <= tolerance &&
          abs(junc_df$junc_end[i] - clusters[[j]]$junc_end[1]) <= tolerance) {
        clusters[[j]] <- rbind(clusters[[j]], junc_df[i, ])
        matched <- TRUE
        break
      }
    }
    if (!matched) clusters <- c(clusters, list(junc_df[i, ]))
  }
  # Collapse each cluster: use anchor coordinates, sum counts
  do.call(rbind, lapply(clusters, function(cl) {
    data.frame(junc_start = cl$junc_start[1],
               junc_end = cl$junc_end[1],
               count = sum(cl$count))
  }))
}

# ============================================================
# Classify junctions: shared (grey) vs unique-10132 (pink/red)
# DYRK4: pink/red = junctions in ENST00000010132 but not ENST00000545571
# ============================================================

classify_junction_colors <- function(junc_df, introns_10132, introns_545571,
                                     rightmost_unique, tolerance = 100) {
  # Only color the SNV-proximal junction pink (4607387-4610154, 2bp from SNV)
  # This is the splice acceptor junction directly affected by the A>T variant
  snv_junction <- data.frame(start = 4607387, end = 4610154)
  colors <- rep("grey60", nrow(junc_df))
  if (nrow(junc_df) == 0) return(colors)
  for (i in seq_len(nrow(junc_df))) {
    if (abs(junc_df$junc_start[i] - snv_junction$start) <= tolerance &&
        abs(junc_df$junc_end[i] - snv_junction$end) <= tolerance) {
      colors[i] <- "#E84C6F"
    }
  }
  colors
}

# ============================================================
# Build a single coverage + sashimi panel
# ylim auto-scales to max_depth (passed in), same across all panels
# ============================================================

build_sashimi_panel <- function(cov_df, junc_df, junc_colors,
                                fill_color, label, snv_positions,
                                xlims, global_max_depth,
                                min_junc_count = 1,
                                show_x_axis = FALSE) {
  max_depth <- global_max_depth
  # Nice round breaks
  round_max <- ceiling(max_depth / 10) * 10
  mid_break <- round(round_max / 2)
  y_breaks <- unique(c(0, mid_break, round_max))

  # Arc depth below baseline (Gviz-style)
  arc_max <- max_depth * 0.5

  p <- ggplot() +
    # Coverage area (above baseline)
    geom_area(data = cov_df, aes(x = pos, y = depth),
              fill = fill_color, color = NA, alpha = 0.85) +
    # Baseline
    geom_hline(yintercept = 0, linewidth = 0.3, color = "black")

  # Sashimi arcs (below baseline, Gviz-style)
  if (nrow(junc_df) > 0) {
    junc_plot <- junc_df %>% dplyr::filter(count >= min_junc_count)
    if (nrow(junc_plot) > 0) {
      max_count <- max(junc_plot$count)
      junc_plot$color <- junc_colors[which(junc_df$count >= min_junc_count)]
      junc_plot <- junc_plot[order(-(junc_plot$junc_end - junc_plot$junc_start)), ]
      for (i in seq_len(nrow(junc_plot))) {
        mid_x <- (junc_plot$junc_start[i] + junc_plot$junc_end[i]) / 2
        span <- junc_plot$junc_end[i] - junc_plot$junc_start[i]
        rank_frac <- junc_plot$count[i] / max_count
        arc_depth <- arc_max * (0.3 + 0.7 * rank_frac)
        lw <- 0.3 + 0.7 * rank_frac
        t <- seq(0, pi, length.out = 50)
        arc_x <- junc_plot$junc_start[i] + span * t / pi
        arc_y <- -arc_depth * sin(t)  # negative = below baseline
        arc_data <- data.frame(x = arc_x, y = arc_y)
        p <- p + geom_line(data = arc_data, aes(x = x, y = y),
                           color = junc_plot$color[i], linewidth = lw, alpha = 0.75)
        # Junction count label at arc bottom
        p <- p + annotate("text", x = mid_x, y = -arc_depth * 1.08,
                          label = junc_plot$count[i], size = 2.0,
                          color = junc_plot$color[i], fontface = "bold")
      }
    }
  }

  # SNV vertical lines + label
  if (length(snv_positions) > 0) {
    p <- p + geom_vline(xintercept = snv_positions, color = "red",
                        linewidth = 0.6, alpha = 0.8) +
      annotate("text", x = snv_positions[1], y = max_depth * 0.95,
               label = "Alt(A>T)", color = "red", size = 2.5,
               fontface = "bold", hjust = -0.1)
  }

  # Axis and theme — ylim extends below 0 for arcs
  p <- p +
    scale_x_continuous(limits = xlims, expand = c(0, 0)) +
    scale_y_continuous(limits = c(-arc_max * 1.2, max_depth * 1.05),
                       breaks = y_breaks, expand = c(0, 0)) +
    labs(y = label) +
    theme_minimal(base_size = 9) +
    theme(
      panel.grid = element_blank(),
      panel.border = element_rect(color = "grey70", fill = NA, linewidth = 0.3),
      axis.title.x = element_blank(),
      axis.title.y = element_text(size = 8, angle = 90, vjust = 0.5),
      axis.text.y = element_text(size = 6),
      plot.margin = margin(1, 5, 1, 5)
    )

  if (!show_x_axis) {
    p <- p + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
  }

  p
}

# ============================================================
# Build transcript structure panel (FIXED: pre-computed data.frames,
# coord_cartesian clip="off" to avoid lazy evaluation issues)
# ============================================================

build_transcript_panel <- function(gtf_annotation, select_isoforms, tx_colors,
                                   snv_positions, snv_labels, xlims,
                                   label_isoforms = NULL) {
  if (is.null(label_isoforms)) {
    label_isoforms <- names(tx_colors)[tx_colors != "grey70"]
  }
  n_tx <- length(select_isoforms)
  tx_y <- setNames(rev(seq_len(n_tx)), select_isoforms)
  exon_height <- 0.25

  # Build a single data.frame for all exons with pre-computed y and color
  all_exon_data <- list()
  intron_data <- list()
  label_data <- list()
  for (i in seq_along(select_isoforms)) {
    tx_name <- select_isoforms[i]
    exons <- gtf_annotation %>% dplyr::filter(transcript_id == !!tx_name) %>% arrange(start)
    y_val <- tx_y[tx_name]
    col <- tx_colors[tx_name]
    is_main <- tx_name %in% label_isoforms
    if (nrow(exons) > 0) {
      all_exon_data[[i]] <- data.frame(
        xmin = exons$start, xmax = exons$end,
        ymin = y_val - exon_height, ymax = y_val + exon_height,
        fill = col, alpha_val = if (is_main) 1.0 else 0.5,
        stringsAsFactors = FALSE
      )
      intron_data[[i]] <- data.frame(
        x = min(exons$start), xend = max(exons$end),
        y = y_val, col = col,
        lw = if (is_main) 0.4 else 0.25,
        alpha_val = if (is_main) 1.0 else 0.5,
        stringsAsFactors = FALSE
      )
    }
    if (tx_name %in% label_isoforms) {
      short_label <- if (grepl("^novelIsoform_", tx_name)) {
        sub("^novelIsoform_", "novel_", tx_name)
      } else {
        tx_name
      }
      # Position label left of the leftmost exon
      left_x <- if (nrow(exons) > 0) min(exons$start) - diff(xlims) * 0.01 else min(xlims)
      label_data[[length(label_data) + 1]] <- data.frame(
        x = left_x,
        y = y_val, label = short_label, col = "black",
        sz = if (is_main) 3.0 else 2.2,
        stringsAsFactors = FALSE
      )
    }
  }

  exon_df <- do.call(rbind, all_exon_data)
  intron_df <- do.call(rbind, intron_data)
  label_df <- if (length(label_data) > 0) do.call(rbind, label_data) else NULL

  p <- ggplot() +
    scale_x_continuous(expand = c(0, 0))

  # Debug
  message(sprintf("  exon_df rows: %d, intron_df rows: %d", nrow(exon_df), nrow(intron_df)))
  message(sprintf("  exon_df y range: %s to %s", min(exon_df$ymin), max(exon_df$ymax)))
  message(sprintf("  unique fills: %s", paste(unique(exon_df$fill), collapse=", ")))

  # Split into main and grey groups for batch drawing
  main_mask <- exon_df$alpha_val == 1.0
  grey_exons <- exon_df[!main_mask, , drop = FALSE]
  main_exons <- exon_df[main_mask, , drop = FALSE]
  main_introns <- intron_df[intron_df$alpha_val == 1.0, , drop = FALSE]
  grey_introns <- intron_df[intron_df$alpha_val < 1.0, , drop = FALSE]

  # Grey intron lines (batch)
  if (nrow(grey_introns) > 0) {
    p <- p + geom_segment(data = grey_introns,
                          aes(x = x, xend = xend, y = y, yend = y),
                          color = "grey70", linewidth = 0.25, alpha = 0.5,
                          inherit.aes = FALSE)
  }
  # Grey exon blocks (batch)
  if (nrow(grey_exons) > 0) {
    p <- p + geom_rect(data = grey_exons,
                       aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
                       fill = "grey70", color = NA, alpha = 0.5,
                       inherit.aes = FALSE)
  }
  # Main intron lines (batch per color)
  if (nrow(main_introns) > 0) {
    for (col_val in unique(main_introns$col)) {
      sub_df <- main_introns[main_introns$col == col_val, , drop = FALSE]
      p <- p + geom_segment(data = sub_df,
                            aes(x = x, xend = xend, y = y, yend = y),
                            color = col_val, linewidth = 0.4,
                            inherit.aes = FALSE)
    }
  }
  # Main exon blocks (batch per color)
  if (nrow(main_exons) > 0) {
    for (fill_val in unique(main_exons$fill)) {
      sub_df <- main_exons[main_exons$fill == fill_val, , drop = FALSE]
      p <- p + geom_rect(data = sub_df,
                         aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
                         fill = fill_val, color = NA,
                         inherit.aes = FALSE)
    }
  }
  # Labels for isoforms (inside plot, right-aligned)
  if (!is.null(label_df)) {
    p <- p + geom_text(data = label_df,
                       aes(x = x, y = y, label = label, size = sz),
                       color = label_df$col, hjust = 1,
                       inherit.aes = FALSE, show.legend = FALSE) +
      scale_size_identity()
  }

  # SNV markers
  if (length(snv_positions) > 0) {
    snv_y_top <- n_tx + 0.5
    snv_seg <- data.frame(x = snv_positions, y_top = snv_y_top)
    p <- p + geom_segment(data = snv_seg,
                          aes(x = x, xend = x, y = 0.3, yend = y_top),
                          color = "red", linewidth = 0.5, alpha = 0.7,
                          inherit.aes = FALSE)
    if (!is.null(snv_labels) && length(snv_labels) > 0) {
      snv_lab_df <- data.frame(x = snv_positions, y = snv_y_top, label = snv_labels)
      p <- p + ggrepel::geom_text_repel(
        data = snv_lab_df,
        aes(x = x, y = y, label = label),
        color = "red", size = 3, fontface = "bold",
        direction = "y", nudge_y = 0.3,
        segment.color = "red", segment.size = 0.3,
        min.segment.length = 0, box.padding = 0.2,
        inherit.aes = FALSE
      )
    }
  }

  p <- p +
    coord_cartesian(xlim = xlims, ylim = c(0.0, n_tx + 2.0)) +
    theme_minimal(base_size = 9) +
    theme(
      panel.grid = element_blank(),
      axis.title = element_blank(),
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      plot.margin = margin(1, 5, 5, 5)
    )

  p
}

# ============================================================
# Main
# ============================================================

args <- commandArgs(trailingOnly = TRUE)
output_pdf <- if (length(args) >= 1) args[1] else file.path(getwd(), "dyrk4_sashimi.pdf")

#--- Paths ---
casestudy_path <- "data/pbmc/casestudy/"
root_path <- "data/pbmc/"
bam_subdir <- file.path(casestudy_path, "bam", "subbams")
gene <- "DYRK4"
gtf_path <- file.path(casestudy_path, "SCOTCH_updated_annotation_filtered_20_0.gtf")

#--- Load SNV data ---
snv_all7 <- read.csv(file.path(root_path, "sample7_v2", "snv_hap_map.csv"))
snv_all8 <- read.csv(file.path(root_path, "sample8_v2", "snv_hap_map.csv"))

#--- Load and parse GTF ---
gene_gtf <- load_gene_gtf(gtf_path, gene)
gtf_gene <- gene_gtf %>% dplyr::filter(feature %in% c("exon", "gene"))
gtf_annotation <- gtf_gene %>% dplyr::filter(feature == "exon", !is.na(transcript_id))
chrom <- unique(gtf_annotation$seqname)[1]
gene_start <- min(gtf_gene$start, na.rm = TRUE)
gene_end <- max(gtf_gene$end, na.rm = TRUE)

#--- Coordinate transform: compress 5' low-expression region ---
COMPRESS_BREAK <- 4604000
COMPRESS_RATIO <- 15

transform_x <- function(x) {
  ifelse(x <= COMPRESS_BREAK,
         (x - gene_start) / COMPRESS_RATIO + gene_start,
         (COMPRESS_BREAK - gene_start) / COMPRESS_RATIO + gene_start + (x - COMPRESS_BREAK))
}

#--- Isoforms ---
# DYRK4: 17 ENST isoforms, no novel isoforms
# Main 2: ENST00000010132 (green), ENST00000545571 (orange), rest grey
all_tx <- unique(gtf_annotation$transcript_id[!is.na(gtf_annotation$transcript_id)])
enst_ids <- sort(all_tx[grepl("^ENST", all_tx)])
main_isoforms <- c("ENST00000010132", "ENST00000545571")
other_enst <- setdiff(enst_ids, main_isoforms)
# Show ALL isoforms: main 2 colored, rest grey (for exploration)
display_isoforms <- c(main_isoforms, other_enst)
tx_colors <- setNames(rep("grey70", length(display_isoforms)), display_isoforms)
tx_colors["ENST00000010132"] <- "#2ca02c"
tx_colors["ENST00000545571"] <- "#d4810a"
gtf_display <- gtf_annotation %>% dplyr::filter(transcript_id %in% display_isoforms)
# Transform transcript coordinates
gtf_display$start <- transform_x(gtf_display$start)
gtf_display$end <- transform_x(gtf_display$end)

#--- Intron pairs for junction filtering (ALL ENST ground truth) ---
introns_10132  <- get_intron_pairs(gtf_annotation, "ENST00000010132")
introns_545571 <- get_intron_pairs(gtf_annotation, "ENST00000545571")
all_introns <- do.call(rbind, lapply(enst_ids, function(tx) get_intron_pairs(gtf_annotation, tx))) %>%
  distinct()

# Rightmost junction unique to ENST00000010132 (not in ENST00000545571)
unique_10132 <- anti_join(introns_10132, introns_545571, by = c("start", "end"))
rightmost_unique <- if (nrow(unique_10132) > 0) {
  unique_10132[which.max(unique_10132$start), ]
} else {
  NULL
}

#--- SNVs ---
snv7 <- filter_confident_snvs(snv_all7, gene)
snv8 <- filter_confident_snvs(snv_all8, gene)
common_snvs <- intersect(snv7$snv_id, snv8$snv_id)
snv_df <- snv8 %>% dplyr::filter(snv_id %in% common_snvs)
snv_positions_raw <- snv_df$pos + 1L  # convert 0-based to 1-based
snv_positions <- transform_x(snv_positions_raw)
# SNV label: chr:pos (1-based)
snv_labels <- sprintf("chr%s:%s\n%s>%s",
                      gsub("chr", "", snv_df$chrom),
                      format(snv_positions_raw, big.mark = ","),
                      snv_df$ref, snv_df$alt)

#--- BAM paths ---
# Pattern: DYRK4_{sample7,sample8}_Bulk_{hapA,hapB}.bam
bam_files <- list(
  s7a = file.path(bam_subdir, "DYRK4_sample7_Bulk_hapA.bam"),
  s7b = file.path(bam_subdir, "DYRK4_sample7_Bulk_hapB.bam"),
  s8a = file.path(bam_subdir, "DYRK4_sample8_Bulk_hapA.bam"),
  s8b = file.path(bam_subdir, "DYRK4_sample8_Bulk_hapB.bam")
)
fill_colors <- c(s7a = "orange", s7b = "#555555",
                 s8a = "orange", s8b = "#555555")
labels <- c(s7a = "Sample7\nHap A", s7b = "Sample7\nHap B",
            s8a = "Sample8\nHap A", s8b = "Sample8\nHap B")
min_junc_counts <- c(s7a = 10, s7b = 10, s8a = 10, s8b = 10)

# Transformed xlims (full gene)
xlims_raw <- c(gene_start - 5500, gene_end - 500)
xlims <- transform_x(xlims_raw)

message("Extracting coverage and junctions from BAMs...")
cov_list   <- list()
junc_list  <- list()
junc_color_list <- list()

for (key in names(bam_files)) {
  message(sprintf("  %s ...", key))
  # Extract in raw coordinates
  cov_df <- extract_coverage(bam_files[[key]], chrom, xlims_raw[1], xlims_raw[2])
  junc_df <- extract_junctions(bam_files[[key]], chrom, gene_start, gene_end)
  junc_df <- filter_junctions_to_isoforms(junc_df, all_introns, tolerance = 100)
  junc_df <- merge_nearby_junctions(junc_df, tolerance = 100)
  junc_colors <- classify_junction_colors(junc_df, introns_10132, introns_545571,
                                          rightmost_unique, tolerance = 100)
  # Transform coordinates
  cov_df$pos <- transform_x(cov_df$pos)
  junc_df$junc_start <- transform_x(junc_df$junc_start)
  junc_df$junc_end <- transform_x(junc_df$junc_end)
  cov_list[[key]]  <- cov_df
  junc_list[[key]] <- junc_df
  junc_color_list[[key]] <- junc_colors
}

#--- Determine global y-axis max (same scale across all 4 panels) ---
global_max_depth <- max(sapply(cov_list, function(df) max(df$depth, na.rm = TRUE)))
# Add a small buffer so arcs don't get clipped
global_max_depth <- global_max_depth * 1.05

message(sprintf("Global max depth: %.0f", global_max_depth))

#--- Build panels using global scale ---
# SNV alt allele is on HapA (h_A ≈ 1.0) → only show red line on HapA panels
snv_per_panel <- list(s7a = snv_positions, s7b = numeric(0),
                      s8a = snv_positions, s8b = numeric(0))

panels <- list()
for (key in names(bam_files)) {
  panels[[key]] <- build_sashimi_panel(
    cov_list[[key]], junc_list[[key]], junc_color_list[[key]],
    fill_color = fill_colors[[key]],
    label = labels[[key]],
    snv_positions = snv_per_panel[[key]],
    xlims = xlims,
    global_max_depth = global_max_depth,
    min_junc_count = min_junc_counts[[key]],
    show_x_axis = FALSE
  )
}

#--- Transcript structure panel ---
message(sprintf("display_isoforms: %d, gtf_display rows: %d, unique tx: %s",
                length(display_isoforms), nrow(gtf_display),
                paste(unique(gtf_display$transcript_id), collapse=",")))
tx_panel <- build_transcript_panel(
  gtf_display, display_isoforms, tx_colors,
  snv_positions, snv_labels, xlims,
  label_isoforms = display_isoforms
)

#--- Assemble with patchwork ---
combined <- panels$s7a / panels$s7b / panels$s8a / panels$s8b / tx_panel +
  plot_layout(heights = c(1, 1, 1, 1, 3)) +
  plot_annotation(
    title = sprintf("%s (%s:%s\u2013%s, +)", gene, chrom, gene_start, gene_end),
    theme = theme(plot.title = element_text(hjust = 0.5, size = 11, face = "bold"))
  )

#--- Save ---
pdf(output_pdf, width = 14, height = 14, useDingbats = FALSE)
print(combined)
dev.off()
message(sprintf("Wrote %s", output_pdf))
