## Figure_ad — panel_rbm23_coverage_agg.R  (RBM23 hap-resolved coverage, MAIN)
##                                                  2026-05-31
##
## MAIN aggregate of panel_rbm23_coverage.R: the 4 EVENT-significant donors
## (event_p_value_adj < 0.05) POOLED by platform into 2 tracks —
##   Discovery (ONT)   = AD1 + C6
##   ENCODE   (PacBio) = ENCSR257YUB + ENCSR169YNI
## Each track = sum of the hap-ALIGNED per-donor depth (== merging the BAMs), so
## the y-axis stays actual pooled read depth (no normalisation — donor depths are
## comparable). Everything else (intron-compression transform, 5-isoform gene
## model, sQTL drop-line annotation, legends) is IDENTICAL to the sup coverage.
## The only difference vs the sup is 10 per-donor tracks -> 2 pooled platform tracks.

source("setup.R")

suppressPackageStartupMessages({ library(ggtext); library(patchwork); library(ggnewscale) })

OUT_PDF <- file.path(OUT_DIR, "panel_rbm23_coverage_agg.pdf")

COV_CHR <- "chr14"
GENE_LO <- 22900645L; GENE_HI <- 22919182L
CASS_LO <- RBM23_CASS_START; CASS_HI <- RBM23_CASS_END
BIN <- 20L
TRACK_ROW_H <- 1.55   # inch per POOLED track (only 2 -> prominent in main)
GM_H        <- 2.21   # gene-model strip (coverage:gene-model = .cov_h:GM_H = 1.4:1)

# ---- Union exons (gene body) -> intron-compression transform (same as sup) ---
UNION_EXONS <- data.frame(
  start = c(22900645,22901814,22901980,22902187,22904261,22904875,22905094,
            22905336,22905606,22906195,22908333,22909483,22911328,22918999),
  end   = c(22901733,22901883,22902099,22902382,22904326,22905012,22905246,
            22905453,22905659,22906368,22908380,22909595,22911403,22919182))
INTRON_DISP <- 130
build_xform <- function(ex_st, ex_en, intron_disp = INTRON_DISP) {
  n <- length(ex_st); g <- numeric(2 * n); d <- numeric(2 * n)
  g[1] <- ex_st[1]; d[1] <- 0; g[2] <- ex_en[1]; d[2] <- ex_en[1] - ex_st[1]
  for (i in 2:n) {
    g[2*i-1] <- ex_st[i]; d[2*i-1] <- d[2*i-2] + intron_disp
    g[2*i]   <- ex_en[i]; d[2*i]   <- d[2*i-1] + (ex_en[i] - ex_st[i])
  }
  stats::approxfun(g, d, rule = 2)
}
xf <- build_xform(UNION_EXONS$start, UNION_EXONS$end)
DISP_LO <- xf(GENE_LO); DISP_HI <- xf(GENE_HI)
CASS_DLO <- xf(CASS_LO); CASS_DHI <- xf(CASS_HI)
HAP_COLORS <- c("Hap A" = "#60A060FF", "Hap B" = "#B0B0B0")

# ---- Pick the EVENT-significant donors (event_p_value_adj < 0.05) -------------
.event_path <- function(s, p) {
  if (p == "disc")        file.path(GDIR, s, "event_snv_all_events_haf.csv")
  else if (p == "enc_pb") file.path(ENC_PB, s, "downstream_hard05_clfinit_haf", "event_snv_all_events.csv")
  else                    file.path(ENC_ONT, s, "downstream_hard05_clfinit_haf", "event_snv_all_events.csv")
}
.cass_event <- "exon:22905605-22905659"
event_padj <- vapply(seq_len(nrow(rbm23_donor_meta)), function(i) {
  fp <- .event_path(rbm23_donor_meta$Sample[i], rbm23_donor_meta$platform[i])
  if (!file.exists(fp)) return(NA_real_)
  r <- data.table::fread(fp, showProgress = FALSE)[
    geneName == "RBM23" & CellType == "Bulk" & eventID == .cass_event]
  if (nrow(r) == 0) return(NA_real_)
  suppressWarnings(as.numeric(r[1]$event_p_value_adj))
}, numeric(1))
names(event_padj) <- rbm23_donor_meta$Sample
AGG_DONORS <- names(event_padj)[!is.na(event_padj) & event_padj < 0.05]
track_of <- function(d) ifelse(RBM23_DONOR_DATASET[d] == "ENCODE PacBio", "ENCODE", "Discovery")
TRACK_LEVELS <- c("Discovery", "ENCODE")
TRACK_PLAT   <- c("Discovery" = "ONT", "ENCODE" = "PacBio")
cat(sprintf("[agg] event-sig donors pooled: %s\n", paste(
  sprintf("%s(%s)", AGG_DONORS, track_of(AGG_DONORS)), collapse = ", ")))

# ---- Per-(donor,hap) binned coverage, align per donor, then POOL (sum) --------
depth_of <- function(donor, hap) {
  bam <- file.path(ROOT,
    "research/ad_differential_allelic/tier5_case_study_scan/rbm23_hap_bams/RBM23",
    sprintf("%s_RBM23_hap%s.bam", donor, hap))
  if (!file.exists(bam)) return(NULL)
  cmd <- sprintf("samtools depth -aa -r %s:%d-%d %s", COV_CHR, GENE_LO, GENE_HI, shQuote(bam))
  raw <- tryCatch(data.table::fread(cmd = cmd, header = FALSE,
                  col.names = c("chrom","pos","depth")), error = function(e) data.table())
  if (nrow(raw) == 0) return(NULL)
  raw[, bin := floor((pos - GENE_LO) / BIN) * BIN + GENE_LO]
  raw[, .(depth = mean(depth)), by = bin][, .(donor = donor, hap = hap, pos = bin, depth)]
}
cov0 <- data.table::rbindlist(lapply(AGG_DONORS, function(d)
  rbind(depth_of(d, "A"), depth_of(d, "B"))))
# align each donor: hap with higher mean cassette depth -> display Hap A (included)
cassd <- cov0[pos >= CASS_LO - BIN & pos <= CASS_HI + BIN, .(cd = mean(depth)), by = .(donor, hap)]
top_hap <- cassd[, .(top = hap[which.max(cd)]), by = donor]
cov0 <- merge(cov0, top_hap, by = "donor")
cov0[, role := ifelse(hap == top, "Hap A", "Hap B")]
cov0[, track := track_of(as.character(donor))]
# POOL: sum the hap-ALIGNED depth across donors within a platform track
cov <- cov0[, .(depth = sum(depth)), by = .(track, role, pos)]
cov[, y_signed := ifelse(role == "Hap A", depth, -depth)]
cov[, role := factor(role, levels = names(HAP_COLORS))]
cov[, x_disp := xf(pos)]
cov[, track := factor(track, levels = TRACK_LEVELS)]

# ---- het SNV markers, pooled per (track, sQTL pos) ---------------------------
.load_snv <- function(sample, platform) {
  p <- snv_hap_path(sample, platform)
  if (!file.exists(p)) return(NULL)
  d <- data.table::fread(p, showProgress = FALSE)
  if (!all(c("chrom", "pos", "h_A") %in% names(d))) return(NULL)
  d <- d[chrom == COV_CHR]
  d[, pos1 := suppressWarnings(as.integer(pos)) + 1L]
  d <- d[pos1 >= GENE_LO & pos1 <= GENE_HI]
  if ("hat_Z_binary" %in% names(d)) d <- d[suppressWarnings(as.integer(hat_Z_binary)) == 1L]
  d <- d[vapply(pos1, function(x) any(x >= UNION_EXONS$start & x <= UNION_EXONS$end), logical(1))]
  if (nrow(d) == 0) return(NULL)
  d[, .(donor = sample, pos = pos1, h_A = suppressWarnings(as.numeric(h_A)))]
}
snv0 <- data.table::rbindlist(lapply(seq_len(nrow(rbm23_donor_meta)), function(i) {
  s <- rbm23_donor_meta$Sample[i]
  if (!s %in% AGG_DONORS) return(NULL)
  .load_snv(s, rbm23_donor_meta$platform[i])
}))
snv0 <- snv0[, .(h_A = mean(h_A, na.rm = TRUE)), by = .(donor, pos)]
snv0 <- merge(snv0, top_hap, by = "donor")
snv0[, track := track_of(as.character(donor))]
snv0[, alt_green := (h_A > 0.5 & top == "A") | (h_A < 0.5 & top == "B")]
# pool to (track, pos): one marker per sQTL position per track
snv <- snv0[, .(h_A = mean(h_A), alt_green = mean(alt_green) >= 0.5), by = .(track, pos)]
snv[, bin := floor((pos - GENE_LO) / BIN) * BIN + GENE_LO]
snv[, x_disp := xf(pos)]
snv <- merge(snv, cov[role == "Hap A", .(track, bin = pos, dA = depth)], by = c("track","bin"), all.x = TRUE)
snv <- merge(snv, cov[role == "Hap B", .(track, bin = pos, dB = depth)], by = c("track","bin"), all.x = TRUE)
snv <- merge(snv, cov[, .(ymax = max(depth, na.rm = TRUE)), by = track], by = "track")
snv[is.na(dA), dA := 0]; snv[is.na(dB), dB := 0]

# ---- sQTL annotation (same convention as sup) --------------------------------
.ldb <- data.table::fread(file.path(SCAN_DIR, "ld_bridge_signif_pairs.csv"), showProgress = FALSE)
.ldb <- .ldb[sgene_symbol == "RBM23", .(beta = mean(sqtl_beta)), by = pos]
.rs  <- data.table::fread(file.path(SCAN_DIR, "rbm23_anchor_snv_sqtl_slope_2026-05-30.csv"), showProgress = FALSE)
.rs  <- .rs[, .(rsid = rsid[1]), by = .(pos = pos_hg38_1based)]
sqtl_ann <- merge(.ldb, .rs, by = "pos", all.x = TRUE)
snv <- merge(snv, sqtl_ann, by = "pos", all.x = TRUE)
snv[, sqtl_cat := data.table::fcase(is.na(beta), "Not sQTL",
                                    beta > 0,    "sQTL ALT→exclude",
                                    default =    "sQTL ALT→include")]
snv[, consistent := (beta > 0 & !alt_green) | (beta < 0 & alt_green)]
snv[, catcol := data.table::fcase(sqtl_cat == "sQTL ALT→exclude", "#C0392B",
                                  sqtl_cat == "sQTL ALT→include", "#2C6CAB", default = "grey60")]
snv[, is_open := !is.na(consistent) & consistent == FALSE]
snv[, track := factor(track, levels = TRACK_LEVELS)]
# ---- LD status: an sQTL SNV is "in LD" with the AD GWAS lead
# rs34344888 iff r2>=0.6  [1000G EUR, LDlink LDmatrix; sup/supfig LD heatmap].
# r2>=0.6 (NOT the earlier hybrid r2/D' rule) to stay consistent with panel a's
# v2r06 cascade; the in-LD set is identical either way. NOT pruned: LD SNVs drawn
# SOLID, non-LD SNVs OPEN, both keeping the sQTL-regulation colour. Only rs7469
# (22,900,988; r2=0.18) is non-LD; chr14:22900785 (r2=0.62) IS in LD.
RBM23_LD_POS <- c(22900785L, 22905226L, 22905653L, 22919117L, 22919173L)
snv[, in_ld := pos %in% RBM23_LD_POS]
# Standard: EVERY drawn marker must be a RBM23 sQTL SNV, so the
# panel has ONE consistent annotation axis (colour = sQTL direction, fill = LD).
# Drop het SNVs that are not significant sQTLs (e.g. chr14:22902059 on ONT,
# beta=NA, previously a legend-less grey triangle).
snv <- snv[sqtl_cat != "Not sQTL"]
snv_top <- snv[alt_green == TRUE]; snv_top[, ytri :=  dA + ymax * 0.08]
snv_top[track == "ENCODE", ytri := dA + ymax * 0.03]   # ENCODE exon triangle a touch lower
snv_top[, shp := data.table::fifelse(in_ld, 25L, 6L)]   # solid / open down-triangle
snv_bot <- snv[alt_green == FALSE]; snv_bot[, ytri := -dB - ymax * 0.08]
snv_bot[, shp := data.table::fifelse(in_ld, 24L, 2L)]   # solid / open up-triangle
.leg_col <- data.frame(x = DISP_LO, y = 0)
.leg_shp <- data.frame(x = DISP_LO, y = 0)

# ---- sQTL drop-line / rsid annotation set (IDENTICAL to sup) -----------------
rsid_lab <- unique(snv[sqtl_cat != "Not sQTL", .(pos, x_disp, rsid, catcol)])
rsid_lab <- rbind(rsid_lab, data.table(pos = 22918376L, x_disp = xf(22918376L),
                  rsid = "rs34344888 (GWAS SNV)", catcol = "#C0392B"))   # intronic GWAS lead
# rsid overrides (LD-confirmed dbSNP IDs; 2026-06-04: show rsid, not coord)
.rsid_ov <- c("22900785" = "rs1043207", "22905653" = "rs2295682",
              "22919173" = "rs2295683")
rsid_lab[as.character(pos) %in% names(.rsid_ov),
         rsid := .rsid_ov[as.character(pos)]]
# LD status of the annotation marker: solid (25) if in LD with the GWAS lead
# (GWAS lead itself counts), open (6) if not (only rs7469).
rsid_lab[, in_ld := pos %in% c(RBM23_LD_POS, 22918376L)]
rsid_lab[, tri_shp := data.table::fifelse(in_ld, 25L, 6L)]
rsid_lab[, label := data.table::fifelse(is.na(rsid), paste0("chr14:", pos), rsid)]
data.table::setorder(rsid_lab, x_disp)
.minsep <- (DISP_HI - DISP_LO) * 0.045
rsid_lab[, lvl := 0L]
for (i in seq_len(nrow(rsid_lab))[-1])
  if (rsid_lab$x_disp[i] - rsid_lab$x_disp[i - 1] < .minsep)
    rsid_lab[i, lvl := 1L - rsid_lab$lvl[i - 1]]
RS_DROP_LO  <- 0.6
RS_TRI_BASE <- 5.6
RS_LVL_DY   <- 0.35
rsid_lab[, tri_y := RS_TRI_BASE + lvl * RS_LVL_DY]
RS_LAB_DX   <- (DISP_HI - DISP_LO) * 0.006
rsid_lab[, `:=`(lab_x = x_disp - RS_LAB_DX, lab_y = tri_y, lab_h = 1)]
rsid_lab[pos == 22900785L, `:=`(lab_x = x_disp * 0.5, lab_y = RS_TRI_BASE + 0.34, lab_h = 0)]
rsid_lab[pos == 22919173L, `:=`(lab_x = x_disp - 2 * RS_LAB_DX, lab_y = RS_TRI_BASE + 0.15, lab_h = 0)]

# ---- 2-line track strip (rotated): cohort study name + (platform) ------------
TRACK_DISP <- c("Discovery" = "Aguzzoli-Heberle", "ENCODE" = "ENCODE")
TRACK_N    <- table(track_of(AGG_DONORS))     # donors pooled per track (-> corner)
strip_html <- setNames(
  sprintf("<span style='color:grey20'>**%s**<br><span style='font-size:7pt'>(%s)</span></span>",
          TRACK_DISP[TRACK_LEVELS], TRACK_PLAT[TRACK_LEVELS]),
  TRACK_LEVELS)

.brk_g <- c(22901000L, 22905606L, 22910000L, 22919000L)
# extend the right limit so the top-right donor label has room (limits clip data,
# not just clip the view); shared by p_cov + gm so the two stay aligned.
DISP_HI_PAD <- DISP_HI + (DISP_HI - DISP_LO) * 0.12
x_scale <- scale_x_continuous(limits = c(DISP_LO, DISP_HI_PAD),
                              expand = expansion(mult = c(0.03, 0.01)),
                              breaks = xf(.brk_g), labels = scales::label_comma()(.brk_g))

# ---- Pooled donor names in the top-right whitespace of each panel ------------
# (no event-sig star: every pooled donor is already event-significant by design)
# (Discovery names
# AD#/C# are self-evident; ENCODE opaque ids get AD/Control spelled out)
.donor_lab <- function(d) ifelse(track_of(d) == "ENCODE",
  paste0(d, " (", ifelse(RBM23_DONOR_GROUP[d] == "AD", "AD", "Control"), ")"), d)
.track_donors <- split(AGG_DONORS, track_of(AGG_DONORS))
n_lab <- vapply(TRACK_LEVELS, function(tk)
  paste(vapply(.track_donors[[tk]], .donor_lab, character(1)), collapse = ", "), character(1))
n_df <- cov[, .(ymax = max(depth, na.rm = TRUE)), by = track]
n_df[, `:=`(x = DISP_HI_PAD, y = ymax * 1.08, label = n_lab[as.character(track)])]

# ---- Coverage plot (mirrored area, facet per POOLED track) -------------------
p_cov <- ggplot(cov, aes(x = x_disp, y = y_signed, fill = role)) +
  annotate("rect", xmin = CASS_DLO, xmax = CASS_DHI, ymin = -Inf, ymax = Inf, fill = "#F6D9B8", alpha = 0.6) +
  geom_area(position = "identity", colour = "grey25", linewidth = 0.18, alpha = 0.9) +
  geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.3) +
  scale_fill_manual(values = HAP_COLORS, name = "Haplotype",
                    labels = c("Hap A" = "A", "Hap B" = "B"), guide = guide_legend(order = 1)) +
  geom_point(data = snv_top, aes(x = x_disp, y = ytri), shape = snv_top$shp,
             fill = snv_top$catcol, colour = snv_top$catcol, size = 1.9, stroke = 0.5, inherit.aes = FALSE) +
  geom_point(data = snv_bot, aes(x = x_disp, y = ytri), shape = snv_bot$shp,
             fill = snv_bot$catcol, colour = snv_bot$catcol, size = 1.9, stroke = 0.5, inherit.aes = FALSE) +
  geom_text(data = n_df, aes(x = x, y = y, label = label), hjust = 1, vjust = 1,
            size = 2.5, lineheight = 0.9, fontface = "italic", colour = "black", inherit.aes = FALSE) +
  x_scale +
  scale_y_continuous(labels = function(y) abs(y), expand = expansion(mult = c(0.08, 0.12))) +
  facet_grid(track ~ ., scales = "free_y", switch = "y",
             labeller = labeller(track = strip_html)) +
  labs(x = NULL, y = NULL,
       title = sprintf("RBM23 (%s:%s-%s, -)", COV_CHR,
                       format(GENE_LO, big.mark = ","), format(GENE_HI, big.mark = ","))) +
  theme_bw(base_size = 9) +
  theme(panel.grid = element_blank(),
        strip.background.y = element_rect(fill = "grey95", colour = "grey80"),
        strip.text.y.left  = ggtext::element_markdown(angle = 90, hjust = 0.5, size = 7),
        strip.placement    = "outside",
        panel.spacing.y    = unit(0.25, "lines"),
        axis.text.x        = element_blank(), axis.ticks.x = element_blank(),
        axis.title.y       = element_text(size = 8),
        axis.text.y        = element_text(size = 6.5),
        legend.position    = "none",
        plot.title         = element_text(face = "bold", size = 11))

# ---- Gene model: 5 featured isoforms (IDENTICAL to sup) ----------------------
ISO_EX <- list(
  "ENST00000399922 (incl)" = list(y = 5, col = "#E67E22", incl = TRUE, st = c(22900766,22901814,22901980,22902187,22904261,22904875,22905094,22905336,22906195,22909483,22911328,22918999), en = c(22901733,22901883,22902099,22902382,22904326,22905012,22905246,22905453,22906368,22909595,22911403,22919182)),
  "ENST00000359890 (incl)" = list(y = 4, col = "#F0AE71", incl = TRUE, st = c(22900645,22901814,22901980,22902187,22904261,22904875,22905094,22905336,22906195,22908333,22909483,22911328,22918999), en = c(22901733,22901883,22902099,22902382,22904326,22905012,22905246,22905453,22906368,22908380,22909595,22911403,22919149)),
  "Novel isoform (incl)" = list(y = 3, col = "#FAD7A0", incl = TRUE, st = c(22900645,22901814,22901980,22902187,22904261,22904875,22905094,22905336,22906195,22909483,22911328,22918999), en = c(22901733,22901883,22902099,22902382,22904326,22905012,22905246,22905453,22906368,22909595,22911403,22919182)),
  "ENST00000555209 (excl)" = list(y = 2, col = "#21618C", incl = FALSE, st = c(22900645,22901814,22901980,22902187,22904261,22904875,22905094,22905336,22906195,22908333,22918999), en = c(22901733,22901883,22902099,22902382,22904326,22905012,22905221,22905453,22906368,22908380,22919129)),
  "ENST00000346528 (excl)" = list(y = 1, col = "#AED6F1", incl = FALSE, st = c(22900777,22901814,22901980,22902187,22904261,22904875,22905094,22905336,22906195,22909483,22911328,22918999), en = c(22901733,22901883,22902099,22902382,22904326,22905012,22905246,22905453,22906368,22909595,22911403,22919178))
)
GM_EXONS <- do.call(rbind, lapply(names(ISO_EX), function(nm) {
  z <- ISO_EX[[nm]]
  data.frame(tx = nm, y = z$y, col = z$col, xmin = xf(pmax(z$st, GENE_LO)), xmax = xf(pmin(z$en, GENE_HI)))
}))
GM_TX <- data.frame(tx = names(ISO_EX), y = sapply(ISO_EX, function(z) z$y),
  col = sapply(ISO_EX, function(z) z$col), incl = sapply(ISO_EX, function(z) z$incl), stringsAsFactors = FALSE)
GM_TX$tx_lo <- xf(pmax(sapply(ISO_EX, function(z) min(z$st)), GENE_LO))
GM_TX$tx_hi <- xf(pmin(sapply(ISO_EX, function(z) max(z$en)), GENE_HI))

gm <- ggplot() +
  annotate("rect", xmin = CASS_DLO, xmax = CASS_DHI, ymin = -Inf, ymax = Inf, fill = "#F6D9B8", alpha = 0.6) +
  geom_segment(data = GM_TX, aes(x = tx_lo, xend = tx_hi, y = y, yend = y), colour = "grey60", linewidth = 0.3) +
  geom_rect(data = GM_EXONS, aes(xmin = xmin, xmax = xmax, ymin = y - 0.23, ymax = y + 0.23, fill = col), colour = NA) +
  geom_rect(data = GM_TX[GM_TX$incl, ],
            aes(xmin = CASS_DLO, xmax = CASS_DHI, ymin = y - 0.28, ymax = y + 0.28, fill = col),
            colour = "#C0392B", linewidth = 0.5) +
  geom_segment(data = rsid_lab, aes(x = x_disp, xend = x_disp, y = RS_DROP_LO, yend = tri_y - 0.1),
               colour = rsid_lab$catcol, linewidth = 0.3, linetype = "dashed", inherit.aes = FALSE) +
  geom_point(data = rsid_lab, aes(x = x_disp, y = tri_y), shape = rsid_lab$tri_shp,
             size = 1.4, fill = rsid_lab$catcol, colour = rsid_lab$catcol, inherit.aes = FALSE) +
  geom_text(data = rsid_lab, aes(x = lab_x, y = lab_y, label = label), inherit.aes = FALSE,
            hjust = rsid_lab$lab_h, vjust = 0.5, size = 2.3, fontface = "bold", colour = rsid_lab$catcol) +
  scale_fill_identity() + x_scale +
  scale_y_continuous(breaks = GM_TX$y, labels = sub(" \\(.*$", "", GM_TX$tx), limits = c(0.5, 6.3), expand = expansion(0)) +
  labs(x = NULL, y = NULL) + coord_cartesian(clip = "off") +
  theme_bw(base_size = 9) +
  theme(panel.grid = element_blank(),
        axis.text.y = element_text(size = 7, face = "italic", colour = "grey30", hjust = 1),
        axis.ticks.y = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        plot.margin = margin(2, 8, 4, 6))

# ---- Bottom legends in TWO rows (Haplotype / sQTL regulation + concordance) ---
.leg_theme <- theme_void() + theme(legend.position = "bottom", legend.box = "horizontal",
  legend.title = element_text(face = "bold", size = 9.5), legend.text = element_text(size = 9),
  legend.key.height = unit(0.52, "cm"), legend.key.width = unit(0.52, "cm"),
  legend.spacing.x = unit(0.35, "cm"), legend.margin = margin(1, 6, 1, 6))
.grab <- function(p) cowplot::get_legend(p + .leg_theme)
.sqtl_v <- c("sQTL ALT→exclude" = "#C0392B", "sQTL ALT→include" = "#2C6CAB")
.sqtl_l <- c("sQTL ALT→exclude" = "Exon exclusion", "sQTL ALT→include" = "Exon inclusion")
.ld_shp <- c("in LD" = 17, "not in LD" = 2)   # solid / open triangle
# Haplotype + sQTL regulation + LD status in ONE row
legend_1row <- .grab(ggplot() +
  geom_col(data = data.frame(h = factor(names(HAP_COLORS), levels = names(HAP_COLORS))),
           aes(h, 1, fill = h)) +
  geom_point(data = data.frame(c = factor(names(.sqtl_v), levels = names(.sqtl_v))),
             aes(1, 1, colour = c), shape = 17, size = 2.8) +
  geom_point(data = data.frame(l = factor(names(.ld_shp), levels = names(.ld_shp))),
             aes(1, 1, shape = l), size = 2.8, colour = "grey25") +
  scale_fill_manual(values = HAP_COLORS, labels = c("Hap A" = "A", "Hap B" = "B"), name = "Haplotype") +
  scale_colour_manual(values = .sqtl_v, labels = .sqtl_l, name = "sQTL regulation (ALT allele)",
                      guide = guide_legend(override.aes = list(size = 2.8))) +
  scale_shape_manual(values = .ld_shp, name = "GWAS-SNV LD",
                     guide = guide_legend(override.aes = list(size = 2.8))))

.cov_h <- TRACK_ROW_H * length(TRACK_LEVELS)
body  <- p_cov / gm + plot_layout(heights = c(.cov_h, GM_H))
final <- cowplot::plot_grid(body, legend_1row, ncol = 1, rel_heights = c(.cov_h + GM_H, 0.5))
ggsave(OUT_PDF, final, width = 11.5, height = .cov_h + GM_H + 0.55, device = cairo_pdf)
cat("Wrote:", OUT_PDF, "\n")
