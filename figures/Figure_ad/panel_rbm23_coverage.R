## Figure_ad — panel_rbm23_coverage.R  (RBM23 hap-resolved coverage, full gene)
##                                                  2026-05-30
##
## Sources ONLY setup.R (donor meta) — coverage recomputed from raw hap-split
## BAMs (samtools depth, no intermediate). Visual = Figure 7 panel c convention:
##   per-donor mirrored coverage (cassette-included hap up / excluded hap down)
##   over the WHOLE RBM23 gene body, with introns compressed so every exon is
##   visible; the cassette exon is highlighted. A 5-isoform gene model (all major
##   isoforms incl the novel — 3 cassette-included, 2 excluded) sits below.
## Hap alignment: per donor the hap with higher mean cassette depth -> top.
## RBM23 = minus strand. Donor strips rotated (angle 90, head-left, Fig7 style).

source("setup.R")

suppressPackageStartupMessages({ library(ggtext); library(patchwork); library(ggnewscale) })

OUT_PDF <- file.path(OUT_DIR, "panel_rbm23_coverage.pdf")

# ---- Kick out not-significant-ASTU donors (sister 5-31): keep ASTU_call != -1 --
# not-sig donors have no allelic ASTU difference, so their hap alignment and the
# downstream direction-concordance call are not meaningful here. SIG (=1) and
# non-conclusive (=0) donors stay. Height adapts to the surviving donor count.
.keep <- names(rbm23_astu_call)[rbm23_astu_call != -1]
RBM23_DONOR_ORDER <- RBM23_DONOR_ORDER[RBM23_DONOR_ORDER %in% .keep]
cat(sprintf("[coverage] donors after not-sig drop: %d (%s)\n",
            length(RBM23_DONOR_ORDER), paste(RBM23_DONOR_ORDER, collapse = ",")))
COV_ROW_H <- 0.79   # inch per donor coverage row (+10% vs 0.72 — less whitespace)
GM_H      <- 1.94   # inch for the gene-model strip (90% of the prior 2.16)

COV_CHR <- "chr14"
GENE_LO <- 22900645L; GENE_HI <- 22919182L      # gene body spanning all featured exons
CASS_LO <- RBM23_CASS_START; CASS_HI <- RBM23_CASS_END
BIN <- 20L

# ---- Union exons (gene body) -> intron-compression transform ----------------
UNION_EXONS <- data.frame(
  start = c(22900645,22901814,22901980,22902187,22904261,22904875,22905094,
            22905336,22905606,22906195,22908333,22909483,22911328,22918999),
  end   = c(22901733,22901883,22902099,22902382,22904326,22905012,22905246,
            22905453,22905659,22906368,22908380,22909595,22911403,22919182))
# All introns compressed to ONE fixed display width (the big 7.6 kb 3' intron
# collapses to the same narrow gap as the rest); exons keep full genomic scale.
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

DISEASE_COLORS <- c("AD" = "#E07B39", "C" = "#888888")
# Both haplotypes carry the cassette — they differ only in % inclusion. So label
# them plainly Hap A / Hap B (green / grey, Figure 7 style); Hap A = the hap with
# higher cassette inclusion (aligned across donors, matching the ASTU panels).
HAP_COLORS <- c("Hap A" = "#60A060FF", "Hap B" = "#B0B0B0")
plat_of   <- function(d) ifelse(RBM23_DONOR_DATASET[d] == "ENCODE PacBio", "PacBio", "ONT")

# ---- Per-(donor,hap) binned coverage via samtools depth (full gene) ---------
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
cov <- data.table::rbindlist(lapply(RBM23_DONOR_ORDER, function(d)
  rbind(depth_of(d, "A"), depth_of(d, "B"))))

# ---- Align: hap with higher mean cassette depth -> top (cassette-included) ---
cassd <- cov[pos >= CASS_LO - BIN & pos <= CASS_HI + BIN, .(cd = mean(depth)), by = .(donor, hap)]
top_hap <- cassd[, .(top = hap[which.max(cd)]), by = donor]
# Between-donor alignment override (sister 5-31): AD6's cassette-depth which.max
# disagrees with the cross-donor pattern -> flip its Hap A/B so the reproducible
# direction reads consistently. Flipping top_hap propagates to both the mirrored
# coverage and the SNV ALT-side placement (both keyed on `top`).
COV_FLIP_DONORS <- c("AD3", "AD6")
top_hap[donor %in% COV_FLIP_DONORS, top := data.table::fifelse(top == "A", "B", "A")]
cov <- merge(cov, top_hap, by = "donor")
cov[, role := ifelse(hap == top, "Hap A", "Hap B")]
cov[, y_signed := ifelse(role == "Hap A", depth, -depth)]
cov[, role := factor(role, levels = names(HAP_COLORS))]
cov[, x_disp := xf(pos)]
cov[, donor := factor(donor, levels = RBM23_DONOR_ORDER)]

# ---- Per-donor het SNV markers, placed on the hap CARRYING the ALT allele ----
# Hap alignment (above): display Hap A (green) = `top` = BAM hap with higher
# cassette depth = the cassette-INCLUDED hap. snv_hap_map h_A = P(ALT on pipeline
# hap A). The ALT allele therefore sits on the GREEN (included) hap iff its
# pipeline hap == top. Marker: GREEN side (▼, above Hap A) if ALT on included hap,
# else GREY side (▲, below Hap B). EXONIC het SNVs only.
.load_snv <- function(sample, platform) {
  p <- snv_hap_path(sample, platform)
  if (!file.exists(p)) return(NULL)
  d <- data.table::fread(p, showProgress = FALSE)
  if (!all(c("chrom", "pos", "h_A") %in% names(d))) return(NULL)
  d <- d[chrom == COV_CHR]
  d[, pos1 := suppressWarnings(as.integer(pos)) + 1L]
  d <- d[pos1 >= GENE_LO & pos1 <= GENE_HI]
  if ("hat_Z_binary" %in% names(d)) d <- d[suppressWarnings(as.integer(hat_Z_binary)) == 1L]
  d <- d[vapply(pos1, function(x) any(x >= UNION_EXONS$start & x <= UNION_EXONS$end),
                logical(1))]
  if (nrow(d) == 0) return(NULL)
  d[, .(donor = sample, pos = pos1, h_A = suppressWarnings(as.numeric(h_A)))]
}
snv <- data.table::rbindlist(lapply(seq_len(nrow(rbm23_donor_meta)), function(i)
  .load_snv(rbm23_donor_meta$Sample[i], rbm23_donor_meta$platform[i])))
snv <- snv[, .(h_A = mean(h_A, na.rm = TRUE)), by = .(donor, pos)]      # collapse dup pos
snv[, bin := floor((pos - GENE_LO) / BIN) * BIN + GENE_LO]
snv[, x_disp := xf(pos)]
snv <- merge(snv, top_hap, by = "donor")                               # donor's green BAM hap
snv <- merge(snv, cov[role == "Hap A", .(donor, bin = pos, dA = depth)], by = c("donor","bin"), all.x = TRUE)
snv <- merge(snv, cov[role == "Hap B", .(donor, bin = pos, dB = depth)], by = c("donor","bin"), all.x = TRUE)
snv <- merge(snv, cov[, .(ymax = max(depth, na.rm = TRUE)), by = donor], by = "donor")
snv[is.na(dA), dA := 0]; snv[is.na(dB), dB := 0]
snv[, alt_green := (h_A > 0.5 & top == "A") | (h_A < 0.5 & top == "B")]
snv[, donor := factor(donor, levels = RBM23_DONOR_ORDER)]

# ---- sQTL annotation: ld_bridge mean beta per pos (sign=direction) + rsid -----
# RBM23 sQTL beta convention (verified, cluster intron spans the cassette):
#   beta>0 -> ALT promotes intron-excision -> cassette EXCLUDE/skip (RED)
#   beta<0 -> ALT inhibits  -> cassette INCLUDE/retain               (BLUE)
#   not a significant sQTL                                            (grey)
.ldb <- data.table::fread(file.path(SCAN_DIR, "ld_bridge_signif_pairs.csv"), showProgress = FALSE)
.ldb <- .ldb[sgene_symbol == "RBM23", .(beta = mean(sqtl_beta)), by = pos]
.rs  <- data.table::fread(file.path(SCAN_DIR, "rbm23_anchor_snv_sqtl_slope_2026-05-30.csv"),
                          showProgress = FALSE)
.rs  <- .rs[, .(rsid = rsid[1]), by = .(pos = pos_hg38_1based)]
sqtl_ann <- merge(.ldb, .rs, by = "pos", all.x = TRUE)
snv <- merge(snv, sqtl_ann, by = "pos", all.x = TRUE)
snv[, sqtl_cat := data.table::fcase(is.na(beta), "Not sQTL",
                                    beta > 0,    "sQTL ALT→exclude",
                                    default =    "sQTL ALT→include")]
# Direction concordance (Step D): does the observed ALT-hap side match the sQTL
# prediction? beta>0 (ALT→exclude) -> ALT should be on EXCLUDED (grey) hap;
# beta<0 (ALT→include) -> ALT on INCLUDED (green) hap. consistent = SOLID,
# inconsistent = HOLLOW; non-sQTL = solid (no prediction). Colour = sQTL regulation.
snv[, consistent := (beta > 0 & !alt_green) | (beta < 0 & alt_green)]
snv[, catcol := data.table::fcase(sqtl_cat == "sQTL ALT→exclude", "#C0392B",
                                  sqtl_cat == "sQTL ALT→include", "#2C6CAB",
                                  default = "grey60")]
snv[, is_open := !is.na(consistent) & consistent == FALSE]
snv_top <- snv[alt_green == TRUE]
snv_top[, ytri :=  dA + ymax * 0.08]
snv_top[, shp := data.table::fifelse(is_open, 6L, 25L)]   # open-down / filled-down
snv_bot <- snv[alt_green == FALSE]
snv_bot[, ytri := -dB - ymax * 0.08]
snv_bot[, shp := data.table::fifelse(is_open, 2L, 24L)]   # open-up / filled-up
# dummy data for the two manual legends (sQTL regulation colour + concordance shape)
.leg_col <- data.frame(x = DISP_LO, y = 0,
  cat = factor(c("sQTL ALT→exclude","sQTL ALT→include","Not sQTL"),
               levels = c("sQTL ALT→exclude","sQTL ALT→include","Not sQTL")))
.leg_shp <- data.frame(x = DISP_LO, y = 0,
  con = factor(c("Concordant (solid)","Discordant (hollow)"),
               levels = c("Concordant (solid)","Discordant (hollow)")))
# rsid labels: one per sQTL position that has an rsid (drawn above the gene model,
# horizontal; alternate two heights so neighbouring labels don't collide)
# sQTL annotation set (sister 5-31): label every OBSERVED exonic sQTL het SNV
# (rsid if curated, else genomic location) PLUS the intronic GWAS lead rs34344888
# (NOT the sQTL lead — that is the exonic rs2295680). The GWAS lead's drop line
# lands in a compressed intron (no exon) so the reader sees it is NOT observable
# in the coverage tracks. A 2-level height stagger avoids label collisions where
# adjacent variants are closer than ~4.5% of the display width.
rsid_lab <- unique(snv[sqtl_cat != "Not sQTL", .(pos, x_disp, rsid, catcol)])
rsid_lab <- rbind(rsid_lab, data.table(pos = 22918376L, x_disp = xf(22918376L),
                  rsid = "rs34344888", catcol = "#C0392B"))   # intronic GWAS lead
rsid_lab[, label := data.table::fifelse(is.na(rsid), paste0("chr14:", pos), rsid)]
data.table::setorder(rsid_lab, x_disp)
.minsep <- (DISP_HI - DISP_LO) * 0.045
rsid_lab[, lvl := 0L]
for (i in seq_len(nrow(rsid_lab))[-1])
  if (rsid_lab$x_disp[i] - rsid_lab$x_disp[i - 1] < .minsep)
    rsid_lab[i, lvl := 1L - rsid_lab$lvl[i - 1]]
RS_DROP_LO  <- 0.6      # dashed drop-line bottom (runs down through the transcripts)
RS_TRI_BASE <- 5.4      # ▼ marker base height (lvl 0); label sits to the LEFT
RS_LVL_DY   <- 0.35     # extra height for staggered (lvl 1) labels
rsid_lab[, tri_y := RS_TRI_BASE + lvl * RS_LVL_DY]
#rsid_lab[pos == 22905653L, tri_y := tri_y + 0.60]   # nudge this label/▼ up (sister 5-31)
RS_LAB_DX   <- (DISP_HI - DISP_LO) * 0.006   # horizontal nudge of the label
# default: label to the LEFT of its ▼, at the ▼ height. Edge cases overridden:
#   leftmost (chr14:22900785) ran off the panel -> place RIGHT + up
#   rightmost (chr14:22919173) overlapped its neighbours -> RIGHT + midway up
rsid_lab[, `:=`(lab_x = x_disp - RS_LAB_DX, lab_y = tri_y, lab_h = 1)]
rsid_lab[pos == 22900785L, `:=`(lab_x = x_disp * 0.5, lab_y = RS_TRI_BASE + 0.2, lab_h = 0)]
rsid_lab[pos == 22919173L, `:=`(lab_x = x_disp - 2* RS_LAB_DX, lab_y = RS_TRI_BASE + 0.15, lab_h = 0)]
cat(sprintf("[panel cov] het SNV: %d sQTL (red/blue) + %d non-sQTL; %d rsid-labelled (%s)\n",
            nrow(snv[sqtl_cat != "Not sQTL"]), nrow(snv[sqtl_cat == "Not sQTL"]),
            nrow(rsid_lab), paste(rsid_lab$label, collapse = ",")))

# ---- Donor strip label (rotated 90, head-left) ------------------------------
# Short donor name only so the vertical label fits each short row; disease by
# colour (AD orange / Control grey). Platform is implied by row order (Discovery
# ONT rows first, then ENCODE) and spelled out in the isoform/cassette panels.
.short_name <- sub("^ENCSR", "", RBM23_DONOR_ORDER)
# 2-line strip (rotated): donor name + platform; ENCODE donors (opaque ids) also
# spell out AD/Control (Discovery names AD#/C# already self-evident).
.is_enc <- RBM23_DONOR_DATASET[RBM23_DONOR_ORDER] != "Discovery"
.strip_sub <- ifelse(.is_enc,
  paste0(plat_of(RBM23_DONOR_ORDER), " · ",
         ifelse(RBM23_DONOR_GROUP[RBM23_DONOR_ORDER] == "AD", "AD", "Control")),
  plat_of(RBM23_DONOR_ORDER))
strip_html <- setNames(
  sprintf("<span style='color:%s'>**%s**<br><span style='font-size:5.5pt'>%s</span></span>",
          DISEASE_COLORS[RBM23_DONOR_GROUP[RBM23_DONOR_ORDER]], .short_name, .strip_sub),
  RBM23_DONOR_ORDER)

# ---- x-axis breaks (genomic, transformed) -----------------------------------
.brk_g <- c(22901000L, 22905606L, 22910000L, 22919000L)
x_scale <- scale_x_continuous(limits = c(DISP_LO, DISP_HI),
                              expand = expansion(mult = c(0.03, 0.07)),
                              breaks = xf(.brk_g), labels = scales::label_comma()(.brk_g))

# ---- Event-level significance star (sister 5-31): mark donors whose cassette ----
# event padj < 0.05 with a ★ beside the cassette exon coverage. This is the
# EVENT-level test (native event_p_value_adj), a DIFFERENT cut from the per-facet
# ASTU_call frame — e.g. ENCSR169YNI is non-conclusive (grey frame) yet event-sig.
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
.sig_donors <- names(event_padj)[!is.na(event_padj) & event_padj < 0.05]
star_df <- cov[, .(ymax = max(depth, na.rm = TRUE)), by = donor][
  as.character(donor) %in% .sig_donors]
star_df[, `:=`(x_disp = (CASS_DLO + CASS_DHI) / 2, ystar = ymax * 1.12)]
star_df[, donor := factor(as.character(donor), levels = RBM23_DONOR_ORDER)]
cat(sprintf("[panel cov] event-padj<0.05 stars: %s\n", paste(.sig_donors, collapse = ",")))

# ---- Per-facet ASTU-status frame (sister 5-31): red solid = significant, ------
# grey dashed = non-conclusive — same encoding as the ASTU / cassette bar borders.
ASTU_COL <- c("-1" = "darkgrey", "0" = "grey50", "1" = "red")
ASTU_LTY <- c("-1" = "solid",    "0" = "dashed", "1" = "solid")
ASTU_LAB <- c("-1" = "Not significant", "0" = "Non-conclusive", "1" = "Significant")
astu_border <- data.frame(
  donor     = factor(RBM23_DONOR_ORDER, levels = RBM23_DONOR_ORDER),
  astu_call = factor(as.character(rbm23_astu_call[RBM23_DONOR_ORDER]),
                     levels = c("-1", "0", "1")))

# ---- Coverage plot (mirrored area, facet per donor) -------------------------
p_cov <- ggplot(cov, aes(x = x_disp, y = y_signed, fill = role)) +
  annotate("rect", xmin = CASS_DLO, xmax = CASS_DHI, ymin = -Inf, ymax = Inf,
           fill = "#F6D9B8", alpha = 0.6) +
  geom_rect(data = astu_border, inherit.aes = FALSE,
            aes(xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf,
                colour = astu_call, linetype = astu_call),
            fill = NA, linewidth = 1.0) +
  scale_colour_manual(values = ASTU_COL, labels = ASTU_LAB[c("1", "0")], name = "ASTU call",
                      breaks = c("1", "0"),
                      guide = guide_legend(order = 4, override.aes = list(fill = NA))) +
  scale_linetype_manual(values = ASTU_LTY, labels = ASTU_LAB[c("1", "0")], name = "ASTU call",
                        breaks = c("1", "0"), guide = guide_legend(order = 4)) +
  geom_area(position = "identity", colour = "grey25", linewidth = 0.18, alpha = 0.9) +
  geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.3) +
  scale_fill_manual(values = HAP_COLORS, name = "Haplotype",
                    labels = c("Hap A" = "A", "Hap B" = "B"),
                    guide = guide_legend(order = 1)) +
  # het SNV markers: position = hap with ALT (above green / below grey); colour =
  # sQTL regulation; SOLID = direction-concordant, HOLLOW = discordant (Step D)
  geom_point(data = snv_top, aes(x = x_disp, y = ytri), shape = snv_top$shp,
             fill = snv_top$catcol, colour = snv_top$catcol, size = 1.7, stroke = 0.45,
             inherit.aes = FALSE) +
  geom_point(data = snv_bot, aes(x = x_disp, y = ytri), shape = snv_bot$shp,
             fill = snv_bot$catcol, colour = snv_bot$catcol, size = 1.7, stroke = 0.45,
             inherit.aes = FALSE) +
  # event-padj<0.05 significance star beside the cassette exon coverage
  geom_text(data = star_df, aes(x = x_disp, y = ystar), label = "★",
            colour = "#C0392B", size = 3.4, inherit.aes = FALSE) +
  ggnewscale::new_scale_colour() +
  geom_point(data = .leg_col, aes(x = x, y = y, colour = cat), shape = 17, size = 1.8,
             alpha = 0, inherit.aes = FALSE) +
  scale_colour_manual(values = c("sQTL ALT→exclude" = "#C0392B",
                                 "sQTL ALT→include" = "#2C6CAB", "Not sQTL" = "grey60"),
                      labels = c("sQTL ALT→exclude" = "Exon exclusion",
                                 "sQTL ALT→include" = "Exon inclusion",
                                 "Not sQTL" = "Not sQTL"),
                      name = "sQTL regulation",
                      guide = guide_legend(order = 2, override.aes = list(alpha = 1))) +
  geom_point(data = .leg_shp, aes(x = x, y = y, shape = con), size = 1.8, alpha = 0,
             colour = "grey25", fill = "grey55", inherit.aes = FALSE) +
  scale_shape_manual(values = c("Concordant (solid)" = 24, "Discordant (hollow)" = 2),
                     labels = c("Concordant (solid)" = "Concordant",
                                "Discordant (hollow)" = "Discordant"),
                     name = "Direction concordance",
                     guide = guide_legend(order = 3,
                       override.aes = list(alpha = 1, fill = c("grey55", "white")))) +
  x_scale +
  scale_y_continuous(labels = function(y) abs(y), expand = expansion(mult = c(0.12, 0.18))) +
  facet_grid(donor ~ ., scales = "free_y", switch = "y",
             labeller = labeller(donor = strip_html)) +
  labs(x = NULL, y = NULL,
       title = sprintf("RBM23 (%s:%s-%s, -)", COV_CHR,
                       format(GENE_LO, big.mark = ","), format(GENE_HI, big.mark = ","))) +
  theme_bw(base_size = 9) +
  theme(panel.grid = element_blank(),
        strip.background.y = element_rect(fill = "grey95", colour = "grey80"),
        strip.text.y.left  = ggtext::element_markdown(angle = 90, hjust = 0.5, size = 7),
        strip.placement    = "outside",
        panel.spacing.y    = unit(0.1, "lines"),
        axis.text.x        = element_blank(), axis.ticks.x = element_blank(),
        axis.text.y        = element_text(size = 5.5),
        legend.position    = "none",   # legends assembled separately into 2 rows
        plot.title         = element_text(face = "bold", size = 12))

# ---- Gene model: 5 featured isoforms (3 incl + 2 excl), cassette highlighted -
ISO_EX <- list(
  "ENST00000399922 (incl)" = list(y = 5, col = "#E67E22", incl = TRUE, st = c(22900766,22901814,22901980,22902187,22904261,22904875,22905094,22905336,22906195,22909483,22911328,22918999), en = c(22901733,22901883,22902099,22902382,22904326,22905012,22905246,22905453,22906368,22909595,22911403,22919182)),
  "ENST00000359890 (incl)" = list(y = 4, col = "#F0AE71", incl = TRUE, st = c(22900645,22901814,22901980,22902187,22904261,22904875,22905094,22905336,22906195,22908333,22909483,22911328,22918999), en = c(22901733,22901883,22902099,22902382,22904326,22905012,22905246,22905453,22906368,22908380,22909595,22911403,22919149)),
  "Novel isoform (incl)" = list(y = 3, col = "#FAD7A0", incl = TRUE, st = c(22900645,22901814,22901980,22902187,22904261,22904875,22905094,22905336,22906195,22909483,22911328,22918999), en = c(22901733,22901883,22902099,22902382,22904326,22905012,22905246,22905453,22906368,22909595,22911403,22919182)),
  "ENST00000555209 (excl)" = list(y = 2, col = "#21618C", incl = FALSE, st = c(22900645,22901814,22901980,22902187,22904261,22904875,22905094,22905336,22906195,22908333,22918999), en = c(22901733,22901883,22902099,22902382,22904326,22905012,22905221,22905453,22906368,22908380,22919129)),
  "ENST00000346528 (excl)" = list(y = 1, col = "#AED6F1", incl = FALSE, st = c(22900777,22901814,22901980,22902187,22904261,22904875,22905094,22905336,22906195,22909483,22911328,22918999), en = c(22901733,22901883,22902099,22902382,22904326,22905012,22905246,22905453,22906368,22909595,22911403,22919178))
)
GM_EXONS <- do.call(rbind, lapply(names(ISO_EX), function(nm) {
  z <- ISO_EX[[nm]]
  data.frame(tx = nm, y = z$y, col = z$col,
             xmin = xf(pmax(z$st, GENE_LO)), xmax = xf(pmin(z$en, GENE_HI)))
}))
GM_TX <- data.frame(
  tx   = names(ISO_EX),
  y    = sapply(ISO_EX, function(z) z$y),
  col  = sapply(ISO_EX, function(z) z$col),
  incl = sapply(ISO_EX, function(z) z$incl),
  stringsAsFactors = FALSE)
# per-isoform backbone span (first exon start -> last exon end), clipped to window
GM_TX$tx_lo <- xf(pmax(sapply(ISO_EX, function(z) min(z$st)), GENE_LO))
GM_TX$tx_hi <- xf(pmin(sapply(ISO_EX, function(z) max(z$en)), GENE_HI))

gm <- 
ggplot() +
  annotate("rect", xmin = CASS_DLO, xmax = CASS_DHI, ymin = -Inf, ymax = Inf,
           fill = "#F6D9B8", alpha = 0.6) +
  geom_segment(data = GM_TX, aes(x = tx_lo, xend = tx_hi, y = y, yend = y),
               colour = "grey60", linewidth = 0.3) +
  geom_rect(data = GM_EXONS,
            aes(xmin = xmin, xmax = xmax, ymin = y - 0.23, ymax = y + 0.23, fill = col),
            colour = NA) +
  geom_rect(data = GM_TX[GM_TX$incl, ],
            aes(xmin = CASS_DLO, xmax = CASS_DHI, ymin = y - 0.28, ymax = y + 0.28, fill = col),
            colour = "#C0392B", linewidth = 0.5) +
  # Figure-7-style anchor annotation: a single uniform-height rsid label + ▼ marker
  # + a full-height dashed drop line running down through the transcripts to the
  # variant x; coloured by sQTL regulation (red exclude / blue include).
  geom_segment(data = rsid_lab, aes(x = x_disp, xend = x_disp, y = RS_DROP_LO, yend = tri_y - 0.1),
               colour = rsid_lab$catcol, linewidth = 0.3, linetype = "dashed",
               inherit.aes = FALSE) +
  geom_point(data = rsid_lab, aes(x = x_disp, y = tri_y), shape = 25, size = 1.4,
             fill = rsid_lab$catcol, colour = rsid_lab$catcol, inherit.aes = FALSE) +
  geom_text(data = rsid_lab, aes(x = lab_x, y = lab_y, label = label),
            inherit.aes = FALSE, hjust = rsid_lab$lab_h, vjust = 0.5, size = 1.95,
            fontface = "bold", colour = rsid_lab$catcol) +
  scale_fill_identity() +
  x_scale +
  scale_y_continuous(breaks = GM_TX$y, labels = sub(" \\(.*$", "", GM_TX$tx),
                     limits = c(0.5, 6.15), expand = expansion(0)) +
  labs(x = NULL, y = NULL) +
  coord_cartesian(clip = "off") +
  theme_bw(base_size = 9) +
  theme(panel.grid = element_blank(),
        axis.text.y = element_text(size = 7, face = "italic", colour = "grey30", hjust = 1),
        axis.ticks.y = element_blank(),
        axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        plot.margin = margin(2, 8, 4, 6))

.cov_h <- COV_ROW_H * length(RBM23_DONOR_ORDER)

# ---- Bottom legends in TWO rows. Pack each row's TWO legends into ONE dummy ----
# plot so they share a single guide-box and sit side-by-side (instead of being
# flung to opposite halves of a plot_grid cell and squashed flat).
.leg_theme <- theme_void() + theme(legend.position = "bottom", legend.box = "horizontal",
  legend.title = element_text(face = "bold", size = 8), legend.text = element_text(size = 7),
  legend.key.height = unit(0.40, "cm"), legend.spacing.x = unit(0.35, "cm"),
  legend.margin = margin(1, 6, 1, 6))
.grab <- function(p) cowplot::get_legend(p + .leg_theme)
.sqtl_v <- c("sQTL ALT→exclude" = "#C0392B", "sQTL ALT→include" = "#2C6CAB", "Not sQTL" = "grey60")
.sqtl_l <- c("sQTL ALT→exclude" = "Exon exclusion", "sQTL ALT→include" = "Exon inclusion", "Not sQTL" = "Not sQTL")
# Row 1: Haplotype (fill) + ASTU call (colour + linetype frame)
leg_row1 <- .grab(ggplot(data.frame(h = factor(names(HAP_COLORS), levels = names(HAP_COLORS)),
                                    a = factor(c("1", "0"), levels = c("1", "0")))) +
  geom_col(aes(h, 1, fill = h)) +
  geom_rect(aes(xmin = 0, xmax = 1, ymin = 0, ymax = 1, colour = a, linetype = a), fill = NA, linewidth = 0.9) +
  scale_fill_manual(values = HAP_COLORS, labels = c("Hap A" = "A", "Hap B" = "B"), name = "Haplotype") +
  scale_colour_manual(values = ASTU_COL[c("1", "0")], labels = ASTU_LAB[c("1", "0")], name = "ASTU call") +
  scale_linetype_manual(values = ASTU_LTY[c("1", "0")], labels = ASTU_LAB[c("1", "0")], name = "ASTU call"))
# Row 2: sQTL regulation (colour) + Direction concordance (shape)
leg_row2 <- .grab(ggplot() +
  geom_point(data = data.frame(c = factor(names(.sqtl_v), levels = names(.sqtl_v))),
             aes(1, 1, colour = c), shape = 17, size = 1.8) +
  geom_point(data = data.frame(s = factor(c("Concordant (solid)", "Discordant (hollow)"),
             levels = c("Concordant (solid)", "Discordant (hollow)"))),
             aes(2, 2, shape = s), fill = "grey55", colour = "grey25", size = 1.8) +
  scale_colour_manual(values = .sqtl_v, labels = .sqtl_l, name = "sQTL regulation\n(ALT allele)") +
  scale_shape_manual(values = c("Concordant (solid)" = 24, "Discordant (hollow)" = 2),
    labels = c("Concordant (solid)" = "Concordant", "Discordant (hollow)" = "Discordant"),
    name = "Direction concordance\n(LongAllele & sQTL)"))

legend_2row <- cowplot::plot_grid(leg_row1, leg_row2, ncol = 1)

body  <- p_cov / gm + plot_layout(heights = c(.cov_h, GM_H))
final <- cowplot::plot_grid(body, legend_2row, ncol = 1, rel_heights = c(.cov_h + GM_H, 0.85))

ggsave(OUT_PDF, final, width = 11.5, height = .cov_h + GM_H + 0.85, device = cairo_pdf)
cat("Wrote:", OUT_PDF, "\n")
