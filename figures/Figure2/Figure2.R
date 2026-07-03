setwd(".")
get_active_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- "--file="
  path <- sub(file_arg, "", args[grepl(file_arg, args)])
  if (length(path) > 0) {
    return(dirname(normalizePath(path[1])))
  }
  normalizePath(getwd())
}

source(file.path(get_active_script_dir(), "setup.R"))
suppressPackageStartupMessages(library(ggnewscale))

panel_a_df <- PANEL_A_DATA$summary_df %>% filter(is.finite(alpha_hat))
panel_a_median_df <- PANEL_A_DATA$summary_df_median %>% filter(is.finite(mu))

panel_a <- ggplot(
  panel_a_df,
  aes(x = alpha_hat, fill = alpha, color = alpha, group = alpha)
) +
  geom_histogram(
    aes(y = after_stat(density)),
    binwidth = 0.01,
    boundary = 0,
    position = "identity",
    alpha = 0.25
  ) +
  geom_density(alpha = 0.25) +
  geom_vline(
    data = panel_a_median_df,
    aes(xintercept = mu, color = alpha),
    linetype = "dashed",
    linewidth = 0.7,
    show.legend = FALSE
  ) +
  ggrepel::geom_text_repel(
    data = panel_a_median_df,
    aes(x = mu, y = 50, label = round(mu, 3), color = alpha),
    inherit.aes = FALSE,
    vjust = 1.7,
    direction = "y",
    seed = 1,
    hjust = 1.3,
    show.legend = FALSE,
    box.padding = 0.5,
    segment.size = 0.4
  ) +
  facet_grid(~model) +
  scale_fill_manual(values = ALPHA_COLORS) +
  scale_color_manual(values = ALPHA_COLORS) +
  labs(
    x = expression(hat(alpha) ~ "(estimated minor haplotype proportion)"),
    y = "Gene Count",
    title = 'Haplotype Phasing', 
    color = expression(alpha),
    fill = expression(alpha)
  ) +
  theme_bw() +
  theme(
    legend.position = "bottom",
    legend.margin = margin(t = -3)
  )

panel_b_data <- PANEL_B_DATA %>%
  mutate(alpha_label = factor(alpha, levels = ALPHA_LEVELS, labels = c("alpha==0.1", "alpha==0.3", "alpha==0.5")))

alpha_parsed_labeller <- as_labeller(
  c("alpha==0.1" = "alpha==0.1", "alpha==0.3" = "alpha==0.3", "alpha==0.5" = "alpha==0.5"),
  label_parsed
)

panel_b <- ggplot(panel_b_data, aes(x = recall, y = precision, color = model)) +
  geom_contour(
    data = F1_REFERENCE$grid,
    aes(x = recall, y = precision, z = F1),
    color = "gray",
    binwidth = 0.1,
    inherit.aes = FALSE
  ) +
  geom_path(aes(group = interaction(alpha, model)), alpha = 0.7, linewidth = 0.8) +
  geom_point(
    data = panel_b_data %>% filter(!is.na(size_group)),
    aes(size = size_group),
    shape = 16, alpha = 0.7
  ) +
  scale_size_manual(
    values = COVERAGE_SIZE_MAP * 0.66,
    breaks = COVERAGE_LEVELS,
    drop = FALSE,
    name = "# Reads\n(alt allele)"
  ) +
  guides(
    color = guide_legend(order = 1, nrow = 2, byrow = T),
    size = guide_legend(order = 2, nrow = 2, byrow = T)
  ) +
  ggnewscale::new_scale("size") +
  geom_point(
    data = panel_b_data %>% filter(!is.na(snv_size_group)),
    aes(size = snv_size_group),
    shape = 17,
    alpha = 0.7
  ) +
  geom_text(
    data = F1_REFERENCE$labels,
    aes(x = recall, y = precision, label = label),
    inherit.aes = FALSE,
    color = "grey30",
    size = 3
  ) +
  facet_grid(
    rows = vars(stratification),
    cols = vars(alpha_label),
    labeller = labeller(alpha_label = alpha_parsed_labeller)
  ) +
  scale_color_manual(values = VARIANT_METHOD_COLORS, name = "Method") +
  scale_size_manual(
    values = c("1-2" = 1.8*0.66, "3-5" = 3.0*0.66, "6+" = 4.2*0.66),
    breaks = SNV_BIN_LEVELS,
    drop = FALSE,
    name = "# Heterozygous SNVs"
  ) +
  guides(size = guide_legend(order = 3, nrow = 2, byrow = T)) +
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(
    x = "Recall (TPR)",
    y = "Precision (PPV)",
    title = "Variant Calling"
  ) +
  theme_bw() +
  theme(
    legend.position = "none",
    strip.background = element_rect(fill = "grey95", color = "grey80"),
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "plain"),
    strip.text.y.right = element_text(angle = -90)
  );panel_b

PANEL_C_DATA = PANEL_C_DATA%>%replace_na(list(precision = 0, recall = 0))
panel_c <- ggplot(PANEL_C_DATA, aes(x = recall, y = precision, color = model)) +
  geom_contour(
    data = F1_REFERENCE$grid,
    aes(x = recall, y = precision, z = F1),
    color = "gray",
    binwidth = 0.1,
    inherit.aes = FALSE
  ) +
  geom_path(aes(group = interaction(model, panel)), alpha = 0.7, linewidth = 0.8) +
  geom_point(
    data = PANEL_C_DATA %>% filter(!is.na(read_size_group)),
    aes(size = read_size_group),
    shape = 16,
    alpha = 0.7
  ) +
  scale_size_manual(
    values = c("<=100" = 1.8*0.66, "101-200" = 3.0*0.66, ">200" = 4.2*0.66),
    breaks = c("<=100", "101-200", ">200"),
    drop = FALSE,
    name = "# Reads (gene)"
  ) +
  guides(
    color = guide_legend(order = 1, nrow = 1, byrow = T),
    size = guide_legend(order = 2, nrow = 1, byrow = T)
  ) +
  ggnewscale::new_scale("size") +
  geom_point(
    data = PANEL_C_DATA %>% filter(!is.na(snv_size_group)),
    aes(size = snv_size_group),
    shape = 17,
    alpha = 0.7
  ) +
  geom_text(
    data = F1_REFERENCE$labels,
    aes(x = recall, y = precision, label = label),
    inherit.aes = FALSE,
    color = "grey30",
    size = 2.8
  ) +
  facet_grid(
    rows = vars(assay),
    cols = vars(stratification)
  ) +
  scale_color_manual(
    values = METHOD_COLORS[c("LongAllele", "LongAllele\n(genotyped)", "isoLASER", "HAPCUT2\n(genotyped)", "longcallR")],
    name = "Method"
  ) +
  scale_size_manual(
    values = c("1-2" = 1.8*0.66, "3-5" = 3.0*0.66, "6+" = 4.2*0.66),
    breaks = SNV_BIN_LEVELS,
    drop = FALSE,
    name = "# Heterozygous\n    SNVs"
  ) +
  guides(size = guide_legend(order = 3, nrow = 1, byrow = T)) +
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(
    x = "Recall (TPR)",
    y = "Precision (PPV)",
    title = "Allelic Imbalance Detection\n(Fully Phasable)"
  ) +
  theme_bw() +
  theme(
    legend.position = "none",
    strip.background = element_rect(fill = "grey95", color = "grey80"),
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "plain"),
  )

panel_d_label_df <- PANEL_D_DATA$plot_df %>%
  group_by(assay, model) %>%
  arrange(desc(mode == "Account"), desc(recall), desc(precision)) %>%
  dplyr::slice(1) %>%
  ungroup()

panel_d <- ggplot(PANEL_D_DATA$plot_df, aes(x = recall, y = precision, color = model, shape = model)) +
  geom_contour(
    data = F1_REFERENCE$grid,
    aes(x = recall, y = precision, z = F1),
    color = "gray",
    binwidth = 0.1,
    inherit.aes = FALSE
  ) +
  geom_segment(
    data = PANEL_D_DATA$arrows,
    aes(
      x = recall_start,
      y = precision_start,
      xend = recall_end,
      yend = precision_end,
      color = model
    ),
    inherit.aes = FALSE,
    linewidth = 0.8,
    alpha = 0.8,
    arrow = arrow(type = "closed", length = unit(0.18, "cm"))
  ) +
  geom_point(aes(size = mode), alpha = 0.6) +
  ggrepel::geom_text_repel(
    data = panel_d_label_df,
    aes(x = recall, y = precision, label = model, color = model),
    inherit.aes = FALSE,
    size = 2.5,
    segment.alpha = 0.5,
    box.padding = 0.25,
    point.padding = 0.15,
    seed = 42,
    show.legend = FALSE
  ) +
  geom_text(
    data = F1_REFERENCE$labels,
    aes(x = recall, y = precision, label = label),
    inherit.aes = FALSE,
    color = "grey30",
    size = 2
  ) +
  facet_grid(assay ~ .) +
  scale_color_manual(
    values = PANEL_D_MODEL_COLORS,
    limits = PANEL_D_MODEL_LEVELS,
    drop = FALSE,
    name = "Method"
  ) +
  scale_shape_manual(
    values = PANEL_D_MODEL_SHAPES,
    limits = PANEL_D_MODEL_LEVELS,
    drop = FALSE,
    name = "Method"
  ) +
  scale_size_manual(
    values = c("Not account" = 2.4*0.66, "Account" = 4.5*0.66),
    limits = c("Not account", "Account"),
    drop = FALSE,
    name = "Read phasability"
  ) +
  guides(
    color = guide_legend(order = 1, nrow = 1, byrow = T),
    shape = guide_legend(order = 1, nrow = 1, byrow = T),
    size = guide_legend(order = 2, nrow = 1, byrow = T)
  ) +
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(
    x = "Recall (TPR)",
    y = "Precision (PPV)",
    title = "Allelic Imbalance Detection\n(Partial Phasable)"
  ) +
  theme_bw() +
  theme(
    legend.position = "none",
    legend.box = "horizontal",
    strip.background = element_rect(fill = "grey95", color = "grey80"),
    panel.grid.minor = element_blank()
  )


#ggarrange(panel_c, panel_d, nrow = 2, heights = c(0.5, 0.5),labels = c('c','d'))

panel_cd <- ggpubr::ggarrange(panel_c, panel_d, ncol = 2,  
                               labels = c('c','d'), widths = c(0.62, 0.35));panel_cd

method_legend_plot <- ggplot(
  tibble::tibble(
    model = factor(
      c(
        "LongAllele",
        "LongAllele\n(genotyped)",
        "isoLASER",
        "longcallR",
        "HAPCUT2\n(genotyped)"
      ),
      levels = c(
        "LongAllele",
        "LongAllele\n(genotyped)",
        "isoLASER",
        "longcallR",
        "HAPCUT2\n(genotyped)"
      )
    ),
    x = c(0, 0, 0, 0, 0),
    xend = c(1, 1, 1, 1, 1),
    y = c(5, 4, 3, 2, 1)
  ),
  aes(y = y, color = model)
) +
  geom_segment(aes(x = x, xend = xend, yend = y), linewidth = 0.8, alpha = 0.8) +
  geom_point(aes(x = 0.5), size = 2, alpha = 0.9) +
  scale_color_manual(
    values = METHOD_COLORS[c(
      "LongAllele",
      "LongAllele\n(genotyped)",
      "isoLASER",
      "longcallR",
      "HAPCUT2\n(genotyped)"
    )],
    limits = c(
      "LongAllele",
      "LongAllele\n(genotyped)",
      "isoLASER",
      "longcallR",
      "HAPCUT2\n(genotyped)"
    ),
    drop = FALSE,
    name = "Method"
  ) +
  theme_void() +
  guides(
    color = guide_legend(
      order = 1,
      nrow = 1,
      byrow = TRUE,
      override.aes = list(linewidth = 0.8, shape = 16, size = 3, alpha = 0.9)
    )
  ) +
  theme(legend.position = "bottom")

method_legend <- ggpubr::get_legend(method_legend_plot)

panel_c_size_legend <- ggpubr::get_legend(
  panel_c +
    guides(
      color = "none",
      size = guide_legend(order = 2, nrow = 1, byrow = TRUE)
    ) +
    theme(legend.position = "bottom")
)

panel_d_size_legend <- ggpubr::get_legend(
  panel_d +
    guides(
      color = "none",
      shape = "none",
      size = guide_legend(order = 2, nrow = 1, byrow = TRUE)
    ) +
    theme(legend.position = "bottom")
)

bottom_legends <- ggpubr::ggarrange(panel_c_size_legend,
  panel_d_size_legend,
  ncol = 2,
  widths = c( 2, 1)
)

bottom_legends <- ggpubr::ggarrange(
  method_legend, bottom_legends,
  nrow = 2,
  heights = c(1, 2 )
)

panel_c_d <- ggpubr::ggarrange(
  panel_cd, bottom_legends, nrow = 2,
  heights = c(1, 0.2)
);panel_c_d

p = ggarrange(panel_a, panel_b, panel_c_d, nrow = 3,
              labels = c('a', 'b', ''), heights = c(0.58, 1, 1.1))
save_plot_pdf(p, "panel_abcd", width = 10, height = 15)


