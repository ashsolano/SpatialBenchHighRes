# Purpose: Figure 3 panels: segmentation summary metrics per platform, MECR, negative-marker purity vs transcripts assigned, purity per cell type, cell type UMAPs and cell type proportions across segmentation methods
# Inputs:  config/config.yaml (segmentation_comp), results/03_benchmarking/segmentation_quality/{platform}/{method}/{metrics,umap_coords,composition,mecr,purity,purity_ct}.rds
# Outputs: figures/fig3/fig3_{metrics_merscope,metrics_xenium,mecr,purity_scatter,purity_heatmap,umaps,cell_type_proportions}.pdf
# Extended figures: fig3ext_segmentation_depth

suppressPackageStartupMessages({
  library(optparse)
  library(yaml)
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(scattermore)
  library(ComplexHeatmap)
  library(circlize)
})

opt <- parse_args(OptionParser(option_list = list(
  make_option("--config", type = "character", default = "config/config.yaml"),
  make_option("--input_dir", type = "character", default = "results/03_benchmarking/segmentation_quality"),
  make_option("--out_dir", type = "character", default = "figures/fig3")
)))

source("04_manuscript/R/utils/theme.R")
source("04_manuscript/R/utils/palettes.R")

read_config <- function(paths) Reduce(modifyList, lapply(strsplit(paths, ",")[[1]], read_yaml))
cfg <- read_config(opt$config)$segmentation_comp
platform_labels <- map_chr(cfg$platforms, "label")
seg_levels <- unlist(cfg$methods, use.names = FALSE)
ct_levels <- unlist(cfg$cell_types)
dir.create(opt$out_dir, recursive = TRUE, showWarnings = FALSE)

read_results <- function(file) {
  expand_grid(platform = names(cfg$platforms), method = names(cfg$methods)) |>
    pmap(\(platform, method) readRDS(file.path(opt$input_dir, platform, method, file))) |>
    list_rbind() |>
    mutate(platform = factor(platform, platform_labels), segmentation = factor(segmentation, seg_levels))
}

save_panel <- function(p, name, width, height) {
  ggsave(file.path(opt$out_dir, paste0(name, ".pdf")), p, width = width, height = height,
         units = "mm", device = cairo_pdf, bg = "white")
  message("Saved: ", name, ".pdf")
}

scale_fill_seg <- scale_fill_manual(values = pal_segmentation, limits = seg_levels, name = "Segmentation")

theme_box <- theme_sb() +
  theme(
    axis.text.x      = element_text(angle = 45, hjust = 1, vjust = 1),
    axis.line        = element_line(colour = "black"),
    panel.background = element_blank(),
    plot.background  = element_blank(),
    legend.position  = "none"
  )

seg_boxplot <- function(d, y) {
  ggplot(d, aes(segmentation, {{ y }}, fill = segmentation)) +
    geom_boxplot(width = 0.7, outlier.shape = NA, colour = "black", alpha = 0.4, coef = 2, linewidth = 0.3) +
    geom_jitter(width = 0.12, height = 0, shape = 21, colour = "black", size = dims$point, stroke = 0.3, alpha = 0.95) +
    scale_fill_seg +
    labs(x = NULL)
}

# ---- fig3_metrics_{platform} ----
# y limits per metric shared across platforms; transcripts assigned fixed at 0-100
metrics <- read_results("metrics.rds")
pct_metric <- unlist(cfg$metrics$columns)[[cfg$metrics$percent[[1]]]]
count_metric <- levels(metrics$metric)[1]
limits <- metrics |>
  summarise(lo = min(value, na.rm = TRUE), hi = max(value, na.rm = TRUE), .by = metric) |>
  mutate(pad = (hi - lo) * 0.05,
         lo = if_else(metric == pct_metric, 0, lo - pad),
         hi = if_else(metric == pct_metric, 100, hi + pad))

metric_panel <- function(d) {
  m <- as.character(d$metric[1])
  lim <- unlist(filter(limits, metric == m)[c("lo", "hi")])
  seg_boxplot(d, value) +
    scale_y_continuous(
      limits = lim, oob = oob_keep,
      breaks = if (m == pct_metric) seq(0, 100, 25) else pretty(lim, n = 4),
      labels = if (m == count_metric) label_number(scale_cut = cut_short_scale()) else label_number(big.mark = ",")
    ) +
    labs(y = m) +
    theme_box +
    theme(panel.border = element_rect(colour = "black", fill = NA))
}

set.seed(1)
walk(names(cfg$platforms), \(p) {
  d <- filter(metrics, platform == platform_labels[[p]])
  save_panel(wrap_plots(map(split(d, d$metric, drop = TRUE), metric_panel), nrow = 1),
             paste0("fig3_metrics_", p), 85, 48)
})

# ---- fig3_mecr ----
set.seed(1)
p_mecr <- seg_boxplot(read_results("mecr.rds"), MECR) +
  facet_wrap(~ platform, nrow = 1) +
  scale_y_continuous(breaks = seq(0, 0.5, 0.1), labels = label_number(accuracy = 0.1),
                     expand = expansion(mult = c(0.02, 0.06))) +
  coord_cartesian(ylim = c(0, 0.5)) +
  theme_box +
  theme(panel.border = element_blank(), strip.background = element_blank(),
        panel.spacing.x = unit(1.2, "lines"))
save_panel(p_mecr, "fig3_mecr", 60, 45)

# ---- fig3_purity_scatter ----
p_scatter <- ggplot(read_results("purity.rds"),
                    aes(tx_assigned, purity, fill = segmentation, shape = platform)) +
  geom_point(size = 2.2, colour = "black", stroke = 0.35, alpha = 0.95) +
  scale_fill_seg +
  scale_shape_manual(values = setNames(c(21, 24), platform_labels), name = "Platform") +
  scale_x_continuous(breaks = seq(0.8, 1, 0.05), labels = label_number(accuracy = 0.01),
                     expand = expansion(mult = 0.06)) +
  scale_y_continuous(breaks = seq(0.65, 0.95, 0.05), labels = label_number(accuracy = 0.01),
                     expand = expansion(mult = 0.06)) +
  guides(shape = guide_legend(order = 1, override.aes = list(fill = "white")),
         fill  = guide_legend(order = 2, override.aes = list(shape = 21, colour = "black"))) +
  labs(x = "Proportion assigned transcripts", y = "Negative-marker purity") +
  theme_sb() +
  theme(panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.6),
        legend.key.size = unit(3, "mm"))
save_panel(p_scatter, "fig3_purity_scatter", 80, 45)

# ---- fig3_purity_heatmap ----
purity_ct <- read_results("purity_ct.rds") |>
  mutate(cell_type = factor(cell_type, ct_levels)) |>
  arrange(platform, segmentation)
mat <- purity_ct |>
  mutate(column = paste(platform, segmentation, sep = "|")) |>
  select(cell_type, column, purity) |>
  pivot_wider(names_from = column, values_from = purity) |>
  arrange(cell_type)
columns <- distinct(purity_ct, platform, segmentation)
mat <- as.matrix(select(mat, -cell_type)) |> `rownames<-`(unname(cell_type_display[as.character(mat$cell_type)]))

purity_col <- colorRamp2(c(0.6, 0.8, 1.0), c("#F5F7FA", "#A9BED3", "#587FA3"))
text_gp <- \(col = "black") gpar(fontsize = 6, fontfamily = "Arial", col = col)
ht <- Heatmap(
  mat, name = "Negative\nmarker\npurity", col = purity_col,
  cluster_rows = FALSE, cluster_columns = FALSE,
  column_split = columns$platform, column_title = NULL, column_gap = unit(0.5, "mm"),
  column_labels = as.character(columns$segmentation), column_names_rot = 45,
  row_names_side = "left", row_names_gp = text_gp(), column_names_gp = text_gp(),
  rect_gp = gpar(col = "white", lwd = 1),
  top_annotation = HeatmapAnnotation(
    Platform = anno_block(gp = gpar(fill = pal_muted[levels(columns$platform)], col = NA),
                          labels = levels(columns$platform), labels_gp = text_gp("white"),
                          height = unit(3.5, "mm")),
    Segmentation = as.character(columns$segmentation),
    col = list(Segmentation = pal_segmentation),
    show_legend = FALSE, annotation_name_side = "left",
    annotation_name_gp = gpar(fontsize = 6, fontfamily = "Arial", fontface = "bold"),
    simple_anno_size = unit(3, "mm")
  ),
  left_annotation = rowAnnotation(
    `Cell type` = rownames(mat), col = list(`Cell type` = pal_cell_type_display),
    show_legend = FALSE, show_annotation_name = FALSE, simple_anno_size = unit(3, "mm")
  ),
  heatmap_legend_param = list(at = seq(0.6, 1, 0.1), labels = sprintf("%.1f", seq(0.6, 1, 0.1)), title_gp = gpar(fontsize = 6, fontfamily = "Arial", fontface = "bold"),
                              labels_gp = text_gp(), grid_width = unit(2.5, "mm")),
  cell_fun = \(j, i, x, y, w, h, fill) {
    v <- mat[i, j]
    if (!is.na(v)) grid.text(sprintf("%.2f", v), x, y, gp = text_gp(if (v >= 0.85) "white" else "black"))
  }
)
cairo_pdf(file.path(opt$out_dir, "fig3_purity_heatmap.pdf"), width = 85 / 25.4, height = 55 / 25.4)
draw(ht, heatmap_legend_side = "right", padding = unit(c(1, 1, 1, 1), "mm"))
decorate_annotation("Platform", slice = 1, grid.text("Platform", x = unit(-1, "mm"), just = "right",
                                                     gp = gpar(fontsize = 6, fontfamily = "Arial", fontface = "bold")))
invisible(dev.off())
message("Saved: fig3_purity_heatmap.pdf")

# ---- fig3_umaps ----
# All cells in random order; one panel per platform x method (own axes); method strips on top row, platform strips on the right
set.seed(cfg$umap$seed)
umap_df <- read_results("umap_coords.rds") |>
  slice_sample(prop = 1) |>
  mutate(cell_type = factor(cell_type_display[cell_type], cell_type_display[ct_levels]))

umap_panel <- function(p, s, top, right) {
  ggplot(filter(umap_df, platform == p, segmentation == s), aes(UMAP1, UMAP2, colour = cell_type)) +
    geom_scattermore(pointsize = cfg$umap$raster_pointsize, pixels = rep(cfg$umap$raster_pixels, 2)) +
    facet_grid(platform ~ segmentation) +
    scale_colour_manual(values = pal_cell_type_display, breaks = cell_type_display[ct_levels],
                        drop = FALSE, name = "Cell type") +
    guides(colour = guide_legend(override.aes = list(size = 2.5, alpha = 1, shape = 15))) +
    theme_sb() +
    theme(
      aspect.ratio       = 1,
      axis.line          = element_line(colour = "black"),
      panel.border       = element_blank(),
      panel.background   = element_blank(),
      plot.background    = element_blank(),
      strip.background   = element_rect(colour = "black", fill = "white"),
      strip.text.x       = if (top) element_text() else element_blank(),
      strip.background.x = if (top) element_rect(colour = "black", fill = "white") else element_blank(),
      strip.text.y       = if (right) element_text() else element_blank(),
      strip.background.y = if (right) element_rect(colour = "black", fill = "white") else element_blank(),
      legend.title       = element_text(face = "bold"),
      legend.key.size    = unit(3, "mm")
    )
}
p_umaps <- expand_grid(p = levels(umap_df$platform), s = seg_levels) |>
  pmap(\(p, s) umap_panel(p, s, top = p == levels(umap_df$platform)[1], right = s == last(seg_levels))) |>
  wrap_plots(ncol = length(seg_levels), guides = "collect")
save_panel(p_umaps, "fig3_umaps", 170, 80)

# ---- fig3_cell_type_proportions ----
# Mean proportion +- SEM across samples; points = samples. Cell types and methods top to bottom
composition <- read_results("composition.rds") |>
  filter(cell_type %in% ct_levels) |>
  mutate(cell_type = factor(cell_type_display[cell_type], rev(cell_type_display[ct_levels])),
         segmentation = factor(segmentation, rev(seg_levels)),
         pct = proportion * 100)
summary_df <- summarise(composition, mean = mean(pct), sem = sd(pct) / sqrt(n()),
                        .by = c(platform, segmentation, cell_type))

set.seed(1)
dodge <- 0.8
p_prop <- ggplot(summary_df, aes(mean, cell_type, fill = segmentation)) +
  geom_col(position = position_dodge(width = dodge), width = dodge, alpha = 0.9) +
  geom_errorbar(aes(xmin = pmax(0, mean - sem), xmax = mean + sem),
                position = position_dodge(width = dodge), width = 0.2, linewidth = dims$line / 2) +
  geom_point(data = composition, aes(pct, cell_type, fill = segmentation),
             position = position_jitterdodge(dodge.width = dodge, jitter.width = 0.07, jitter.height = 0),
             shape = 21, colour = "black", size = 0.9, alpha = 0.85, stroke = 0.25) +
  facet_wrap(~ platform, nrow = 1) +
  scale_fill_manual(values = pal_segmentation, breaks = seg_levels, name = "Segmentation") +
  scale_x_continuous(expand = expansion(mult = c(0.02, 0.08))) +
  guides(fill = guide_legend(nrow = 1, title.position = "top", title.hjust = 0.5)) +
  labs(x = "Cell type proportion (%)", y = NULL) +
  theme_sb() +
  theme(
    legend.position  = "bottom",
    legend.key.size  = unit(3, "mm"),
    legend.title     = element_text(face = "bold"),
    strip.background = element_rect(colour = "black", fill = "white")
  )
save_panel(p_prop, "fig3_cell_type_proportions", 95, 80)
