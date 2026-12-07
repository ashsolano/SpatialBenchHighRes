# Purpose:  Fig 3 extended: segmentation comparison under binomial downsampling; MECR and negative-marker purity across depth and at matched median depth (pooled per platform; per cell type in the heatmap).
# Supports: fig3.R — fig3_mecr, fig3_purity_scatter, fig3_purity_heatmap.
# Inputs:   config/config.yaml (segmentation_comp), results/03_benchmarking/segmentation_depth/{platform}/{method}/{curves,matched,ct_matched}.rds, results/03_benchmarking/segmentation_depth/{targets,pooled_targets}.csv
# Outputs:  extended_figures/fig3ext_segmentation_depth/{mecr_depth,purity_depth,mecr_matched,purity_matched,purity_heatmap_matched,fig3ext_segmentation_depth}.pdf, fig3ext_segmentation_depth_{targets,pooled_targets}.csv

suppressPackageStartupMessages({
  library(optparse)
  library(yaml)
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(gridExtra)
  library(ComplexHeatmap)
  library(circlize)
})

opt <- parse_args(OptionParser(option_list = list(
  make_option("--config", type = "character", default = "config/config.yaml"),
  make_option("--depth_dir", type = "character", default = "results/03_benchmarking/segmentation_depth"),
  make_option("--out_dir", type = "character", default = "extended_figures/fig3ext_segmentation_depth")
)))

source("04_manuscript/R/utils/theme.R")
source("04_manuscript/R/utils/palettes.R")
source("04_manuscript/R/utils/plot_helpers.R")

# --config: comma-separated YAML files, merged in order (as Snakemake --configfile)
read_config <- function(paths) Reduce(modifyList, lapply(strsplit(paths, ",")[[1]], read_yaml))
cfg <- read_config(opt$config)$segmentation_comp
platform_labels <- map_chr(cfg$platforms, "label")
seg_levels <- unlist(cfg$methods, use.names = FALSE)
ct_levels <- unlist(cfg$cell_types)
dir.create(opt$out_dir, recursive = TRUE, showWarnings = FALSE)
# Cairo device first: text is measured with Arial metrics, and no Rplots.pdf
cairo_pdf(tempfile(fileext = ".pdf"))

read_depth <- function(mode, part) {
  expand_grid(platform = names(cfg$platforms), method = names(cfg$methods)) |>
    pmap(\(platform, method) readRDS(file.path(opt$depth_dir, platform, method, paste0(mode, ".rds")))[[part]]) |>
    list_rbind() |>
    mutate(platform = factor(platform, platform_labels), segmentation = factor(segmentation, seg_levels))
}
save_panel <- function(p, name, width, height) {
  ggsave(file.path(opt$out_dir, paste0(name, ".pdf")), p, width = width, height = height,
         units = "mm", device = cairo_pdf, bg = "white")
  message("Saved: ", name, ".pdf")
}
scale_fill_seg <- scale_fill_manual(values = pal_segmentation, limits = seg_levels, name = "Segmentation")

# ---- Data: seed means per sample (biological replicates) ----
targets <- read_depth("matched", "depth") |> distinct(platform, target_depth)
per_sample <- function(mode) {
  bind_rows(
    read_depth(mode, "mecr") |> transmute(platform, segmentation, fraction, seed, sample, metric = "mecr", value = MECR),
    read_depth(mode, "purity_sample") |> filter(cell_type == "All") |>
      transmute(platform, segmentation, fraction, seed, sample, metric = "purity", value = purity)
  ) |>
    summarise(value = mean(value), .by = c(platform, segmentation, fraction, sample, metric))
}
matched <- per_sample("matched")
curves <- per_sample("curves") |>
  summarise(mean = mean(value), sem = sd(value) / sqrt(n()), .by = c(platform, segmentation, fraction, metric)) |>
  left_join(read_depth("curves", "depth") |> summarise(median_depth = mean(median_depth), .by = c(platform, segmentation, fraction)),
            by = c("platform", "segmentation", "fraction"))

# ---- mecr_depth, purity_depth: per-sample mean +- SEM; dashed line at the platform's matched depth ----
theme_facet <- theme_sb() +
  theme(panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.6),
        strip.background = element_blank(), legend.position = "none")
curve_panel <- function(m, ylab) {
  d <- filter(curves, metric == m)
  ggplot(d, aes(median_depth, mean, colour = segmentation, fill = segmentation)) +
    geom_vline(data = targets, aes(xintercept = target_depth), linetype = "dashed", linewidth = 0.3, colour = "grey40") +
    geom_text(data = targets, aes(x = target_depth, y = Inf, label = target_depth), inherit.aes = FALSE,
              hjust = -0.2, vjust = 1.5, size = 5 / .pt, family = "Arial", colour = "grey40") +
    geom_ribbon(aes(ymin = mean - sem, ymax = mean + sem), alpha = 0.15, colour = NA) +
    geom_line(linewidth = 0.5) +
    geom_point(size = 1, shape = 16) +
    geom_point(data = filter(d, fraction == 1), shape = 21, colour = "black", size = 1.8, stroke = 0.35) +
    facet_wrap(~ platform, nrow = 1, scales = "free_x") +
    scale_x_log10(breaks = breaks_log(6), labels = label_number()) +
    scale_colour_manual(values = pal_segmentation, limits = seg_levels) + scale_fill_seg +
    labs(x = "Median transcripts per cell (log scale)", y = ylab) +
    theme_facet
}
p_mecr_depth <- curve_panel("mecr", "MECR (mean ± SEM)")
p_purity_depth <- curve_panel("purity", "Negative-marker purity (mean ± SEM)")
save_panel(p_mecr_depth, "mecr_depth", 90, 52)
save_panel(p_purity_depth, "purity_depth", 90, 52)

# ---- mecr_matched, purity_matched: per-sample boxplots (as fig3_mecr), free y ----
theme_box <- theme_sb() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1), axis.line = element_line(colour = "black"),
        panel.background = element_blank(), plot.background = element_blank(), legend.position = "none",
        panel.border = element_blank(), strip.background = element_blank(), panel.spacing.x = unit(1.2, "lines"))
matched_box <- function(m, ylab) {
  set.seed(1)
  ggplot(filter(matched, metric == m), aes(segmentation, value, fill = segmentation)) +
    geom_boxplot(width = 0.7, outlier.shape = NA, colour = "black", alpha = 0.4, coef = 2, linewidth = 0.3) +
    geom_jitter(width = 0.12, height = 0, shape = 21, colour = "black", size = dims$point, stroke = 0.3, alpha = 0.95) +
    scale_fill_seg +
    facet_wrap(~ platform, nrow = 1, scales = "free_y",
               labeller = as_labeller(setNames(sprintf("%s (%s transcripts/cell)", targets$platform, targets$target_depth),
                                               targets$platform))) +
    scale_y_continuous(labels = label_number(accuracy = 0.01), expand = expansion(mult = c(0.06, 0.06))) +
    labs(x = NULL, y = ylab) +
    theme_box
}
p_mecr <- matched_box("mecr", "MECR (matched depth)")
p_purity <- matched_box("purity", "Negative-marker purity (matched depth)")
save_panel(p_mecr, "mecr_matched", 90, 52)
save_panel(p_purity, "purity_matched", 90, 52)

# ---- purity_heatmap_matched: fig3_purity_heatmap colour scale and cell-type order; square tiles ----
purity_ct <- read_depth("ct_matched", "purity") |>
  filter(cell_type %in% ct_levels) |>
  summarise(purity = mean(purity), .by = c(platform, segmentation, cell_type)) |>
  mutate(cell_type = factor(cell_type, ct_levels)) |>
  arrange(platform, segmentation)
mat <- purity_ct |>
  mutate(column = paste(platform, segmentation, sep = "|")) |>
  select(cell_type, column, purity) |>
  pivot_wider(names_from = column, values_from = purity) |>
  arrange(cell_type)
columns <- distinct(purity_ct, platform, segmentation)
mat <- as.matrix(select(mat, -cell_type)) |> `rownames<-`(unname(cell_type_display[as.character(mat$cell_type)]))

tile <- 6.5
purity_col <- colorRamp2(c(0.6, 0.8, 1.0), c("#F5F7FA", "#A9BED3", "#587FA3"))
text_gp <- \(col = "black") gpar(fontsize = 6, fontfamily = "Arial", col = col)
name_gp <- gpar(fontsize = 6, fontfamily = "Arial", fontface = "bold")
row_ct <- levels(purity_ct$cell_type)[levels(purity_ct$cell_type) %in% purity_ct$cell_type]

# Depth column: transcripts/cell each cell type was matched to
depth_targets <- read_depth("ct_matched", "depth") |> distinct(platform, cell_type, target_depth = target)

# One heatmap per platform, each followed by its Depth column; unique internal names, shared labels
platform_heatmap <- function(pl, first) {
  cols <- columns$platform == pl
  m <- mat[, cols, drop = FALSE]
  key <- gsub("[^A-Za-z]", "", pl)
  top <- do.call(HeatmapAnnotation, c(
    setNames(list(anno_block(gp = gpar(fill = pal_muted[[pl]], col = NA), labels = pl, labels_gp = text_gp("white"),
                             height = unit(3.5, "mm")),
                  as.character(columns$segmentation[cols])), paste0(c("Platform_", "Segmentation_"), key)),
    list(col = setNames(list(pal_segmentation), paste0("Segmentation_", key)),
         annotation_label = c("Platform", "Segmentation"), show_legend = FALSE,
         show_annotation_name = c(FALSE, first), annotation_name_side = "left", annotation_name_gp = name_gp,
         simple_anno_size = unit(3, "mm"))
  ))
  Heatmap(
    m, name = paste0("purity_", key), col = purity_col, show_heatmap_legend = first,
    width = unit(ncol(m) * tile, "mm"), height = unit(nrow(m) * tile, "mm"),
    cluster_rows = FALSE, cluster_columns = FALSE, column_title = NULL,
    column_labels = as.character(columns$segmentation[cols]), column_names_rot = 45,
    show_row_names = first, row_names_side = "left", row_names_gp = text_gp(), column_names_gp = text_gp(),
    rect_gp = gpar(col = "white", lwd = 1),
    top_annotation = top,
    left_annotation = if (first) rowAnnotation(
      `Cell type` = rownames(mat), col = list(`Cell type` = pal_cell_type_display),
      show_legend = FALSE, show_annotation_name = FALSE, simple_anno_size = unit(3, "mm")
    ),
    heatmap_legend_param = list(title = "Purity", at = seq(0.6, 1, 0.1), labels = sprintf("%.1f", seq(0.6, 1, 0.1)),
                                title_gp = name_gp, labels_gp = text_gp(), grid_width = unit(2.5, "mm")),
    cell_fun = \(j, i, x, y, w, h, fill) {
      v <- m[i, j]
      if (!is.na(v)) grid.text(sprintf("%.2f", v), x, y, gp = text_gp(if (v >= 0.85) "white" else "black"))
    }
  )
}
depth_column <- function(pl) {
  d <- filter(depth_targets, platform == pl)
  depth <- d$target_depth[match(row_ct, d$cell_type)]
  do.call(rowAnnotation, c(
    setNames(list(anno_text(format(round(depth)), which = "row", gp = text_gp(), just = "center", location = unit(0.5, "npc"),
                            width = unit(7, "mm"))), paste0("Depth_", gsub("[^A-Za-z]", "", pl))),
    list(show_annotation_name = FALSE)
  ))
}
platforms <- levels(columns$platform)
ht <- Reduce(`+`, unlist(map(seq_along(platforms), \(k) list(platform_heatmap(platforms[k], k == 1), depth_column(platforms[k])))))
# Page Segmentation legend, under the colour bar
seg_legend <- Legend(
  labels = seg_levels, title = "Segmentation", type = "points", pch = 21, size = unit(2.6, "mm"),
  legend_gp = gpar(fill = pal_segmentation[seg_levels], col = "black"), background = NA,
  grid_height = unit(3, "mm"), grid_width = unit(3, "mm"),
  title_gp = gpar(fontsize = 6, fontfamily = "Arial", fontface = "bold"), labels_gp = text_gp()
)
full_note <- Legend(labels = "Large point: full depth", type = "points", pch = NA, background = NA,
                    grid_height = unit(3, "mm"), grid_width = unit(0, "mm"), labels_gp = text_gp())
draw_heatmap <- function(newpage = TRUE) {
  draw(ht, heatmap_legend_side = "right", annotation_legend_list = list(seg_legend, full_note),
       merge_legends = TRUE, legend_gap = unit(3, "mm"), ht_gap = unit(rep(c(0.5, 2), length(platforms))[-2 * length(platforms)], "mm"),
       padding = unit(c(1, 1, 1, 1), "mm"), newpage = newpage)
  decorate_annotation(paste0("Platform_", gsub("[^A-Za-z]", "", platforms[1])), slice = 1, grid.text("Platform", x = unit(-1, "mm"), just = "right",
                                                       gp = gpar(fontsize = 6, fontfamily = "Arial", fontface = "bold")))
  # "Depth" header level with the Segmentation bar
  walk(platforms, \(pl) decorate_annotation(paste0("Depth_", gsub("[^A-Za-z]", "", pl)),
                                            grid.text("Depth", y = unit(1, "npc") + unit(2.5, "mm"), gp = text_gp())))
}
heat_w <- 132; heat_h <- 74
cairo_pdf(file.path(opt$out_dir, "purity_heatmap_matched.pdf"), width = heat_w / 25.4, height = heat_h / 25.4)
draw_heatmap()
invisible(dev.off())
message("Saved: purity_heatmap_matched.pdf")
# Drawn at render time in the page viewport (decorate_annotation needs the heatmap's live viewports)
drawDetails.heatmap_grob <- function(x, recording = TRUE) draw_heatmap(newpage = FALSE)
g_heat <- grob(cl = "heatmap_grob")

# ---- Depth targets tables (segmentation_depth_targets), with display cell-type names ----
for (f in c("targets", "pooled_targets")) {
  d <- read.csv(file.path(opt$depth_dir, paste0(f, ".csv")), check.names = FALSE)
  if ("cell_type" %in% names(d)) d$cell_type <- unname(cell_type_display[d$cell_type])
  write.csv(d, file.path(opt$out_dir, paste0("fig3ext_segmentation_depth_", f, ".csv")), row.names = FALSE)
}

# ---- Assembled: A, B depth curves; C, D matched depth; E heatmap with the page legend ----
row_3 <- arrangeGrob(g_heat, nullGrob(), widths = unit(c(heat_w, 180 - heat_w - 4), "mm"))
save_assembled((p_mecr_depth | p_purity_depth) / (p_mecr | p_purity) / wrap_elements(full = row_3) +
                 plot_layout(heights = c(52, 52, heat_h)),
               file.path(opt$out_dir, "fig3ext_segmentation_depth.pdf"), 180, 208)
invisible(dev.off())
