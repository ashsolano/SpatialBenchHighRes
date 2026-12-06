# Purpose:  Fig 5 extended: joint GC B subclustering of MERSCOPE and Xenium; all-cell UMAP with the GC B cut-out by k = 2 zone, matched-k marker heatmaps with k = 2 log2 FC, zone marker detection, zone alluvia k = 2-5, example GCs across k (WT713, KO167), zone share per animal.
# Supports: fig5.R — fig5_gc_zonation_maps.
# Inputs:   config/config.yaml (gc_zonation, cell_type_embedding), results/03_benchmarking/gc_zone_recovery/{platform}/zones.rds, results/03_benchmarking/cell_type_embedding/{platform}/{umap_coords,marker_expression,gc_coords}.rds, results/03_benchmarking/gc_quantification/{gcs,animals,outlines}.rds
# Outputs:  extended_figures/fig5ext_gc_zonation/{umap_subclusters,zone_heatmaps,marker_dotplot,zone_alluvia,gc_maps,zone_share_animal,fig5ext_gc_zonation}.pdf, {zone_clusters,k2_log2fc,zone_share_animal,key_numbers}.csv

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(ggplot2)
  library(patchwork)
  library(ggalluvial)
  library(scattermore)
  library(optparse)
})

source("04_manuscript/R/utils/theme.R")
source("04_manuscript/R/utils/palettes.R")
source("04_manuscript/R/utils/plot_helpers.R")

opt <- parse_args(OptionParser(option_list = list(
  make_option("--config", type = "character", default = "config/config.yaml"),
  make_option("--zone_dir", type = "character", default = "results/03_benchmarking/gc_zone_recovery"),
  make_option("--cte_dir", type = "character", default = "results/03_benchmarking/cell_type_embedding"),
  make_option("--gc_dir", type = "character", default = "results/03_benchmarking/gc_quantification"),
  make_option("--out_dir", type = "character", default = "extended_figures/fig5ext_gc_zonation")
)))

# --config: comma-separated YAML files, merged in order (as Snakemake --configfile)
read_config <- function(paths) Reduce(modifyList, lapply(strsplit(paths, ",")[[1]], yaml::read_yaml))
cfg <- read_config(opt$config)
gz <- cfg$gc_zonation
dz_genes <- unlist(gz$markers$DZ); lz_genes <- unlist(gz$markers$LZ); markers <- c(dz_genes, lz_genes)
keys <- set_names(map_chr(cfg$cell_type_embedding$platforms[unlist(gz$platforms)], "label"), unlist(gz$platforms))
k_values <- unlist(gz$k)
unassigned <- gz$unassigned_label
zone_levels <- c("DZ", "LZ", unassigned)
# GC B cell colour of pal_cell_type_display, alpha flattened on white (opaque on dark map backgrounds)
flatten <- function(col) { v <- col2rgb(col, alpha = TRUE)[, 1]; a <- v[4] / 255; rgb(t(round(a * v[1:3] + (1 - a) * 255)), maxColorValue = 255) }
gc_colour <- flatten(pal_cell_type_display[["GC B cells"]])
pal_zone <- setNames(c(unname(pal_gc_zone[c("Dark zone", "Light zone")]), gc_colour), zone_levels)
map_animals <- unlist(gz$map_animals)
out <- opt$out_dir
dir.create(out, recursive = TRUE, showWarnings = FALSE)
title_theme <- theme(plot.title = element_text(size = 7, face = "bold", hjust = 0))
legend_theme <- theme(legend.margin = margin(0, 0, 0, 0), legend.key.size = unit(2.5, "mm"), legend.box.spacing = unit(1, "mm"),
                      legend.title = element_text(size = 5.5), legend.text = element_text(size = 5.5))
k_lab <- labeller(k = \(x) paste("k =", x))
save_panel <- function(p, name, w, h) {
  ggsave(file.path(out, paste0(name, ".pdf")), p, width = w, height = h, units = "mm", device = cairo_pdf, bg = "white")
  message("Saved: ", name, " (", w, " x ", h, " mm)")
}
write_table <- function(d, name) write.csv(mutate(d, across(where(is.double), \(v) round(v, 3))), file.path(out, paste0(name, ".csv")), row.names = FALSE)

# ---- Subclusters and zone calls ----
zones <- map(keys, \(label) readRDS(file.path(opt$zone_dir, names(keys)[keys == label], "zones.rds"))) |> set_names(keys)
clusters <- imap_dfr(zones, \(z, label) mutate(z$clusters, platform = label, .before = 1))
cell_zones <- imap_dfr(zones, \(z, label) {
  zone_of <- \(kv) filter(z$clusters, k == kv)$zone[match(z$cells[[paste0("k", kv)]], filter(z$clusters, k == kv)$column)]
  z$cells |> mutate(platform = label, k2_cluster = paste0("C", k2), !!!set_names(map(k_values, zone_of), paste0("k", k_values)))
})
write_table(select(clusters, platform, k, resolution, column, zone, dz, lz, n, pct), "zone_clusters")
write_table(imap_dfr(zones, \(z, label) mutate(z$log2fc, platform = label, .before = 1)), "k2_log2fc")

# ---- A. All-cell UMAP with GC B cells, linked to the GC B subcluster UMAP (k = 2) ----
fit_box <- function(x, y, box) {
  s <- min(diff(box$x) / diff(range(x)), diff(box$y) / diff(range(y)))
  list(x = box$x[1] + (x - min(x)) * s + (diff(box$x) - diff(range(x)) * s) / 2,
       y = box$y[1] + (y - min(y)) * s + (diff(box$y) - diff(range(y)) * s) / 2)
}
# Dashed outline enclosing ~level of the zone's cells (2D kernel density on a subsample)
zone_outline <- function(x, y, level = 0.95, bw_scale = 1.5, n_max = 20000) {
  set.seed(1)
  i <- if (length(x) > n_max) sample(length(x), n_max) else seq_along(x)
  pad <- 0.08 * max(diff(range(x)), diff(range(y)))
  kd <- MASS::kde2d(x[i], y[i], h = bw_scale * c(MASS::bandwidth.nrd(x[i]), MASS::bandwidth.nrd(y[i])), n = 150, lims = c(range(x) + c(-pad, pad), range(y) + c(-pad, pad)))
  at <- kd$z[cbind(findInterval(x[i], kd$x, all.inside = TRUE), findInterval(y[i], kd$y, all.inside = TRUE))]
  cl <- contourLines(kd$x, kd$y, kd$z, levels = quantile(at, 1 - level))
  len <- map_int(cl, \(p) length(p$x))
  cl <- cl[len >= 0.15 * max(len)]
  nested <- map_lgl(seq_along(cl), \(i) any(map_lgl(cl[-i], \(q) in_polygon(cl[[i]]$x[1], cl[[i]]$y[1], q$x, q$y))))
  imap_dfr(cl[!nested], \(p, j) tibble(x = p$x, y = p$y, piece = j))
}
in_polygon <- function(px, py, x, y) {
  j <- c(length(x), seq_len(length(x) - 1))
  sum(((y > py) != (y[j] > py)) & (px < (x[j] - x) * (py - y) / (y[j] - y) + x)) %% 2 == 1
}
umap_all <- map_dfr(names(keys), \(k) readRDS(file.path(opt$cte_dir, k, "umap_coords.rds")) |>
                      select(platform, cell, cell_type, UMAP1, UMAP2))
umap_axes <- function(box, size = 0.22) {
  x0 <- box$x[1]; y0 <- box$y[1]; l <- size * diff(box$x)
  list(annotate("segment", x = x0, xend = x0 + l, y = y0, yend = y0, linewidth = 0.25, arrow = arrow(length = unit(0.8, "mm"), type = "closed")),
       annotate("segment", x = x0, xend = x0, y = y0, yend = y0 + l, linewidth = 0.25, arrow = arrow(length = unit(0.8, "mm"), type = "closed")),
       annotate("text", x = x0 + l / 2, y = y0 - 0.03, label = "UMAP1", size = 4.5 / .pt, vjust = 1),
       annotate("text", x = x0 - 0.03, y = y0 + l / 2, label = "UMAP2", size = 4.5 / .pt, angle = 90, vjust = 0))
}
plot_a <- function(label) {
  small_box <- list(x = c(0.05, 0.6), y = c(0.32, 0.87)); big_box <- list(x = c(0.95, 1.95), y = c(0.08, 1.0))
  all <- filter(umap_all, platform == label) |>
    left_join(select(filter(cell_zones, platform == label), cell, zone = k2, cluster = k2_cluster), by = "cell")
  s <- fit_box(all$UMAP1, all$UMAP2, small_box)
  all <- mutate(all, x = s$x, y = s$y, gc = cell_type == "GC B cells")
  stopifnot(!anyNA(all$zone[all$gc]))
  g <- filter(all, gc)
  rect <- tibble(xmin = quantile(g$x, 0.002) - 0.02, xmax = quantile(g$x, 0.998) + 0.02,
                 ymin = quantile(g$y, 0.002) - 0.02, ymax = quantile(g$y, 0.998) + 0.02)
  # Cut-out: the box region of the all-cells UMAP scaled into big_box
  sc <- min(diff(big_box$x) / (rect$xmax - rect$xmin), diff(big_box$y) / (rect$ymax - rect$ymin))
  cut_box <- list(x = mean(big_box$x) + c(-1, 1) * (rect$xmax - rect$xmin) * sc / 2,
                  y = mean(big_box$y) + c(-1, 1) * (rect$ymax - rect$ymin) * sc / 2)
  set.seed(1)
  cut <- all |> filter(x >= rect$xmin, x <= rect$xmax, y >= rect$ymin, y <= rect$ymax) |>
    mutate(x = cut_box$x[1] + (x - rect$xmin) * sc, y = cut_box$y[1] + (y - rect$ymin) * sc)
  cut_gc <- filter(cut, gc) |> slice_sample(prop = 1) |> mutate(zone = factor(zone, zone_levels))
  outlines <- map_dfr(zone_levels, \(z) { d <- filter(cut_gc, zone == z); if (nrow(d)) mutate(zone_outline(d$x, d$y), zone = z) })
  # Zone names at each outline's vertex farthest from the GC B centre, placed outward
  centre <- c(median(cut_gc$x), median(cut_gc$y))
  # Zones spanning several clusters: one bracket right of the cut-out instead of a single outline label
  shared <- cut_gc |> distinct(zone, cluster) |> count(zone) |> filter(n > 1) |> pull(zone) |> as.character()
  bracket <- tibble(zone = shared, ymin = map_dbl(shared, \(z) min(outlines$y[outlines$zone == z])),
                    ymax = map_dbl(shared, \(z) max(outlines$y[outlines$zone == z])), x = cut_box$x[2] + 0.03)
  outline_lab <- outlines |> filter(!zone %in% shared) |> mutate(dx = x - centre[1], dy = y - centre[2]) |> group_by(zone) |>
    slice_max(dx^2 + dy^2, n = 1, with_ties = FALSE) |> ungroup() |>
    mutate(horizontal = abs(dx) > abs(dy), hjust = if_else(horizontal, if_else(dx > 0, -0.15, 1.15), 0.5),
           vjust = if_else(horizontal, 0.5, if_else(dy > 0, -0.4, 1.4)))
  cluster_lab <- cut_gc |> summarise(x = median(x), y = median(y), .by = cluster)
  pix <- c(900, 520)
  ggplot() +
    geom_scattermore(data = filter(all, !gc), aes(x, y), colour = "grey85", pointsize = 0.6, pixels = pix) +
    geom_scattermore(data = g, aes(x, y), colour = gc_colour, pointsize = 0.6, pixels = pix) +
    geom_rect(data = rect, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax), fill = NA, colour = "black", linewidth = 0.25, linetype = "22") +
    geom_rect(aes(xmin = cut_box$x[1], xmax = cut_box$x[2], ymin = cut_box$y[1], ymax = cut_box$y[2]), fill = NA, colour = "black",
              linewidth = 0.25, linetype = "22") +
    geom_segment(data = rect, aes(x = xmax, xend = cut_box$x[1], y = ymax, yend = cut_box$y[2]), linewidth = 0.2, linetype = "22", colour = "grey40") +
    geom_segment(data = rect, aes(x = xmax, xend = cut_box$x[1], y = ymin, yend = cut_box$y[1]), linewidth = 0.2, linetype = "22", colour = "grey40") +
    geom_scattermore(data = filter(cut, !gc), aes(x, y), colour = "grey85", pointsize = 0.6, pixels = pix) +
    geom_scattermore(data = cut_gc, aes(x, y, colour = zone), pointsize = 0.6, pixels = pix) +
    geom_path(data = outlines, aes(x, y, group = paste(zone, piece)), linewidth = 0.3, linetype = "22") +
    geom_text(data = outline_lab, aes(x, y, label = zone, hjust = hjust, vjust = vjust), size = 5.5 / .pt, fontface = "bold") +
    geom_segment(data = bracket, aes(x = x, xend = x, y = ymin, yend = ymax), linewidth = 0.25) +
    geom_segment(data = bracket, aes(x = x - 0.015, xend = x, y = ymin, yend = ymin), linewidth = 0.25) +
    geom_segment(data = bracket, aes(x = x - 0.015, xend = x, y = ymax, yend = ymax), linewidth = 0.25) +
    geom_text(data = bracket, aes(x + 0.02, (ymin + ymax) / 2, label = zone), angle = 90, vjust = 1, size = 5.5 / .pt, fontface = "bold") +
    geom_label(data = cluster_lab, aes(x, y, label = cluster), size = 5.5 / .pt, label.size = 0, label.padding = unit(0.4, "mm"),
               fill = alpha("white", 0.75)) +
    annotate("text", x = mean(small_box$x), y = small_box$y[2] + 0.04, label = "All cells", size = 5.5 / .pt, vjust = 0) +
    annotate("text", x = cut_box$x[2], y = cut_box$y[2] + 0.03, label = sprintf("n = %s GC B cells", format(nrow(g), big.mark = ",")),
             size = 5 / .pt, hjust = 1, vjust = 0) +
    geom_point(data = tibble(x = cut_box$x[1], y = cut_box$y[1], zone = factor(zone_levels, zone_levels)), aes(x, y, colour = zone), alpha = 0) +
    umap_axes(small_box) +
    scale_colour_manual(values = pal_zone, limits = zone_levels, name = NULL) +
    guides(colour = guide_legend(override.aes = list(size = 2.5, shape = 15, alpha = 1))) +
    coord_fixed(xlim = c(-0.05, 2.0), ylim = c(-0.08, 1.12), expand = FALSE, clip = "off") +
    labs(title = label) +
    theme_void(base_size = 6, base_family = "Arial") + title_theme + legend_theme +
    theme(plot.margin = margin(1, 1, 1, 1, "mm"))
}
p_a <- (plot_a("MERSCOPE") + guides(colour = "none")) + plot_a("Xenium") + plot_layout(guides = "collect") & theme(legend.position = "right")

# ---- B. Matched-k heatmaps + k = 2 log2 FC ----
fc_tick <- 0.25
gene_set <- \(g) factor(if_else(g %in% dz_genes, "DZ", "LZ"), c("DZ", "LZ"))
heat_theme <- theme(axis.ticks = element_blank(), axis.line = element_blank(), panel.border = element_blank(),
                    strip.background = element_rect(colour = "black", fill = "white"), panel.spacing.x = unit(1, "mm"),
                    panel.spacing.y = unit(0.8, "mm"))
heat_parts <- function(label, zone_legend) {
  set_levels <- c("Zone", "DZ", "LZ")
  zone_row <- filter(clusters, platform == label) |>
    transmute(k, column, gene = "Zone", set = factor("Zone", set_levels), zone = factor(zone, zone_levels), pct)
  h <- zones[[label]]$z |> mutate(set = factor(gene_set(gene), set_levels))
  gene_levels <- c(rev(markers), "Zone")
  fc <- zones[[label]]$log2fc |>
    mutate(set = factor(gene_set(gene), set_levels), gene = factor(gene, gene_levels))
  heat <- ggplot(h, aes(factor(column), factor(gene, gene_levels))) +
    geom_tile(aes(fill = z), colour = "white", linewidth = 0.3) +
    geom_tile(data = zone_row, aes(fill = I(pal_zone[as.character(zone)])), colour = "white", linewidth = 0.3) +
    geom_point(data = zone_row, aes(colour = zone), alpha = 0) +
    geom_text(data = zone_row, aes(label = sprintf("%.0f", pct), colour = I(if_else(zone == unassigned, "black", "white"))),
              size = 4.5 / .pt) +
    facet_grid(set ~ k, scales = "free", space = "free", switch = "y",
               labeller = labeller(k = \(x) paste("k =", x), set = \(x) if_else(x == "Zone", "", x))) +
    scale_fill_gradient2(low = "#54278F", mid = "#FCFAFD", high = "#D93623", limits = c(-2, 2), oob = scales::squish,
                         breaks = -2:2, name = "Z-score") +
    scale_colour_manual(values = pal_zone, limits = zone_levels, name = "Zone",
                        guide = if (zone_legend) guide_legend(override.aes = list(alpha = 1, shape = 15, size = 2.5)) else "none") +
    scale_x_discrete(expand = c(0, 0)) +
    scale_y_discrete(expand = c(0, 0), labels = \(x) if_else(x == "Zone", "% GC B", x)) +
    labs(x = "Cluster", y = NULL, title = label) +
    theme_sb() + heat_theme + title_theme +
    theme(strip.text.y.left = element_text(size = 5.5, face = "bold", angle = 90, margin = margin(0, 0.8, 0, 0, "mm")),
          strip.background.y = element_blank(), strip.placement = "outside", strip.text.x = element_text(size = 5.5, margin = margin(0.5, 0.5, 0.5, 0.5, "mm")),
          axis.text.y = element_text(face = "italic", size = 5.5), axis.text.x = element_text(size = 5.5))
  fcp <- ggplot(fc, aes(log2_fc, gene)) +
    geom_blank(data = tibble(gene = factor("Zone", gene_levels), set = factor("Zone", set_levels), log2_fc = 0)) +
    geom_segment(aes(x = -4.2, xend = 4.2, yend = gene), colour = "grey90", linewidth = 0.3) +
    geom_vline(data = distinct(fc, set), aes(xintercept = 0), linewidth = 0.25) +
    geom_col(aes(fill = set), width = 0.7) +
    geom_point(data = \(d) filter(d, abs(log2_fc) < fc_tick), aes(colour = set), size = 0.5, show.legend = FALSE) +
    facet_grid(set ~ ., scales = "free_y", space = "free_y") +
    scale_fill_manual(values = c(DZ = pal_zone[["DZ"]], LZ = pal_zone[["LZ"]]), guide = "none") +
    scale_colour_manual(values = c(DZ = pal_zone[["DZ"]], LZ = pal_zone[["LZ"]]), guide = "none") +
    scale_x_continuous(limits = c(-4.2, 4.2), breaks = c(-4, 0, 4), expand = c(0, 0)) +
    scale_y_discrete(position = "right", expand = expansion(add = 0.5), labels = \(x) if_else(x == "Zone", "", x)) +
    labs(x = "k = 2 log2 FC, C1 vs C2", y = NULL) +
    theme_sb() + theme_gc +
    theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(), axis.text.y.right = element_text(face = "italic", size = 5.5),
          strip.text.y = element_blank(), strip.background.y = element_blank(), panel.spacing.y = unit(0.8, "mm"),
          axis.text.x = element_text(size = 5.5), axis.title.x = element_text(size = 5.5))
  list(heat = heat, fc = fcp)
}
hm <- imap(set_names(keys), \(label, i) heat_parts(label, label == "Xenium"))
p_b <- wrap_plots(hm$MERSCOPE$heat, hm$MERSCOPE$fc, hm$Xenium$heat, hm$Xenium$fc, guide_area(),
                  design = "ABCD\nEEEE", widths = c(4, 1.7, 4, 1.7), heights = c(13, 1.2), guides = "collect") &
  legend_theme & theme(legend.position = "bottom", legend.box = "horizontal")

# ---- C. Zone marker detection ----
me <- map_dfr(names(keys), \(k) readRDS(file.path(opt$cte_dir, k, "marker_expression.rds"))) |>
  filter(cell_type == "GC B cells", gene %in% markers)
dot <- me |> summarise(pct = 100 * sum(n_detected) / sum(n), avg = sum(sum_logexpr) / sum(n), .by = c(platform, gene)) |>
  mutate(set = factor(if_else(gene %in% dz_genes, "DZ markers", "LZ markers")), gene = factor(gene, markers),
         platform = factor(platform, rev(keys)))
p_c <- ggplot(dot, aes(gene, platform)) +
  geom_point(aes(size = pct, fill = avg), shape = 21, colour = "black", stroke = 0.2) +
  facet_grid(. ~ set, scales = "free_x", space = "free_x") +
  scale_fill_viridis_c(name = "Mean log-normalised expression") +
  scale_size_area(name = "% detected", max_size = 3.6, limits = c(0, 100), breaks = c(25, 50, 75)) +
  guides(size = guide_legend(override.aes = list(fill = "black"), order = 2, title.position = "top"),
         fill = guide_colourbar(order = 1, barwidth = unit(12, "mm"), barheight = unit(2, "mm"), title.position = "top")) +
  labs(x = NULL, y = NULL) +
  theme_sb() + theme_gc + title_theme + legend_theme +
  theme(axis.text.x = element_text(face = "italic", angle = 90, hjust = 1, vjust = 0.5), panel.spacing.x = unit(1, "mm"),
        legend.position = "bottom", legend.box = "horizontal")

# ---- D. Zone alluvia ----
alluvia <- cell_zones |> count(platform, k2, k3, k4, k5) |> mutate(pct = 100 * n / sum(n), alluvium = row_number(), .by = platform) |>
  pivot_longer(c(k2, k3, k4, k5), names_to = "k", values_to = "zone") |>
  mutate(k = factor(sub("k", "", k)), zone = factor(zone, zone_levels))
plot_alluvium <- function(label) {
  ggplot(filter(alluvia, platform == label), aes(k, stratum = zone, alluvium = alluvium, y = pct)) +
    geom_flow(aes(fill = zone), aes.flow = "forward", width = 0.3, alpha = 0.55, colour = "transparent") +
    geom_stratum(aes(fill = zone), width = 0.3, colour = "white", linewidth = 0.3) +
    scale_fill_manual(values = pal_zone, name = NULL) +
    scale_y_continuous(expand = c(0, 0)) +
    labs(x = "Clusters (k)", y = "GC B cells (%)", title = label) +
    theme_sb() + theme_gc + title_theme
}
p_d <- (plot_alluvium("MERSCOPE") + guides(fill = "none")) + (plot_alluvium("Xenium") + labs(y = NULL)) +
  plot_layout(guides = "collect") & legend_theme & theme(legend.position = "right")

# ---- E. Example GCs across k: largest GC of each map animal per platform ----
gcs <- readRDS(file.path(opt$gc_dir, "gcs.rds")) |> filter(run == "default") |> mutate(platform = as.character(platform))
gc_outlines <- readRDS(file.path(opt$gc_dir, "outlines.rds"))$gc |> mutate(platform = as.character(platform))
coords <- map_dfr(names(keys), \(k) readRDS(file.path(opt$cte_dir, k, "gc_coords.rds")) |>
                    filter(animal_id %in% map_animals) |> select(platform, sample_name, animal_id, cell, cell_type, x, y))
circles <- function(d, n = 12) {
  a <- seq(0, 2 * pi, length.out = n + 1)[-1]
  d <- mutate(d, id = row_number())
  tibble(id = rep(d$id, each = n), x = rep(d$x, each = n) + rep(d$r, each = n) * cos(a), y = rep(d$y, each = n) + rep(d$r, each = n) * sin(a)) |>
    left_join(select(d, -x, -y), by = "id")
}
gc_window <- function(platform, sample_name, gc_id, gc) {
  o <- filter(gc_outlines, sample_name == !!sample_name, gc_id == !!gc_id)
  cx <- mean(range(o$x)); cy <- mean(range(o$y))
  half <- gz$map_window_um / 2
  stopifnot(max(diff(range(o$x)), diff(range(o$y))) <= 2 * half)
  d <- coords |> filter(sample_name == !!sample_name, abs(x - cx) <= half + 10, abs(y - cy) <= half + 10) |>
    mutate(x = (x - cx) / half, y = (y - cy) / half, r = 5 / half, gc = gc)
  z <- filter(cell_zones, platform == !!platform)
  gcb <- filter(d, cell_type == "GC B cells")
  gcb <- map_dfr(k_values, \(kv) mutate(gcb, k = kv, zone = coalesce(z[[paste0("k", kv)]][match(cell, z$cell)], unassigned)))
  list(other = filter(d, cell_type != "GC B cells"), gcb = gcb,
       outline = mutate(o, x = (x - cx) / half, y = (y - cy) / half, gc = gc, part = paste(gc, part)),
       bar = scale_bar(gc, gz$scale_bar_um / half))
}
# Scale bar with end caps (as fig4 / fig5 maps), window coordinates scaled to [-1, 1]
scale_bar <- function(gc, len, cap = 0.03) {
  bx <- 0.92 - c(len, 0); by <- -0.92
  tibble(gc = gc, x = c(bx[1], bx[1], bx[2]), xend = c(bx[2], bx[1], bx[2]), y = c(by, by - cap, by - cap), yend = c(by, by + cap, by + cap))
}
plot_e <- function() {
  picks <- gcs |> filter(platform %in% keys, animal_id %in% map_animals) |>
    slice_max(n_gc_b, n = 1, by = c(platform, animal_id), with_ties = FALSE) |>
    mutate(animal_id = factor(animal_id, map_animals), platform = factor(platform, keys)) |> arrange(platform, animal_id, desc(n_gc_b)) |>
    mutate(gc = sprintf("%s\n%s", platform, toupper(animal_id)),
           gc = factor(gc, unique(gc)))
  print(as.data.frame(select(picks, platform, animal_id, gc_id, n_gc_b)))
  windows <- pmap(select(picks, platform, sample_name, gc_id, gc), \(platform, sample_name, gc_id, gc)
                  gc_window(as.character(platform), sample_name, gc_id, gc))
  w <- map(set_names(names(windows[[1]])), \(n) bind_rows(map(windows, n)))
  ggplot() +
    geom_polygon(data = circles(w$other), aes(x, y, group = id), fill = "#3d3d3d", colour = NA) +
    geom_polygon(data = circles(w$gcb), aes(x, y, group = id, fill = zone), colour = NA) +
    geom_path(data = w$outline, aes(x, y, group = part), colour = "white", linewidth = 0.25, linetype = "22") +
    geom_segment(data = w$bar, aes(x = x, xend = xend, y = y, yend = yend), colour = "white", linewidth = 0.4) +
    facet_grid(gc ~ k, switch = "y", labeller = k_lab) +
    scale_fill_manual(values = pal_zone, guide = "none") +
    coord_fixed(xlim = c(-1, 1), ylim = c(-1, 1), expand = FALSE) +
    theme_void(base_size = 6, base_family = "Arial") +
    theme(panel.background = element_rect(fill = "black", colour = NA), panel.spacing = unit(0.5, "mm"),
          strip.background = element_rect(colour = "black", fill = "white"),
          strip.text = element_text(size = 5.5, margin = margin(0.6, 0.6, 0.6, 0.6, "mm")),
          strip.text.y.left = element_text(angle = 90), plot.margin = margin(1, 1, 1, 1, "mm"))
}
p_e <- plot_e()

# ---- F. Zone share per animal ----
share <- cell_zones |> pivot_longer(all_of(paste0("k", k_values)), names_to = "k", values_to = "zone") |>
  mutate(k = as.integer(sub("k", "", k))) |>
  count(platform, animal_id, condition, k, zone) |>
  complete(nesting(platform, animal_id, condition), k, zone = zone_levels, fill = list(n = 0)) |>
  mutate(pct = 100 * n / sum(n), .by = c(platform, animal_id, k)) |>
  mutate(zone = factor(zone, zone_levels))
animal_levels <- share |> distinct(animal_id, condition) |> arrange(factor(condition, c("wt", "ko", "ctrl")), animal_id) |> pull(animal_id)
plot_share <- function(label) {
  filter(share, platform == label) |> mutate(animal_id = factor(animal_id, animal_levels)) |>
    ggplot(aes(animal_id, pct, fill = zone)) +
    geom_col(width = 0.75) +
    facet_grid(. ~ k, labeller = k_lab) +
    scale_fill_manual(values = pal_zone, name = NULL) +
    scale_x_discrete(labels = toupper) +
    scale_y_continuous(limits = c(0, 100.01), breaks = c(0, 50, 100), expand = expansion(mult = c(0, 0.02))) +
    labs(x = NULL, y = "GC B cells (%)", title = label) +
    theme_sb() + theme_gc + title_theme +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 5), panel.spacing.x = unit(0.8, "mm"))
}
p_f <- (plot_share("MERSCOPE") + guides(fill = "none")) + (plot_share("Xenium") + labs(y = NULL)) +
  plot_layout(guides = "collect") & legend_theme & theme(legend.position = "right")

# ---- Tables ----
write_table(select(share, platform, animal_id, condition, k, zone, n, pct), "zone_share_animal")
outside <- readRDS(file.path(opt$gc_dir, "animals.rds")) |> filter(run == "default", platform %in% keys) |>
  mutate(platform = as.character(platform), pct = 100 * (1 - n_gc_b_in_gc / n_gc_b))
key_numbers <- imap_dfr(zones, \(z, label) tibble(platform = label, n_gc_b = nrow(z$cells),
                                                  pct_aicda_detected = z$detection$pct[z$detection$gene == "Aicda"],
                                                  pct_nek2_detected = z$detection$pct[z$detection$gene == "Nek2"],
                                                  pct_no_dz_counts = z$detection$pct[z$detection$gene == "no DZ marker"])) |>
  left_join(summarise(outside, n_gc_b_in_tissue = sum(n_gc_b), pct_outside_gc = 100 * (1 - sum(n_gc_b_in_gc) / sum(n_gc_b)),
                      pct_outside_gc_animal_min = min(pct), pct_outside_gc_animal_max = max(pct), .by = platform), by = "platform")
write_table(key_numbers, "key_numbers")
print(as.data.frame(key_numbers), digits = 4)

# ---- Individual panels (final sizes) and assembled ----
sizes <- list(a = c(180, 42), b = c(180, 72), c = c(86, 42), d = c(86, 42), e = c(94, 84), f = c(180, 42))
save_panel(p_a, "umap_subclusters", sizes$a[1], sizes$a[2])
save_panel(p_b, "zone_heatmaps", sizes$b[1], sizes$b[2])
save_panel(p_c, "marker_dotplot", sizes$c[1], sizes$c[2])
save_panel(p_d, "zone_alluvia", sizes$d[1], sizes$d[2])
save_panel(p_e, "gc_maps", sizes$e[1], sizes$e[2])
save_panel(p_f, "zone_share_animal", sizes$f[1], sizes$f[2])

row3 <- (wrap_elements(full = p_c) / wrap_elements(full = p_d)) - wrap_elements(full = p_e) + plot_layout(widths = c(86, 94))
assembled <- wrap_elements(full = p_a) / wrap_elements(full = p_b) / row3 / wrap_elements(full = p_f) +
  plot_layout(heights = c(42, 72, 84, 42))
save_assembled(assembled, file.path(out, "fig5ext_gc_zonation.pdf"), 180, 240)
