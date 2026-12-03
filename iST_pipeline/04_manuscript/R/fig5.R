# Purpose: Figure 5 panels: GC zonation maps (cell types with GC zones, Bcl6, Aicda, Cd83; whole tissue and ROI) and their legends; GC density and GC diameter, KO vs WT
# Inputs:  config/config.yaml (cell_type_embedding), results/03_benchmarking/cell_type_embedding/{platform}/{spatial_coords,spatial_genes}.rds, results/03_benchmarking/gc_quantification/{animals,gcs}.rds
# Outputs: figures/fig5/fig5_{gc_zonation_maps,gc_zonation_legends,gc_density,gc_diameter}.pdf
# Extended figures: fig5ext_gc_quantification

suppressPackageStartupMessages({
  library(dplyr)
  library(purrr)
  library(ggplot2)
  library(optparse)
  library(yaml)
  library(scattermore)
  library(grid)
})

source("04_manuscript/R/utils/theme.R")
source("04_manuscript/R/utils/palettes.R")
source("04_manuscript/R/utils/plot_helpers.R")

opt <- parse_args(OptionParser(option_list = list(
  make_option("--config", type = "character", default = "config/config.yaml"),
  make_option("--input_dir", type = "character", default = "results/03_benchmarking/cell_type_embedding"),
  make_option("--gc_dir", type = "character", default = "results/03_benchmarking/gc_quantification"),
  make_option("--out_dir", type = "character", default = "figures/fig5")
)))

# --config: comma-separated YAML files, merged in order (as Snakemake --configfile)
read_config <- function(paths) Reduce(modifyList, lapply(strsplit(paths, ",")[[1]], read_yaml))
cfg <- read_config(opt$config)
cte <- cfg$cell_type_embedding
spt <- cte$spatial
zon <- spt$zonation
keys <- unlist(spt$platforms)
animals <- unlist(spt$animals)
dir.create(opt$out_dir, recursive = TRUE, showWarnings = FALSE)

label_of <- function(keys) map_chr(cte$platforms[keys], "label")
pow_trans <- function(p) scales::trans_new(paste0("pow-", p), \(x) x^p, \(x) x^(1 / p), domain = c(0, Inf))

# ---- Shared: oriented coordinates ----
# Mirror x, then rotate anticlockwise about the tissue centre (as fig4_cell_type_maps)
orient <- function(x, y, key, animal, centre) {
  t <- spt$display[[key]][[animal]] %||% list()
  x <- x - centre[1]; y <- y - centre[2]
  if (isTRUE(t$mirror)) x <- -x
  a <- (t$rotate %||% 0) * pi / 180
  list(x = x * cos(a) - y * sin(a), y = x * sin(a) + y * cos(a))
}

cells <- map_dfr(keys, \(k) readRDS(file.path(opt$input_dir, k, "spatial_coords.rds")) |>
                   filter(in_tissue) |>
                   mutate(key = k))
centres <- cells |> summarise(cx = mean(range(x)), cy = mean(range(y)), .by = c(key, animal_id))
roi <- imap_dfr(zon$roi, \(a, k) imap_dfr(a, \(xy, animal) tibble(key = k, animal_id = animal, nx = xy[1], ny = xy[2])))

cells <- cells |>
  group_by(key, animal_id) |>
  group_modify(\(d, g) {
    cen <- unlist(filter(centres, key == g$key, animal_id == g$animal_id)[c("cx", "cy")])
    r <- filter(roi, key == g$key, animal_id == g$animal_id)
    o <- orient(c(d$x, r$nx), c(d$y, r$ny), g$key, g$animal_id, cen)
    n <- nrow(d)
    mutate(d, x = o$x[seq_len(n)], y = o$y[seq_len(n)], rx = o$x[n + 1], ry = o$y[n + 1])
  }) |>
  ungroup() |>
  mutate(label = coalesce(gc_zone, cell_type_display[cell_type]))

pal_map <- c(pal_cell_type_display, pal_gc_zone)
unknown <- setdiff(cells$label, names(pal_map))
if (length(unknown)) stop("Labels without a palette entry: ", paste(unknown, collapse = ", "))
label_levels <- intersect(names(pal_map), cells$label)

genes <- names(zon$genes)
expr <- map_dfr(keys, \(k) readRDS(file.path(opt$input_dir, k, "spatial_genes.rds"))) |>
  filter(gene %in% genes) |>
  inner_join(select(cells, cell, key, animal_id), by = "cell", relationship = "many-to-one")
if (nrow(expr) != nrow(cells) * length(genes)) stop("Mapped cells without expression of ", paste(genes, collapse = ", "))
upper <- expr |>
  filter(counts >= cte$expression$min_count) |>
  summarise(upper = unname(quantile(logexpr, zon$upper_q)), .by = c(key, gene))

# One square window for all whole-tissue tiles (as fig4_cell_type_maps)
half <- max(abs(c(cells$x, cells$y))) * (1 + spt$map$pad)
r_roi <- zon$roi_um / 2
set.seed(spt$map$seed)
cells <- slice_sample(cells, prop = 1)

# ---- Shared: tile elements ----
in_roi <- function(d, pad = 0) filter(d, abs(x - rx) <= r_roi + pad, abs(y - ry) <= r_roi + pad)

scale_bar <- function(cx, cy, h, len) {
  bx <- cx + h * 0.92 - c(len, 0); by <- cy - h * 0.92; cap <- 0.03 * h
  geom_segment(data = tibble(x = c(bx[1], bx[1], bx[2]), xend = c(bx[2], bx[1], bx[2]),
                             y = c(by, by - cap, by - cap), yend = c(by, by + cap, by + cap)),
               aes(x = x, xend = xend, y = y, yend = yend), inherit.aes = FALSE,
               colour = "white", linewidth = zon$linewidth)
}

tile_theme <- function(top = FALSE) theme_void() +
  theme(panel.background = element_rect(fill = "black", colour = NA),
        plot.margin = margin(if (top) zon$block_gap_mm else zon$gap_mm / 2, zon$gap_mm / 2,
                             zon$gap_mm / 2, zon$gap_mm / 2, "mm"),
        legend.position = "none")

whole_tile <- function(d, layers, top) {
  r <- d[1, ]
  ggplot(d, aes(x, y)) +
    layers +
    annotate("rect", xmin = r$rx - r_roi, xmax = r$rx + r_roi, ymin = r$ry - r_roi, ymax = r$ry + r_roi,
             fill = NA, colour = "white", linewidth = zon$linewidth) +
    scale_bar(0, 0, half, spt$map$scale_bar_um) +
    coord_fixed(xlim = c(-half, half), ylim = c(-half, half), expand = FALSE) +
    tile_theme(top)
}

zoom_tile <- function(d, layers, top) {
  r <- d[1, ]
  ggplot(d, aes(x, y)) +
    layers +
    scale_bar(r$rx, r$ry, r_roi, zon$scale_bar_um) +
    coord_fixed(xlim = r$rx + c(-r_roi, r_roi), ylim = r$ry + c(-r_roi, r_roi), expand = FALSE) +
    tile_theme(top)
}

# ROI units coloured by col as circles of diameter um, drawn as polygons (cairo_pdf draws points no smaller than 1 pt)
zoom_units <- function(d, um) {
  if (!nrow(d)) return(NULL)
  a <- seq(0, 2 * pi, length.out = zon$circle_vertices + 1)[-1]
  k <- length(a)
  circles <- tibble(id = rep(seq_len(nrow(d)), each = k), col = rep(d$col, each = k),
                    x = rep(d$x, each = k) + um / 2 * cos(a), y = rep(d$y, each = k) + um / 2 * sin(a))
  geom_polygon(data = circles, aes(x, y, group = id, fill = I(col)), colour = NA, inherit.aes = FALSE)
}

# Bins (pixel_platforms) span the bin diagonal so neighbouring circles leave no gaps
unit_um <- function(key) if (key %in% unlist(spt$pixel_platforms)) zon$bin_um * sqrt(2) else zon$cell_um

raster_units <- function(d, key, mapping = aes(), pointsize = zon$raster_pointsize[[key]], ...) {
  geom_scattermore(data = d, mapping = mapping, pointsize = pointsize, pixels = rep(zon$raster_pixels, 2), ...)
}

# ---- GC outlines ----
# GC B fraction and zone shares from Gaussian-smoothed unit counts on a grid around the ROI;
# regions: zone (zone share > 0.5 among zoned GC B units, zoned units > half of GC B units) or GC
gc_regions <- function(d, has_zones) {
  o <- zon$outline
  m <- 3 * o$bandwidth_um
  r <- d[1, ]
  gx <- seq(r$rx - r_roi - m, r$rx + r_roi + m, by = o$grid_um)
  gy <- seq(r$ry - r_roi - m, r$ry + r_roi + m, by = o$grid_um)
  ix <- findInterval(d$x, gx, all.inside = TRUE); iy <- findInterval(d$y, gy, all.inside = TRUE)
  kern <- function(g) dnorm(outer(g, g, "-"), sd = o$bandwidth_um)
  kx <- kern(gx); ky <- kern(gy)
  smooth <- function(w) {
    m <- as.matrix(Matrix::sparseMatrix(i = ix[w], j = iy[w], x = 1, dims = c(length(gx), length(gy))))
    kx %*% m %*% t(ky)
  }
  all <- smooth(rep(TRUE, nrow(d)))
  gc  <- smooth(d$cell_type == "GC B cells")
  frac <- ifelse(all > max(all) * 0.05, gc / all, 0) - o$gc_frac
  fields <- if (has_zones) {
    dz <- smooth(d$gc_zone %in% "Dark zone"); lz <- smooth(d$gc_zone %in% "Light zone")
    zoned <- (dz + lz) / pmax(gc, 1e-12) - 0.5
    share <- dz / pmax(dz + lz, 1e-12) - 0.5
    list(`Dark zone` = pmin(frac, zoned, share), `Light zone` = pmin(frac, zoned, -share),
         `GC B cells` = pmin(frac, -zoned))
  } else {
    list(`GC B cells` = frac)
  }
  imap_dfr(fields, \(f, region) {
    f[c(1, nrow(f)), ] <- -1; f[, c(1, ncol(f))] <- -1
    cl <- contourLines(gx, gy, f, levels = 0)
    imap_dfr(cl, \(p, i) tibble(region = region, id = paste(region, i), x = p$x, y = p$y))
  }) |>
    filter(abs(sum(x * lead(y, default = first(y)) - lead(x, default = first(x)) * y)) / 2 >= o$min_area_um2,
           .by = id)
}

outline_layers <- function(reg) {
  if (!nrow(reg)) return(list())
  fills <- c(pal_gc_zone, `GC B cells` = unname(pal_cell_type["GC B cells"]))
  c(map(split(reg, reg$region), \(r) geom_polygon(data = r, aes(x, y, group = id), fill = fills[[r$region[1]]],
                                                   alpha = zon$outline$alpha, colour = NA, inherit.aes = FALSE)),
    list(geom_polygon(data = reg, aes(x, y, group = id), fill = NA, colour = "white",
                      linewidth = zon$linewidth, linetype = "22", inherit.aes = FALSE)))
}

# ---- fig5_gc_zonation_maps ----
gene_upper <- function(key, gene) filter(upper, key == !!key, gene == !!gene)$upper

gene_scale <- function(key, gene, ...) {
  scale_colour_gradientn(colours = unlist(zon$genes[[gene]]$colours), values = unlist(zon$gene_values),
                         limits = c(0, gene_upper(key, gene)), oob = scales::squish, transform = pow_trans(zon$power), ...)
}

# Colours of gene_scale for ROI units
gene_colour <- function(key, gene, x) {
  u <- gene_upper(key, gene)
  scales::gradient_n_pal(unlist(zon$genes[[gene]]$colours), unlist(zon$gene_values))(pmin(x, u)^zon$power / u^zon$power)
}

# Zero units in zero_colour; detected units on top, bins (pixel_platforms) of bin_expressed_scale bins
zoom_expression <- function(zero, pos, key) {
  pos_um <- if (key %in% unlist(spt$pixel_platforms)) zon$bin_um * zon$bin_expressed_scale else zon$cell_um
  list(zoom_units(mutate(zero, col = zon$zero_colour), unit_um(key)), zoom_units(pos, pos_um))
}

cell_type_tiles <- function(d, key, top) {
  z <- mutate(in_roi(d, 3 * zon$cell_um), col = pal_map[label])
  list(
    whole_tile(d, list(raster_units(d, key, aes(colour = label)),
                       scale_colour_manual(values = pal_map)), top),
    zoom_tile(z, zoom_units(z, unit_um(key)), top)
  )
}

gene_tiles <- function(d, key, gene, reg, top) {
  e <- filter(expr, key == !!key, gene == !!gene)
  d <- inner_join(d, select(e, cell, counts, logexpr), by = "cell")
  pos <- d |> filter(counts >= cte$expression$min_count) |> arrange(logexpr)
  zero <- filter(d, counts < cte$expression$min_count)
  label <- annotate("text", x = half * 0.92, y = half * 0.92, label = gene, fontface = "italic",
                    colour = "white", size = 6 / .pt, hjust = 1, vjust = 1, family = "Arial")
  list(
    whole_tile(d, list(raster_units(zero, key, colour = zon$zero_colour, alpha = zon$zero_alpha),
                       raster_units(pos, key, aes(colour = logexpr), pointsize = zon$raster_pointsize_expressed[[key]]),
                       gene_scale(key, gene), label), top),
    zoom_tile(in_roi(d, 3 * zon$cell_um), list(
      zoom_expression(in_roi(zero, 3 * zon$cell_um),
                      mutate(in_roi(pos, 3 * zon$cell_um), col = gene_colour(!!key, !!gene, logexpr)), key),
      outline_layers(reg)), top)
  )
}

strip <- function(label, fill, angle = 0, top = FALSE) {
  ggplot() +
    annotation_custom(roundrectGrob(r = unit(0.6, "mm"), gp = gpar(fill = fill, col = NA))) +
    annotate("text", x = 0.5, y = 0.5, label = label, angle = angle, size = 7 / .pt,
             fontface = "bold", family = "Arial") +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
    theme_void() +
    theme(plot.margin = margin(if (top) zon$block_gap_mm else zon$gap_mm / 2, zon$gap_mm / 2,
                               zon$gap_mm / 2, zon$gap_mm / 2, "mm"))
}

rows <- tidyr::expand_grid(key = keys, animal_id = animals) |>
  mutate(top = animal_id == animals[1] & key != keys[1])
tiles <- pmap(rows, \(key, animal_id, top) {
  d <- filter(cells, key == !!key, animal_id == !!animal_id)
  reg <- gc_regions(in_roi(d, 3 * zon$outline$bandwidth_um), any(!is.na(filter(cells, key == !!key)$gc_zone)))
  c(cell_type_tiles(d, key, top), unlist(map(genes, \(g) gene_tiles(d, key, g, reg, top)), recursive = FALSE))
})

headers <- c("Cell type", map_chr(zon$genes, "group"))
n_col <- 2 * length(headers)
na <- length(animals)
design <- c(
  map(seq_along(headers), \(j) patchwork::area(1, 2 + 2 * j - 1, 1, 2 + 2 * j)),
  map(seq_along(keys), \(i) patchwork::area(2 + na * (i - 1), 1, 1 + na * i, 1)),
  map(seq_len(nrow(rows)), \(r) patchwork::area(r + 1, 2, r + 1, 2)),
  unlist(map(seq_len(nrow(rows)), \(r) map(seq_len(n_col), \(c) patchwork::area(r + 1, c + 2, r + 1, c + 2))),
         recursive = FALSE)
)
design <- do.call(c, design)
plots <- c(
  map(headers, \(h) strip(h, zon$strip_fill)),
  imap(keys, \(k, i) strip(label_of(k), pal_muted[[cte$platforms[[k]]$key]], 90, i > 1)),
  map2(rows$animal_id, rows$top, \(a, top) strip(toupper(a), zon$strip_fill, 90, top)),
  unlist(tiles, recursive = FALSE)
)
# Panel sizes; tile margins (gap_mm, block_gap_mm above platform blocks) are added around them
widths <- c(zon$strip_mm, zon$strip_mm, rep(zon$tile_mm, n_col))
heights <- c(zon$strip_mm, rep(zon$tile_mm, nrow(rows)))
page <- c(sum(widths) + length(widths) * zon$gap_mm,
          sum(heights) + length(heights) * zon$gap_mm + sum(rows$top) * (zon$block_gap_mm - zon$gap_mm / 2))
p_maps <- wrap_plots(plots, design = design, widths = unit(widths, "mm"), heights = unit(heights, "mm")) +
  plot_annotation(theme = theme(plot.margin = margin(0, 0, 0, 0)))

ggsave(file.path(opt$out_dir, "fig5_gc_zonation_maps.pdf"), p_maps,
       width = page[1], height = page[2], units = "mm", device = cairo_pdf, bg = "transparent")
message("Saved: fig5_gc_zonation_maps.pdf")

# ---- fig5_gc_zonation_legends ----
# Cairo device so legend text is measured with the Arial metrics used in the PDFs
cairo_pdf(file.path(tempdir(), "measure.pdf"))

legend_grob <- function(p) {
  g <- ggplotGrob(p)
  keep <- grepl("guide-box", g$layout$name) & !map_lgl(g$grobs, \(x) inherits(x, "zeroGrob"))
  g$grobs[[which(keep)[1]]]
}

cell_legend <- legend_grob(
  ggplot(tibble(x = 0, y = 0, label = factor(label_levels, label_levels)), aes(x, y, colour = label)) +
    geom_point(shape = 15, size = 2.5) +
    scale_colour_manual(values = pal_map, name = "Cell type") +
    theme_sb() +
    theme(legend.title = element_text(face = "bold"), legend.key.size = unit(3, "mm"),
          legend.key = element_blank(), legend.background = element_blank())
)

bar <- function(key, gene) {
  u <- gene_upper(key, gene)
  legend_grob(
    ggplot(tibble(x = 0, y = 0), aes(x, y, colour = 0)) +
      geom_point() +
      gene_scale(key, gene, breaks = c(0, u), labels = c("0", sprintf("%.1f", u)), name = gene) +
      guides(colour = guide_colourbar(barwidth = unit(2, "mm"), barheight = unit(12, "mm"), ticks.colour = "black")) +
      theme_sb() +
      theme(legend.title = element_text(face = "italic"), legend.background = element_blank())
  )
}

title_plot <- function(label, face = "bold") wrap_elements(full = textGrob(label, x = 0, hjust = 0,
                                                            gp = gpar(fontsize = 6, fontface = face, fontfamily = "Arial")))
bar_rows <- map(keys, \(k) title_plot(paste(label_of(k), "expression")) /
                  wrap_plots(map(genes, \(g) wrap_elements(full = bar(k, g))), nrow = 1) +
                  plot_layout(heights = c(1, 9)))
p_legends <- wrap_elements(full = cell_legend) | (wrap_plots(bar_rows, ncol = 1) /
  title_plot("Log-normalised expression", "plain") + plot_layout(heights = c(rep(1, length(keys)), 0.15)))

ggsave(file.path(opt$out_dir, "fig5_gc_zonation_legends.pdf"), p_legends + plot_layout(widths = c(1.15, 1.3)),
       width = 60, height = 85, units = "mm", device = cairo_pdf, bg = "transparent")
invisible(dev.off())
message("Saved: fig5_gc_zonation_legends.pdf")

# ---- fig5_gc_density, fig5_gc_diameter: default segmentation, WT and KO ----
gc_conditions <- c(wt = "WT", ko = "KO")
gc_data <- function(file) readRDS(file.path(opt$gc_dir, file)) |>
  filter(run == "default", condition %in% names(gc_conditions)) |>
  mutate(condition = factor(condition, names(gc_conditions)))

save_gc_panel <- function(p, name) {
  ggsave(file.path(opt$out_dir, paste0(name, ".pdf")), p,
         width = 55, height = 40, units = "mm", device = cairo_pdf, bg = "transparent")
  message("Saved: ", name, ".pdf")
}
save_gc_panel(plot_gc_density(gc_data("animals.rds"), gc_conditions), "fig5_gc_density")
save_gc_panel(plot_gc_diameter(gc_data("gcs.rds"), gc_conditions), "fig5_gc_diameter")
