# Purpose:  Fig 5 extended: GC gallery, one page per platform (Visium HD, MERSCOPE, Xenium); per animal, full-tissue map and the largest segmented GCs, GC B units coloured by zone.
# Supports: fig5.R — fig5_gc_zonation_maps.
# Inputs:   config/config.yaml (gc_gallery, gc_zonation, cell_type_embedding), results/03_benchmarking/gc_zone_recovery/{platform}/zones.rds, results/03_benchmarking/cell_type_embedding/{platform}/gc_coords.rds, results/03_benchmarking/gc_quantification/{gcs,outlines}.rds
# Outputs:  extended_figures/fig5ext_gc_gallery/fig5ext_gc_gallery_{platform}.pdf, {platform}_{animal}_{map,gallery}.pdf, gc_zone_fractions.csv, gc_both_zones_animal.csv

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(ggplot2)
  library(patchwork)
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
  make_option("--out_dir", type = "character", default = "extended_figures/fig5ext_gc_gallery")
)))

# --config: comma-separated YAML files, merged in order (as Snakemake --configfile)
read_config <- function(paths) Reduce(modifyList, lapply(strsplit(paths, ",")[[1]], yaml::read_yaml))
cfg <- read_config(opt$config)
gg <- cfg$gc_gallery; gz <- cfg$gc_zonation; cte <- cfg$cell_type_embedding
map_cfg <- cte$spatial$map
animals <- unlist(gg$animals)
keys <- set_names(map_chr(cte$platforms[unlist(gg$platforms)], "label"), unlist(gg$platforms))
zone_keys <- intersect(names(keys), unlist(gz$platforms))
unassigned <- gz$unassigned_label
zone_levels <- c("DZ", "LZ", unassigned)
# GC B cell colour of pal_cell_type_display, alpha flattened on white (opaque on dark map backgrounds)
flatten <- function(col) { v <- col2rgb(col, alpha = TRUE)[, 1]; a <- v[4] / 255; rgb(t(round(a * v[1:3] + (1 - a) * 255)), maxColorValue = 255) }
pal_zone <- setNames(c(unname(pal_gc_zone[c("Dark zone", "Light zone")]), flatten(pal_cell_type_display[["GC B cells"]])), zone_levels)
n_col <- gg$n_col; n_row <- gg$n_row; n_show <- n_col * n_row
lab_h <- 0.22; strip_mm <- 3
gallery_h <- gg$gallery_mm / n_col * n_row * (1 + lab_h)
dot_mm <- unlist(gg$dot_mm)
out <- opt$out_dir
dir.create(out, recursive = TRUE, showWarnings = FALSE)
save_pdf <- function(p, name, w, h, bg = "transparent") {
  ggsave(file.path(out, paste0(name, ".pdf")), p, width = w, height = h, units = "mm", device = cairo_pdf, bg = bg)
  message("Saved: ", name, " (", round(w), " x ", round(h), " mm)")
}

# ---- Units, zones (k = zone_k rule labels; Visium HD original labels), GC membership ----
gcs <- readRDS(file.path(opt$gc_dir, "gcs.rds")) |>
  filter(run == "default", platform %in% keys, animal_id %in% animals) |> mutate(platform = as.character(platform))
outlines <- readRDS(file.path(opt$gc_dir, "outlines.rds")) |>
  map(\(d) filter(d, platform %in% keys, animal_id %in% animals) |> mutate(platform = as.character(platform)))
rule_zones <- map_dfr(zone_keys, \(k) {
  z <- readRDS(file.path(opt$zone_dir, k, "zones.rds"))
  cl <- filter(z$clusters, k == gg$zone_k)
  tibble(platform = keys[[k]], cell = z$cells$cell, rule_zone = cl$zone[match(z$cells[[paste0("k", gg$zone_k)]], cl$column)])
})
cells <- map_dfr(names(keys), \(k) readRDS(file.path(opt$cte_dir, k, "gc_coords.rds")) |>
                   filter(in_tissue, animal_id %in% animals) |>
                   transmute(platform, animal_id, condition, cell, cell_type, x = unname(x), y = unname(y), gc_zone)) |>
  left_join(rule_zones, by = c("platform", "cell")) |>
  mutate(gc_b = cell_type == "GC B cells",
         rule = platform %in% keys[zone_keys],
         zone = case_when(!gc_b ~ NA_character_,
                          rule ~ coalesce(rule_zone, unassigned),
                          .default = coalesce(unlist(gg$visiumhd_zones)[gc_zone], unassigned))) |>
  select(-gc_zone, -rule_zone, -rule)
print(count(filter(cells, gc_b), platform, zone))

# Even-odd ray casting
in_polygon <- function(x, y, px, py) {
  inside <- logical(length(x)); j <- length(px)
  for (i in seq_along(px)) {
    cross <- (py[i] > y) != (py[j] > y) & x < (px[j] - px[i]) * (y - py[i]) / (py[j] - py[i]) + px[i]
    inside <- xor(inside, cross); j <- i
  }
  inside
}
assign_gc <- function(d, o) {
  gc <- integer(nrow(d))
  for (p in split(o, list(o$gc_id, o$part), drop = TRUE)) {
    i <- which(d$x >= min(p$x) & d$x <= max(p$x) & d$y >= min(p$y) & d$y <= max(p$y))
    gc[i[in_polygon(d$x[i], d$y[i], p$x, p$y)]] <- p$gc_id[1]
  }
  gc
}
cells <- cells |> group_by(platform, animal_id) |>
  group_modify(\(d, k) mutate(d, gc_id = if_else(d$gc_b, assign_gc(d, filter(outlines$gc, platform == k$platform, animal_id == k$animal_id)), 0L))) |>
  ungroup()

# ---- Shown GCs: >= min_gc_b GC B units (segmentation count), largest n_show by area ----
gcs <- gcs |> mutate(eligible = n_gc_b >= gg$min_gc_b) |> arrange(platform, animal_id, desc(area_um2)) |>
  mutate(shown = eligible & cumsum(eligible) <= n_show, .by = c(platform, animal_id))
print(as.data.frame(summarise(gcs, n_gc = n(), n_small = sum(!eligible), n_shown = sum(shown), .by = c(platform, animal_id))))

# ---- Per-GC zone fractions (CSV only) ----
per_gc <- cells |> filter(gc_b, gc_id > 0) |> count(platform, animal_id, gc_id, zone) |>
  pivot_wider(names_from = zone, values_from = n, values_fill = 0)
for (z in zone_levels) if (!z %in% names(per_gc)) per_gc[[z]] <- 0L
per_gc <- select(gcs, platform, animal_id, condition, gc_id, area_um2, diameter_um, n_gc_b_segmentation = n_gc_b, eligible, shown) |>
  left_join(per_gc, by = c("platform", "animal_id", "gc_id")) |>
  mutate(across(all_of(zone_levels), \(v) coalesce(v, 0L)), n_gc_b = DZ + LZ + .data[[unassigned]],
         dz_frac = DZ / n_gc_b, lz_frac = LZ / n_gc_b, both_zones = dz_frac >= gg$min_zone_frac & lz_frac >= gg$min_zone_frac) |>
  select(platform, animal_id, condition, gc_id, area_um2, diameter_um, n_gc_b, n_gc_b_segmentation, n_dz = DZ, n_lz = LZ,
         n_unassigned = all_of(unassigned), dz_frac, lz_frac, both_zones, eligible, shown)
both <- per_gc |> filter(eligible) |>
  summarise(n_gc = n(), n_both = sum(both_zones), pct_both = 100 * n_both / n_gc, median_dz_frac = median(dz_frac), .by = c(platform, animal_id, condition))
write.csv(per_gc, file.path(out, "gc_zone_fractions.csv"), row.names = FALSE)
write.csv(both, file.path(out, "gc_both_zones_animal.csv"), row.names = FALSE)
print(as.data.frame(both), digits = 3)

# ---- Display orientation (as fig5ext_gc_quantification orient()) ----
orient <- function(x, y, key, animal, centre) {
  t <- cte$spatial$display[[key]][[animal]] %||% list()
  x <- x - centre[1]; y <- y - centre[2]
  if (isTRUE(t$mirror)) x <- -x
  a <- (t$rotate %||% 0) * pi / 180
  list(x = x * cos(a) - y * sin(a), y = x * sin(a) + y * cos(a))
}
centres <- summarise(outlines$tissue, cx = mean(range(x)), cy = mean(range(y)), .by = c(platform, animal_id))
oriented <- function(d) {
  d |> group_by(platform, animal_id) |>
    group_modify(\(g, k) {
      cen <- unlist(filter(centres, platform == k$platform, animal_id == k$animal_id)[c("cx", "cy")])
      o <- orient(g$x, g$y, names(keys)[keys == k$platform], k$animal_id, cen)
      mutate(g, x = o$x, y = o$y)
    }) |> ungroup()
}
cells <- oriented(cells)
gc_poly <- oriented(outlines$gc) |> mutate(group = paste(gc_id, part))
half <- max(abs(unlist(oriented(outlines$tissue)[c("x", "y")]))) * (1 + map_cfg$pad)

# ---- Panels ----
plot_map <- function(platform, animal) {
  d <- filter(cells, platform == !!platform, animal_id == animal) |> mutate(label = sprintf("%s %s", platform, toupper(animal)))
  bx <- half * 0.92 - c(gg$scale_bar_um, 0); by <- -half * 0.92; cap <- 0.03 * half
  bar <- tibble(x = c(bx[1], bx[1], bx[2]), xend = c(bx[2], bx[1], bx[2]), y = c(by, by - cap, by - cap), yend = c(by, by + cap, by + cap))
  ggplot() +
    geom_scattermore(data = filter(d, !gc_b), aes(x, y), colour = "#3d3d3d", pointsize = map_cfg$raster_pointsize,
                     pixels = rep(map_cfg$raster_pixels, 2)) +
    geom_scattermore(data = filter(d, gc_b), aes(x, y, colour = zone), pointsize = map_cfg$raster_pointsize,
                     pixels = rep(map_cfg$raster_pixels, 2)) +
    geom_polygon(data = filter(gc_poly, platform == !!platform, animal_id == animal), aes(x, y, group = group),
                 fill = NA, colour = "white", linewidth = 0.15) +
    geom_segment(data = bar, aes(x = x, xend = xend, y = y, yend = yend), colour = "white", linewidth = 0.4) +
    facet_wrap(~ label) +
    scale_colour_manual(values = pal_zone, guide = "none") +
    coord_fixed(xlim = c(-half, half), ylim = c(-half, half), expand = FALSE) +
    theme_void(base_size = 6, base_family = "Arial") +
    theme(panel.background = element_rect(fill = "black", colour = NA),
          strip.background = element_rect(colour = "black", fill = "white"),
          strip.text = element_text(size = 6, face = "bold", margin = margin(0.6, 0, 0.6, 0, "mm")))
}
# One panel on a fixed n_col x n_row grid (tile = 1 unit, label strip lab_h above) so tiles match across rows and pages;
# units as fixed-size dots (dot_mm on the page, not scaled with the GC)
plot_gallery <- function(platform, animal) {
  key <- names(keys)[keys == platform]
  g <- filter(gcs, platform == !!platform, animal_id == animal, shown) |> arrange(desc(area_um2)) |>
    mutate(i = row_number() - 1, x0 = i %% n_col + 0.5, top = -(i %/% n_col) * (1 + lab_h), y0 = top - lab_h - 0.5)
  o <- filter(gc_poly, platform == !!platform, animal_id == animal, gc_id %in% g$gc_id)
  win <- o |> summarise(cx = mean(range(x)), cy = mean(range(y)), h = max(diff(range(x)), diff(range(y))) / 2 * 1.08, .by = gc_id) |>
    left_join(select(g, gc_id, x0, y0), by = "gc_id")
  s <- 0.47
  d <- filter(cells, platform == !!platform, animal_id == animal)
  units <- map_dfr(seq_len(nrow(win)), \(j) {
    w <- win[j, ]; m <- w$h * 0.97
    filter(d, abs(x - w$cx) <= m, abs(y - w$cy) <= m) |>
      arrange(gc_b) |>
      transmute(x = w$x0 + (x - w$cx) / w$h * s, y = w$y0 + (y - w$cy) / w$h * s,
                col = if_else(gc_b, pal_zone[zone], "#3d3d3d"))
  })
  lines <- left_join(o, win, by = "gc_id") |> mutate(x = x0 + (x - cx) / h * s, y = y0 + (y - cy) / h * s)
  present <- intersect(zone_levels, filter(cells, platform == !!platform, gc_b)$zone)
  ggplot() +
    geom_rect(data = g, aes(xmin = x0 - s, xmax = x0 + s, ymin = y0 - s, ymax = y0 + s), fill = "black") +
    geom_point(data = units, aes(x, y, colour = col), size = dot_mm[[key]], shape = 16, stroke = 0) +
    geom_path(data = lines, aes(x, y, group = paste(gc_id, part)), colour = "white", linewidth = 0.15, linetype = "22") +
    geom_text(data = g, aes(x0, top - lab_h / 2, label = sprintf("GC %d · %.3f mm²", gc_id, area_um2 / 1e6)), size = 3.3 / .pt, family = "Arial") +
    # Off-panel points carry the zone key
    geom_point(data = tibble(zone = factor(present, zone_levels)), aes(x = -10, y = -10, fill = zone), shape = 22, colour = "transparent", size = 2) +
    scale_colour_identity() +
    scale_fill_manual(values = pal_zone, name = NULL, drop = TRUE) +
    coord_fixed(xlim = c(0, n_col), ylim = c(-n_row * (1 + lab_h), 0), expand = FALSE, clip = "on") +
    theme_void(base_size = 6, base_family = "Arial") +
    theme(legend.text = element_text(size = 6), legend.key.size = unit(3, "mm"))
}

# ---- Pages: one per platform, tags A-D on each ----
build_page <- function(key) {
  platform <- keys[[key]]
  rows <- imap(animals, \(a, i) {
    m <- plot_map(platform, a)
    gal <- plot_gallery(platform, a)
    save_pdf(m, sprintf("%s_%s_map", key, a), gg$map_mm, gg$map_mm + strip_mm)
    save_pdf(gal + theme(legend.position = "none"), sprintf("%s_%s_gallery", key, a), gg$gallery_mm, gallery_h)
    (m + labs(tag = LETTERS[i]) + theme(plot.tag = element_text(size = dims$tagsize, face = dims$tagface))) + gal +
      plot_layout(widths = c(gg$page_mm[[1]] - gg$gallery_mm - 2, gg$gallery_mm + 2))
  })
  p <- wrap_plots(rows, ncol = 1, heights = rep(gg$row_mm, length(animals)), guides = "collect") &
    theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1, "mm"))
  stopifnot(gg$page_mm[[1]] <= assembled_max_mm[["width"]], gg$page_mm[[2]] <= assembled_max_mm[["height"]])
  save_pdf(p, paste0("fig5ext_gc_gallery_", key), gg$page_mm[[1]], gg$page_mm[[2]], bg = "white")
}
walk(names(keys), build_page)
