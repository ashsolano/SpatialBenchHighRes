# Purpose:  Fig 4 extended: Fcer2a (CD23) spatial maps of WT709, WT713, KO167 and KO168 on every platform (gene from config fcer2a_maps), fig4_tbx21_maps style, fig5ext_gc_quantification framing.
# Supports: fig4.R — fig4_tbx21_maps.
# Inputs:   config/config.yaml (fcer2a_maps, cell_type_embedding), results/03_benchmarking/cell_type_embedding/{platform}/gc_coords.rds, results/03_benchmarking/spatial_gene_expression/{platform}/expression.rds, results/03_benchmarking/gc_quantification/outlines.rds
# Outputs:  extended_figures/fig4ext_fcer2a_maps/fig4ext_fcer2a_maps.pdf

suppressPackageStartupMessages({
  library(dplyr)
  library(purrr)
  library(ggplot2)
  library(scattermore)
  library(gtable)
  library(optparse)
})

source("04_manuscript/R/utils/theme.R")
source("04_manuscript/R/utils/palettes.R")
source("04_manuscript/R/utils/spatial_maps.R")

opt <- parse_args(OptionParser(option_list = list(
  make_option("--config", type = "character", default = "config/config.yaml"),
  make_option("--cte_dir", type = "character", default = "results/03_benchmarking/cell_type_embedding"),
  make_option("--expr_dir", type = "character", default = "results/03_benchmarking/spatial_gene_expression"),
  make_option("--gc_dir", type = "character", default = "results/03_benchmarking/gc_quantification"),
  make_option("--out_dir", type = "character", default = "extended_figures/fig4ext_fcer2a_maps")
)))

# --config: comma-separated YAML files, merged in order (as Snakemake --configfile)
read_config <- function(paths) Reduce(modifyList, lapply(strsplit(paths, ",")[[1]], yaml::read_yaml))
cfg <- read_config(opt$config)
fm <- cfg$fcer2a_maps; cte <- cfg$cell_type_embedding; cts <- cte$spatial; ex <- cte$expression; emap <- ex$map
keys <- unlist(fm$platforms)
labels <- map_chr(cte$platforms[keys], "label")
key_of <- setNames(keys, labels)
animals <- unlist(fm$animals)
dir.create(opt$out_dir, recursive = TRUE, showWarnings = FALSE)
cairo_pdf(tempfile(fileext = ".pdf"))  # text measured with Arial

# ---- Framing (as fig5ext_gc_quantification): tissue outline centres, one window over all oriented outlines ----
tissue <- readRDS(file.path(opt$gc_dir, "outlines.rds"))$tissue |>
  mutate(platform = as.character(platform)) |>
  filter(platform %in% labels, animal_id %in% animals)
centres <- summarise(tissue, cx = mean(range(x)), cy = mean(range(y)), .by = c(platform, animal_id))
if (nrow(centres) != length(labels) * length(animals)) stop("Tissue outlines missing for some platform x animal")
oriented <- function(d) {
  d |> group_by(platform, animal_id) |>
    group_modify(\(g, k) {
      cen <- filter(centres, platform == k$platform, animal_id == k$animal_id)
      orient_display(g, cts$display[[key_of[[k$platform]]]][[k$animal_id]], c(cen$cx, cen$cy))
    }) |>
    ungroup()
}
half <- max(abs(unlist(oriented(tissue)[c("x", "y")]))) * (1 + fm$pad)
bar <- scale_bar(half, cts$map$scale_bar_um)
pixels <- round(2 * half / fm$raster_um_per_px)

# ---- Data: in-tissue units of gc_coords with their expression ----
units <- map_dfr(keys, \(k) {
  coords <- readRDS(file.path(opt$cte_dir, k, "gc_coords.rds")) |>
    filter(in_tissue, animal_id %in% animals) |>
    transmute(platform = labels[[k]], animal_id, cell, x = unname(x), y = unname(y))
  expr <- readRDS(file.path(opt$expr_dir, k, "expression.rds")) |> filter(gene == fm$gene)
  if (!nrow(expr)) stop(fm$gene, " not in spatial_gene_expression for ", k)
  d <- inner_join(coords, select(expr, cell, counts, logexpr), by = "cell", relationship = "one-to-one")
  if (nrow(d) != nrow(coords)) stop(nrow(coords) - nrow(d), " ", k, " units have no expression")
  d
}) |>
  oriented() |>
  mutate(animal = factor(toupper(animal_id), toupper(animals)))
if (!all(abs(c(units$x, units$y)) < half)) stop("Units outside the map window")

detected <- units |>
  summarise(n = n(), pct_detected = round(100 * mean(counts >= ex$min_count), 1), .by = c(platform, animal_id))
print(as.data.frame(detected))

# ---- Maps: one row per platform with its own colour limit ----
pal_platform <- setNames(unname(pal_muted[map_chr(cte$platforms[keys], "key")]), labels)
strip_fill <- "#d0d0d0"

map_row <- function(pf, first) {
  d <- filter(units, platform == pf) |> mutate(platform = factor(platform, labels))
  upper <- expression_upper(d, ex$min_count, emap$upper_q)
  message(sprintf("%s: colour limits 0 - %.2f (q%.3g of detected units)", pf, upper, emap$upper_q))
  p <- ggplot(d, aes(x, y)) +
    expression_layers(d, emap, ex$min_count, upper, cts$map$raster_pointsize, emap$pointsize[[key_of[[pf]]]], pixels) +
    geom_segment(data = bar, aes(x = x, xend = xend, y = y, yend = yend), colour = "white", linewidth = 0.4) +
    geom_text(data = distinct(d, platform, animal) |> mutate(x = -half * 0.92, y = half * 0.92), label = fm$gene,
              fontface = "italic", colour = "white", size = 7 / .pt, hjust = 0, vjust = 1, family = "Arial") +
    facet_grid(platform ~ animal, switch = "y") +
    coord_fixed(xlim = c(-half, half), ylim = c(-half, half), expand = FALSE) +
    theme_sb() +
    theme(
      axis.text             = element_blank(),
      axis.ticks            = element_blank(),
      axis.title            = element_blank(),
      panel.background      = element_rect(fill = "black", colour = NA),
      panel.border          = element_blank(),
      plot.background       = element_blank(),
      plot.margin           = margin(0, 0, 0, 0),
      panel.spacing         = unit(fm$spacing_mm, "mm"),
      strip.background      = element_rect(fill = strip_fill, colour = NA),
      strip.text            = element_text(size = 7, face = "bold", colour = "black", margin = margin(0.8, 0.8, 0.8, 0.8, "mm")),
      strip.text.y.left     = element_text(angle = 90),
      strip.placement       = "outside",
      strip.switch.pad.grid = unit(0.6, "mm"),
      strip.text.x          = if (first) element_text() else element_blank(),
      strip.background.x    = if (first) element_rect(fill = strip_fill, colour = NA) else element_blank(),
      legend.title          = element_text(size = 7),
      legend.text           = element_text(size = 7)
    )
  g <- ggplotGrob(p)
  panels <- g$layout[grepl("^panel", g$layout$name), ]
  g$widths[unique(panels$l)] <- unit(fm$tile_mm, "mm")
  g$heights[unique(panels$t)] <- unit(fm$tile_mm, "mm")
  round_strips(g, pal_platform[pf], strip_fill)
}
mm_w <- function(g) grid::convertWidth(sum(g$widths), "mm", valueOnly = TRUE)
mm_h <- function(g) grid::convertHeight(sum(g$heights), "mm", valueOnly = TRUE)

rows <- imap(unname(labels), \(pf, i) map_row(pf, i == 1))
row_w <- map_dbl(rows, mm_w)
row_h <- map_dbl(rows, mm_h)
title <- grid::textGrob(bquote(italic(.(fm$gene)) * " (" * .(fm$protein) * ")"), x = 0, hjust = 0,
                        gp = grid::gpar(fontsize = 7, fontfamily = "Arial"))
title_h <- 4
gap <- 2 * fm$spacing_mm

# Rows left-aligned (panels share the left strip width), title above
page <- gtable(widths = unit(max(row_w), "mm"),
               heights = unit(c(title_h, head(c(rbind(row_h, gap)), -1)), "mm"))
page <- gtable_add_grob(page, title, t = 1, l = 1)
for (i in seq_along(rows)) page <- gtable_add_grob(page, gtable_add_cols(rows[[i]], unit(1, "null")), t = 2 * i, l = 1)
page_w <- ceiling(max(row_w)); page_h <- ceiling(title_h + sum(row_h) + gap * (length(rows) - 1))
message(sprintf("Tile %.1f mm; window %.0f um; raster %d px; row widths %s mm; page %d x %d mm",
                fm$tile_mm, 2 * half, pixels, paste(round(row_w, 1), collapse = ", "), page_w, page_h))
invisible(dev.off())

# ---- Save ----
file <- file.path(opt$out_dir, "fig4ext_fcer2a_maps.pdf")
cairo_pdf(file, width = page_w / 25.4, height = page_h / 25.4, bg = "transparent")
grid::grid.draw(page)
invisible(dev.off())
message("Saved: ", basename(file), sprintf(" (%d x %d mm)", page_w, page_h))
