# Purpose:  Fig 4 extended: cell type maps of every sample on every platform (fig4_cell_type_maps style, one row per platform) and cell type composition per sample.
# Supports: fig4.R — fig4_cell_type_maps, fig4_cell_type_proportions.
# Inputs:   config/config.yaml (cell_type_maps_all, cell_type_embedding), results/03_benchmarking/cell_type_embedding/{platform}/{gc_coords,composition}.rds
# Outputs:  extended_figures/fig4ext_cell_type_maps_all/{fig4ext_cell_type_maps_all,maps,composition}.pdf

suppressPackageStartupMessages({
  library(dplyr)
  library(purrr)
  library(ggplot2)
  library(patchwork)
  library(scattermore)
  library(gtable)
  library(optparse)
})

source("04_manuscript/R/utils/theme.R")
source("04_manuscript/R/utils/palettes.R")
source("04_manuscript/R/utils/plot_helpers.R")
source("04_manuscript/R/utils/extended_helpers.R")

opt <- parse_args(OptionParser(option_list = list(
  make_option("--config", type = "character", default = "config/config.yaml"),
  make_option("--cte_dir", type = "character", default = "results/03_benchmarking/cell_type_embedding"),
  make_option("--out_dir", type = "character", default = "extended_figures/fig4ext_cell_type_maps_all")
)))

# --config: comma-separated YAML files, merged in order (as Snakemake --configfile)
read_config <- function(paths) Reduce(modifyList, lapply(strsplit(paths, ",")[[1]], yaml::read_yaml))
cfg <- read_config(opt$config)
cte <- cfg$cell_type_embedding; cts <- cte$spatial; map_cfg <- cts$map; cm <- cfg$cell_type_maps_all
platforms <- unlist(cm$platforms)
labels <- map_chr(cte$platforms[platforms], "label")
dir.create(opt$out_dir, recursive = TRUE, showWarnings = FALSE)
cairo_pdf(tempfile(fileext = ".pdf"))  # text measured with Arial

# Mirror x, then rotate anticlockwise about the tissue centre (as fig4_cell_type_maps)
orient <- function(d, platform, animal) {
  t <- cts$display[[platform]][[animal]] %||% list()
  x <- d$x - mean(range(d$x)); y <- d$y - mean(range(d$y))
  if (isTRUE(t$mirror)) x <- -x
  a <- (t$rotate %||% 0) * pi / 180
  d$x <- x * cos(a) - y * sin(a); d$y <- x * sin(a) + y * cos(a); d
}

# ---- Data ----
maps <- map_dfr(platforms, \(p) readRDS(file.path(opt$cte_dir, p, "gc_coords.rds")) |>
                  filter(in_tissue) |>
                  transmute(platform = p, animal_id, cell_type, x = unname(x), y = unname(y)) |>
                  group_by(animal_id) |> group_modify(\(d, k) orient(d, p, k$animal_id)) |> ungroup())
unknown <- setdiff(maps$cell_type, cell_type_levels)
if (length(unknown)) stop("Cell types without a palette entry: ", paste(unknown, collapse = ", "))
animals <- order_animals(unique(maps$animal_id), unlist(cm$condition_order))
composition <- map_dfr(platforms, \(p) readRDS(file.path(opt$cte_dir, p, "composition.rds"))) |>
  mutate(platform = factor(platform, labels), animal = factor(toupper(animal_id), toupper(animals)),
         cell_type = factor(cell_type_display[cell_type], cell_type_display[cell_type_levels]))
stopifnot(!anyNA(composition$animal), !anyNA(composition$cell_type))

# One square window for all tiles (shared scale); scale bar bottom right of every tile, as fig4_cell_type_maps
half <- max(abs(c(maps$x, maps$y))) * (1 + map_cfg$pad)
bar_x <- half * 0.92 - c(map_cfg$scale_bar_um, 0)
bar_y <- -half * 0.92
cap <- 0.03 * half
bar <- tibble(x = c(bar_x[1], bar_x[1], bar_x[2]), xend = c(bar_x[2], bar_x[1], bar_x[2]),
              y = c(bar_y, bar_y - cap, bar_y - cap), yend = c(bar_y, bar_y + cap, bar_y + cap))

set.seed(map_cfg$seed)
maps <- maps |>
  slice_sample(prop = 1) |>
  mutate(platform = factor(labels[platform], labels), animal = factor(toupper(animal_id), toupper(animals)),
         cell_type = factor(cell_type_display[cell_type], cell_type_display[cell_type_levels]))

# ---- A: one row of tiles per platform; tiles as large as maps_w_mm allows ----
# Point size scaled with raster resolution, keeping fig4_cell_type_maps proportions
pointsize <- map_cfg$raster_pointsize * cm$raster_pixels / map_cfg$raster_pixels
text_7 <- theme(axis.text = element_text(size = 7, colour = "black"), axis.title = element_text(size = 7, colour = "black"),
                strip.text = element_text(size = 7, colour = "black"), legend.text = element_text(size = 7),
                legend.title = element_text(size = 7, face = "bold"))
theme_map <- theme_sb() + text_7 + theme(
  axis.text = element_blank(), axis.ticks = element_blank(), axis.title.x = element_blank(),
  axis.title.y = element_text(face = "bold", angle = 90, margin = margin(r = 1, unit = "mm")),
  panel.background = element_rect(fill = "black", colour = NA), panel.border = element_blank(),
  plot.background = element_blank(), plot.margin = margin(0, 0, 0, 0),
  strip.background = element_blank(), strip.text = element_text(margin = margin(b = 0.5, unit = "mm")),
  panel.spacing = unit(cm$spacing_mm, "mm"), legend.position = "none")

map_row <- function(pf, tile) {
  d <- filter(maps, platform == pf) |> droplevels()
  p <- ggplot(d, aes(x, y, colour = cell_type)) +
    geom_scattermore(pointsize = pointsize, pixels = rep(cm$raster_pixels, 2)) +
    geom_segment(data = bar, aes(x = x, xend = xend, y = y, yend = yend), inherit.aes = FALSE,
                 colour = "white", linewidth = 0.4) +
    facet_wrap(~ animal, nrow = 1) +
    scale_colour_manual(values = pal_cell_type_display) +
    coord_fixed(xlim = c(-half, half), ylim = c(-half, half), expand = FALSE) +
    labs(y = pf) +
    theme_map
  g <- ggplotGrob(p)
  panels <- g$layout[grepl("^panel", g$layout$name), ]
  g$widths[unique(panels$l)] <- unit(tile, "mm")
  g$heights[unique(panels$t)] <- unit(tile, "mm")
  g
}
mm_w <- function(g) grid::convertWidth(sum(g$widths), "mm", valueOnly = TRUE)
mm_h <- function(g) grid::convertHeight(sum(g$heights), "mm", valueOnly = TRUE)

# Tile size: widest row (most samples) fills maps_w_mm
n_max <- max(count(distinct(maps, platform, animal), platform)$n)
widest <- names(which.max(table(distinct(maps, platform, animal)$platform)))
tile <- (cm$maps_w_mm - (mm_w(map_row(widest, 10)) - n_max * 10)) / n_max

# Shared cell type legend (all cell types present on any platform)
legend_grob <- local({
  p <- ggplot(maps, aes(x, y, colour = cell_type)) + geom_point() +
    scale_colour_manual(values = pal_cell_type_display, drop = TRUE) +
    guides(colour = guide_legend(ncol = cm$legend_ncol, override.aes = list(size = 2.5, shape = 15))) +
    labs(colour = "Cell type") + theme_sb() + text_7 +
    theme(legend.key.size = unit(3, "mm"), legend.background = element_blank(), legend.margin = margin(0, 0, 0, 0))
  g <- ggplotGrob(p); g$grobs[[grep("guide-box-right", g$layout$name)]]
})

# Rows left-aligned; legend centred in the space right of the first row (sample labels to tile bottom)
rows <- map(labels, map_row, tile = tile)
row_w <- map_dbl(rows, mm_w)
row_h <- map_dbl(rows, mm_h)
rows <- map2(unname(rows), seq_along(rows), \(g, i) {
  g <- gtable_add_cols(g, unit(1, "null"))
  if (i > 1) return(g)
  rows_used <- g$layout[grepl("^(panel|strip-t)", g$layout$name), ]
  gtable_add_grob(g, legend_grob, t = min(rows_used$t), b = max(rows_used$b), l = ncol(g), name = "legend")
})
legend_mm <- c(w = mm_w(legend_grob), h = mm_h(legend_grob))
stopifnot(legend_mm[["w"]] <= cm$maps_w_mm - row_w[1], legend_mm[["h"]] <= row_h[1])
gap <- cm$row_gap_mm
maps_gt <- gtable(widths = unit(1, "null"), heights = unit(head(c(rbind(row_h, gap)), -1), "mm"))
for (i in seq_along(rows)) maps_gt <- gtable_add_grob(maps_gt, rows[[i]], t = 2 * i - 1, l = 1)
maps_h <- sum(row_h) + gap * (length(rows) - 1)
message(sprintf("Tile %.2f mm; maps %.1f mm tall; row widths %s mm; legend %.0f x %.0f mm; window %.0f um",
                tile, maps_h, paste(round(row_w, 1), collapse = ", "), legend_mm[["w"]], legend_mm[["h"]], 2 * half))

# ---- B: composition per sample ----
p_bars <- ggplot(composition, aes(animal, prop, fill = cell_type)) +
  geom_col(width = cm$bar_width) +
  facet_grid(. ~ platform, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = pal_cell_type_display, guide = "none") +
  scale_y_continuous(expand = expansion(0), breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1")) +
  coord_cartesian(clip = "off") +
  labs(x = NULL, y = "Cell type proportion") +
  theme_sb() + theme_ext + text_7 +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.spacing = unit(2, "mm"),
        plot.background = element_blank())

# ---- Save ----
dev.off()
save_pdf <- function(p, name, w, h) {
  ggsave(file.path(opt$out_dir, paste0(name, ".pdf")), p, width = w, height = h, units = "mm", device = cairo_pdf, bg = "transparent")
  message("Saved: ", name, sprintf(" (%.1f x %.1f mm)", w, h))
}
save_pdf(wrap_elements(full = maps_gt), "maps", cm$page_w_mm, maps_h)
# Bars: whole panel B bars_h_mm tall (fixed heights size panel areas only)
probe <- 50
bars_panel_h <- probe + cm$bars_h_mm - layout_height_mm(p_bars + plot_layout(heights = unit(probe, "mm")), cm$page_w_mm)
p_bars_fixed <- p_bars + plot_layout(heights = unit(bars_panel_h, "mm"))
save_pdf(p_bars_fixed, "composition", cm$page_w_mm, cm$bars_h_mm)
p_page <- wrap_elements(full = maps_gt) / p_bars + plot_layout(heights = unit(c(maps_h, bars_panel_h), "mm"))
page_h <- ceiling(layout_height_mm(tag_panels(p_page), cm$page_w_mm))
message(sprintf("Bars panel %.1f mm; page height %d mm", bars_panel_h, page_h))
save_assembled(p_page, file.path(opt$out_dir, "fig4ext_cell_type_maps_all.pdf"), cm$page_w_mm, page_h)
