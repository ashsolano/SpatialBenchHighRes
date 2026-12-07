# Purpose:  Fig 5 extended: GC segmentation maps (WT709, WT713, KO167, KO168, all platforms); GC density and GC diameter on all platforms (WT, KO and CTRL; Visium HD WT and KO only).
# Supports: fig5.R — fig5_gc_density, fig5_gc_diameter.
# Inputs:   config/config.yaml (gc_quantification, cell_type_embedding), results/03_benchmarking/gc_quantification/{animals,gcs,outlines}.rds
# Outputs:  extended_figures/fig5ext_gc_quantification/{maps,density,diameter,fig5ext_gc_quantification}.pdf

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(ggplot2)
  library(optparse)
  library(yaml)
})

source("04_manuscript/R/utils/theme.R")
source("04_manuscript/R/utils/palettes.R")
source("04_manuscript/R/utils/plot_helpers.R")

opt <- parse_args(OptionParser(option_list = list(
  make_option("--config", type = "character", default = "config/config.yaml"),
  make_option("--gc_dir", type = "character", default = "results/03_benchmarking/gc_quantification"),
  make_option("--out_dir", type = "character", default = "extended_figures/fig5ext_gc_quantification")
)))

# --config: comma-separated YAML files, merged in order (as Snakemake --configfile)
read_config <- function(paths) Reduce(modifyList, lapply(strsplit(paths, ",")[[1]], read_yaml))
cfg <- read_config(opt$config)
gcq <- cfg$gc_quantification
cte <- cfg$cell_type_embedding
keys <- unlist(cte$spatial$platforms)
platform_levels <- map_chr(cte$platforms[keys], "label")
pal_platform <- setNames(unname(pal_muted[map_chr(cte$platforms[keys], "key")]), platform_levels)
key_of <- setNames(keys, platform_levels)
conditions <- c(wt = "WT", ko = "KO", ctrl = "CTRL")
dir.create(opt$out_dir, recursive = TRUE, showWarnings = FALSE)

read_gc <- function(file) readRDS(file.path(opt$gc_dir, file)) |> mutate(platform = factor(platform, platform_levels))
save_panel <- function(p, name, width, height) {
  ggsave(file.path(opt$out_dir, paste0(name, ".pdf")), p,
         width = width, height = height, units = "mm", device = cairo_pdf, bg = "transparent")
  message("Saved: ", name, ".pdf")
}
animals <- filter(read_gc("animals.rds"), run == "default")
gcs <- filter(read_gc("gcs.rds"), run == "default")
outlines <- readRDS(file.path(opt$gc_dir, "outlines.rds"))

# ---- density, diameter: WT, KO, CTRL on all platforms (Visium HD has no CTRL) ----
by_condition <- function(d) filter(d, condition %in% names(conditions)) |> mutate(condition = factor(condition, names(conditions)))
# free x: each platform shows only its own conditions
facet_platform <- facet_grid(~ platform, scales = "free_x", space = "free_x")

p_density <- plot_gc_density(by_condition(animals), conditions) + facet_platform
p_diameter <- plot_gc_diameter(by_condition(gcs), conditions) + facet_platform
save_panel(p_density, "density", 65, 40)
save_panel(p_diameter, "diameter", 65, 40)

# ---- maps: GC outlines in display orientation (as fig5.R orient()) ----
orient <- function(x, y, key, animal, centre) {
  t <- cte$spatial$display[[key]][[animal]] %||% list()
  x <- x - centre[1]; y <- y - centre[2]
  if (isTRUE(t$mirror)) x <- -x
  a <- (t$rotate %||% 0) * pi / 180
  list(x = x * cos(a) - y * sin(a), y = x * sin(a) + y * cos(a))
}

map_animals <- unlist(gcq$map_animals)
tissue <- outlines$tissue |> filter(animal_id %in% map_animals) |> mutate(platform = factor(platform, platform_levels))
centres <- summarise(tissue, cx = mean(range(x)), cy = mean(range(y)), .by = c(platform, animal_id))
oriented <- function(d) {
  d |> group_by(platform, animal_id) |>
    group_modify(\(g, k) {
      cen <- unlist(filter(centres, platform == k$platform, animal_id == k$animal_id)[c("cx", "cy")])
      o <- orient(g$x, g$y, key_of[[as.character(k$platform)]], k$animal_id, cen)
      mutate(g, x = o$x, y = o$y)
    }) |>
    ungroup() |>
    mutate(animal = factor(toupper(animal_id), toupper(map_animals)))
}

tissue <- oriented(tissue) |> mutate(group = paste(platform, animal, part))
gc_poly <- outlines$gc |> filter(animal_id %in% map_animals) |> mutate(platform = factor(platform, platform_levels)) |>
  oriented() |> mutate(group = paste(platform, animal, gc_id, part))
# Light colours of Polychrome 36, drawn at random per GC
pc <- palette.colors(palette = "Polychrome 36")
gc_cols <- pc[colSums(col2rgb(pc) * c(0.299, 0.587, 0.114)) > 110]
set.seed(1)
gc_poly$fill <- sample(gc_cols, n_distinct(gc_poly$group), replace = TRUE)[match(gc_poly$group, unique(gc_poly$group))]
# GC ids just above each GC (radius from GC area)
gc_lab <- gcs |> filter(animal_id %in% map_animals) |> select(platform, animal_id, gc_id, x, y, area_um2) |>
  oriented() |> mutate(y = y + sqrt(area_um2 / pi) + 25)

half <- max(abs(c(tissue$x, tissue$y))) * 1.02
bar <- tissue |> distinct(platform, animal) |> mutate(xend = 0.93 * half, x = xend - gcq$scale_bar_um, y = -0.92 * half)
cap <- 0.025 * half
p_maps <- ggplot() +
  geom_polygon(data = gc_poly, aes(x, y, group = group, fill = fill), colour = "white", linewidth = 0.1) +
  geom_path(data = tissue, aes(x, y, group = group), colour = "white", linewidth = 0.25) +
  geom_text(data = gc_lab, aes(x, y, label = gc_id), colour = "white", size = 3 / .pt, vjust = 0) +
  geom_segment(data = bar, aes(x = x, xend = xend, y = y, yend = y), colour = "white", linewidth = 0.5) +
  geom_segment(data = pivot_longer(bar, c(x, xend), values_to = "bx"), aes(x = bx, xend = bx, y = y - cap, yend = y + cap),
               colour = "white", linewidth = 0.5) +
  facet_grid(platform ~ animal, switch = "y") +
  scale_fill_identity() +
  coord_equal(xlim = c(-half, half), ylim = c(-half, half), expand = FALSE) +
  theme_void(base_size = 7) +
  theme(panel.background = element_rect(fill = "black", colour = NA), panel.spacing.x = unit(0, "mm"),
        panel.spacing.y = unit(1, "mm"), strip.background = element_rect(fill = "#d0d0d0", colour = NA),
        strip.text = element_text(size = 7, face = "bold", margin = margin(0.8, 0.8, 0.8, 0.8, "mm")),
        strip.text.y.left = element_text(angle = 90), strip.switch.pad.grid = unit(0.6, "mm"))

# Strip backgrounds as rounded rectangles (as fig5.R strip()); platform colours on rows
# Cairo device so strip text is measured with the Arial metrics used in the PDFs (and no Rplots.pdf)
cairo_pdf(file.path(tempdir(), "measure.pdf"))
g_maps <- ggplotGrob(p_maps)
for (side in c("t", "l")) {
  idx <- grep(paste0("^strip-", side), g_maps$layout$name)
  idx <- idx[if (side == "t") order(g_maps$layout$l[idx]) else order(g_maps$layout$t[idx])]
  for (k in seq_along(idx)) {
    fill <- if (side == "l") pal_platform[[k]] else "#d0d0d0"
    g_maps$grobs[[idx[k]]]$grobs[[1]]$children[[1]] <- grid::roundrectGrob(r = unit(0.6, "mm"), gp = grid::gpar(fill = fill, col = NA))
  }
}
save_panel(g_maps, "maps", 160, 125)

# ---- Assembled: A maps; B density and diameter ----
save_assembled(wrap_elements(full = g_maps) / wrap_elements(full = p_density | p_diameter) + plot_layout(heights = c(142, 60)),
               file.path(opt$out_dir, "fig5ext_gc_quantification.pdf"), 180, 205)
invisible(dev.off())
