# Purpose: Figure 4 panels: cell type UMAPs, ASW, cell type spatial maps, cell type proportions and GC B cell proportion
# Inputs:  config/config.yaml (cell_type_embedding), results/03_benchmarking/cell_type_embedding/{platform}/
# Outputs: figures/fig4/fig4_{umaps,asw,cell_type_maps,cell_type_proportions,gc_b_proportion}.pdf

suppressPackageStartupMessages({
  library(dplyr)
  library(purrr)
  library(ggplot2)
  library(optparse)
  library(yaml)
  library(scattermore)
})

source("04_manuscript/R/utils/theme.R")
source("04_manuscript/R/utils/palettes.R")

opt <- parse_args(OptionParser(option_list = list(
  make_option("--config", type = "character", default = "config/config.yaml"),
  make_option("--input_dir", type = "character", default = "results/03_benchmarking/cell_type_embedding"),
  make_option("--out_dir", type = "character", default = "figures/fig4")
)))

# --config: comma-separated YAML files, merged in order (as Snakemake --configfile)
read_config <- function(paths) Reduce(modifyList, lapply(strsplit(paths, ",")[[1]], read_yaml))
cte <- read_config(opt$config)$cell_type_embedding
platforms <- names(cte$platforms)
platform_labels <- map_chr(cte$platforms, "label")
dir.create(opt$out_dir, recursive = TRUE, showWarnings = FALSE)

read_platforms <- function(file, keys = platforms) map_dfr(unlist(keys), \(p) readRDS(file.path(opt$input_dir, p, file)))

# ---- fig4_umaps ----
umap_coords <- read_platforms("umap_coords.rds")
unknown <- setdiff(umap_coords$cell_type, cell_type_levels)
if (length(unknown)) stop("Cell types without a palette entry: ", paste(unknown, collapse = ", "))

umap_cfg <- cte$umap
vector_labels <- platform_labels[unlist(umap_cfg$vector_platforms)]

# All cells in random order, so no cell type is drawn on top by row order
set.seed(umap_cfg$seed)
umap_df <- umap_coords |>
  slice_sample(prop = 1) |>
  mutate(platform  = factor(platform, platform_labels),
         cell_type = factor(cell_type_display[cell_type], cell_type_display[cell_type_levels]))

# Rasterised points for large platforms; vector squares for vector_platforms
# (cairo_pdf draws circles no smaller than 0.5 pt radius)
p_umaps <- ggplot(umap_df, aes(UMAP1, UMAP2, colour = cell_type)) +
  geom_scattermore(data = filter(umap_df, !platform %in% vector_labels),
                   pointsize = umap_cfg$raster_pointsize,
                   pixels = rep(umap_cfg$raster_pixels, 2)) +
  geom_point(data = filter(umap_df, platform %in% vector_labels),
             size = umap_cfg$vector_point_size, shape = 15, stroke = 0) +
  facet_wrap(~ platform, scales = "free", nrow = 1) +
  scale_colour_manual(values = pal_cell_type_display, breaks = cell_type_display[cell_type_levels]) +
  guides(colour = guide_legend(ncol = 2, override.aes = list(size = 2.5, alpha = 1, shape = 15))) +
  labs(colour = "Cell type") +
  theme_sb() +
  theme(
    aspect.ratio     = 1,
    axis.line        = element_line(colour = "black"),
    panel.border     = element_blank(),
    panel.background = element_blank(),
    plot.background  = element_blank(),
    strip.background = element_rect(colour = "black", fill = "white"),
    legend.title     = element_text(face = "bold"),
    legend.key.size  = unit(3, "mm")
  )

ggsave(file.path(opt$out_dir, "fig4_umaps.pdf"), p_umaps,
       width = dims$full_w, height = 45, units = "mm", device = cairo_pdf, bg = "white")
message("Saved: fig4_umaps.pdf")

# ---- fig4_asw ----
asw_df <- read_platforms("asw_summary.rds") |>
  mutate(platform = factor(platform, platform_labels))

p_asw <- ggplot(asw_df, aes(platform, asw, fill = platform_key)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = sprintf("%.2f", asw)), vjust = -0.4, size = dims$tagsize / 3) +
  scale_fill_platform() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(x = NULL, y = "ASW") +
  theme_sb() +
  theme(
    axis.text.x      = element_text(angle = 45, hjust = 1),
    axis.line        = element_line(colour = "black"),
    panel.border     = element_blank(),
    panel.background = element_blank(),
    plot.background  = element_blank(),
    legend.position  = "none"
  )

ggsave(file.path(opt$out_dir, "fig4_asw.pdf"), p_asw,
       width = 45, height = 35, units = "mm", device = cairo_pdf, bg = "transparent")
message("Saved: fig4_asw.pdf")

# ---- Shared: spatial and composition panels ----
condition_labels <- c(wt = "WT", ko = "KO", ctrl = "CTRL")
label_of <- function(keys) map_chr(cte$platforms[unlist(keys)], "label")

theme_fig4 <- theme(
  axis.line        = element_line(colour = "black"),
  panel.border     = element_blank(),
  panel.background = element_blank(),
  plot.background  = element_blank(),
  strip.background = element_rect(colour = "black", fill = "white"),
  panel.spacing    = unit(2, "mm")
)

# ---- fig4_cell_type_maps ----
cts <- cte$spatial
map_cfg <- cts$map
animals <- unlist(cts$animals)

# Mirror x, then rotate anticlockwise about the tissue centre
orient <- function(d, platform, animal) {
  t <- cts$display[[platform]][[animal]] %||% list()
  x <- d$x - mean(range(d$x)); y <- d$y - mean(range(d$y))
  if (isTRUE(t$mirror)) x <- -x
  a <- (t$rotate %||% 0) * pi / 180
  d$x <- x * cos(a) - y * sin(a)
  d$y <- x * sin(a) + y * cos(a)
  d
}

maps <- map_dfr(unlist(cts$platforms), \(p) read_platforms("spatial_coords.rds", p) |>
                  filter(in_tissue) |>
                  group_by(animal_id) |>
                  group_modify(\(d, k) orient(d, p, k$animal_id)) |>
                  ungroup())
unknown <- setdiff(maps$cell_type, cell_type_levels)
if (length(unknown)) stop("Cell types without a palette entry: ", paste(unknown, collapse = ", "))

# Tissue centred in each tile; one square window for all tiles so they share a scale
half <- max(abs(c(maps$x, maps$y))) * (1 + map_cfg$pad)
bar_x <- half * 0.92 - c(map_cfg$scale_bar_um, 0)
bar_y <- -half * 0.92
cap <- 0.03 * half
bar <- tibble::tibble(x = c(bar_x[1], bar_x[1], bar_x[2]), xend = c(bar_x[2], bar_x[1], bar_x[2]),
                      y = c(bar_y, bar_y - cap, bar_y - cap), yend = c(bar_y, bar_y + cap, bar_y + cap))

set.seed(map_cfg$seed)
maps <- maps |>
  slice_sample(prop = 1) |>
  mutate(platform  = factor(platform, label_of(cts$platforms)),
         animal    = factor(toupper(animal_id), toupper(animals)),
         cell_type = factor(cell_type_display[cell_type], cell_type_display[cell_type_levels]))

p_maps <- ggplot(maps, aes(x, y, colour = cell_type)) +
  geom_scattermore(pointsize = map_cfg$raster_pointsize, pixels = rep(map_cfg$raster_pixels, 2)) +
  geom_segment(data = bar, aes(x = x, xend = xend, y = y, yend = yend), inherit.aes = FALSE,
               colour = "white", linewidth = 0.4) +
  facet_grid(platform ~ animal, switch = "y") +
  scale_colour_manual(values = pal_cell_type_display, guide = "none") +
  coord_fixed(xlim = c(-half, half), ylim = c(-half, half), expand = FALSE) +
  theme_sb() +
  theme(
    axis.text        = element_blank(),
    axis.ticks       = element_blank(),
    axis.title       = element_blank(),
    panel.background = element_rect(fill = "black", colour = NA),
    panel.border     = element_blank(),
    plot.background  = element_blank(),
    strip.background = element_rect(colour = "black", fill = "white"),
    strip.placement  = "outside",
    panel.spacing    = unit(1, "mm")
  )

ggsave(file.path(opt$out_dir, "fig4_cell_type_maps.pdf"), p_maps,
       width = 75, height = 105, units = "mm", device = cairo_pdf, bg = "transparent")
message("Saved: fig4_cell_type_maps.pdf")

# ---- fig4_cell_type_proportions ----
ctc <- cte$composition
conditions <- unlist(ctc$plot_conditions)
composition <- read_platforms("composition.rds", ctc$platforms) |>
  filter(condition %in% conditions) |>
  mutate(platform = factor(platform, label_of(ctc$platforms)))

# Dodge order is bottom-up, so conditions are reversed to draw the first on top
prop_df <- composition |>
  mutate(cell_type = factor(cell_type_display[cell_type], rev(cell_type_display[cell_type_levels])),
         condition = factor(condition, rev(conditions)))
prop_mean <- prop_df |>
  group_by(platform, cell_type, condition) |>
  summarise(prop = mean(prop), .groups = "drop")

set.seed(1)
p_prop <- ggplot(prop_df, aes(cell_type, prop, fill = condition)) +
  geom_col(data = prop_mean, position = position_dodge(width = 0.8), width = 0.65) +
  geom_point(position = position_jitterdodge(jitter.width = 0.12, jitter.height = 0, dodge.width = 0.8),
             shape = 21, colour = "black", size = 0.9, stroke = 0.25, alpha = 0.7) +
  coord_flip() +
  facet_grid(platform ~ ., scales = "free_y", space = "free_y") +
  scale_fill_manual(values = pal_condition, breaks = conditions, labels = condition_labels[conditions]) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(x = NULL, y = "Cell type proportion", fill = "Group") +
  theme_sb() +
  theme_fig4 +
  theme(legend.position = "top", legend.key.size = unit(3, "mm"))

ggsave(file.path(opt$out_dir, "fig4_cell_type_proportions.pdf"), p_prop,
       width = 55, height = 90, units = "mm", device = cairo_pdf, bg = "transparent")
message("Saved: fig4_cell_type_proportions.pdf")

# ---- fig4_gc_b_proportion ----
gc_df <- composition |>
  filter(cell_type == "GC B cells") |>
  mutate(pct = 100 * prop, condition = factor(condition, conditions))

p_gc <- ggplot(gc_df, aes(condition, pct)) +
  stat_summary(fun = median, fun.min = median, fun.max = median, geom = "errorbar",
               width = 0.35, linewidth = 0.6, colour = "black") +
  geom_point(aes(fill = condition, group = animal_id), position = position_dodge(width = 0.3),
             shape = 21, colour = "grey20", stroke = 0.35, size = 2, alpha = 0.8) +
  facet_wrap(~ platform, nrow = 1) +
  scale_fill_manual(values = pal_condition, guide = "none") +
  scale_x_discrete(labels = condition_labels) +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
  labs(x = NULL, y = "GC B cells (%)") +
  theme_sb() +
  theme_fig4

ggsave(file.path(opt$out_dir, "fig4_gc_b_proportion.pdf"), p_gc,
       width = 55, height = 40, units = "mm", device = cairo_pdf, bg = "transparent")
message("Saved: fig4_gc_b_proportion.pdf")
