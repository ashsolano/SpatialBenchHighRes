# Purpose: Figure 4 panels: cell type UMAPs per platform (fig4_umaps) and ASW per platform (fig4_asw)
# Inputs:  config/config.yaml (cell_type_embedding), results/03_benchmarking/cell_type_embedding/{platform}/
# Outputs: figures/fig4/fig4_umaps.pdf, figures/fig4/fig4_asw.pdf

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

read_platforms <- function(file) map_dfr(platforms, \(p) readRDS(file.path(opt$input_dir, p, file)))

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
