# Purpose:  Fig 4 extended: KO vs WT pseudobulk DE volcanoes for every cell type, one PDF per imaging platform.
# Supports: fig4.R — fig4_de_volcano, extended from Naive B and GC B cells to all cell types.
# Inputs:   config/config.yaml (de_concordance, cell_type_embedding labels), results/03_benchmarking/de_concordance/de_tables.rds
# Outputs:  extended_figures/fig4ext_de_volcano/{merscope,xenium,fig4ext_de_volcano}.pdf

suppressPackageStartupMessages({
  library(dplyr)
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
  make_option("--de_dir", type = "character", default = "results/03_benchmarking/de_concordance"),
  make_option("--out_dir", type = "character", default = "extended_figures/fig4ext_de_volcano")
)))

# --config: comma-separated YAML files, merged in order (as Snakemake --configfile)
read_config <- function(paths) Reduce(modifyList, lapply(strsplit(paths, ",")[[1]], read_yaml))
cfg <- read_config(opt$config)
dc <- cfg$de_concordance
plot_keys <- unlist(dc$plot$ext_platforms)
platform_labels <- map_chr(cfg$cell_type_embedding$platforms[plot_keys], "label")
cell_types <- unlist(dc$plot$ext_cell_types)
dir.create(opt$out_dir, recursive = TRUE, showWarnings = FALSE)

volcano <- readRDS(file.path(opt$de_dir, "de_tables.rds")) |>
  filter(contrast == dc$plot$contrast, platform %in% platform_labels, cell_type %in% cell_types) |>
  mutate(cell_type = factor(cell_type_display[cell_type], cell_type_display[cell_types])) |>
  volcano_data(dc$fdr, unlist(dc$plot$genes))
x_lim <- max(abs(volcano$logFC))
y_max <- max(volcano$neg_log_fdr)

plots <- imap(platform_labels, \(label, key) {
  p <- plot_de_volcano(filter(volcano, platform == label), dc$fdr, x_breaks = c(-2, 0, 2), x_lim = x_lim,
                       point_size = 0.9) +
    facet_grid(platform ~ cell_type) +
    scale_y_continuous(limits = c(0, y_max)) +
    theme_plain_strips +
    theme(legend.box = "horizontal", aspect.ratio = 1)
  ggsave(file.path(opt$out_dir, paste0(key, ".pdf")), p,
         width = dims$full_w, height = 52, units = "mm", device = cairo_pdf, bg = "transparent")
  message("Saved: ", key, ".pdf")
  p
})

# ---- Assembled: platforms stacked, one legend ----
assembled <- wrap_plots(plots, ncol = 1) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom")
save_assembled(assembled, file.path(opt$out_dir, "fig4ext_de_volcano.pdf"), 180, 90)
