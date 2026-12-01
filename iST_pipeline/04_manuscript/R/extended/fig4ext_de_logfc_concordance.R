# Purpose:  Fig 4 extended: KO vs WT log2 FC between platform pairs, Naive B and GC B cells, with DE and all-gene r and directional concordance.
# Supports: fig4.R — fig4_de_logfc_concordance, per pair on its own axes with all Tbet signature genes labelled.
# Inputs:   config/config.yaml (de_concordance, cell_type_embedding labels), results/03_benchmarking/de_concordance/{logfc_pairs,concordance}.rds
# Outputs:  extended_figures/fig4ext_de_logfc_concordance/de_logfc_concordance.pdf

suppressPackageStartupMessages({
  library(dplyr)
  library(purrr)
  library(ggplot2)
  library(ggrepel)
  library(optparse)
  library(yaml)
})

source("04_manuscript/R/utils/theme.R")
source("04_manuscript/R/utils/palettes.R")

opt <- parse_args(OptionParser(option_list = list(
  make_option("--config", type = "character", default = "config/config.yaml"),
  make_option("--de_dir", type = "character", default = "results/03_benchmarking/de_concordance"),
  make_option("--out_dir", type = "character", default = "extended_figures/fig4ext_de_logfc_concordance")
)))

# --config: comma-separated YAML files, merged in order (as Snakemake --configfile)
read_config <- function(paths) Reduce(modifyList, lapply(strsplit(paths, ",")[[1]], read_yaml))
cfg <- read_config(opt$config)
dc <- cfg$de_concordance
cell_types <- unlist(dc$plot$cell_types)
genes <- unlist(dc$plot$genes)
platform_labels <- map_chr(cfg$cell_type_embedding$platforms[names(dc$platforms)], "label")
text_mm <- 6 / .pt
dir.create(opt$out_dir, recursive = TRUE, showWarnings = FALSE)

cell_type_factor <- function(x) factor(cell_type_display[x], cell_type_display[cell_types])
logfc_pairs <- readRDS(file.path(opt$de_dir, "logfc_pairs.rds")) |>
  filter(cell_type %in% cell_types) |>
  mutate(cell_type = cell_type_factor(cell_type),
         de_status = factor(de_status_levels[de_status], de_status_levels),
         highlight = gene %in% genes) |>
  arrange(desc(de_status))
concordance <- readRDS(file.path(opt$de_dir, "concordance.rds")) |>
  filter(cell_type %in% cell_types) |>
  tidyr::pivot_wider(names_from = genes, values_from = c(n, r, DC)) |>
  mutate(cell_type = cell_type_factor(cell_type),
         stats = sprintf("DE:  r = %.2f, DC = %.0f%%\nAll:  r = %.2f, DC = %.0f%%", r_DE, DC_DE, r_All, DC_All))

# ---- One pair: own axes; cell type strips on the last pair only ----
plot_pair <- function(pair, last) {
  x <- platform_labels[[pair[1]]]
  y <- platform_labels[[pair[2]]]
  d <- filter(logfc_pairs, platform_x == x, platform_y == y) |> mutate(pair = paste(x, "vs", y))
  stats <- filter(concordance, platform_x == x, platform_y == y) |> mutate(pair = paste(x, "vs", y))
  lim <- 1.15 * max(abs(c(d$logFC_x, d$logFC_y)))
  breaks <- seq(-floor(lim), floor(lim), by = if (lim > 3) 2 else 1)
  ggplot(d, aes(logFC_x, logFC_y)) +
    geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.3) +
    geom_vline(xintercept = 0, colour = "grey70", linewidth = 0.3) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey45", linewidth = 0.4) +
    geom_point(data = \(d) filter(d, !highlight), aes(fill = de_status),
               shape = 21, colour = "transparent", size = 1.4, alpha = 0.9) +
    geom_point(data = \(d) filter(d, highlight), aes(fill = de_status, colour = "Tbet signature gene"),
               shape = 21, size = 1.4, stroke = 0.6, show.legend = c(fill = FALSE, colour = TRUE)) +
    geom_text_repel(data = \(d) filter(d, highlight), aes(label = gene), size = text_mm, fontface = "italic",
                    colour = "black", box.padding = 0.3, point.padding = 0.15, max.overlaps = Inf,
                    min.segment.length = 0, segment.size = 0.25, force = 4, seed = 1) +
    geom_text(data = stats, aes(x = -Inf, y = Inf, label = stats), inherit.aes = FALSE,
              hjust = -0.06, vjust = 1.15, size = text_mm, lineheight = 1.2) +
    facet_grid(cell_type ~ pair) +
    scale_fill_manual(values = pal_de_status, breaks = de_status_levels, drop = FALSE, name = NULL) +
    scale_colour_manual(values = c("Tbet signature gene" = "black"), name = NULL) +
    scale_x_continuous(breaks = breaks) +
    scale_y_continuous(breaks = breaks) +
    coord_fixed(xlim = c(-lim, lim), ylim = c(-lim, lim), expand = FALSE) +
    labs(x = bquote(.(x)~log[2]~FC), y = bquote(.(y)~log[2]~FC)) +
    guides(fill = guide_legend(order = 1, nrow = 1, override.aes = list(size = 2, colour = "transparent")),
           colour = guide_legend(order = 2, override.aes = list(fill = "white", size = 2))) +
    theme_sb() +
    theme(
      panel.background   = element_blank(),
      plot.background    = element_blank(),
      panel.grid         = element_blank(),
      panel.border       = element_rect(colour = "black", fill = NA, linewidth = 0.4),
      strip.background   = element_rect(colour = "black", fill = "white"),
      strip.text         = element_text(face = "bold"),
      panel.spacing      = unit(1.5, "mm"),
      legend.key.size    = unit(3, "mm"),
      strip.text.y       = if (last) element_text(face = "bold") else element_blank(),
      strip.background.y = if (last) element_rect(colour = "black", fill = "white") else element_blank()
    )
}

p <- wrap_plots(imap(dc$pairs, \(pair, i) plot_pair(unlist(pair), i == length(dc$pairs))), nrow = 1) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom", legend.box = "horizontal", legend.margin = margin(0, 0, 0, 0))

ggsave(file.path(opt$out_dir, "de_logfc_concordance.pdf"), p,
       width = dims$full_w, height = 100, units = "mm", device = cairo_pdf, bg = "transparent")
message("Saved: de_logfc_concordance.pdf")
