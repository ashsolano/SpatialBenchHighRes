# Purpose:  Fig 4 extended: marker gene dot plots per annotated cell type, one PDF per imaging platform.
# Supports: fig4.R — fig4_umaps, fig4_cell_type_maps (annotation).
# Inputs:   config/config.yaml (cell_type_embedding.markers), results/03_benchmarking/cell_type_embedding/{platform}/marker_expression.rds
# Outputs:  extended_figures/fig4ext_cell_type_markers/{merscope,xenium,fig4ext_cell_type_markers}.pdf

suppressPackageStartupMessages({
  library(dplyr)
  library(purrr)
  library(tibble)
  library(ggplot2)
  library(optparse)
  library(yaml)
})

source("04_manuscript/R/utils/theme.R")
source("04_manuscript/R/utils/palettes.R")
source("04_manuscript/R/utils/plot_helpers.R")

opt <- parse_args(OptionParser(option_list = list(
  make_option("--config", type = "character", default = "config/config.yaml"),
  make_option("--input_dir", type = "character", default = "results/03_benchmarking/cell_type_embedding"),
  make_option("--out_dir", type = "character", default = "extended_figures/fig4ext_cell_type_markers")
)))

# --config: comma-separated YAML files, merged in order (as Snakemake --configfile)
read_config <- function(paths) Reduce(modifyList, lapply(strsplit(paths, ",")[[1]], read_yaml))
cfg <- read_config(opt$config)
mk <- cfg$cell_type_embedding$markers
platform_keys <- unlist(mk$platforms)
platform_labels <- map_chr(cfg$cell_type_embedding$platforms[platform_keys], "label")
dir.create(opt$out_dir, recursive = TRUE, showWarnings = FALSE)

markers <- imap_dfr(mk$plot$genes, \(genes, group) tibble(group = group, gene = unlist(genes)))
if (anyDuplicated(markers$gene)) stop("Genes listed in more than one group")
group_labels <- replace(cell_type_display, names(mk$plot$group_labels), unlist(mk$plot$group_labels))
group_levels <- unname(group_labels[names(mk$plot$genes)])

# ---- Summaries: all samples pooled ----
marker_summary <- function(key) {
  d <- readRDS(file.path(opt$input_dir, key, "marker_expression.rds"))
  absent <- setdiff(markers$gene, d$gene)
  if (length(absent)) message(platform_labels[[key]], ": not on panel, dropped: ", paste(absent, collapse = ", "))
  cell_types <- intersect(cell_type_levels, d$cell_type)
  d |>
    filter(gene %in% markers$gene) |>
    summarise(pct = 100 * sum(n_detected) / sum(n), avg = sum(sum_logexpr) / sum(n),
              .by = c(platform, cell_type, gene)) |>
    mutate(scaled = as.vector(scale(avg)), .by = gene) |>
    left_join(markers, by = "gene") |>
    mutate(cell_type = factor(cell_type_display[cell_type], cell_type_display[cell_types]),
           group = factor(group_labels[group], group_levels),
           gene = factor(gene, rev(markers$gene)))
}

# ---- Dot plot ----
plot_markers <- function(d, label) {
  shade <- tibble(group = factor(levels(d$group), levels(d$group))) |>
    filter(row_number() %% 2 == 0)
  ggplot(d, aes(cell_type, gene)) +
    geom_rect(data = shade, xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf,
              fill = "grey93", inherit.aes = FALSE) +
    geom_point(aes(size = pct, fill = scaled), shape = 21, colour = "black", stroke = 0.2) +
    facet_grid(group ~ ., scales = "free_y", space = "free_y", switch = "y") +
    scale_fill_viridis_c(name = "Scaled mean\nexpression", limits = unlist(mk$plot$fill_limits),
                         oob = scales::squish) +
    scale_size_area(name = "% expressing", max_size = 4.8, limits = c(0, 100),
                    breaks = unlist(mk$plot$size_breaks)) +
    guides(size = guide_legend(override.aes = list(fill = "black"), order = 2),
           fill = guide_colourbar(order = 1, barwidth = unit(18, "mm"), barheight = unit(2.5, "mm"),
                                  title.vjust = 1)) +
    labs(title = label, x = "Annotated cell type", y = "Gene") +
    theme_sb() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          axis.text.y = element_text(face = "italic"),
          axis.line = element_line(colour = "black", linewidth = 0.3),
          panel.border = element_blank(),
          panel.spacing = unit(0.6, "mm"),
          strip.placement = "outside",
          strip.background = element_rect(fill = "grey90", colour = NA),
          strip.text.y.left = element_text(angle = 90, face = "bold", size = 6),
          plot.title = element_text(size = 7, face = "bold"),
          legend.position = "bottom", legend.box = "vertical",
          legend.margin = margin(0, 4, 0, 4, "mm"))
}

panel_size <- c(width = 85, height = 235)
plots <- imap(platform_labels, \(label, key) {
  d <- marker_summary(key)
  message(label, ": scaled range ", paste(round(range(d$scaled), 2), collapse = " to "))
  p <- plot_markers(d, label)
  ggsave(file.path(opt$out_dir, paste0(key, ".pdf")), p, width = panel_size[["width"]],
         height = panel_size[["height"]], units = "mm", device = cairo_pdf, bg = "transparent")
  message("Saved: ", key, ".pdf")
  p
})

# ---- Assembled: platforms side by side, one legend ----
assembled <- wrap_plots(plots, nrow = 1) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom", legend.box = "horizontal")
save_assembled(assembled, file.path(opt$out_dir, "fig4ext_cell_type_markers.pdf"), 170, 230)
