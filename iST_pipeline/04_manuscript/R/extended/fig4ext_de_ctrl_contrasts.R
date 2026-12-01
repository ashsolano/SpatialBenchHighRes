# Purpose:  Fig 4 extended: genotype contrasts against floxed controls on MERSCOPE and Xenium — Tbet signature panel coverage, contrast volcanoes, KO vs WT vs KO vs CTRL log2 FC, Tbet gene effect sizes and TREAT.
# Supports: fig4.R — fig4_de_volcano, fig4_tbet_effect_sizes, fig4_tbet_treat, with KO vs CTRL and WT vs CTRL added.
# Inputs:   config/config.yaml (de_concordance, cell_type_embedding labels), results/03_benchmarking/de_concordance/{de_tables,treat,contrast_pairs,contrast_concordance,tbet_signature}.rds
# Outputs:  extended_figures/fig4ext_de_ctrl_contrasts/{tbet_signature_overlap,tbet_signature_rank,contrast_volcano,contrast_logfc_concordance,contrast_effect_sizes,contrast_treat}.pdf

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
  make_option("--out_dir", type = "character", default = "extended_figures/fig4ext_de_ctrl_contrasts")
)))

# --config: comma-separated YAML files, merged in order (as Snakemake --configfile)
read_config <- function(paths) Reduce(modifyList, lapply(strsplit(paths, ",")[[1]], read_yaml))
cfg <- read_config(opt$config)
dc <- cfg$de_concordance
plot_keys <- unlist(dc$plot$ext_platforms)
cte_platforms <- cfg$cell_type_embedding$platforms[plot_keys]
platform_labels <- map_chr(cte_platforms, "label")
pal_platform <- setNames(pal_muted[map_chr(cte_platforms, "key")], platform_labels)
genes <- unlist(dc$plot$genes)
b_cell_types <- unlist(dc$plot$cell_types)
all_cell_types <- unlist(dc$plot$ext_cell_types)
dir.create(opt$out_dir, recursive = TRUE, showWarnings = FALSE)

read_de <- function(file) readRDS(file.path(opt$de_dir, file))
save_panel <- function(p, name, width, height) {
  ggsave(file.path(opt$out_dir, paste0(name, ".pdf")), p & theme_plain_strips,
         width = width, height = height, units = "mm", device = cairo_pdf, bg = "transparent")
  message("Saved: ", name, ".pdf")
}
de_rows <- function(d, cell_types, contrasts = names(contrast_labels)) {
  filter(d, platform %in% platform_labels, cell_type %in% cell_types, contrast %in% contrasts) |>
    mutate(platform = factor(platform, platform_labels),
           cell_type = factor(cell_type_display[cell_type], cell_type_display[cell_types]),
           contrast = factor(contrast_labels[contrast], contrast_labels[contrasts]))
}
# One plot per platform side by side, platform as title, y axis text on the first and cell type strips on the last
by_platform <- function(d, build) {
  plots <- imap(platform_labels, \(label, key) {
    p <- build(filter(d, platform == label)) + ggtitle(label) +
      theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 7))
    if (key != last(names(platform_labels))) {
      p <- p + theme(strip.text.y = element_blank(), strip.background.y = element_blank())
    }
    if (key != first(names(platform_labels))) p <- p + theme(axis.text.y = element_blank())
    p
  })
  wrap_plots(plots, nrow = 1) + plot_layout(guides = "collect", axis_titles = "collect") &
    theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0))
}
de_tables <- read_de("de_tables.rds")
signature <- read_de("tbet_signature.rds")

# ---- tbet_signature_overlap ----
signature_label <- sprintf("Ly et al. (2019) Tbet signature\n(%d genes)", nrow(signature))
sets <- c(map(platform_labels, \(p) unique(filter(de_tables, platform == p)$gene)),
          list(signature = signature$gene))
set_names_venn <- c(sprintf("%s\n(%d genes)", platform_labels, lengths(sets[1:2])), signature_label)
circles <- tibble(set = factor(set_names_venn, set_names_venn), x = c(-0.6, 0.6, 0), y = c(0.35, 0.35, -0.65),
                  fill = c(pal_platform, "grey60"))
circle_paths <- circles |>
  reframe(theta = seq(0, 2 * pi, length.out = 200), .by = c(set, x, y, fill)) |>
  mutate(px = x + cos(theta), py = y + sin(theta))
membership <- expand.grid(a = c(TRUE, FALSE), b = c(TRUE, FALSE), s = c(TRUE, FALSE)) |>
  filter(a | b | s)
in_set <- function(gene, flag, set) if (flag) gene %in% set else !gene %in% set
universe <- unique(unlist(sets))
regions <- membership |>
  mutate(n = pmap_int(list(a, b, s), \(a, b, s) {
    sum(in_set(universe, a, sets[[1]]) & in_set(universe, b, sets[[2]]) & in_set(universe, s, sets[[3]]))
  }),
  x = case_when(a & b & s ~ 0, a & b ~ 0, a & s ~ -0.62, b & s ~ 0.62, a ~ -1, b ~ 1, TRUE ~ 0),
  y = case_when(a & b & s ~ 0, a & b ~ 0.75, a & s ~ -0.35, b & s ~ -0.35, a ~ 0.6, b ~ 0.6, TRUE ~ -1.15))
set_text <- tibble(label = set_names_venn, x = c(-1.15, 1.15, 0), y = c(1.6, 1.6, -1.95),
                   colour = c(pal_platform, "grey30"))

p_overlap <- ggplot() +
  geom_polygon(data = circle_paths, aes(px, py, group = set, fill = fill), alpha = 0.25, colour = "grey30",
               linewidth = 0.3) +
  geom_text(data = regions, aes(x, y, label = n), size = 7 / .pt) +
  geom_text(data = set_text, aes(x, y, label = label, colour = colour), size = 6 / .pt, fontface = "bold",
            lineheight = 0.9) +
  scale_fill_identity() +
  scale_colour_identity() +
  coord_fixed(clip = "off") +
  theme_void()
save_panel(p_overlap, "tbet_signature_overlap", 56, 55)

# ---- tbet_signature_rank ----
signature_rank <- signature |>
  mutate(on_panel = if_any(all_of(unname(platform_labels))),
         status = factor(if_else(logFC > 0, "up", "down"), c("up", "down")))
y_lim <- ceiling(max(abs(signature_rank$logFC)))

p_rank <- ggplot(signature_rank, aes(rank, logFC)) +
  geom_hline(yintercept = 0, linetype = "dotted", colour = "grey40", linewidth = 0.3) +
  geom_point(aes(colour = status), size = 0.9, alpha = 0.8, stroke = 0) +
  geom_point(data = \(d) filter(d, on_panel), aes(fill = "Tbet signature genes on imaging panels"),
             shape = 21, colour = "black", size = 1.4, stroke = 0.3) +
  ggrepel::geom_text_repel(data = \(d) filter(d, on_panel), aes(label = sprintf("%s (%.1f)", gene, logFC)),
                           size = de_text_mm, fontface = "italic", box.padding = 0.3, point.padding = 0.15,
                           max.overlaps = Inf, min.segment.length = 0, segment.size = 0.25, force = 4, seed = 1) +
  scale_colour_manual(values = c(up = "#B83227", down = "#2B6CB0"),
                      labels = c(up = "Up in KO", down = "Down in KO"), name = NULL) +
  scale_fill_manual(values = "#E0A91A", name = NULL) +
  scale_y_continuous(limits = c(-y_lim, y_lim)) +
  guides(colour = guide_legend(order = 1, override.aes = list(size = 1.5, alpha = 1)), fill = guide_legend(order = 2)) +
  labs(x = expression(Tbet~signature~genes~ranked~by~log[2]~FC), y = expression(Ly~et~al.~KO~vs~WT~log[2]~FC)) +
  theme_sb() +
  theme_de +
  theme(legend.position = "bottom", legend.box = "vertical", legend.spacing.y = unit(0, "mm"),
        legend.margin = margin(0, 0, 0, 0))
save_panel(p_rank, "tbet_signature_rank", 56, 71)

# ---- contrast_volcano ----
volcano <- de_rows(de_tables, b_cell_types) |>
  volcano_data(dc$fdr, genes)
volcano_x_lim <- max(abs(volcano$logFC))
volcano_y_max <- max(volcano$neg_log_fdr)
contrast_status_labels <- c(up = "Significant (up)", down = "Significant (down)", ns = "Not significant")

p_volcano <- by_platform(volcano, \(d) {
  plot_de_volcano(d, dc$fdr, x_breaks = seq(-4, 4, 2), x_lim = volcano_x_lim, status_labels = contrast_status_labels,
                  point_size = 0.9) +
    facet_grid(cell_type ~ contrast) +
    scale_y_continuous(limits = c(0, volcano_y_max)) +
    theme(aspect.ratio = 1)
}) & theme(legend.box = "horizontal")
save_panel(p_volcano, "contrast_volcano", 124, 64)

# ---- contrast_logfc_concordance ----
pair <- unlist(dc$contrast_pairs[[1]])
pair_labels <- contrast_labels[pair]
pair_status_levels <- c(both = "DE in both", x = paste("DE in", pair_labels[[1]], "only"),
                        y = paste("DE in", pair_labels[[2]], "only"), none = "Not DE")
pal_pair_status <- setNames(unname(pal_de_status), pair_status_levels)
pair_rows <- function(d) {
  filter(d, contrast_x == pair[1], contrast_y == pair[2], platform %in% platform_labels,
         cell_type %in% b_cell_types) |>
    mutate(platform = factor(platform, platform_labels),
           cell_type = factor(cell_type_display[cell_type], cell_type_display[b_cell_types]))
}
contrast_pairs <- read_de("contrast_pairs.rds") |>
  pair_rows() |>
  mutate(de_status = factor(pair_status_levels[de_status], pair_status_levels), highlight = gene %in% genes) |>
  arrange(desc(de_status))
pair_stats <- read_de("contrast_concordance.rds") |>
  pair_rows() |>
  tidyr::pivot_wider(names_from = genes, values_from = c(n, r, DC)) |>
  mutate(stats = sprintf("DE: r %.2f, DC %.0f%%\nAll: r %.2f, DC %.0f%%", r_DE, DC_DE, r_All, DC_All))
pair_lim <- 1.08 * max(abs(c(contrast_pairs$logFC_x, contrast_pairs$logFC_y)))

p_pairs <- ggplot(contrast_pairs, aes(logFC_x, logFC_y)) +
  geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.25) +
  geom_vline(xintercept = 0, colour = "grey70", linewidth = 0.25) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey45", linewidth = 0.3) +
  geom_point(data = \(d) filter(d, !highlight), aes(fill = de_status),
             shape = 21, colour = "transparent", size = 1.3, alpha = 0.9, show.legend = TRUE) +
  geom_point(data = \(d) filter(d, highlight), aes(fill = de_status, colour = "Tbet signature gene"),
             shape = 21, size = 1.2, stroke = 0.4, show.legend = c(fill = FALSE, colour = TRUE)) +
  gene_labels(\(d) filter(d, highlight)) +
  geom_text(data = pair_stats, aes(x = -Inf, y = Inf, label = stats), inherit.aes = FALSE,
            hjust = -0.06, vjust = 1.15, size = de_text_mm, lineheight = 1.1) +
  facet_grid(cell_type ~ platform) +
  scale_fill_manual(values = pal_pair_status, breaks = pair_status_levels, drop = FALSE, name = NULL) +
  scale_colour_manual(values = c("Tbet signature gene" = "black"), name = NULL) +
  # equal x and y ranges, shifted up to leave room for the statistics
  coord_cartesian(xlim = c(-1.2, 1.2) * pair_lim, ylim = c(-1, 1.4) * pair_lim, expand = FALSE) +
  labs(x = bquote(.(pair_labels[[1]])~log[2]~FC), y = bquote(.(pair_labels[[2]])~log[2]~FC)) +
  guides(fill = guide_legend(order = 1, ncol = 1, override.aes = list(size = 1.8, colour = "transparent")),
         colour = guide_legend(order = 2, override.aes = list(fill = "white", size = 1.8))) +
  theme_sb() +
  theme_de +
  theme(aspect.ratio = 1, legend.position = "bottom", legend.box = "vertical", legend.margin = margin(0, 0, 0, 0),
        legend.spacing.y = unit(0, "mm"), legend.key.size = unit(2.5, "mm"))
save_panel(p_pairs, "contrast_logfc_concordance", 56, 96)

# ---- contrast_effect_sizes ----
ext_contrasts <- unlist(dc$plot$ext_contrasts)
effects <- de_rows(de_tables, all_cell_types, ext_contrasts) |>
  filter(gene %in% genes) |>
  mutate(gene = factor(gene, rev(genes)))
dodge <- position_dodge(width = 0.6)

p_effects <- ggplot(effects, aes(logFC, gene, colour = contrast, group = factor(contrast, rev(levels(contrast))))) +
  geom_vline(xintercept = 0, linetype = "dotted", colour = "grey40", linewidth = 0.3) +
  geom_errorbar(aes(xmin = CI.L, xmax = CI.R), width = 0.3, linewidth = 0.4, orientation = "y", position = dodge) +
  geom_point(size = 1, position = dodge) +
  facet_grid(cell_type ~ platform, labeller = labeller(cell_type = label_wrap_gen(8))) +
  scale_colour_manual(values = pal_contrast, name = NULL) +
  labs(x = expression(Log[2]~FC~"(95% CI)"), y = NULL) +
  theme_sb() +
  theme_de +
  theme(axis.text.y = element_text(face = "italic"), strip.text = element_text(face = "bold", size = 6),
        legend.position = "top", legend.margin = margin(0, 0, 0, 0))
save_panel(p_effects, "contrast_effect_sizes", 52, 158)

# ---- contrast_treat ----
treat <- de_rows(read_de("treat.rds"), all_cell_types, ext_contrasts) |>
  filter(gene %in% genes) |>
  mutate(gene = factor(gene, rev(genes)),
         fc = factor(fc, unlist(dc$treat_fc)),
         fdr = factor(if_else(adj.P.Val < dc$fdr, "sig", "ns"), c("sig", "ns")),
         fill = if_else(fdr == "sig", as.character(platform), "ns"))

p_treat <- by_platform(treat, \(d) {
  ggplot(d, aes(fc, gene)) +
    geom_point(aes(fill = fill, shape = fdr), size = 1.4, stroke = 0.3, colour = "grey20") +
    facet_grid(cell_type ~ contrast, labeller = labeller(contrast = label_wrap_gen(6), cell_type = label_wrap_gen(8))) +
    scale_fill_manual(values = c(pal_platform, ns = "grey90"), guide = "none") +
    scale_shape_manual(values = c(sig = 21, ns = 21), drop = FALSE, name = NULL,
                       labels = c(sig = paste("FDR <", dc$fdr), ns = paste("FDR \u2265", dc$fdr))) +
    guides(shape = guide_legend(override.aes = list(fill = c("grey40", "grey90")))) +
    labs(x = "Minimum fold change tested (TREAT)", y = NULL) +
    theme_sb() +
    theme_de +
    theme(axis.text.y = element_text(face = "italic"), axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
          strip.text.y = element_text(face = "bold", size = 6))
})
save_panel(p_treat, "contrast_treat", 72, 158)
