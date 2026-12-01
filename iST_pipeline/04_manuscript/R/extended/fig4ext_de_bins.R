# Purpose:  Fig 4 extended: cell-segmented vs 8 um binned analysis on MERSCOPE and Xenium — GC B cell proportion, KO vs WT log2 FC, Tbet gene effect sizes, Tbet signature ROAST, composition and DE counts.
# Supports: fig4.R — fig4_gc_b_proportion, fig4_de_volcano, fig4_tbet_effect_sizes, repeated without cell segmentation.
# Inputs:   config/config.yaml (de_concordance, cell_type_embedding labels), results/03_benchmarking/de_concordance/{bins_de_tables,bins_pairs,bins_concordance,bins_composition,bins_de_counts,roast}.rds
# Outputs:  extended_figures/fig4ext_de_bins/{gc_b_proportion,de_logfc,tbet_effect_sizes,roast,de_logfc_ko_ctrl,composition,de_counts,fig4ext_de_bins}.pdf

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
  make_option("--out_dir", type = "character", default = "extended_figures/fig4ext_de_bins")
)))

# --config: comma-separated YAML files, merged in order (as Snakemake --configfile)
read_config <- function(paths) Reduce(modifyList, lapply(strsplit(paths, ",")[[1]], read_yaml))
cfg <- read_config(opt$config)
dc <- cfg$de_concordance
keys <- names(dc$bins$methods)
platform_labels <- map_chr(cfg$cell_type_embedding$platforms[keys], "label")
genes <- unlist(dc$plot$genes)
b_cell_types <- unlist(dc$plot$cell_types)
all_cell_types <- unlist(dc$plot$ext_cell_types)
units_labels <- c(cells = "Cells", bins = "8 µm bins")
pal_units <- setNames(c("#4D4D4D", "#3F7EA6"), units_labels)
conditions <- c("wt", "ko")
condition_labels <- c(wt = "WT", ko = "KO")
dir.create(opt$out_dir, recursive = TRUE, showWarnings = FALSE)

read_de <- function(file) readRDS(file.path(opt$de_dir, file))
save_panel <- function(p, name, width, height) {
  ggsave(file.path(opt$out_dir, paste0(name, ".pdf")), p,
         width = width, height = height, units = "mm", device = cairo_pdf, bg = "transparent")
  message("Saved: ", name, ".pdf")
}
tidy_rows <- function(d, cell_types) {
  filter(d, platform %in% platform_labels, cell_type %in% cell_types) |>
    mutate(platform = factor(platform, platform_labels),
           cell_type = factor(cell_type_display[cell_type], cell_type_display[cell_types]))
}
units_factor <- function(x) factor(units_labels[x], units_labels)
theme_bins <- theme_sb() + theme_de + theme_plain_strips

# ---- gc_b_proportion ----
gc <- read_de("bins_composition.rds") |>
  filter(cell_type == "GC B cells", condition %in% conditions) |>
  mutate(platform = factor(platform, platform_labels), units = factor(units_labels[units], rev(units_labels)),
         condition = factor(condition, rev(conditions)))
gc_mean <- summarise(gc, pct = mean(pct), .by = c(platform, units, condition))

set.seed(1)
p_gc <- ggplot(gc, aes(units, pct, fill = condition)) +
  geom_col(data = gc_mean, position = position_dodge(width = 0.8), width = 0.7) +
  geom_point(position = position_jitterdodge(jitter.width = 0.15, jitter.height = 0, dodge.width = 0.8),
             shape = 21, colour = "black", size = 0.9, stroke = 0.25, alpha = 0.7) +
  coord_flip() +
  facet_wrap(~ platform, ncol = 1) +
  scale_fill_manual(values = pal_condition, breaks = conditions, labels = condition_labels, name = NULL) +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
  labs(x = NULL, y = "GC B cells (% of units)") +
  theme_bins +
  theme(legend.position = "top", legend.margin = margin(0, 0, 0, 0))
save_panel(p_gc, "gc_b_proportion", 60, 55)

# ---- de_logfc: cells (x) vs bins (y) ----
fmt_r <- function(r) if_else(is.na(r), "\u2013", sprintf("%.2f", r))
pair_status_levels <- c(both = "DE in both", x = "DE with cells only", y = "DE with bins only", none = "Not DE")
pal_pair_status <- setNames(unname(pal_de_status), pair_status_levels)
concordance <- read_de("bins_concordance.rds") |>
  tidyr::pivot_wider(names_from = genes, values_from = c(n, r, DC)) |>
  mutate(stats = sprintf("DE: r %s, DC %.0f%%\nAll: r %s, DC %.0f%%", fmt_r(r_DE), DC_DE, fmt_r(r_All), DC_All))
pairs <- read_de("bins_pairs.rds")

# Fixed label positions where repelled labels collide: Tbx21 right of, Cxcr3 above the point
fixed_labels <- tibble::tibble(contrast = "KovsWt", platform = "MERSCOPE", cell_type = "Naive B cells",
                               gene = c("Tbx21", "Cxcr3"), dx = c(0.25, 0), dy = c(0, 0.25), hjust = c(0, 0.5), vjust = c(0.5, 0))
plot_logfc <- function(con) {
  d <- filter(pairs, contrast == con) |>
    tidy_rows(b_cell_types) |>
    mutate(de_status = factor(pair_status_levels[de_status], pair_status_levels), highlight = gene %in% genes) |>
    arrange(desc(de_status))
  stats <- filter(concordance, contrast == con) |> tidy_rows(b_cell_types)
  fixed <- d |>
    semi_join(mutate(fixed_labels, cell_type = cell_type_display[cell_type]), by = c("contrast", "gene", "platform", "cell_type")) |>
    left_join(select(fixed_labels, gene, dx, dy, hjust, vjust), by = "gene") |>
    mutate(label_x = logFC_x + dx, label_y = logFC_y + dy)
  lim <- 1.08 * max(abs(c(d$logFC_x, d$logFC_y)))
  con_label <- contrast_labels[[con]]
  ggplot(d, aes(logFC_x, logFC_y)) +
    geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.25) +
    geom_vline(xintercept = 0, colour = "grey70", linewidth = 0.25) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey45", linewidth = 0.3) +
    geom_point(data = \(x) filter(x, !highlight), aes(fill = de_status),
               shape = 21, colour = "transparent", size = 1.3, alpha = 0.9, show.legend = TRUE) +
    geom_point(data = \(x) filter(x, highlight), aes(fill = de_status, colour = "Tbet signature gene"),
               shape = 21, size = 1.3, stroke = 0.4, show.legend = c(fill = FALSE, colour = TRUE)) +
    gene_labels(\(x) anti_join(filter(x, highlight), fixed, by = c("platform", "cell_type", "gene"))) +
    geom_text(data = fixed, aes(label_x, label_y, label = gene, hjust = hjust, vjust = vjust),
              size = de_text_mm, fontface = "italic") +
    geom_text(data = stats, aes(x = -Inf, y = Inf, label = stats), inherit.aes = FALSE,
              hjust = -0.06, vjust = 1.15, size = de_text_mm, lineheight = 1.1) +
    facet_grid(cell_type ~ platform) +
    scale_fill_manual(values = pal_pair_status, breaks = pair_status_levels, drop = FALSE, name = NULL) +
    scale_colour_manual(values = c("Tbet signature gene" = "black"), name = NULL) +
    # equal x and y ranges, shifted up to leave room for the statistics
    coord_cartesian(xlim = c(-1.2, 1.2) * lim, ylim = c(-1, 1.4) * lim, expand = FALSE) +
    labs(x = bquote(Cells~.(con_label)~log[2]~FC), y = bquote("8 µm bins"~.(con_label)~log[2]~FC)) +
    guides(fill = guide_legend(order = 1, nrow = 2, override.aes = list(size = 1.8, colour = "transparent")),
           colour = guide_legend(order = 2, override.aes = list(fill = "white", size = 1.8))) +
    theme_bins +
    theme(aspect.ratio = 1, panel.grid.major = element_line(colour = "grey92", linewidth = 0.25),
          legend.position = "bottom", legend.box = "horizontal", legend.margin = margin(0, 0, 0, 0),
          legend.key.size = unit(2.5, "mm"))
}
p_logfc <- plot_logfc("KovsWt")
p_logfc_ko_ctrl <- plot_logfc("KovsCtrl")
save_panel(p_logfc, "de_logfc", 90, 95)
save_panel(p_logfc_ko_ctrl, "de_logfc_ko_ctrl", 90, 95)

# ---- tbet_effect_sizes ----
effects <- read_de("bins_de_tables.rds") |>
  filter(contrast == dc$plot$contrast, gene %in% genes) |>
  tidy_rows(b_cell_types) |>
  mutate(gene = factor(gene, rev(genes)), units = units_factor(units))
dodge <- position_dodge(width = 0.6)

p_effects <- ggplot(effects, aes(logFC, gene, colour = units, group = factor(units, rev(units_labels)))) +
  geom_vline(xintercept = 0, linetype = "dotted", colour = "grey40", linewidth = 0.3) +
  geom_errorbar(aes(xmin = CI.L, xmax = CI.R), width = 0.3, linewidth = 0.4, orientation = "y", position = dodge) +
  geom_point(size = 1, position = dodge) +
  facet_grid(cell_type ~ platform) +
  scale_colour_manual(values = pal_units, name = NULL) +
  labs(x = bquote(.(contrast_labels[[dc$plot$contrast]])~log[2]~FC~"(95% CI)"), y = NULL) +
  theme_bins +
  theme(axis.text.y = element_text(face = "italic"), legend.position = "top", legend.margin = margin(0, 0, 0, 0))
save_panel(p_effects, "tbet_effect_sizes", 75, 70)

# ---- roast: directional P-value per cell type, cells vs bins ----
roast <- read_de("roast.rds") |>
  filter(direction == "Up") |>
  tidy_rows(all_cell_types) |>
  mutate(units = units_factor(units), contrast = factor(contrast_labels[contrast], contrast_labels[unlist(dc$roast$contrasts)]),
         cell_type = factor(cell_type, rev(levels(cell_type))))

p_roast <- ggplot(roast, aes(-log10(P.Value), cell_type, colour = units)) +
  geom_vline(xintercept = -log10(dc$fdr), linetype = "dotted", colour = "grey40", linewidth = 0.3) +
  geom_point(size = 1.4, alpha = 0.9) +
  facet_grid(contrast ~ platform) +
  scale_colour_manual(values = pal_units, name = NULL) +
  scale_x_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
  labs(x = expression(Tbet~signature~ROAST~-log[10]~P), y = NULL) +
  theme_bins +
  theme(legend.position = "top", legend.margin = margin(0, 0, 0, 0))
save_panel(p_roast, "roast", 80, 80)

# ---- composition: all cell types per animal ----
composition <- read_de("bins_composition.rds") |>
  filter(condition %in% conditions) |>
  tidy_rows(all_cell_types) |>
  mutate(units = units_factor(units), condition = factor(condition, conditions),
         animal_id = factor(animal_id, unique(animal_id[order(condition, animal_id)])))

p_composition <- ggplot(composition, aes(animal_id, pct, fill = cell_type)) +
  geom_col(width = 0.8) +
  facet_grid(units ~ platform, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = pal_cell_type_display, name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "% of units") +
  theme_bins +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5), legend.key.size = unit(2.5, "mm"))
save_panel(p_composition, "composition", 100, 70)

# ---- de_counts: DE genes per cell type ----
de_counts <- read_de("bins_de_counts.rds") |>
  filter(contrast %in% unlist(dc$bins$contrasts)) |>
  tidy_rows(all_cell_types) |>
  mutate(units = units_factor(units), n_de = n_up + n_down,
         contrast = factor(contrast_labels[contrast], contrast_labels[unlist(dc$bins$contrasts)]),
         cell_type = factor(cell_type, rev(levels(cell_type))))

p_de_counts <- ggplot(de_counts, aes(n_de, cell_type, fill = units)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.75) +
  facet_grid(contrast ~ platform) +
  scale_fill_manual(values = pal_units, name = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(x = paste0("DE genes (FDR < ", dc$fdr, ")"), y = NULL) +
  theme_bins +
  theme(legend.position = "top", legend.margin = margin(0, 0, 0, 0))
save_panel(p_de_counts, "de_counts", 80, 80)

# ---- Assembled: GC B proportion, effect sizes, ROAST above (own legends); KO vs WT and KO vs CTRL log2 FC below (shared legend) ----
top <- (p_gc | p_effects | p_roast) + plot_layout(widths = c(52, 66, 62))
bottom <- (p_logfc | p_logfc_ko_ctrl) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom")
save_assembled(top / bottom + plot_layout(heights = c(75, 100)),
               file.path(opt$out_dir, "fig4ext_de_bins.pdf"), 180, 180)
