# Purpose:  Shared plotting helpers for manuscript figure scripts
#           (scRNA-seq vs ST density scatter; pseudobulk DE panels). Source after theme.R.
# Inputs:   none
# Outputs:  density_contour_bins, generate_density_plot(), de_text_mm, gene_labels(), theme_de,
#           volcano_status_labels, volcano_data(), plot_de_volcano(), theme_plain_strips, tag_panels(),
#           save_assembled(), theme_gc, plot_gc_density(), plot_gc_diameter() (in calling environment)

# Contour levels per platform; fewer for Visium HD (~15-19k genes)
density_contour_bins <- c(VisiumHD = 6, MERSCOPE = 8, Xenium = 8)

# Pseudobulk log10(CPM + 1) density scatter, platform (y) vs single-cell
# reference (x). Defaults reproduce Fig 1c. density_data (default: expr_data)
# feeds the contours only; points, R and n always use expr_data.
generate_density_plot <- function(expr_data, cor_value, n_genes,
                                  platform_name, color_low, color_high,
                                  axis_limits, adjust = 1.5, bins = 8,
                                  x_label = "10X FLEX WT log10(CPM + 1)",
                                  y_label = paste0(platform_name, " WT log10(CPM + 1)"),
                                  annot_pos = c("bottom-right", "top-left"),
                                  annot_size  = 3,
                                  contour_linewidth = 0.3,
                                  axis_breaks = NULL,
                                  base_size   = 7,
                                  density_data = NULL,
                                  point_alpha  = 0.35) {
  annot_pos <- match.arg(annot_pos)

  inset <- 0.05 * diff(axis_limits)
  annot <- if (annot_pos == "bottom-right") {
    list(x = axis_limits[2] - inset, y = axis_limits[1] + inset, hjust = 1, vjust = 0)
  } else {
    list(x = axis_limits[1] + inset, y = axis_limits[2] - inset, hjust = 0, vjust = 1)
  }

  breaks_scales <- if (!is.null(axis_breaks)) {
    list(scale_x_continuous(breaks = axis_breaks),
         scale_y_continuous(breaks = axis_breaks))
  }

  ggplot(expr_data, aes(x = scRNA, y = ST)) +
    geom_point(color = "grey80", size = 0.4, alpha = point_alpha, na.rm = TRUE) +
    stat_density_2d(
      data = density_data,
      aes(fill = after_stat(level), alpha = after_stat(level)),
      geom = "polygon", color = "black", linewidth = contour_linewidth,
      contour = TRUE, bins = bins, adjust = adjust, na.rm = TRUE
    ) +
    scale_fill_gradient(low = color_low, high = color_high) +
    scale_alpha(range = c(0.2, 0.75), guide = "none") +
    breaks_scales +
    geom_abline(slope = 1, intercept = 0,
                color = "black", linewidth = 0.4, linetype = "dashed") +
    # Widen the KDE grid to the full axis range without dropping points
    # (scale limits would set out-of-range values to NA)
    expand_limits(x = axis_limits, y = axis_limits) +
    coord_fixed(xlim = axis_limits, ylim = axis_limits, expand = FALSE) +
    annotate("text", x = annot$x, y = annot$y,
             label = paste0("R = ", round(cor_value, 2), "\nn = ", n_genes),
             size = annot_size, hjust = annot$hjust, vjust = annot$vjust,
             color = "black") +
    labs(x = x_label, y = y_label) +
    theme_sb(base_size = base_size) +
    theme(
      panel.border    = element_rect(color = "black", fill = NA, linewidth = 0.8),
      aspect.ratio    = 1,
      legend.position = "none"
    )
}

# ---- Pseudobulk DE panels ----
de_text_mm <- 6 / .pt

gene_labels <- function(data) {
  ggrepel::geom_text_repel(data = data, aes(label = gene), size = de_text_mm, fontface = "italic",
                           colour = "black", box.padding = 0.3, point.padding = 0.15, max.overlaps = Inf,
                           min.segment.length = 0, segment.size = 0.25, force = 4, seed = 1)
}

theme_de <- theme(
  panel.background = element_blank(),
  plot.background  = element_blank(),
  panel.grid       = element_blank(),
  panel.border     = element_rect(colour = "black", fill = NA, linewidth = 0.4),
  strip.background = element_rect(colour = "black", fill = "white"),
  strip.text       = element_text(face = "bold"),
  panel.spacing    = unit(1.5, "mm"),
  legend.key.size  = unit(3, "mm")
)

volcano_status_labels <- c(up = "Significant (up in KO)", down = "Significant (down in KO)", ns = "Not significant")

# Rows of a DE table (logFC, adj.P.Val, gene) with volcano y, DE status and highlight flag
volcano_data <- function(d, fdr, genes) {
  d |>
    dplyr::mutate(neg_log_fdr = -log10(adj.P.Val),
                  status = factor(dplyr::case_when(adj.P.Val >= fdr ~ "ns", logFC > 0 ~ "up", TRUE ~ "down"),
                                  names(volcano_status_labels)),
                  highlight = gene %in% genes) |>
    dplyr::arrange(dplyr::desc(status))
}

# Volcano with highlighted genes outlined and labelled; add facets in the caller
plot_de_volcano <- function(d, fdr, x_breaks = c(-5, 0, 5), x_lim = max(abs(d$logFC)),
                            status_labels = volcano_status_labels, point_size = 0.5) {
  ggplot(d, aes(logFC, neg_log_fdr)) +
    geom_vline(xintercept = 0, linetype = "dotted", colour = "grey40", linewidth = 0.3) +
    geom_hline(yintercept = -log10(fdr), linetype = "dotted", colour = "grey40", linewidth = 0.3) +
    geom_point(aes(colour = status), size = point_size, alpha = 0.7, stroke = 0) +
    geom_point(data = \(d) dplyr::filter(d, highlight), aes(fill = "Tbet signature genes"),
               shape = 21, colour = "black", size = 1.4, stroke = 0.3) +
    gene_labels(\(d) dplyr::filter(d, highlight)) +
    scale_colour_manual(values = c(up = "#B83227", down = "#2B6CB0", ns = "#CFCFCF"),
                        labels = status_labels, breaks = c("up", "down", "ns"), name = "DE status") +
    scale_fill_manual(values = "#E0A91A", name = NULL) +
    scale_x_continuous(breaks = x_breaks) +
    coord_cartesian(xlim = c(-x_lim, x_lim)) +
    guides(fill = guide_legend(order = 1),
           colour = guide_legend(order = 2, override.aes = list(size = 1.5, alpha = 1))) +
    labs(x = expression(Log[2]~FC), y = expression(-Log[10]~FDR)) +
    theme_sb() +
    theme_de +
    theme(legend.position = "bottom", legend.box = "vertical", legend.spacing.y = unit(0, "mm"),
          legend.margin = margin(0, 0, 0, 0))
}

# ---- GC quantification panels (fig5, fig5ext_gc_quantification) ----
# As fig4.R theme_fig4
theme_gc <- theme(axis.line = element_line(colour = "black"), panel.border = element_blank(),
                  panel.background = element_blank(), plot.background = element_blank(),
                  strip.background = element_rect(colour = "black", fill = "white"), panel.spacing = unit(2, "mm"))

# GC density: mean per condition with one point per animal (as fig4_tbx21_proportion)
plot_gc_density <- function(d, condition_labels) {
  m <- dplyr::summarise(d, density_mm2 = mean(density_mm2), .by = c(platform, condition))
  ggplot(d, aes(condition, density_mm2, fill = condition)) +
    geom_col(data = m, width = 0.65) +
    geom_point(position = position_jitter(width = 0.12, height = 0, seed = 1),
               shape = 21, colour = "black", size = 0.9, stroke = 0.25, alpha = 0.7) +
    facet_wrap(~ platform, nrow = 1) +
    scale_fill_manual(values = pal_condition, guide = "none") +
    scale_x_discrete(labels = condition_labels) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
    labs(x = NULL, y = expression("GC density (mm"^-2 * ")")) +
    theme_sb() +
    theme_gc
}

# Diameter of all GCs: violin with a narrow box (as fig2ext_qc_violins)
plot_gc_diameter <- function(d, condition_labels) {
  ggplot(d, aes(condition, diameter_um, fill = condition)) +
    geom_violin(alpha = 0.7, colour = NA, scale = "width", width = 0.85, trim = TRUE) +
    geom_boxplot(width = 0.18, outlier.shape = NA, linewidth = 0.25) +
    facet_wrap(~ platform, nrow = 1) +
    scale_fill_manual(values = pal_condition, guide = "none") +
    scale_x_discrete(labels = condition_labels) +
    labs(x = NULL, y = "GC diameter (µm)") +
    theme_sb() +
    theme_gc
}

# ---- Assembled multi-panel figures ----
theme_plain_strips <- theme(strip.background = element_blank())

assembled_max_mm <- c(width = 180, height = 240)

tag_panels <- function(p) {
  p + plot_annotation(tag_levels = "A") &
    theme(plot.tag = element_text(size = dims$tagsize, face = dims$tagface))
}

save_assembled <- function(p, file, width, height) {
  stopifnot(width <= assembled_max_mm[["width"]], height <= assembled_max_mm[["height"]])
  ggsave(file, tag_panels(p), width = width, height = height, units = "mm", device = cairo_pdf, bg = "white")
  message("Saved: ", basename(file), " (", width, " x ", height, " mm)")
}
