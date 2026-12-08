# Visualisation helper functions.
#
# Key spatial plot functions:
#   plot_spatial_binned() — aggregates 8 µm bins into a coarser grid (default
#     300 bins per axis) using mean (continuous) or majority vote (discrete),
#     then renders with geom_raster().  Fast for full-tissue views.
#   plot_spatial_tiles() — renders every 8 µm bin as an individual tile
#     (hardcoded 29.3 px bin size).  Slower but preserves full resolution;

plot_spatial_binned <- function(
    spe, value, # column in colData(spe) to plot
    n_bins = 300, # resolution in x and y
    palette # optional custom palette
    ) {
  # stopifnot(value_col %in% colnames(colData(spe)))
  if (length(value) == 1) {
    stopifnot(value %in% colnames(colData(spe)))
    tb <- spatialCoords(spe) |>
      data.frame() |>
      as_tibble() |>
      mutate(
        sample_id = spe$sample_id,
        value = colData(spe)[[value]]
      )
  } else {
    stopifnot(length(value) == ncol(spe))
    tb <- spatialCoords(spe) |>
      data.frame() |>
      as_tibble() |>
      mutate(
        sample_id = spe$sample_id,
        value = value
      )
  }


  # bin sizes per sample
  bin_sizes <- tb |>
    group_by(sample_id) |>
    summarise(
      bin_size_x = (max(x) - min(x)) / n_bins,
      bin_size_y = (max(y) - min(y)) / n_bins,
      .groups = "drop"
    )

  # binning
  tb_grid <- tb |>
    left_join(bin_sizes, by = "sample_id") |>
    mutate(
      x = round(x / bin_size_x) * bin_size_x,
      y = round(y / bin_size_y) * bin_size_y
    )

  # decide categorical vs numerical
  if (is.numeric(tb_grid$value)) {
    tb_grid <- tb_grid |>
      group_by(sample_id, x, y) |>
      summarise(value = mean(value, na.rm = TRUE), .groups = "drop")
    fill_scale <- scale_fill_viridis_c()
  } else {
    tb_grid <- tb_grid |>
      group_by(sample_id, x, y) |>
      summarise(
        value = names(sort(table(value), decreasing = TRUE))[1],
        .groups = "drop"
      )
    if (missing(palette)) {
      fill_scale <- scale_fill_brewer(palette = "Set3")
    } else {
      fill_scale <- scale_fill_manual(values = palette)
    }
  }

  # shared theme
  base_theme <- theme_minimal() +
    theme(
      plot.margin = unit(c(1, 0, 0, 0), "cm"),
      axis.text.x = element_blank(),
      axis.text.y = element_blank(),
      plot.title = element_text(hjust = 0.5, size = 14),
      strip.text = element_text(size = 14),
      legend.text = element_text(size = 14),
      legend.title = element_text(size = 14)
    )

  ggplot(tb_grid, aes(x = x, y = y, fill = value)) +
    geom_raster() +
    coord_fixed() +
    facet_wrap(~sample_id, ncol = 2) +
    fill_scale +
    base_theme +
    xlab("") +
    ylab("")
}

plot_spatial_tiles <- function(
    spe, value, # column in colData(spe) to plot
    palette # optional custom palette
    ) {
  # stopifnot(value_col %in% colnames(colData(spe)))
  if (length(value) == 1) {
    stopifnot(value %in% colnames(colData(spe)))
    tb <- spatialCoords(spe) |>
      data.frame() |>
      as_tibble() |>
      mutate(
        sample_id = spe$sample_id,
        value = colData(spe)[[value]]
      )
  } else {
    stopifnot(length(value) == ncol(spe))
    tb <- spatialCoords(spe) |>
      data.frame() |>
      as_tibble() |>
      mutate(
        sample_id = spe$sample_id,
        value = value
      )
  }

  tb <- tb |>
    mutate(
      x = x %/% 29.3,
      y = y %/% 29.3
    )

  # decide categorical vs numerical
  if (is.numeric(tb$value)) {
    fill_scale <- scale_fill_viridis_c()
  } else {
    if (missing(palette)) {
      fill_scale <- scale_fill_brewer(palette = "Set3")
    } else {
      fill_scale <- scale_fill_manual(values = palette)
    }
  }

  # shared theme
  base_theme <- theme_minimal() +
    theme(
      plot.margin = unit(c(1, 0, 0, 0), "cm"),
      axis.text.x = element_blank(),
      axis.text.y = element_blank(),
      plot.title = element_text(hjust = 0.5, size = 14),
      strip.text = element_text(size = 14),
      legend.text = element_text(size = 14),
      legend.title = element_text(size = 14)
    )

  p <- ggplot(tb, aes(x = x, y = y, fill = value)) +
    geom_tile() +
    coord_fixed() +
    fill_scale +
    base_theme +
    xlab("") +
    ylab("")
  if (length(unique(tb$sample_id)) > 1) {
    p <- p + facet_wrap(~sample_id, ncol = 2)
  }

  return(p)
}


# Wrapper function that takes multiple vectors and returns a logical matrix
strings_to_matrix <- function(...) {
  # Capture all the input vectors
  input_list <- list(...)

  # Combine all vectors into one unique set of values (all unique values across all input vectors)
  all_values <- unique(unlist(input_list))

  # Initialize a logical matrix
  result_matrix <- matrix(FALSE, nrow = length(all_values), ncol = length(input_list))

  # Set column names to the names of the input arguments
  colnames(result_matrix) <- names(input_list)

  # Set row names to the unique values
  rownames(result_matrix) <- all_values

  # Loop through each input vector and fill in the logical matrix
  for (i in seq_along(input_list)) {
    result_matrix[, i] <- all_values %in% input_list[[i]]
  }

  # append set sizes to column names
  colnames(result_matrix) <- paste0(
    colnames(result_matrix),
    " (",
    colSums(result_matrix),
    ")"
  )

  # Return the logical matrix
  return(result_matrix)
}

# helper function to add arial font from my folder
add_arial <- function() {
  sysfonts::font_add(
    family = "Arial",
    regular = "~/fonts/Arial/Arial.ttf",
    bold = "~/fonts/Arial/Arial Bold.ttf",
    italic = "~/fonts/Arial/Arial Italic.ttf",
    bolditalic = "~/fonts/Arial/Arial Bold Italic.ttf"
  )
  showtext::showtext_auto()
}


plot_volcano_facet <- function(
    efits, id = "Cell-type", p.val.cutoff = 0.05, logFC.cutoff = 1, first = "KO",
    hl_gene, box.padding = 0.35, point.padding = 0.5, size = 5, nudge_x = -2, nudge_y = 5,
    scales = "fixed", ncol = NULL, nrow = NULL) {

  tb <- lapply(efits, function(x) {
    limma::topTable(x, n = Inf) |>
      mutate(
        DE_Status = case_when(
          adj.P.Val < p.val.cutoff & logFC > logFC.cutoff ~
            sprintf("Significant (Upregulated in %s)", first),
          adj.P.Val < p.val.cutoff & logFC < -logFC.cutoff ~
            sprintf("Significant (Downregulated in %s)", first),
          TRUE ~ "Not Significant"
        )
      ) |>
      as_tibble()
  }) |>
    bind_rows(.id = id) |>
    mutate(
      !!id := factor(!!sym(id), levels = names(efits))
    )

  hl_tb <- tb |>
    filter(symbol %in% hl_gene)

  p <- ggplot(tb, aes(x = logFC, y = -log10(adj.P.Val))) +
    # Rasterized layer for non-significant points
    ggrastr::geom_point_rast(
      data = filter(tb, DE_Status == "Not Significant"),
      aes(color = DE_Status), size = 0.5, alpha = 0.5
    ) +
    # add cutoff lines
    geom_vline(xintercept = c(-logFC.cutoff, logFC.cutoff), linetype = "dashed") +
    geom_hline(yintercept = -log10(p.val.cutoff), linetype = "dashed") +
    # Standard layer for significant points
    geom_point(
      data = filter(tb, DE_Status != "Not Significant"),
      aes(color = DE_Status), size = 1, alpha = 0.8
    ) +
    # Highlight gene (Yellow point)
    geom_point(
      data = hl_tb,
      color = "yellow", size = 2
    ) +
    # Highlight gene label
    ggrepel::geom_text_repel(
      data = hl_tb,
      aes(label = symbol),
      box.padding = box.padding, point.padding = point.padding,
      size = size, nudge_x = nudge_x, nudge_y = nudge_y
    ) +
    facet_wrap(
      as.formula(sprintf("~`%s`", id)),
      scales = scales,
      ncol = ncol,
      nrow = nrow
    ) +
    xlim(-max(abs(tb$logFC)), max(abs(tb$logFC))) +
    scale_color_manual(
      values =
        setNames(
          c("#b2182b", "#2166ac", "grey"),
          c(
            sprintf("Significant (Upregulated in %s)", first),
            sprintf("Significant (Downregulated in %s)", first),
            "Not Significant"
          )
        ),
      drop = FALSE
    ) +
    theme_classic() +
    theme(
      panel.border = element_rect(color = "black", fill = NA, size = 1),
      strip.text = element_text(face = "bold", size = 14, hjust = 0), # facet titles
      strip.background = element_blank()
    ) +
    labs(x = "Log2 Fold Change", y = "-Log10(Adjusted P-value)", color = "DE Status")
  p
}

# Shared styling for marker-gene bubble/dot plots. Matches the iST dotplots
# (marker_dotplot_iST.R)
# NB: the colour is mapped to the point *fill* (scale_fill_*), so the geom_point
# must use shape = 21 and map fill = <value> to get the black outline round each
# bubble (e.g. geom_point(shape = 21, colour = "black", stroke = 0.2, aes(fill = ...))).
dotplot_style <- function(color_name = "Scaled Avg Expression",
                          size_name  = "% Expressed",
                          x_angle    = 45) {
  x_text <- if (x_angle == 90) {
    element_text(angle = 90, vjust = 0.5, hjust = 1, size = 8)
  } else {
    element_text(angle = x_angle, vjust = 1, hjust = 1, size = 8)
  }
  list(
    scale_fill_viridis_c(name = color_name),
    scale_size_continuous(
      trans = "sqrt", range = c(0.2, 12),
      breaks = c(1, 5, 25, 50, 75), name = size_name
    ),
    # the size-legend keys inherit shape 21 but have no mapped fill, so give
    # them a solid grey fill instead of rendering as hollow white circles
    guides(size = guide_legend(override.aes = list(fill = "black"))),
    theme_classic(),
    theme(
      axis.text.x      = x_text,
      axis.text.y      = element_text(size = 8),
      strip.text       = element_text(size = 10, face = "bold"),
      strip.background = element_rect(fill = "grey90", color = NA),
      strip.placement  = "outside",
      panel.spacing    = unit(0.15, "lines")
    )
  )
}

# go_barplot(): horizontal bar plot of GO terms (bar length = -log10 P.DE) with
# italic representative-gene labels, used for the DZ/LZ GO enrichment panels
# (Fig 5H). `df` needs columns Term, Log10P and Genes. Gene labels with more
# than `wrap_at` genes are wrapped onto two lines
go_barplot <- function(df, title, fill, y_expand = 0.65, label_size = 3.2, wrap_at = 4) {
  wrap_genes <- function(s) {
    g <- trimws(strsplit(s, ",")[[1]])
    g <- g[g != ""]
    if (length(g) > wrap_at) {
      half <- ceiling(length(g) / 2)
      paste0(
        paste(g[seq_len(half)], collapse = ", "), ",\n",
        paste(g[-seq_len(half)], collapse = ", ")
      )
    } else {
      paste(g, collapse = ", ")
    }
  }
  df$Genes <- vapply(df$Genes, wrap_genes, character(1))
  ggplot(df, aes(x = reorder(Term, Log10P), y = Log10P)) +
    geom_col(fill = fill) +
    geom_text(aes(label = Genes),
      hjust = -0.05, size = label_size, fontface = "italic", lineheight = 0.9
    ) +
    coord_flip(clip = "off") +
    scale_y_continuous(expand = expansion(mult = c(0, y_expand))) +
    labs(title = title, x = NULL, y = expression(-log[10] ~ P)) +
    theme_minimal(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      axis.text.y = element_text(color = "black", size = 12),
      panel.grid = element_blank(),
      axis.line.x = element_line(color = "black"),
      axis.ticks.x = element_line(color = "black"),
      plot.margin = margin(5.5, 40, 5.5, 5.5)
    )
}
