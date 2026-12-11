# Visualisation targets for the Tbx21 KO vs wild-type Visium HD experiment.
# All plots are saved as PDFs in output/.  Targets with format = "file" return
# the output file path so that targets tracks file freshness automatically.

list(
  # ---------------------------------------------------------------------------
  # Colour palettes
  # ---------------------------------------------------------------------------
  # cell type colours shared with the cross-platform SpatialBench figures
  # (Fig 4 UMAP palette), converted from rgba to rgb
  tar_target(
    ash_palette,
    c(
      "Erythrocytes"   = "#00A087",
      "Naive B cells"  = "#E9967A",
      "GC B Cells"     = "#525ecc",
      "Plasma B cells" = "#480607",
      "T cells"        = "#4DBBD5",
      "NK cells"       = "#7E6148",
      "ILC"            = "#802268",
      "Monocytes"      = "#F0E685",
      "Macrophages"    = "#CCEBC5",
      "DC"             = "#386CB0",
      "Granulocytes"   = "#cc52c0",
      "Stem cells"     = "#F0027F"
    )
  ),

  # Rachel's colour palette
  tar_target(rachel_palette,
    deployment = "main",
    c(
      "#9d183299", "#00A087FF", "#525ecc99", "#E9967A",
      "#4DBBD5FF", "#480607", "#386CB0", "#7E6148FF",
      "#ADB6B6FF", "#F0027F", "#F0E685FF", "#cc52c099",
      "#CCEBC5", "#DC143C", "#802268FF", "#FFBB78",
      "#3C548899", "#189b3699", "#cc9b5299", "#1B1919FF",
      "#6acc5299", "#cc527699", "#42857599", "#868686FF",
      "#006400", "#0A47FFFF", "#3B1B53FF", "#749B58FF",
      "#ccc05299", "#cc765299", "#1f0fdf99", "#00D68FFF",
      "#14FFB1FF", "#3C5488FF", "#8F7700FF", "#164194FF",
      "#0094CDFF", "#FFDAB9", "#FF00FF", "#00FFFF", "green",
      "blue", "#003C67FF", "#52a7cc99", "yellow"
    )
  ),

  # ---------------------------------------------------------------------------
  # QC spatial maps
  # plots covering all four tissue sections:
  #   libsize  — total UMI count per bin (Spectral palette).
  #   mt_pct   — mitochondrial gene fraction per bin.
  # ---------------------------------------------------------------------------
  # QC
  # UMI counts
  tar_target(
    spe_hd_ko_wt_libsize_8um,
    format = "file",
    {
      p <- plot_spatial_binned(
        spe = spe_hd_ko_wt_cut_8um_labeled,
        value = "sum",
      ) +
        scale_fill_gradientn(
          colours = colorRampPalette(rev(RColorBrewer::brewer.pal(11, "Spectral")))(100)
        ) +
        guides(fill = guide_colorbar(title = "UMI counts"))

      file_path <- file.path("output", "spe_hd_ko_wt_libsize_8um.pdf")
      ggsave(file_path, p, width = 20, height = 20, dpi = 300, units = "cm")
      file_path
    },
    resources = tar_resources(
      crew = tar_resources_crew(controller = "scheduler_1c40g")
    )
  ),
  tar_target(
    spe_hd_ko_wt_mt_pct_8um,
    format = "file",
    {
      p <- plot_spatial_binned(
        spe = spe_hd_ko_wt_cut_8um_labeled,
        value = "subsets_mt_percent",
      ) +
        scale_fill_gradientn(
          colours = colorRampPalette(rev(RColorBrewer::brewer.pal(11, "Spectral")))(100)
        ) +
        guides(fill = guide_colorbar(title = "% mitochondrial genes"))

      file_path <- file.path("output", "spe_hd_ko_wt_mt_pct_8um.pdf")
      ggsave(file_path, p, width = 20, height = 20, dpi = 300, units = "cm")
      file_path
    },
    resources = tar_resources(
      crew = tar_resources_crew(controller = "scheduler_1c40g")
    )
  ),
  # Debris removal
  tar_target(
    spe_hd_ko_wt_debris_8um,
    format = "file",
    {
      p <- plot_spatial_binned(
        spe = spe_hd_ko_wt_cut_8um,
        value = as.numeric(!qc_flags_hd_ko_wt_8um$main_tissue)
      ) +
        scale_fill_gradient(
          low = "grey90", high = "#b2182b",
          limits = c(0, 1), labels = scales::percent
        ) +
        guides(fill = guide_colorbar(title = "Bins removed\n(debris fragment)"))
      file_path <- file.path("output", "spe_hd_ko_wt_debris_8um.pdf")
      ggsave(file_path, p, width = 20, height = 20, dpi = 300, units = "cm")
      file_path
    },
    resources = tar_resources(
      crew = tar_resources_crew(controller = "scheduler_1c40g")
    )
  ),
  # Bins removed by the combined bin QC (qc_flags_hd_ko_wt_8um: debris
  # fragments, high mito %, RCTD reject, SpotSweeper local outlier), shown as the fraction of 8 µm bins
  # removed per display pixel (same approach as the mito-only plot below).
  tar_target(
    spe_hd_ko_wt_qc_removed_8um,
    format = "file",
    {
      # unlabelled object, avoids depending on GC sub-clustering)
      p <- plot_spatial_binned(
        spe = spe_hd_ko_wt_cut_8um,
        value = as.numeric(!qc_flags_hd_ko_wt_8um$qc_pass)
      ) +
        scale_fill_gradient(
          low = "grey90", high = "#b2182b",
          limits = c(0, 1), labels = scales::percent
        ) +
        guides(fill = guide_colorbar(title = "Bins removed\n(debris, mito %,\nRCTD reject,\nlocal outlier)"))

      file_path <- file.path("output", "spe_hd_ko_wt_qc_removed_8um.pdf")
      ggsave(file_path, p, width = 20, height = 20, dpi = 300, units = "cm")
      file_path
    },
    resources = tar_resources(
      crew = tar_resources_crew(controller = "scheduler_1c40g")
    )
  ),
  # SpotSweeper local outliers (any of library size / detected genes / mito %),
  tar_target(
    spe_hd_ko_wt_local_outliers_8um,
    format = "file",
    {
      p <- plot_spatial_binned(
        spe = spe_hd_ko_wt_cut_8um,
        value = as.numeric(dplyr::coalesce(spotsweeper_hd_ko_wt_8um$local_outlier, FALSE))
      ) +
        scale_fill_gradient(
          low = "grey90", high = "#b2182b",
          limits = c(0, 1), labels = scales::percent
        ) +
        guides(fill = guide_colorbar(title = "Bins flagged\n(SpotSweeper\nlocal outlier)"))

      file_path <- file.path("output", "spe_hd_ko_wt_local_outliers_8um.pdf")
      ggsave(file_path, p, width = 20, height = 20, dpi = 300, units = "cm")
      file_path
    },
    resources = tar_resources(
      crew = tar_resources_crew(controller = "scheduler_1c40g")
    )
  ),
  # Bins removed by the mitochondrial-% QC filter (spe$filter == FALSE).
  tar_target(
    spe_hd_ko_wt_mt_filtered_8um,
    format = "file",
    {
      spe <- spe_hd_ko_wt_cut_8um_labeled
      p <- plot_spatial_binned(
        spe = spe,
        value = as.numeric(!spe$filter)
      ) +
        scale_fill_gradient(
          low = "grey90", high = "#b2182b",
          limits = c(0, 1), labels = scales::percent
        ) +
        guides(fill = guide_colorbar(title = "Bins filtered\n(high mito %)"))

      file_path <- file.path("output", "spe_hd_ko_wt_mt_filtered_8um.pdf")
      ggsave(file_path, p, width = 20, height = 20, dpi = 300, units = "cm")
      file_path
    },
    resources = tar_resources(
      crew = tar_resources_crew(controller = "scheduler_1c40g")
    )
  ),

  # ---------------------------------------------------------------------------
  # Zoomed spatial view of a single germinal centre in sample 709 (WT).
  # Three panels side by side: RCTD cluster labels, light zone signature score,
  # and dark zone signature score (sum of raw counts for zone-specific genes).
  # ---------------------------------------------------------------------------
  tar_target(
    zoomed_spatial_plot,
    format = "file",
    {
      # subset to a gc region in 709
      spe <- spe_hd_ko_wt_cut_8um_labeled
      spe <- spe[, spe$sample_id == "hd_wt_8um_709"]
      spe <- spe[, spatialCoords(spe)[, 1] > 5500 & spatialCoords(spe)[, 1] < 7500 &
                   spatialCoords(spe)[, 2] > 10900 & spatialCoords(spe)[, 2] < 12900]
      spe$cluster <- fct_drop(spe$cluster) |>
        fct_recode("Progenitor-like cells" = "Stem cells")

      lz_sum <- colSums(SingleCellExperiment::counts(spe[dz_lz_signatures_novic$gene[dz_lz_signatures_novic$zone == "LZ"], ]))
      dz_sum <- colSums(SingleCellExperiment::counts(spe[dz_lz_signatures_novic$gene[dz_lz_signatures_novic$zone == "DZ"], ]))

      # Colours matched by name
      cluster_palette <- c(
        ash_palette,
        "Progenitor-like cells"        = ash_palette[["Stem cells"]],
        "Germinal centre (unassigned)" = ash_palette[["GC B Cells"]],
        "Dark zone"                    = "#FF8C00",
        "Light zone"                   = "#68228B"
      )
      stopifnot(all(levels(spe$cluster) %in% names(cluster_palette)))

      p1 <- plot_spatial_tiles(
        spe,
        "cluster",
        cluster_palette[levels(spe$cluster)]
      ) +
        ggtitle("") +
        guides(fill = guide_legend(title = "Cluster"))
      p2 <- plot_spatial_tiles(spe, lz_sum) +
        ggtitle("Light zone signature genes expression") +
        guides(fill = guide_colorbar(title = "Sum"))
      p3 <- plot_spatial_tiles(spe, dz_sum) +
        ggtitle("Dark zone signature genes expression") +
        guides(fill = guide_colorbar(title = "Sum"))
      p <- (p1 | p2 | p3) & theme(panel.grid = element_blank())

      file_path <- file.path("output", "zoomed_spatial_plot.pdf")
      ggsave(
        filename = file_path,
        plot = p,
        width = 40, height = 10, dpi = 300, units = "cm"
      )
      file_path
    },
    resources = tar_resources(
      crew = tar_resources_crew(controller = "scheduler_1c40g")
    )
  ),

  # ---------------------------------------------------------------------------
  # DE result plots — T-bet target gene enrichment
  # MA plots (mean expression vs log-fold-change) and barcode plots showing
  # the rank positions of T-bet target genes in each cell type's KO vs WT
  # DE analysis, ordered by ROAST p-value significance.
  # Points/bars are coloured by prior directional DE status (up/down in
  # Tbx21 KO from the reference bulk RNA-seq study).
  # ---------------------------------------------------------------------------
  # DE result plots
  # T-bet
  tar_target(HD_KO_WT_Tbet_MAplot_all,
    format = "file",
    deployment = "main",
    efits_hd_ko_wt_cut_8um |>
      # subset(names(efits_hd_ko_wt) != "B cell") |>
      (\(efits) {
        out_file <- file.path("output", "HD_KO_WT_Tbet_MAplot_all.pdf")
        pdf(out_file, width = 10, height = 16)
        par(mfrow = c(3, 2))
        for (efit in efits) {
          status <- efit$genes |>
            dplyr::left_join(prev_de, by = c("symbol" = "Symbol")) |>
            mutate(status = case_when(
              is.na(logFC) ~ "Other",
              symbol == "Tbx21" ~ "T-bet",
              logFC > 0 ~ "T-bet up-regulated",
              logFC < 0 ~ "T-bet down-regulated"
            )) |>
            dplyr::pull(status) |>
            factor()
          limma::plotMA(efit,
            status = status,
            main = paste0("KO vs. WT MA plot of ", efit$cluster, " DE analysis"),
            values = c("T-bet up-regulated", "T-bet down-regulated", "T-bet"),
            hl.col = c("red", "blue", "blue"),
            hl.pch = c(16, 16, 17),
            hl.cex = c(0.7, 0.7, 1)
          )
        }
        dev.off()
        return(out_file)
      })()
  ),
  tar_target(
    HD_KO_WT_Tbet_barcodeplot_all,
    format = "file",
    deployment = "main",

    efits_hd_ko_wt_cut_8um |>
      (\(efits) {
        add_arial()
        out_file <- file.path("output", "HD_KO_WT_Tbet_barcodeplot_all.pdf")
        pdf(out_file, width = 12, height = 16)
        par(
          mfrow = c(5, 3),
          family = "Arial",
          mai = c(0, 0, 0, 0),
          mar = c(3, 1, 1, 0) + 1.5
        )
        # order by significance
        clusters <- roast_table_tbet_hd_ko_wt_cut_8um |>
          arrange(P.Value) |>
          pull('cell-type')
        for (i in seq_along(efits)) {
          efit <- efits[[clusters[i]]]
          status <- efit$genes |>
            dplyr::left_join(prev_de, by = c("symbol" = "Symbol")) |>
            mutate(
              status = case_when(
                is.na(logFC) ~ "Other",
                logFC > 0 ~ "T-bet up-regulated",
                logFC < 0 ~ "T-bet down-regulated"
              )
            ) |>
            dplyr::pull(status) |>
            factor(levels = c("T-bet up-regulated", "T-bet down-regulated", "Other"))
          barcodeplot(efit$t[, "KovsWt"],
            index = status == "T-bet up-regulated", index2 = status == "T-bet down-regulated",
            main = ""
          )
          # "Stem cells" should read "progenitor-like"
          panel_title <- dplyr::recode(efit$cluster, "Stem cells" = "Progenitor-like cells")
          mtext(sprintf("%s. %s", LETTERS[i], panel_title), side = 3, adj = 0, line = 1, font = 2, cex = 1.2)
        }
        dev.off()
        return(out_file)
      })()

  ),
  # ---------------------------------------------------------------------------
  # DE result plots — sex-linked gene enrichment
  # MA and barcode plots for Y-chromosome and X-inactivation-escape genes
  # ---------------------------------------------------------------------------
  # Sex specific genes
  tar_target(HD_KO_WT_sex_MAplot_all,
    format = "file",
    deployment = "main",
    efits_hd_ko_wt_cut_8um |>
      # subset(names(efits_hd_ko_wt) != "B cell") |>
      (\(efits) {
        out_file <- file.path("output", "HD_KO_WT_sex_MAplot_all.pdf")
        pdf(out_file, width = 10, height = 16)
        par(mfrow = c(3, 2))
        for (efit in efits) {
          chr <- efit$gene$chromosome_name
          chr <- ifelse(efit$gene$symbol %in% xie_genes, "XiE", chr)
          chr[!chr %in% c("XiE", "Y")] <- "Other"
          chr <- factor(chr,
            levels = c("XiE", "Y", "Other"),
            labels = c("XiE gene", "chrY gene", "Other")
          )
          limma::plotMA(efit,
            status = chr,
            coef = "KovsWt",
            main = paste0("Male vs. Female\nMA plot of ", efit$cluster, " DE analysis"),
            hl.col = c("blue", "red", "black")
          )
        }
        dev.off()
        return(out_file)
      })()
  ),
  tar_target(
    HD_KO_WT_sex_barcodeplot_all,
    format = "file",
    deployment = "main",
    efits_hd_ko_wt_cut_8um |>
      (\(efits) {
        add_arial()
        out_file <- file.path("output", "HD_KO_WT_sex_barcodeplot_all.pdf")
        pdf(out_file, width = 28, height = 20)
        par(
          mfrow = c(4, 4),
          family = "Arial"
        )
        clusters <- roast_table_sex_hd_ko_wt_cut_8um |>
          arrange(P.Value) |>
          pull('cell-type')
        for (i in seq_along(efits)) {
          efit <- efits[[clusters[i]]]
          chr <- efit$gene$chromosome_name
          chr <- ifelse(efit$gene$symbol %in% xie_genes, "XiE", chr)
          chr[!chr %in% c("XiE", "Y")] <- "Other"
          chr <- factor(chr,
            levels = c("XiE", "Y", "Other")
          )
          barcodeplot(
            efit$t[, "KovsWt"],
            index = chr == "Y", index2 = chr == "XiE", main = ""
          )
          mtext(sprintf("%s. %s", LETTERS[i], efit$cluster), side = 3, adj = 0, line = 1, font = 2, cex = 1.8)
        }
        dev.off()
        return(out_file)
      })()
  ),

  # ---------------------------------------------------------------------------
  # DZ vs LZ barcode plot (WT samples only)
  # ---------------------------------------------------------------------------
  tar_target(
    HD_WT_dzlz_barcodeplot,
    format = "file",
    deployment = "main",
    {
      outfile <- file.path("output", "dz_lz_barcodeplot.pdf")
      add_arial()
      pdf(outfile, width = 8, height = 6)
      par(family = "Arial")
      efit <- efits_dz_lz_cut_8um[["wt"]]
      status <- efit$genes |>
        dplyr::mutate(symbol = toupper(symbol)) |>
        dplyr::left_join(bulk_dz_lz_signatures, by = c("symbol" = "symbol")) |>
        dplyr::mutate(
          status = case_when(
            is.na(z) ~ "Other",
            z > 0 ~ "Up in previous DZ vs. LZ signature",
            z < 0 ~ "Down in previous DZ vs. LZ signature"
          )
        ) |>
        dplyr::pull(status)
      barcodeplot(efit$t[, "DZvsLZ"],
        index = status == "Up in previous DZ vs. LZ signature",
        index2 = status == "Down in previous DZ vs. LZ signature",
        main = ""
      )
      dev.off()
      outfile
    }
  ),

  # ---------------------------------------------------------------------------
  # Spatial cluster / zone maps
  # spe_zone_hd_ko_wt_ggplot_8um_ash     — RCTD cell type labels
  # spe_zone_hd_ko_wt_ggplot_8um — same but different styling...
  # ---------------------------------------------------------------------------
  tar_target(
    spe_zone_hd_ko_wt_ggplot_8um,
    format = "file",
    {
      p <- plot_spatial_binned(
        spe = spe_hd_ko_wt_cut_8um_labeled,
        value = "cluster",
        palette = rachel_palette
      )

      file_path <- file.path("output", "spe_zone_hd_ko_wt_8um.pdf")
      ggsave(file_path, p, width = 20, height = 20, dpi = 300, units = "cm")
      file_path
    },
    resources = tar_resources(
      crew = tar_resources_crew(controller = "scheduler_1c40g")
    )
  ),
  # in ash's palette, with black background
  tar_target(
    spe_zone_hd_ko_wt_ggplot_8um_ash,
    format = "file",
    {
      spe <- spe_hd_ko_wt_cut_8um_labeled
      labels <- spe$cluster |>
        fct_recode(
          "GC B Cells" = "Light zone",
          "GC B Cells" = "Dark zone",
          "GC B Cells" = "Germinal centre (unassigned)"
        )
      p <- plot_spatial_binned(
        spe = spe,
        value = labels,
        palette = ash_palette
      ) +
        theme(
          plot.title = element_text(hjust = 0.5, size = 14, color = "white"),
          strip.text = element_text(size = 14, color = "white"),
          legend.text = element_text(size = 14, color = "white"),
          legend.title = element_text(size = 14, color = "white"),
          plot.background = element_rect(fill = "black", color = NA),
          panel.background = element_rect(fill = "black", color = NA),
          panel.grid = element_blank()
        ) +
        annotation_custom(
          grob = grid::linesGrob(gp = grid::gpar(col = "white", lwd = 2)),
          xmin = 5, xmax = 3768, ymin = -5005, ymax = -5000
        )
      file_path <- file.path("output", "spe_zone_hd_ko_wt_8um_ash.pdf")
      ggsave(
        filename = file_path,
        plot = p,
        width = 20,
        height = 20,
        dpi = 300,
        units = "cm"
      )
      file_path
    },
    resources = tar_resources(
      crew = tar_resources_crew(controller = "scheduler_1c40g")
    )
  ),
  # ---------------------------------------------------------------------------
  # UMAP visualisations
  # banksy_umap — the joint Banksy UMAP.
  # umap_hd_ko_wt_8um — an expression-only UMAP (PCA on log-normalised
  #   counts) as an alternative view.
  # Both are coloured by RCTD cell type label using ash_palette.
  # ---------------------------------------------------------------------------
  # UMAP
  # Using the banksy UMAP
  tar_target(
    banksy_umap_hd_ko_wt_8um,
    format = "file",
    {
      spe <- spe_hd_ko_wt_cut_8um_labeled
      df <- cbind(
        as.data.frame(reducedDim(spe, "UMAP")),
        as.data.frame(colData(spe))
      ) |>
        mutate(
          cluster = fct_recode(cluster,
            "GC B Cells" = "Light zone",
            "GC B Cells" = "Dark zone",
            "GC B Cells" = "Germinal centre (unassigned)"
          )
        )

      p <- df |>
        ggplot(aes(x = V1, y = V2, color = cluster)) +
        ggrastr::geom_point_rast(size = 0.01, alpha = 0.5) +
        scale_color_manual(values = ash_palette) +
        theme_classic() +
        labs(
          title = "Banksy UMAP of VisiumHD samples",
          x = "UMAP1",
          y = "UMAP2",
          color = "Cell Type"
        ) +
        theme(
          plot.title = element_text(hjust = 0.5),
          legend.text = element_text(size = 10),
          legend.title = element_text(size = 12)
        ) +
        # Large points in the legend
        guides(color = guide_legend(override.aes = list(
          size = 4,
          alpha = 1
        )))
      file_path <- file.path("output", "banksy_umap_hd_ko_wt_8um.pdf")
      ggsave(file_path, p, width = 12, height = 9, dpi = 300)
      file_path
    },
    resources = tar_resources(
      crew = tar_resources_crew(controller = "scheduler_1c120g")
    )
  ),

  # Computing UMAP without spatial information
  tar_target(
    umap_df_hd_ko_wt_8um,
    {
      # Embedding of bins passing QC.
      keep <- which(qc_flags_hd_ko_wt_8um$qc_pass)
      spe <- spe_hd_ko_wt_cut_8um[, keep]
      spe <- computeLibraryFactors(spe) |>
        logNormCounts()
      spe <- spe |>
        scater::runPCA() |>
        scater::runUMAP()

      tibble(
        bin = keep,
        UMAP1 = reducedDim(spe, "UMAP")[, 1],
        UMAP2 = reducedDim(spe, "UMAP")[, 2]
      )
    },
    resources = tar_resources(
      crew = tar_resources_crew(controller = "scheduler_1c120g")
    )
  ),
  # UMAP plot
  tar_target(
    umap_hd_ko_wt_8um,
    format = "file",
    {
      p <- umap_df_hd_ko_wt_8um |>
        mutate(
          cluster = rctd_subclustered_labels_hd_ko_wt_8um[bin],
          cluster = fct_recode(cluster,
            "GC B Cells" = "Light zone",
            "GC B Cells" = "Dark zone",
            "GC B Cells" = "Germinal centre (unassigned)"
          )
        ) |>
        ggplot(aes(x = UMAP1, y = UMAP2, color = cluster)) +
        ggrastr::geom_point_rast(size = 0.01, alpha = 0.3) +
        scale_color_manual(values = ash_palette) +
        theme_classic() +
        labs(
          title = "UMAP of VisiumHD samples",
          x = "UMAP1",
          y = "UMAP2",
          color = "Cell Type"
        ) +
        guides(color = guide_legend(override.aes = list(size = 4)))
      file_path <- file.path("output", "umap_hd_ko_wt_8um.pdf")
      ggsave(file_path, p, width = 12, height = 9, dpi = 300)
      file_path 
    },
    resources = tar_resources(
      crew = tar_resources_crew(controller = "scheduler_1c40g")
    )
  ),

  # ---------------------------------------------------------------------------
  # Tbx21 spatial expression map
  # Raw count for the Tbx21 gene plotted across all four tissue sections to
  # visually verify that KO samples have substantially reduced expression.
  # ---------------------------------------------------------------------------
  # Tbet counts
  tar_target(
    spe_hd_ko_wt_tbx21_8um,
    format = "file",
    {
      tbx21 <- SingleCellExperiment::counts(
        spe_hd_ko_wt_cut_8um_labeled
      )["Tbx21", ]

      p <- plot_spatial_binned(
        spe = spe_hd_ko_wt_cut_8um_labeled,
        value = tbx21
      ) +
        scale_fill_gradientn(
          colours = colorRampPalette(rev(RColorBrewer::brewer.pal(11, "Spectral")))(100)
        ) +
        guides(fill = guide_colorbar(title = "Raw counts")) +
        ggtitle("Tbx21")

      file_path <- file.path("output", "spe_hd_ko_wt_tbx21_8um.pdf")
      ggsave(file_path, p, width = 20, height = 20, dpi = 300, units = "cm")
      file_path
    },
    resources = tar_resources(
      crew = tar_resources_crew(controller = "scheduler_1c40g")
    )
  ),

  # ---------------------------------------------------------------------------
  # Cell type composition bar chart
  # Proportion of each RCTD-assigned cell type per sample, grouped by KO/WT,
  # as a grouped bar chart to summarise overall tissue composition.
  # ---------------------------------------------------------------------------
  tar_target(
    cell_type_composition_hd_ko_wt_ggplot_8um,
    format = "file",
    {
      tb <- SummarizedExperiment::colData(spe_hd_ko_wt_cut_8um_labeled) |>
        as.data.frame() |>
        as_tibble()

      p_bars <- tb |>
        dplyr::count(group, cluster) |>
        mutate(pct = n / sum(n), .by = group) |>
        ggplot(aes(x = cluster, y = pct, fill = group)) +
        geom_col(position = "dodge")
      file_path <- file.path("output", "cell_type_composition_hd_ko_wt_ggplot_8um.pdf")
      ggsave(file_path, p_bars, width = 15, height = 10, dpi = 300, units = "cm")
      file_path
    },
    resources = tar_resources(
      crew = tar_resources_crew(controller = "scheduler_1c120g")
    )
  ),

  # ---------------------------------------------------------------------------
  # GC marker gene heatmaps (Banksy DZ/LZ subclusters)
  # For each genotype (KO, WT), bins classified as GC B cells are extracted
  # and their Banksy subclusters are used as columns.  Rows are DZ/LZ marker
  # genes; expression is row-scaled z-scored mean counts per cluster.
  # ---------------------------------------------------------------------------
  tar_target(
    GC_markers_heatmap_hd_8um_ko,
    format = "file",
    {
      #spe <- spe_hd_ko_wt_8um[, as.numeric(colnames(spe_banksy_gc_subclustering_hd_8um_ko))]
      #spe$cluster <- spe_banksy_gc_subclustering_hd_8um_ko$clust_M0_lam0.2_k50_res0.7
      spe <- spe_hd_ko_wt_cut_8um[, as.numeric(colnames(rctd_hd_ko_wt_8um_ko_gc_subclusters))]
      spe$cluster <- rctd_hd_ko_wt_8um_ko_gc_subclusters$clust_M0_lam0.2_k50_res0.5

      mtx <- SingleCellExperiment::counts(spe[dz_lz_signatures$gene, ]) |>
        as("CsparseMatrix") |>
        S4Arrays::colsum(group = spe$cluster, reorder = TRUE)

      cell_numbers <- table(spe$cluster) |>
        as.data.frame() |>
        (\(x) setNames(x$Freq, x$Var1))()
      cell_numbers_elsewhere <- sum(cell_numbers) - cell_numbers

      expr <- sweep(mtx, 2, cell_numbers[colnames(mtx)], "/")
      expr_elsewhere <- rowSums(mtx) - mtx
      expr_elsewhere <- sweep(expr_elsewhere, 2, cell_numbers_elsewhere[colnames(expr_elsewhere)], "/")
      logfc <- log2(expr / expr_elsewhere)

      p <- ComplexHeatmap::Heatmap(
        t(scale(t(expr))),
        name = "expression",
        col = circlize::colorRamp2(c(-2, 0, 2), c("blue", "white", "red")),
        cluster_rows = FALSE,
        cluster_columns = FALSE,
        row_split = dz_lz_signatures$zone,
        show_row_names = TRUE,
        show_column_names = TRUE,
        row_title = "",
        column_title = "Cluster",
        row_names_gp = grid::gpar(fontsize = 24),
        column_names_gp = grid::gpar(fontsize = 24)
      )

      file_path <- file.path("output", "GC_markers_heatmap_hd_8um_ko.pdf")
      pdf(file_path, width = 8, height = 10)
      print(p)
      dev.off()
      file_path
    },
    resources = tar_resources(
      crew = tar_resources_crew(controller = "scheduler_1c80g")
    )
  ),

  tar_target(
    GC_markers_heatmap_hd_8um_wt,
    format = "file",
    {
      #spe <- spe_hd_ko_wt_8um[, as.numeric(colnames(spe_banksy_gc_subclustering_hd_8um_wt))]
      #spe$cluster <- spe_banksy_gc_subclustering_hd_8um_wt$clust_M0_lam0.2_k50_res0.7
      spe <- spe_hd_ko_wt_cut_8um[, as.numeric(colnames(rctd_hd_ko_wt_8um_wt_gc_subclusters))]
      spe$cluster <- rctd_hd_ko_wt_8um_wt_gc_subclusters$clust_M0_lam0.2_k50_res0.5

      mtx <- SingleCellExperiment::counts(spe[dz_lz_signatures$gene, ]) |>
        as("CsparseMatrix") |>
        S4Arrays::colsum(group = spe$cluster, reorder = TRUE)

      cell_numbers <- table(spe$cluster) |>
        as.data.frame() |>
        (\(x) setNames(x$Freq, x$Var1))()
      cell_numbers_elsewhere <- sum(cell_numbers) - cell_numbers

      expr <- sweep(mtx, 2, cell_numbers[colnames(mtx)], "/")
      expr_elsewhere <- rowSums(mtx) - mtx
      expr_elsewhere <- sweep(expr_elsewhere, 2, cell_numbers_elsewhere[colnames(expr_elsewhere)], "/")
      logfc <- log2(expr / expr_elsewhere)

      p <- ComplexHeatmap::Heatmap(
        t(scale(t(expr))),
        name = "expression",
        col = circlize::colorRamp2(c(-2, 0, 2), c("blue", "white", "red")),
        cluster_rows = FALSE,
        cluster_columns = FALSE,
        row_split = dz_lz_signatures$zone,
        show_row_names = TRUE,
        show_column_names = TRUE,
        row_title = "",
        column_title = "Cluster",
        row_names_gp = grid::gpar(fontsize = 24),
        column_names_gp = grid::gpar(fontsize = 24)
      )

      file_path <- file.path("output", "GC_markers_heatmap_hd_8um_wt.pdf")
      pdf(file_path, width = 8, height = 10)
      print(p)
      dev.off()
      file_path
    },
    resources = tar_resources(
      crew = tar_resources_crew(controller = "scheduler_1c80g")
    )
  ),

  # volcano plots
  tar_target(
    HD_DZ_LZ_volcano_plot_8um,
    format = "file",
    {
    label_genes <- c(
      # up in light zone
      "Sdc4", "S100a10", "Slc17a9", "Cxcl13", "Irf4", "Fcer2a", "Cd5", "Cd83",
      "Cd40", "Cd38", "Cxcr5",
      # up in dark zone
      "Foxm1", "Phf19", "Helq", "Sh2b2", "Cxcr4", "Rgs13", "Ighe", "Msh3",
      "Cdca8", "Ccna2", "Nek2", "Rassf6", "Bub1b", "Gpsm2", "Msh6", "Cenpa",
      "Ighg1"
    )
    tt <- topTable(efits_dz_lz_cut_8um$wt, coef = "DZvsLZ", n = Inf)
    label_df <- tt |> filter(symbol %in% label_genes, adj.P.Val < 0.05)
    (
      tt |>
        ggplot(aes(x = logFC, y = -log10(adj.P.Val))) +
        geom_point(
          aes(
            color = ifelse(
              adj.P.Val < 0.05 & abs(logFC) > 1,
              ifelse(
                logFC > 0,
                "Significant (Upregulated)",
                "Significant (Downregulated)"
              ),
              "Not Significant"
            )
          ), size = 2, alpha = 0.8
        ) +
        scale_color_manual(values = c("Significant (Downregulated)" = "#2B6CB0",
                                      "Significant (Upregulated)" = "#B83227",
                                      "Not Significant" = "#CFCFCF")) +
        # Add reference lines
        geom_vline(xintercept = 1, linetype = "dashed", color = "black") +
        geom_vline(xintercept = -1, linetype = "dashed", color = "black") +
        geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "black") +
        # symmetric x-axis limits
        scale_x_continuous(limits = c(-5.1, 5.1)) +
        # Add plot title and axis labels
        ggrepel::geom_text_repel(
          data = label_df, aes(label = symbol),
          fontface = "italic", size = 3.5, max.overlaps = Inf,
          min.segment.length = 0, segment.size = 0.3, seed = 1
        ) +
        labs(title = "Dark Zone vs. Light Zone in Wild Type samples",
             x = "Log2 Fold Change",
             y = "-Log10(Adjusted P-value)",
             color = "DE Status") +
        # Use a theme with a border
        theme_classic() +
        theme(panel.border = element_rect(color = "black", fill = NA, size = 1),
              plot.title = element_text(hjust = 0.5))
    ) |>
      ggsave(
        filename = file.path("output", "HD_DZ_LZ_volcano_plot_8um.pdf"),
        plot = _,
        width = 8, height = 6
      )
    }
  ),

  # GC WT vs. KO volcano plot
  tar_target(
    HD_KO_WT_volcano_plot_gc_8um,
    format = "file",
    (
      topTable(efits_hd_ko_wt_cut_8um$`Germinal centre`, n = Inf) |>
        mutate(
          DE_Status = case_when(
          adj.P.Val < 0.05 & logFC > 1 ~ "Significant (Upregulated in KO)",
          adj.P.Val < 0.05 & logFC < -1 ~ "Significant (Downregulated in KO)",
          TRUE ~ "Not Significant"
        )
      ) |>
        ggplot(aes(x = logFC, y = -log10(adj.P.Val))) +
        geom_point(aes(color = DE_Status), size = 2, alpha = 0.8) +
        # highlight Tbx21
        geom_point(
          data = filter(topTable(efits_hd_ko_wt_cut_8um$`Germinal centre`, n = Inf), symbol == "Tbx21"),
          aes(x = logFC, y = -log10(adj.P.Val)),
          color = "yellow", size = 3
        ) +
        ggrepel::geom_text_repel(
          data = subset(topTable(efits_hd_ko_wt_cut_8um$`Germinal centre`, n = Inf), symbol == "Tbx21"),
          aes(label = "Tbx21"),
          box.padding = 0.35, point.padding = 0.5, size = 5, nudge_x = -2, nudge_y = 0.4
        ) +
        scale_color_manual(values = c("Significant (Upregulated in KO)" = "#b2182b",
                                      "Significant (Downregulated in KO)" = "#2166ac",
                                      "Not Significant" = "grey")) +
        # Add reference lines
        geom_vline(xintercept = 1, linetype = "dashed", color = "black") +
        geom_vline(xintercept = -1, linetype = "dashed", color = "black") +
        geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "black") +
        # symmetric x-axis limits
        scale_x_continuous(limits = c(-9, 9)) +
        # Add plot title and axis labels
        labs(title = "Germinal Centre KO vs. WT",
             x = "Log2 Fold Change",
             y = "-Log10(Adjusted P-value)",
             color = "DE Status") +
        # Use a theme with a border
        theme_classic() +
        theme(panel.border = element_rect(color = "black", fill = NA, size = 1),
              plot.title = element_text(hjust = 0.5))
    ) |>
      ggsave(
        filename = file.path("output", "HD_KO_WT_volcano_plot_gc_8um.pdf"),
        plot = _,
        width = 8, height = 6
      )
  ),

  # Tbet (ko vs. wt) volcano plots - all other cell types
  tar_target(
    HD_KO_WT_volcano_plot_other,
    format = "file",
    {
      cell_types <- roast_table_tbet_hd_ko_wt_cut_8um |>
        filter(! `cell-type` %in% c("Germinal centre", "Naive B cells")) |>
        arrange(P.Value) |>
        pull(`cell-type`) |>
        as.character()
      efits <- efits_hd_ko_wt_cut_8um[cell_types]
      # "Stem cells" should read as progenitor-like
      names(efits) <- dplyr::recode(names(efits), "Stem cells" = "Progenitor-like cells")
      add_arial()
      p_all <- plot_volcano_facet(efits, hl_gene = "Tbx21", size = 3) +
        theme(
          text = element_text(family = "Arial")
        )
      out_file <- file.path("output", "HD_KO_WT_volcano_plot_other_cell_types_8um.pdf")
      ggsave(out_file, p_all, width = 15, height = 10, dpi = 300)
      out_file
    }
  ),

  # expression for marker gene dot plots
  tar_target(
    dotplot_tb_rctd_hd_ko_wt_8um,
    {
      markers_df <- rbind(zone_markers_df, dz_lz_signatures_novic) |>
        as_tibble() |>
        select(-EnsembleID) |>
        mutate(
          zone = fct_recode(
            zone,
            "Light zone" = "LZ",
            "Dark zone" = "DZ",
            "Plasma B cells" = "Plasma cell",
            "Erythrocytes" = "Erythrocyte",
            "Macrophages" = "Macrophage",
            "T cells" = "T cell"
          )
        )

      spe <- spe_hd_ko_wt_cut_8um_labeled
      # apply the bin QC (qc_flags_hd_ko_wt_8um) so the bubble plots use the same bins as the DE
      spe <- spe[, qc_flags_hd_ko_wt_8um$qc_pass]
      gc_spe <- spe[, spe$cluster %in% c("Dark zone", "Light zone", "Germinal centre (unassigned)")]
      gc_spe$cluster <- "Germinal centre"
      spe <- cbind(spe, gc_spe)

      tb <- counts(spe)[rownames(spe) %in% markers_df$gene, ] |>
        as.matrix() |>
        t() |>
        as.data.frame()
      tb <- sapply(
        split.default(tb, names(tb)),
        function(x) rowSums(as.matrix(x))
      ) |>
        as.data.frame() |>
        as_tibble() |>
        mutate(
          # genotype = spe$group,
          cell_type = spe$cluster
        ) |>
        pivot_longer(
          cols = all_of(markers_df$gene),
          names_to = "gene",
          values_to = "expression"
        ) |>
        left_join(markers_df,
          by = "gene", relationship = "many-to-many"
        )

      tb
    },
    resources = tar_resources(
      crew = tar_resources_crew(controller = "scheduler_1c120g")
    )
  ),

  # dot plot for marker genes
  tar_target(
    dotplot_rctd_hd_ko_wt_8um,
    format = "file",
    {
      tb_summary <- dotplot_tb_rctd_hd_ko_wt_8um |>
        group_by(cell_type, gene, zone) |>
        summarise(
          average_expression = mean(expression),
          pct_expressing = sum(expression > 0) / n() * 100,
          .groups = "drop"
        )

      tb <- tb_summary |>
        filter(
          ! cell_type %in% c("Germinal centre (unassigned)", "Dark zone", "Light zone"),
          ! zone %in% c(
            "Dark zone", "Light zone",
            "Red pulp", "Marginal zone", "White pulp"
          )
        ) |>
        # reorder levels in cell_type and zone
        mutate(
          cell_type = fct_recode(
            factor(cell_type, levels = c(
              "Plasma B cells", "Naive B cells", "Germinal centre",
              "T cells", "Erythrocytes", "Macrophages", "Granulocytes",
              "Monocytes", "DC", "NK cells", "Stem cells"
            )),
            "Progenitor-like cells" = "Stem cells"
          ),
          zone = factor(zone, levels = c(
            "Plasma B cells", "B cell", "Germinal centre",
            "T cells", "Erythrocytes", "Macrophages", "Neutrophil"
            # "Red pulp", "Marginal zone", "White pulp"
          ))
        ) |>
        mutate(
          scaled_average_expression = as.vector(scale(average_expression)),
          .by = c(gene, zone)
        ) |>
        na.fail()

      facet_bg <- tibble(zone = factor(levels(tb$zone), levels = levels(tb$zone))) |>
        mutate(
          id = row_number(),
          fill_group = id %% 2 == 0
        ) |>
        filter(fill_group) # keep every second zone for background shading
      diag_bg <- expand_grid(
        zone = factor(levels(tb$zone), levels = levels(tb$zone)),
        cell_type = factor(levels(tb$cell_type), levels = levels(tb$cell_type))
      ) |>
        mutate(
          fill_group = as.character(zone) == as.character(cell_type),
          y_center = as.numeric(cell_type),
          ymin = y_center - 0.5,
          ymax = y_center + 0.5
        ) |>
        filter(fill_group)


      p <- ggplot() +
        geom_rect(
          data = facet_bg,
          aes(xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf),
          fill = "grey95",
          inherit.aes = FALSE # Prevents it from looking for 'color' or 'size'
        ) +
        geom_point(data = tb, shape = 21, colour = "black", stroke = 0.2, aes(
          x = cell_type, y = gene, size = pct_expressing, fill = scaled_average_expression
        )) +
        facet_grid(zone ~ ., scales = "free_y", space = "free_y", switch = "y") +
        dotplot_style() +
        labs(
          x = "Annotated cell type",
          y = "Gene"
        )
      file_path <- file.path("output", "dotplot_rctd_hd_ko_wt_8um.pdf")
      ggsave(file_path, p, width = 10, height = 16, dpi = 300, device = cairo_pdf, bg = "white")
      file_path
    }
  ),

  # dot plot for DZ LZ marker genes
  tar_target(
    dotplot_dzlz_rctd_hd_ko_wt_8um,
    format = "file",
    {
      tb_summary <- dotplot_tb_rctd_hd_ko_wt_8um |>
        filter(
          cell_type %in% c("Germinal centre (unassigned)", "Dark zone", "Light zone"),
          zone %in% c("Dark zone", "Light zone")
        ) |>
        group_by(cell_type, gene, zone) |>
        summarise(
          average_expression = mean(expression),
          pct_expressing = sum(expression > 0) / n() * 100,
          .groups = "drop"
        )

      tb <- tb_summary |>
        mutate(
          cell_type = factor(
            cell_type,
            levels = rev(c("Light zone", "Dark zone", "Germinal centre (unassigned)"))
          ),
          zone = factor(zone, levels = c("Light zone", "Dark zone"))
        ) |>
        na.fail() |>
        mutate(
          scaled_average_expression = as.vector(scale(average_expression)),
          .by = c(gene, zone)
        )

      facet_bg <- tibble(zone = factor(levels(tb$zone), levels = levels(tb$zone))) |>
        mutate(
          id = row_number(),
          fill_group = id %% 2 == 0
        ) |>
        filter(fill_group) # keep every second zone for background shading

      p <- ggplot() +
        geom_rect(
          data = facet_bg,
          aes(xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf),
          fill = "grey95", # A very light grey
          alpha = 0.5,
          inherit.aes = FALSE # Prevents it from looking for 'color' or 'size'
        ) +
        geom_point(data = tb, shape = 21, colour = "black", stroke = 0.2, aes(
          x = gene, y = cell_type, size = pct_expressing, fill = scaled_average_expression
        )) +
        facet_grid(. ~ zone, scales = "free_x", space = "free_x", switch = "x") +
        dotplot_style(x_angle = 90) +
        labs(
          x = "Gene",
          y = "Annotated cell type"
        )
      file_path <- file.path("output", "dotplot_dzlz_rctd_hd_ko_wt_8um.pdf")
      ggsave(file_path, p, width = 10, height = 4, dpi = 300, device = cairo_pdf, bg = "white")
      file_path
    }
  ),

  # Copy of dotplot_dzlz_rctd_hd_ko_wt_8um with dark-zone genes shown before
  # light-zone genes (zone facet order DZ -> LZ) and the Germinal centre
  # (unassigned) row dropped
  tar_target(
    dotplot_dzlz_rctd_hd_ko_wt_8um_dzfirst,
    format = "file",
    {
      tb_summary <- dotplot_tb_rctd_hd_ko_wt_8um |>
        filter(
          cell_type %in% c("Dark zone", "Light zone"),
          zone %in% c("Dark zone", "Light zone")
        ) |>
        group_by(cell_type, gene, zone) |>
        summarise(
          average_expression = mean(expression),
          pct_expressing = sum(expression > 0) / n() * 100,
          .groups = "drop"
        )

      tb <- tb_summary |>
        mutate(
          cell_type = factor(
            cell_type,
            levels = rev(c("Light zone", "Dark zone"))
          ),
          zone = factor(zone, levels = c("Dark zone", "Light zone"))
        ) |>
        na.fail() |>
        mutate(
          scaled_average_expression = as.vector(scale(average_expression)),
          .by = zone
        )

      facet_bg <- tibble(zone = factor(levels(tb$zone), levels = levels(tb$zone))) |>
        mutate(
          id = row_number(),
          fill_group = id %% 2 == 0
        ) |>
        filter(fill_group) # keep every second zone for background shading

      p <- ggplot() +
        geom_rect(
          data = facet_bg,
          aes(xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf),
          fill = "grey95",
          alpha = 0.5,
          inherit.aes = FALSE
        ) +
        geom_point(data = tb, shape = 21, colour = "black", stroke = 0.2, aes(
          x = gene, y = cell_type, size = pct_expressing, fill = scaled_average_expression
        )) +
        facet_grid(. ~ zone, scales = "free_x", space = "free_x", switch = "x") +
        dotplot_style(x_angle = 90) +
        labs(
          x = "Gene",
          y = "Annotated cell type"
        )
      file_path <- file.path("output", "dotplot_dzlz_rctd_hd_ko_wt_8um_dzfirst.pdf")
      ggsave(file_path, p, width = 10, height = 4, dpi = 300, device = cairo_pdf, bg = "white")
      file_path
    }
  ),

  # dot plot of Tbx21 by genotype and cell type
  tar_target(
    dotplot_Tbx21_hd_ko_wt_8um,
    format = "file",
    {
      spe <- spe_hd_ko_wt_cut_8um_labeled
      # apply the bin QC (qc_flags_hd_ko_wt_8um) so the plot uses the same bins as the DE
      spe <- spe[, qc_flags_hd_ko_wt_8um$qc_pass]

      tb <- tibble(
        Tbx21 = SingleCellExperiment::counts(spe)["Tbx21", ],
        genotype = spe$group,
        cell_type = spe$cluster
      )
      tb <- bind_rows(
        tb,
        filter(tb, cell_type %in% c("Dark zone", "Light zone", "Germinal centre (unassigned)")) |>
          mutate(cell_type = "Germinal centre")
      )

      p <- tb |>
        mutate(
          genotype = fct_recode(genotype, "KO" = "ko", "WT" = "wt"),
          cell_type = fct_recode(
              factor(
                cell_type,
                levels = arrange(roast_table_tbet_hd_ko_wt_cut_8um, P.Value)$`cell-type`),
              "Progenitor-like cells" = "Stem cells")
        ) |>
        group_by(genotype, cell_type) |>
        summarise(
          average_expression = mean(Tbx21),
          pct_expressing = sum(Tbx21 > 0) / n() * 100,
          .groups = "drop"
        ) |>
        ggplot(aes(x = cell_type, y = genotype, fill = average_expression, size = pct_expressing)) +
        geom_point(shape = 21, colour = "black", stroke = 0.2) +
        dotplot_style(color_name = "Avg Expression") +
        labs(
          title = paste(""),
          x = "Cell Type",
          y = "Genotype"
        ) +
        theme(legend.position = "right", legend.box = "horizontal")

      file_path <- file.path("output", "dotplot_Tbx21_hd_ko_wt_8um.pdf")
      ggsave(p, filename = file_path, width = 9, height = 3, dpi = 300, device = cairo_pdf, bg = "white")
      file_path
    },
    resources = tar_resources(
      crew = tar_resources_crew(controller = "scheduler_1c80g")
    )
  ),

  # venn / euler diagram
  tar_target(
    venn_dz_lz,
    format = "file",
    {
      p <- strings_to_matrix(
        `Victora et al` = bulk_dz_lz_signatures$symbol,
        `Not in Visium probe set` = setdiff(
          bulk_dz_lz_signatures$symbol,
          toupper(rownames(pseudo_bulk_counts_hd_ko_wt_cut_8um$Erythrocytes))
        ),
        `VisiumHD` =  topTable(efits_dz_lz_cut_8um$wt, p = 0.05, n = Inf) |>
          dplyr::pull(symbol) |>
          toupper()
      ) |>
        eulerr::euler() |>
        plot(
          quantities = TRUE,
          edges = FALSE,
          fills = list(fill = c("red", "grey", "steelblue4"), alpha = 0.5)
        )
      file_path <- file.path("output", "venn_dz_lz_8um.pdf")
      pdf(file_path, width = 6, height = 6)
      print(p)
      dev.off()
      file_path
    }
  ),

  # GC marker gene heatmaps restricted to marker genes NOT present in the bulk
  # (Victora et al.) DZ/LZ signature. Mirrors GC_markers_heatmap_hd_8um_ko /
  # GC_markers_heatmap_hd_8um_wt but drops any dz_lz_signatures gene that
  # overlaps bulk_dz_lz_signatures (matched case-insensitively).
  tar_target(
    GC_markers_heatmap_hd_8um_ko_novic,
    format = "file",
    {
      sig <- dz_lz_signatures_novic

      spe <- spe_hd_ko_wt_cut_8um[, as.numeric(colnames(rctd_hd_ko_wt_8um_ko_gc_subclusters))]
      spe$cluster <- rctd_hd_ko_wt_8um_ko_gc_subclusters$clust_M0_lam0.2_k50_res0.5

      mtx <- SingleCellExperiment::counts(spe[sig$gene, ]) |>
        as("CsparseMatrix") |>
        S4Arrays::colsum(group = spe$cluster, reorder = TRUE)

      cell_numbers <- table(spe$cluster) |>
        as.data.frame() |>
        (\(x) setNames(x$Freq, x$Var1))()
      cell_numbers_elsewhere <- sum(cell_numbers) - cell_numbers

      expr <- sweep(mtx, 2, cell_numbers[colnames(mtx)], "/")
      expr_elsewhere <- rowSums(mtx) - mtx
      expr_elsewhere <- sweep(expr_elsewhere, 2, cell_numbers_elsewhere[colnames(expr_elsewhere)], "/")
      logfc <- log2(expr / expr_elsewhere)

      p <- ComplexHeatmap::Heatmap(
        t(scale(t(expr))),
        name = "expression",
        col = circlize::colorRamp2(c(-2, 0, 2), c("blue", "white", "red")),
        cluster_rows = FALSE,
        cluster_columns = FALSE,
        row_split = sig$zone,
        show_row_names = TRUE,
        show_column_names = TRUE,
        row_title = "",
        column_title = "Cluster",
        row_names_gp = grid::gpar(fontsize = 24),
        column_names_gp = grid::gpar(fontsize = 24)
      )

      file_path <- file.path("output", "GC_markers_heatmap_hd_8um_ko_novic.pdf")
      pdf(file_path, width = 8, height = 10)
      print(p)
      dev.off()
      file_path
    },
    resources = tar_resources(
      crew = tar_resources_crew(controller = "scheduler_1c80g")
    )
  ),

  tar_target(
    GC_markers_heatmap_hd_8um_wt_novic,
    format = "file",
    {
      sig <- dz_lz_signatures_novic

      spe <- spe_hd_ko_wt_cut_8um[, as.numeric(colnames(rctd_hd_ko_wt_8um_wt_gc_subclusters))]
      spe$cluster <- rctd_hd_ko_wt_8um_wt_gc_subclusters$clust_M0_lam0.2_k50_res0.5

      mtx <- SingleCellExperiment::counts(spe[sig$gene, ]) |>
        as("CsparseMatrix") |>
        S4Arrays::colsum(group = spe$cluster, reorder = TRUE)

      cell_numbers <- table(spe$cluster) |>
        as.data.frame() |>
        (\(x) setNames(x$Freq, x$Var1))()
      cell_numbers_elsewhere <- sum(cell_numbers) - cell_numbers

      expr <- sweep(mtx, 2, cell_numbers[colnames(mtx)], "/")
      expr_elsewhere <- rowSums(mtx) - mtx
      expr_elsewhere <- sweep(expr_elsewhere, 2, cell_numbers_elsewhere[colnames(expr_elsewhere)], "/")
      logfc <- log2(expr / expr_elsewhere)

      p <- ComplexHeatmap::Heatmap(
        t(scale(t(expr))),
        name = "expression",
        col = circlize::colorRamp2(c(-2, 0, 2), c("blue", "white", "red")),
        cluster_rows = FALSE,
        cluster_columns = FALSE,
        row_split = sig$zone,
        show_row_names = TRUE,
        show_column_names = TRUE,
        row_title = "",
        column_title = "Cluster",
        row_names_gp = grid::gpar(fontsize = 24),
        column_names_gp = grid::gpar(fontsize = 24)
      )

      file_path <- file.path("output", "GC_markers_heatmap_hd_8um_wt_novic.pdf")
      pdf(file_path, width = 8, height = 10)
      print(p)
      dev.off()
      file_path
    },
    resources = tar_resources(
      crew = tar_resources_crew(controller = "scheduler_1c80g")
    )
  )
)
