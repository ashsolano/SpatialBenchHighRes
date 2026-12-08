# Gene Ontology (biological process) enrichment for the Visium HD germinal-centre
# dark-zone vs light-zone comparison in wild-type samples (Fig 5H).
# Adapted from `VisiumHD_DZvsLZinWT.qmd` (S. Studniberg):
# limma::goana(species = "Mm") over-representation with goana's default (genome)
# universe on the significant DZ/LZ DE genes, ranked with limma::topGO, run
# separately for genes up in the dark zone (logFC > 0 for the DZvsLZ contrast)
# and up in the light zone (logFC < 0). See goana_bp() in R/DE.R.
#
# The reported values are the raw hypergeometric P.DE (an extra BH-adjusted
# adj.P.Val column is included for reference). Exact P.DE values depend on the
# org.Mm.eg.db / GO.db annotation snapshot, we used `3.22` here.
# The conclusions -- proliferation / cell-cycle terms in the dark zone and
# immune-activation / differentiation terms in the light zone -- are robust across
# annotation versions.
list(
  tar_target(
    go_dz_lz_wt_cut_8um,
    list(
      dark_zone  = goana_bp(efits_dz_lz_cut_8um$wt, coef = "DZvsLZ", direction = "up"),
      light_zone = goana_bp(efits_dz_lz_cut_8um$wt, coef = "DZvsLZ", direction = "down")
    ),
    resources = tar_resources(
      crew = tar_resources_crew(controller = "scheduler_1c40g")
    )
  ),

  # Excel export of the DZ/LZ GO BP results (one sheet per zone), for updating the
  # manuscript statistics and deposition. Mirrors the dz_lz_cut_8um_xlsx export.
  tar_target(
    go_dz_lz_wt_cut_8um_xlsx,
    format = "file",
    {
      output_file <- "output/go_dz_lz_wt_cut_8um.xlsx"
      lapply(
        go_dz_lz_wt_cut_8um,
        function(go) tibble::rownames_to_column(go, var = "GOID")
      ) |>
        writexl::write_xlsx(
          path = output_file,
          format_headers = TRUE,
          col_names = TRUE
        )
      output_file
    }
  ),

  # The curated "Selected pathways" term lists, tracked as workflow inputs.
  tar_target(go_dz_file, "data/go-dzinwt.xlsx", format = "file"),
  tar_target(go_lz_file, "data/go-lzinwt.xlsx", format = "file"),

  # Selected GO BP terms for Fig 5H, with checked gene labels.
  # The term selection and representative gene labels are loaded from the
  # "Selected pathways" sheets (data/go-dzinwt.xlsx and data/go-lzinwt.xlsx);
  # terms are matched to our goana results by GO ID (first column of that sheet).
  # The gene labels in the xlsx were picked on an earlier run. Labels that no
  # longer hold are removed here (the xlsx is left untouched):
  #   - no longer significant in that zone 
  #   - not annotated to the GO term anymore
  tar_target(
    go_dz_lz_selected_wt_cut_8um,
    {
      tt <- topTable(efits_dz_lz_cut_8um$wt, coef = "DZvsLZ", n = Inf)
      de_genes <- list(
        dark_zone  = tt$symbol[tt$adj.P.Val < 0.05 & tt$logFC > 0],
        light_zone = tt$symbol[tt$adj.P.Val < 0.05 & tt$logFC < 0]
      )
      term_genes <- function(id) {
        suppressMessages(AnnotationDbi::select(
          org.Mm.eg.db::org.Mm.eg.db, keys = id, keytype = "GOALL", columns = "SYMBOL"
        ))$SYMBOL
      }
      read_selected <- function(path, g, de) {
        # sheet 2 is the collaborator's curated selection (its name differs between
        # files -- "Selected pathways" vs "Sel" -- so read by position, as the qmd does)
        s <- as.data.frame(readxl::read_excel(path, sheet = 2))
        sel <- data.frame(
          GOID = as.character(s[[1]]), Term = s$Term, Genes = s$Genes,
          stringsAsFactors = FALSE
        )
        sel$P.DE <- g$P.DE[match(sel$GOID, rownames(g))]
        missing <- sel$GOID[is.na(sel$P.DE)]
        if (length(missing)) {
          warning("GO IDs not found in current goana results: ",
                  paste(missing, collapse = ", "))
        }
        sel <- sel[!is.na(sel$P.DE), ]
        checked <- lapply(seq_len(nrow(sel)), function(i) {
          genes <- trimws(strsplit(sel$Genes[i], "[,;]")[[1]])
          genes <- genes[genes != ""]
          ok <- genes %in% de & genes %in% term_genes(sel$GOID[i])
          c(keep = paste(genes[ok], collapse = ", "),
            removed = paste(genes[!ok], collapse = ", "))
        })
        sel$Genes <- vapply(checked, `[[`, "", "keep")
        sel$Genes_removed <- vapply(checked, `[[`, "", "removed")
        sel$Log10P <- -log10(sel$P.DE)
        sel
      }
      list(
        dark_zone = read_selected(go_dz_file, go_dz_lz_wt_cut_8um$dark_zone,
                                  de_genes$dark_zone),
        light_zone = read_selected(go_lz_file, go_dz_lz_wt_cut_8um$light_zone,
                                   de_genes$light_zone)
      )
    }
  ),

  # Fig 5H: horizontal bar plots of the selected GO BP terms
  # (labels checked in go_dz_lz_selected_wt_cut_8um).
  tar_target(
    go_dz_lz_barplot_wt_cut_8um,
    format = "file",
    {
      dz <- go_dz_lz_selected_wt_cut_8um$dark_zone
      lz <- go_dz_lz_selected_wt_cut_8um$light_zone

      dz_file <- file.path("output", "go_dz_barplot_wt_cut_8um.pdf")
      lz_file <- file.path("output", "go_lz_barplot_wt_cut_8um.pdf")
      ggplot2::ggsave(dz_file, go_barplot(dz, "Dark Zone", "#FF8C00", y_expand = 0.75),
                      width = 7, height = 3.5)
      ggplot2::ggsave(lz_file, go_barplot(lz, "Light Zone", "#68228B", y_expand = 0.5),
                      width = 7, height = 3.5)
      c(dz_file, lz_file)
    }
  )
)
