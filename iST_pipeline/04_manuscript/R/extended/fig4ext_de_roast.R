# Purpose:  Fig 4 extended: Tbet signature ROAST summary tables, cell-segmented MERSCOPE and Xenium, KO vs WT and KO vs CTRL.
# Supports: fig4.R — fig4_tbet_effect_sizes, fig4_tbet_treat, as a gene set test of the Tbet signature genes on both panels.
# Inputs:   config/config.yaml (de_concordance, pseudobulk_de contrasts, cell_type_embedding labels), results/03_benchmarking/de_concordance/{roast,tbet_signature}.rds
# Outputs:  extended_figures/fig4ext_de_roast/roast_{platform}_{contrast}.{csv,pdf}, table_notes.txt

suppressPackageStartupMessages({
  library(dplyr)
  library(purrr)
  library(ggplot2)
  library(gridExtra)
  library(optparse)
  library(yaml)
})

source("04_manuscript/R/utils/theme.R")
source("04_manuscript/R/utils/palettes.R")

opt <- parse_args(OptionParser(option_list = list(
  make_option("--config", type = "character", default = "config/config.yaml"),
  make_option("--de_dir", type = "character", default = "results/03_benchmarking/de_concordance"),
  make_option("--out_dir", type = "character", default = "extended_figures/fig4ext_de_roast")
)))

# --config: comma-separated YAML files, merged in order (as Snakemake --configfile)
read_config <- function(paths) Reduce(modifyList, lapply(strsplit(paths, ",")[[1]], read_yaml))
cfg <- read_config(opt$config)
dc <- cfg$de_concordance
keys <- names(dc$bins$methods)
platform_labels <- map_chr(cfg$cell_type_embedding$platforms[keys], "label")
dir.create(opt$out_dir, recursive = TRUE, showWarnings = FALSE)

roast <- readRDS(file.path(opt$de_dir, "roast.rds")) |>
  filter(units == "cells", direction == "Up")
signature <- readRDS(file.path(opt$de_dir, "tbet_signature.rds"))

# ---- One formatted table per platform x contrast ----
table_theme <- ttheme_minimal(
  base_size = 7, base_family = "Arial", padding = unit(c(3, 1.5), "mm"),
  core = list(fg_params = list(hjust = 0, x = 0.05)),
  colhead = list(fg_params = list(hjust = 0, x = 0.05, fontface = "bold"))
)
rule <- function(g, row) {
  gtable::gtable_add_grob(g, grid::segmentsGrob(y0 = unit(0, "npc"), y1 = unit(0, "npc"),
                                                gp = grid::gpar(lwd = 0.6)),
                          t = row, l = 1, r = ncol(g))
}

# Cairo device so table text is measured with the Arial metrics used in the PDFs
cairo_pdf(file.path(tempdir(), "measure.pdf"))
iwalk(platform_labels, \(label, key) walk(unlist(dc$roast$contrasts), \(con) {
  tab <- filter(roast, platform == label, contrast == con) |>
    arrange(P.Value, desc(Active.Prop)) |>
    transmute(`Cell Type` = cell_type_display[cell_type],
              `Active Proportion` = sprintf("%.3f", Active.Prop),
              `P-Value` = sprintf("%.6f", P.Value),
              `Number of Genes` = n_genes)
  name <- paste0("roast_", key, "_", tolower(con))
  readr::write_csv(tab, file.path(opt$out_dir, paste0(name, ".csv")))
  g <- tableGrob(tab, rows = NULL, theme = table_theme)
  g <- rule(rule(g, 1), nrow(g))
  g <- gtable::gtable_add_grob(g, grid::segmentsGrob(y0 = unit(1, "npc"), y1 = unit(1, "npc"), gp = grid::gpar(lwd = 0.6)),
                               t = 1, l = 1, r = ncol(g))
  width <- grid::convertWidth(sum(g$widths), "mm", valueOnly = TRUE) + 2
  height <- grid::convertHeight(sum(g$heights), "mm", valueOnly = TRUE) + 2
  ggsave(file.path(opt$out_dir, paste0(name, ".pdf")), g, width = width, height = height, units = "mm",
         device = cairo_pdf, bg = "white")
  message("Saved: ", name, " (", round(width), " x ", round(height), " mm)")
}))
invisible(dev.off())

# ---- Notes for the table legends ----
genes <- unique(unlist(strsplit(roast$genes, ",")))
b_types <- c("Naive B cells", "GC B cells", "Plasma B cells")
non_b <- unique(filter(roast, !cell_type %in% b_types, P.Value < dc$fdr)$cell_type)
writeLines(c(
  sprintf(paste("Tbet signature ROAST (limma::roast, %d rotations, seed %d): the %d genes of the Ly et al. (2019)",
                "T-bet KO vs WT GC B cell signature (adj. P < %s; %d genes) present on both imaging panels (%s),",
                "weighted by their signature moderated t-statistic. Active Proportion and P-Value are for the \"Up\"",
                "direction: change in the same direction as in the signature. Pseudobulk limma-voom per cell type and",
                "animal; 3 vs 3 animals per contrast, with WT, KO and CTRL in one model."),
          as.integer(dc$roast$nrot), as.integer(dc$roast$seed), length(genes), dc$tbet_signature$fdr,
          nrow(signature), paste(genes, collapse = ", ")),
  sprintf("Non-B cell types (%s) are also significant (P < %s).",
          paste(cell_type_display[intersect(cell_type_levels, non_b)], collapse = ", "), dc$fdr),
  "",
  paste("Differences from the Visium HD ROAST: Visium HD tests the full signature (all signature genes passing",
        "expression filtering, up to 90) rather than the 5-gene panel overlap, and compares 2 KO vs 2 WT animals",
        "without a CTRL group.")
), file.path(opt$out_dir, "table_notes.txt"))
message("Saved: table_notes.txt")
