# Purpose: Segmentation quality for one platform x segmentation method: summary metrics, UMAP coordinates, cell type composition, MECR and negative-marker purity (pooled, per cell type, per sample)
# Inputs:  config segmentation_comp (metrics table, object and columns per method, markers, purity settings, scRNA reference); annotated object for --platform/--method
# Outputs: --out_dir/{metrics,umap_coords,composition,mecr,purity,purity_ct,purity_sample}.rds

suppressPackageStartupMessages({
  library(optparse)
  library(yaml)
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(tibble)
  library(readr)
  library(Matrix)
  library(Seurat)
})

opt <- parse_args(OptionParser(option_list = list(
  make_option("--config", type = "character", default = "config/config.yaml"),
  make_option("--platform", type = "character"),
  make_option("--method", type = "character"),
  make_option("--out_dir", type = "character")
)))

source("03_benchmarking/R/utils/segmentation_metrics.R")
cfg <- read_config(opt$config)$segmentation_comp
settings <- seg_settings(cfg, opt$platform, opt$method)
plat <- settings$plat
meth <- settings$meth
seg_label <- settings$label
dir.create(opt$out_dir, recursive = TRUE, showWarnings = FALSE)

tag <- function(d) mutate(d, platform = plat$label, segmentation = seg_label, .before = 1)
save_out <- function(d, name) saveRDS(tag(d), file.path(opt$out_dir, paste0(name, ".rds")))

# ---- Summary metrics (final metrics table) ----
metrics <- read_csv(plat$metrics_csv, na = c("", "NA", "N/A", "NULL"), show_col_types = FALSE) |>
  filter(!is.na(Sample)) |>
  select(Sample, all_of(paste(names(cfg$metrics$columns), "-", meth$metrics_column))) |>
  pivot_longer(-Sample, names_to = "metric", values_to = "value") |>
  mutate(
    metric = sub(paste0(" - ", meth$metrics_column, "$"), "", metric),
    value  = if_else(metric %in% cfg$metrics$percent, value * 100, value),
    metric = factor(unlist(cfg$metrics$columns[metric]), levels = unlist(cfg$metrics$columns)),
    sample = unname(coalesce(unlist(plat$metrics_sample_values)[Sample], Sample))
  ) |>
  select(sample, metric, value)
save_out(metrics, "metrics")

# ---- Object ----
message("Loading ", meth$object)
obj <- readRDS(meth$object)
obj[[plat$assay]] <- join_layers(obj[[plat$assay]])
counts <- LayerData(obj, assay = plat$assay, layer = "counts")
meta <- seg_meta(obj, meth)
message("Cells: ", nrow(meta), "; cell types: ", paste(sort(unique(meta$cell_type)), collapse = ", "))

# ---- UMAP and composition ----
umap <- Embeddings(obj, reduction = meth$reduction)[meta$cell, 1:2]
save_out(mutate(select(meta, sample, cell_type), UMAP1 = umap[, 1], UMAP2 = umap[, 2]), "umap_coords")
rm(obj, umap)
gc()

composition <- meta |>
  filter(!is.na(cell_type), cell_type != "") |>
  count(sample, cell_type, name = "n_cells") |>
  complete(sample, cell_type = union(cfg$cell_types, cell_type), fill = list(n_cells = 0)) |>
  mutate(proportion = n_cells / sum(n_cells), .by = sample)
save_out(composition, "composition")

# ---- MECR per sample ----
save_out(mecr_by_sample(counts, meta$sample, mecr_setup(rownames(counts), cfg$mecr_markers)), "mecr")

# ---- Negative-marker purity ----
message("Loading scRNA reference")
ref <- purity_reference(cfg$scrna_path, cfg$scrna_celltype_col, rownames(counts), meta$cell_type)
sp_counts <- counts[ref$genes, ]
rm(counts)
gc()
purity_scores_cells <- \(cols) purity_scores(cols, sp_counts, meta$cell_type, ref, cfg$purity)

pooled <- purity_scores_cells(seq_len(nrow(meta)))
tx_assigned <- metrics |>
  filter(metric == unlist(cfg$metrics$columns)[[cfg$metrics$percent[[1]]]]) |>
  summarise(tx_assigned = median(value / 100, na.rm = TRUE))
save_out(bind_cols(filter(pooled, cell_type == "All") |> select(purity, n_negative_pairs), tx_assigned), "purity")
save_out(filter(pooled, cell_type %in% cfg$cell_types), "purity_ct")
save_out(map(split(seq_len(nrow(meta)), meta$sample), purity_scores_cells) |> list_rbind(names_to = "sample"),
         "purity_sample")

message("Done: ", opt$out_dir)
