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

join_layers <- function(assay) if (inherits(assay, "Assay5")) JoinLayers(assay) else assay
read_config <- function(paths) Reduce(modifyList, lapply(strsplit(paths, ",")[[1]], read_yaml))
cfg <- read_config(opt$config)$segmentation_comp
plat <- cfg$platforms[[opt$platform]]
meth <- plat$methods[[opt$method]]
meth <- modifyList(modifyList(plat$defaults, meth[setdiff(names(meth), "override")]), meth$override %||% list())
seg_label <- cfg$methods[[opt$method]]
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
meta <- tibble(
  cell      = colnames(obj),
  sample    = as.character(obj@meta.data[[meth$columns$sample]]),
  cell_type = as.character(obj@meta.data[[meth$columns$cell_type]])
)
unmapped <- setdiff(unique(meta$sample), names(meth$sample_values))
if (length(unmapped)) stop("Sample values without a config key: ", paste(unmapped, collapse = ", "))
meta$sample <- unlist(meth$sample_values)[meta$sample]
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
# Mean co-detection rate (both / either) over marker pairs from different cell types
markers <- enframe(cfg$mecr_markers, name = "group", value = "gene") |> unnest(gene)
mecr_genes <- intersect(rownames(counts), markers$gene)
if (length(mecr_genes) < 6) stop("Too few MECR marker genes: ", length(mecr_genes))
group <- setNames(markers$group, markers$gene)[mecr_genes]
detected <- (counts[mecr_genes, , drop = FALSE] > 0) * 1
pairs <- which(upper.tri(diag(length(mecr_genes))) & outer(group, group, "!="), arr.ind = TRUE)

mecr <- map(split(seq_len(ncol(detected)), meta$sample), \(cols) {
  d <- detected[, cols, drop = FALSE]
  both <- as.matrix(tcrossprod(d))
  either <- outer(rowSums(d), rowSums(d), "+") - both
  rates <- (both / either)[pairs][either[pairs] > 0]
  tibble(MECR = mean(rates), n_pairs = length(rates), n_genes = length(mecr_genes))
}) |>
  list_rbind(names_to = "sample")
save_out(mecr, "mecr")

# ---- Negative-marker purity ----
# Negative markers: genes detected in < max_ratio_cells of a reference cell type;
# purity = 1 - max(mean spatial - mean reference positive fraction over negative markers, 0)
message("Loading scRNA reference")
sc <- readRDS(cfg$scrna_path)
sc[["RNA"]] <- join_layers(sc[["RNA"]])
sc_counts <- LayerData(sc, assay = "RNA", layer = "counts")
sc_ct <- as.character(sc@meta.data[colnames(sc_counts), cfg$scrna_celltype_col])
rm(sc)

genes <- intersect(rownames(counts), rownames(sc_counts))
positive_fraction <- function(x, ct, cts) {
  ind <- sparseMatrix(i = seq_along(ct), j = match(ct, cts), x = 1, dims = c(length(ct), length(cts)))
  sweep(as.matrix(((x > 0) * 1) %*% ind), 2, pmax(colSums(ind), 1), "/") |> `colnames<-`(cts)
}
shared_ct <- intersect(unique(meta$cell_type), unique(sc_ct))
sc_ct_ok <- !is.na(sc_ct) & sc_ct %in% shared_ct
ratio_sc <- positive_fraction(sc_counts[genes, sc_ct_ok], sc_ct[sc_ct_ok], shared_ct)
n_sc <- table(factor(sc_ct, levels = shared_ct))
sp_counts <- counts[genes, ]
rm(sc_counts, counts)
gc()

purity_scores <- function(cols) {
  ct <- meta$cell_type[cols]
  n_sp <- table(factor(ct, levels = shared_ct))
  keep <- shared_ct[n_sp >= cfg$purity$min_cells & n_sc >= cfg$purity$min_cells]
  if (length(keep) < 2) return(tibble(cell_type = "All", purity = NaN))
  in_keep <- ct %in% keep
  ratio_sp <- positive_fraction(sp_counts[, cols[in_keep], drop = FALSE], ct[in_keep], keep)
  rsc <- ratio_sc[, keep, drop = FALSE]
  neg <- rsc < cfg$purity$max_ratio_cells
  score <- \(m) if (!any(m)) NA_real_ else 1 - max(mean(ratio_sp[m]) - mean(rsc[m]), 0)
  tibble(
    cell_type = c("All", keep),
    purity    = c(score(neg), map_dbl(keep, \(k) score(neg & col(neg) == match(k, keep)))),
    n_negative_pairs = c(sum(neg), colSums(neg))
  )
}

pooled <- purity_scores(seq_len(nrow(meta)))
tx_assigned <- metrics |>
  filter(metric == unlist(cfg$metrics$columns)[[cfg$metrics$percent[[1]]]]) |>
  summarise(tx_assigned = median(value / 100, na.rm = TRUE))
save_out(bind_cols(filter(pooled, cell_type == "All") |> select(purity, n_negative_pairs), tx_assigned), "purity")
save_out(filter(pooled, cell_type %in% cfg$cell_types), "purity_ct")
save_out(map(split(seq_len(nrow(meta)), meta$sample), purity_scores) |> list_rbind(names_to = "sample"),
         "purity_sample")

message("Done: ", opt$out_dir)
