# Purpose: Shared helpers for segmentation_quality.R and segmentation_depth.R: config and object loading, MECR per sample, negative-marker purity
# Inputs:  none (functions only)
# Outputs: none (defines objects in the calling environment)

join_layers <- function(assay) if (inherits(assay, "Assay5")) JoinLayers(assay) else assay
read_config <- function(paths) Reduce(modifyList, lapply(strsplit(paths, ",")[[1]], read_yaml))

# Method block with platform defaults and override applied (as _seg_settings in benchmarking.smk)
seg_settings <- function(cfg, platform, method) {
  plat <- cfg$platforms[[platform]]
  meth <- plat$methods[[method]]
  meth <- modifyList(modifyList(plat$defaults, meth[setdiff(names(meth), "override")]), meth$override %||% list())
  list(plat = plat, meth = meth, label = cfg$methods[[method]])
}

# Cell, sample (config key value) and cell type per cell; stops on unmapped sample values
seg_meta <- function(obj, meth) {
  meta <- tibble(
    cell      = colnames(obj),
    sample    = as.character(obj@meta.data[[meth$columns$sample]]),
    cell_type = as.character(obj@meta.data[[meth$columns$cell_type]])
  )
  unmapped <- setdiff(unique(meta$sample), names(meth$sample_values))
  if (length(unmapped)) stop("Sample values without a config key: ", paste(unmapped, collapse = ", "))
  meta$sample <- unlist(meth$sample_values)[meta$sample]
  meta
}

# ---- MECR per sample ----
# Mean co-detection rate (both / either) over marker pairs from different cell types
mecr_setup <- function(genes, mecr_markers) {
  markers <- enframe(mecr_markers, name = "group", value = "gene") |> unnest(gene)
  mecr_genes <- intersect(genes, markers$gene)
  if (length(mecr_genes) < 6) stop("Too few MECR marker genes: ", length(mecr_genes))
  group <- setNames(markers$group, markers$gene)[mecr_genes]
  list(genes = mecr_genes,
       pairs = which(upper.tri(diag(length(mecr_genes))) & outer(group, group, "!="), arr.ind = TRUE))
}

mecr_by_sample <- function(counts, sample, setup) {
  detected <- (counts[setup$genes, , drop = FALSE] > 0) * 1
  map(split(seq_len(ncol(detected)), sample), \(cols) {
    d <- detected[, cols, drop = FALSE]
    both <- as.matrix(tcrossprod(d))
    either <- outer(rowSums(d), rowSums(d), "+") - both
    rates <- (both / either)[setup$pairs][either[setup$pairs] > 0]
    tibble(MECR = mean(rates), n_pairs = length(rates), n_genes = length(setup$genes))
  }) |>
    list_rbind(names_to = "sample")
}

# ---- Negative-marker purity ----
# Negative markers: genes detected in < max_ratio_cells of a reference cell type;
# purity = 1 - max(mean spatial - mean reference positive fraction over negative markers, 0)
positive_fraction <- function(x, ct, cts) {
  ind <- sparseMatrix(i = seq_along(ct), j = match(ct, cts), x = 1, dims = c(length(ct), length(cts)))
  sweep(as.matrix(((x > 0) * 1) %*% ind), 2, pmax(colSums(ind), 1), "/") |> `colnames<-`(cts)
}

# Reference positive fractions on the genes shared with the spatial panel
purity_reference <- function(scrna_path, celltype_col, spatial_genes, spatial_cell_types) {
  sc <- readRDS(scrna_path)
  sc[["RNA"]] <- join_layers(sc[["RNA"]])
  sc_counts <- LayerData(sc, assay = "RNA", layer = "counts")
  sc_ct <- as.character(sc@meta.data[colnames(sc_counts), celltype_col])
  rm(sc)
  genes <- intersect(spatial_genes, rownames(sc_counts))
  shared_ct <- intersect(unique(spatial_cell_types), unique(sc_ct))
  sc_ct_ok <- !is.na(sc_ct) & sc_ct %in% shared_ct
  list(genes = genes, shared_ct = shared_ct,
       ratio_sc = positive_fraction(sc_counts[genes, sc_ct_ok], sc_ct[sc_ct_ok], shared_ct),
       n_sc = table(factor(sc_ct, levels = shared_ct)))
}

# Pooled (cell_type "All") and per cell type purity for the cells in cols; sp_counts restricted to ref$genes
purity_scores <- function(cols, sp_counts, cell_type, ref, settings) {
  ct <- cell_type[cols]
  n_sp <- table(factor(ct, levels = ref$shared_ct))
  keep <- ref$shared_ct[n_sp >= settings$min_cells & ref$n_sc >= settings$min_cells]
  if (length(keep) < 2) return(tibble(cell_type = "All", purity = NaN))
  in_keep <- ct %in% keep
  ratio_sp <- positive_fraction(sp_counts[, cols[in_keep], drop = FALSE], ct[in_keep], keep)
  rsc <- ref$ratio_sc[, keep, drop = FALSE]
  neg <- rsc < settings$max_ratio_cells
  score <- \(m) if (!any(m)) NA_real_ else 1 - max(mean(ratio_sp[m]) - mean(rsc[m]), 0)
  tibble(
    cell_type = c("All", keep),
    purity    = c(score(neg), map_dbl(keep, \(k) score(neg & col(neg) == match(k, keep)))),
    n_negative_pairs = c(sum(neg), colSums(neg))
  )
}
