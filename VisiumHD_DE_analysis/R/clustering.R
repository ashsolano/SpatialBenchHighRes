# Helper functions for RCTD cell type deconvolution and GC zone assignment.

# check if a vector is consecutive
# e.g. c("A", "A", "B", "B", "B") -> TRUE
#      c("A", "B", "A", "B") -> FALSE
is_consecutive <- function(vec) {
  anyDuplicated(rle(vec)$values) == 0
}

# run RCTD on a single sample
run_RCTD_sample <- function(spe, ref_sce, cell_type_col, rctd_mode = "doublet", max_cores = 1) {
  rctd_data <- spacexr::createRctd(
    spe, ref_sce, cell_type_col = cell_type_col,
    # stop RCTD from removing spots
    pixel_count_min = 0, UMI_min = 0
  )
  spacexr::runRctd(rctd_data, rctd_mode = rctd_mode, max_cores = max_cores)
}

# run_RCTD() splits a multi-sample SPE by sample_id, runs RCTD on each sample
# independently, then reassembles the
# weight matrix and colData in the original bin order.
# Requires spe$sample_id to be consecutive (all bins of the same sample
# grouped together) — validated with is_consecutive() above.
run_RCTD <- function(spe, ref_sce, cell_type_col, rctd_mode = "doublet", max_cores = 1) {

  if (!is_consecutive(spe$sample_id)) {
    stop("spe$sample_id must be consecutive")
  }
  if (!cell_type_col %in% colnames(SummarizedExperiment::colData(ref_sce))) {
    stop(paste0(cell_type_col, " not found in colData of ref_sce"))
  }

  # filter reference sce to only include cell types with > 25 cells
  # as per required by RCTD
  cell_types <- table(ref_sce[[cell_type_col]]) |>
    as.data.frame() |>
    dplyr::filter(Freq > 25) |>
    dplyr::pull(Var1)
  ref_sce <- ref_sce[, ref_sce[[cell_type_col]] %in% cell_types]

  spe_list <- split(seq_len(ncol(spe)), spe$sample_id)
  results_list <- lapply(spe_list, function(idx) {
    message("Running RCTD on sample: ", spe$sample_id[idx[1]])
    results_spe <- run_RCTD_sample(
      spe[, idx], ref_sce,
      cell_type_col, rctd_mode, max_cores
    )
    list(
      mat = SummarizedExperiment::assays(results_spe)$weights,
      cd = as.data.frame(SummarizedExperiment::colData(results_spe)),
      idx = idx
    )
  })

  mat <- do.call(cbind, lapply(results_list, `[[`, "mat"))
  cd <- dplyr::bind_rows(lapply(results_list, `[[`, "cd"))

  original_order <- order(unlist(lapply(results_list, `[[`, "idx")))
  mat <- mat[, original_order]
  cd <- cd[original_order, ]

  list(weights = mat, colData = cd)
}
