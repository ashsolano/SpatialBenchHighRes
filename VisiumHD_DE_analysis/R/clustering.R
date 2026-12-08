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

# score_gc_zones() — codified DZ/LZ assignment of GC subclusters.
#   expr: genes x subclusters matrix of mean marker counts per bin (one genotype;
#         the same matrix shown in the GC marker heatmaps)
#   sig:  tibble with columns gene, zone ("DZ"/"LZ")
# Each gene is z-scored across subclusters; a subcluster's score is the mean z
# of DZ markers minus the mean z of LZ markers (subcluster depth differences
# cancel in the difference). The null distribution is every split of the
# markers into two groups of the same sizes as DZ/LZ: enumerated exactly when
# there are at most `max_splits` splits (e.g. 3,432 for 7 + 7 markers; no
# seed involved), otherwise a random sample of `max_splits` splits with a fixed
# `seed` (e.g. ~40 million splits for 14 + 14 markers). One-sided permutation p-values (DZ: null >= observed; LZ: null <=
# observed) are Bonferroni-adjusted across the subclusters of the genotype; a
# subcluster is DZ / LZ if the adjusted p-value is < alpha, otherwise unassigned.
score_gc_zones <- function(expr, sig, alpha = 0.05, max_splits = 1e5, seed = 1) {
  sig <- sig[sig$gene %in% rownames(expr), ]
  z <- t(scale(t(expr[sig$gene, , drop = FALSE])))
  keep <- stats::complete.cases(z) # drop genes with no variance across subclusters
  z <- z[keep, , drop = FALSE]
  zone <- sig$zone[keep]
  n_dz <- sum(zone == "DZ")
  score_of <- function(dz_rows) colMeans(z[dz_rows, , drop = FALSE]) - colMeans(z[-dz_rows, , drop = FALSE])
  observed <- score_of(which(zone == "DZ"))
  if (choose(nrow(z), n_dz) <= max_splits) {
    splits <- utils::combn(nrow(z), n_dz)
  } else {
    set.seed(seed)
    splits <- replicate(max_splits, sort(sample.int(nrow(z), n_dz)))
  }
  null <- apply(splits, 2, score_of) # subclusters x splits
  null <- matrix(null, nrow = ncol(z), dimnames = list(colnames(z), NULL))
  k <- ncol(z)
  tibble::tibble(
    cluster = colnames(z),
    score = unname(observed),
    p_dz = rowMeans(null >= observed),
    p_lz = rowMeans(null <= observed),
    p_dz_adj = pmin(1, p_dz * k),
    p_lz_adj = pmin(1, p_lz * k),
    n_markers = nrow(z),
    zone = dplyr::case_when(
      p_dz_adj < alpha ~ "Dark zone",
      p_lz_adj < alpha ~ "Light zone",
      .default = "Germinal centre (unassigned)"
    )
  )
}
