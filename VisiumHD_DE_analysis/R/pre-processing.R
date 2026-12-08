# Helper functions for bin-level QC: tissue debris and SpotSweeper local outliers.

# flag_main_tissue() — TRUE for bins in the main tissue section, FALSE for bins
#   in small tissue fragments / debris disconnected from it.
# SpaceRanger's tissue mask keeps small detached fragments (debris) as "in
# tissue"; these have very low counts and are not part of the section. Bins are
# placed on their 8 µm grid (array row/col parsed from the barcode,
# "s_008um_<row>_<col>-1"), joined to their 8 neighbours, and connected
# components smaller than `min_bins` (per sample) are flagged.
flag_main_tissue <- function(barcodes, sample_id, min_bins = 1000) {
  rc <- stringr::str_match(barcodes, "s_\\d+um_(\\d+)_(\\d+)")
  stopifnot(!anyNA(rc[, 1]))
  row <- as.integer(rc[, 2])
  col <- as.integer(rc[, 3])
  keep <- logical(length(barcodes))
  for (idx in split(seq_along(barcodes), sample_id)) {
    key <- paste(row[idx], col[idx])
    # half of the 8-neighbourhood is enough for an undirected graph
    edges <- lapply(list(c(0, 1), c(1, 0), c(1, 1), c(1, -1)), function(o) {
      j <- match(paste(row[idx] + o[1], col[idx] + o[2]), key)
      cbind(seq_along(idx)[!is.na(j)], j[!is.na(j)])
    })
    g <- igraph::make_undirected_graph(t(do.call(rbind, edges)), n = length(idx))
    cp <- igraph::components(g)
    keep[idx] <- cp$csize[cp$membership] >= min_bins
  }
  keep
}

# run_local_outliers() — SpotSweeper local (spatially-aware) outlier detection
#   for one sample and one QC metric, on bins of the main tissue section with
#   non-zero counts. Neighbours are found on the 8 µm bin grid (array row/col);
#   k = 48 is third-order neighbours on a square grid (OSTA recommendation).
#   Library size / detected genes: low outliers on log scale; mito %: high
#   outliers on linear scale (as in OSTA). Returns one row per tested bin, with
#   `bin` = row index in `metrics` (i.e. column index in spe_hd_ko_wt_cut_8um).
run_local_outliers <- function(metrics, sample, metric, n_neighbors = 48, cutoff = 3) {
  idx <- which(metrics$sample_id == sample & metrics$main_tissue & metrics$sum > 0)
  m <- metrics[idx, ]
  spe <- SpatialExperiment::SpatialExperiment(
    assays = list(counts = matrix(0, 0, length(idx))),
    colData = S4Vectors::DataFrame(sample_id = m$sample_id, value = m[[metric]]),
    spatialCoords = cbind(x = as.numeric(m$array_col), y = as.numeric(m$array_row))
  )
  is_mito <- metric == "mt_percent"
  spe <- SpotSweeper::localOutliers(spe,
    metric = "value", direction = if (is_mito) "higher" else "lower",
    log = !is_mito, n_neighbors = n_neighbors, cutoff = cutoff
  )
  tibble::tibble(
    bin = idx, sample_id = sample, metric = metric,
    z = spe$value_z, outlier = spe$value_outliers
  )
}
