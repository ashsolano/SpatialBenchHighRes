# Purpose: Shared readers for annotated cell objects (Seurat, SingleCellExperiment/SpatialExperiment): metadata, reductions, centroids, gene counts
# Inputs:  None (function definitions only)
# Outputs: None

# --config: comma-separated YAML files, merged in order (as Snakemake --configfile)
read_config <- function(paths) Reduce(modifyList, lapply(strsplit(paths, ",")[[1]], yaml::read_yaml))

platform_settings <- function(cfg, platform) {
  p <- cfg$cell_type_embedding$platforms[[platform]]
  if (is.null(p)) stop("Unknown --platform: ", platform)
  p[names(p$override)] <- p$override
  p$override <- NULL
  p$object <- p$object %||% file.path(cfg$output_dir, "02_spatial_analysis", p$method, "annotated.rds")
  p
}

read_object <- function(path, n_threads = 1) {
  if (grepl("\\.rds$", path, ignore.case = TRUE)) readRDS(path) else qs::qread(path, nthreads = n_threads)
}

# Seurat (any assay version) or SingleCellExperiment/SpatialExperiment, read from slots
object_parts <- function(obj, columns, reductions, filter_col = NULL) {
  is_seurat <- inherits(obj, "Seurat")
  if (!is_seurat && !.hasSlot(obj, "int_colData")) stop("Unsupported object class: ", class(obj)[1])
  meta <- if (is_seurat) obj@meta.data else obj@colData
  barcodes <- rownames(meta)
  cols <- unique(c(unlist(columns), filter_col))
  missing_cols <- setdiff(cols, names(meta))
  if (length(missing_cols)) stop("Columns not found: ", paste(missing_cols, collapse = ", "))
  meta <- tibble::as_tibble(purrr::map(rlang::set_names(cols), \(k) meta[[k]]))
  cell <- paste(meta[[columns$sample_name]], barcodes, sep = "|")
  red <- function(r) {
    m <- if (is_seurat) obj@reductions[[r]]@cell.embeddings else obj@int_colData$reducedDims[[r]]
    if (is.null(m)) stop("Reduction not found: ", r)
    m <- as.matrix(m)
    if (is_seurat) m <- m[barcodes, , drop = FALSE]
    rownames(m) <- cell
    m
  }
  keep <- if (is.null(filter_col)) rep(TRUE, length(cell)) else meta[[filter_col]] %in% TRUE
  list(meta = dplyr::mutate(meta, cell = cell), keep = keep, barcodes = barcodes,
       reductions = purrr::map(rlang::set_names(unlist(reductions)), red))
}

tidy_meta <- function(meta, p, gc_labels, drop_labels) {
  cols <- p$columns
  raw_sample <- as.character(meta[[cols$sample_name]])
  sample_name <- if (is.null(p$sample_values)) raw_sample else unname(unlist(p$sample_values)[raw_sample])
  unmapped <- unique(raw_sample[is.na(sample_name)])
  if (length(unmapped)) stop("Sample values missing from sample_values: ", paste(unmapped, collapse = ", "))
  condition <- if (is.null(cols$condition)) rep(p$condition, nrow(meta)) else tolower(as.character(meta[[cols$condition]]))
  animal_id <- if (is.null(cols$animal_id)) {
    paste0(condition, sub(".*?(\\d{3}).*", "\\1", sample_name, perl = TRUE))
  } else {
    as.character(meta[[cols$animal_id]])
  }
  tibble::tibble(cell = meta$cell, cell_type = as.character(meta[[cols$cell_type]]),
                 sample_name = sample_name, condition = condition, animal_id = animal_id) |>
    dplyr::mutate(cell_type = dplyr::if_else(cell_type %in% gc_labels, "GC B cells", cell_type)) |>
    dplyr::filter(!is.na(cell_type), !cell_type %in% drop_labels)
}

# Cell centroids keyed by parts$meta$cell: Seurat FOV centroids (all images) or SpatialExperiment spatialCoords
spatial_coords <- function(obj, parts) {
  if (inherits(obj, "Seurat")) {
    cen <- purrr::map_dfr(obj@images, \(im) {
      b <- im@boundaries$centroids
      tibble::tibble(barcode = b@cells, x = b@coords[, 1], y = b@coords[, 2])
    })
    return(dplyr::mutate(cen, cell = parts$meta$cell[match(barcode, parts$barcodes)], .keep = "unused"))
  }
  m <- obj@int_colData$spatialCoords
  if (is.null(m)) stop("No spatialCoords in object")
  tibble::tibble(cell = parts$meta$cell, x = m[, 1], y = m[, 2])
}

# Counts of genes in units (columns in object order) and unit totals: Seurat assay layer or SCE assay
gene_counts <- function(obj, genes, assay = NULL, layer = "counts") {
  m <- if (inherits(obj, "Seurat")) SeuratObject::LayerData(obj, assay = assay, layer = layer) else
    SummarizedExperiment::assay(obj, layer, withDimnames = TRUE)
  if (!identical(colnames(m), colnames(obj))) stop("Layer ", layer, " columns differ from the object's units")
  missing_genes <- setdiff(genes, rownames(m))
  if (length(missing_genes)) stop("Genes not measured: ", paste(missing_genes, collapse = ", "))
  list(counts = Matrix::t(m[genes, , drop = FALSE]), total = Matrix::colSums(m))
}
