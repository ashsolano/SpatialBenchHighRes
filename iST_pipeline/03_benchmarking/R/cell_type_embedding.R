# Purpose: Cell type UMAP coordinates and average silhouette width (ASW) in the stored embedding for one platform
# Inputs:  config/config.yaml (cell_type_embedding), annotated object for --platform
# Outputs: --out_dir/{umap_coords,asw_repeats,asw_summary,asw_cluster,exclusions}.rds

suppressPackageStartupMessages({
  library(optparse)
  library(yaml)
  library(dplyr)
  library(purrr)
  library(tibble)
  library(cluster)
})

# Bioconductor packages attached when SingleCellExperiment objects are read mask
# dplyr verbs; those used below are namespaced

opt <- parse_args(OptionParser(option_list = list(
  make_option("--config", type = "character", default = "config/config.yaml"),
  make_option("--platform", type = "character"),
  make_option("--out_dir", type = "character")
)))

# --config: comma-separated YAML files, merged in order (as Snakemake --configfile)
read_config <- function(paths) Reduce(modifyList, lapply(strsplit(paths, ",")[[1]], read_yaml))
cfg <- read_config(opt$config)
cte <- cfg$cell_type_embedding
sil <- cte$silhouette
n_threads <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1"))
dir.create(opt$out_dir, recursive = TRUE, showWarnings = FALSE)
msg <- function(...) message(format(Sys.time(), "%H:%M:%S "), ...)

# ---- Platform settings ----
platform_settings <- function(platform) {
  p <- cte$platforms[[platform]]
  if (is.null(p)) stop("Unknown --platform: ", platform)
  p[names(p$override)] <- p$override
  p$override <- NULL
  p$object <- p$object %||% file.path(cfg$output_dir, "02_spatial_analysis", p$method, "annotated.rds")
  p
}

p <- platform_settings(opt$platform)
msg("platform: ", p$label, "; object: ", p$object)

# ---- Loading ----
read_object <- function(path) {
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
  meta <- as_tibble(map(set_names(cols), \(k) meta[[k]]))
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
  list(meta = mutate(meta, cell = cell), keep = keep, reductions = map(set_names(unlist(reductions)), red))
}

tidy_meta <- function(meta, p) {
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
  tibble(cell = meta$cell, cell_type = as.character(meta[[cols$cell_type]]),
         sample_name = sample_name, condition = condition, animal_id = animal_id) |>
    mutate(cell_type = if_else(cell_type %in% cte$gc_labels, "GC B cells", cell_type)) |>
    filter(!is.na(cell_type), !cell_type %in% cte$drop_labels)
}

read_cell_object <- function(p) {
  own_reductions <- if (is.null(p$embedding_object)) p$reductions else p$reductions["umap"]
  obj <- read_object(p$object)
  parts <- object_parts(obj, p$columns, own_reductions, p$filter_col)
  rm(obj); gc()
  if (!is.null(p$filter_col)) msg(p$filter_col, " removes ", sum(!parts$keep), " of ", length(parts$keep), " cells")
  meta <- tidy_meta(parts$meta[parts$keep, ], p)
  if (!is.null(p$embedding_object)) {
    emb_obj <- read_object(p$embedding_object)
    parts$reductions[[p$reductions$embedding]] <-
      object_parts(emb_obj, p$columns["sample_name"], p$reductions["embedding"])$reductions[[1]]
    rm(emb_obj); gc()
  }
  emb <- parts$reductions[[p$reductions$embedding]]
  missing_cells <- setdiff(meta$cell, rownames(emb))
  if (length(missing_cells)) stop(length(missing_cells), " cells have no embedding")
  list(meta = meta,
       embedding = emb[meta$cell, , drop = FALSE],
       umap = parts$reductions[[p$reductions$umap]][meta$cell, 1:2, drop = FALSE])
}

dat <- read_cell_object(p)
msg("cells: ", nrow(dat$meta), "; types: ", n_distinct(dat$meta$cell_type),
    "; samples: ", n_distinct(dat$meta$sample_name))

umap_coords <- dat$meta |>
  mutate(platform = p$label, UMAP1 = dat$umap[, 1], UMAP2 = dat$umap[, 2], .before = 1)
saveRDS(umap_coords, file.path(opt$out_dir, "umap_coords.rds"))

# ---- Silhouette ----
stratified_idx <- function(labels, n, seed) {
  set.seed(seed)
  labs <- as.factor(labels)
  unlist(lapply(levels(labs), function(k) {
    ii <- which(labs == k)
    if (length(ii) > n) sample(ii, n) else ii
  }), use.names = FALSE)
}

asw_once <- function(emb, labels, seed) {
  idx <- stratified_idx(labels, sil$n_per_cluster, seed)
  labs <- factor(labels[idx])
  s <- silhouette(as.integer(labs), dist(emb[idx, , drop = FALSE]))[, "sil_width"]
  tibble(cell_type = as.character(labs), s = s)
}

# Cell types with fewer than min_cells cells in a sample are dropped from that sample
exclusions <- dat$meta |>
  dplyr::count(sample_name, cell_type) |>
  filter(n < sil$min_cells)
meta <- anti_join(dat$meta, exclusions, by = c("sample_name", "cell_type"))
msg("min_cells = ", sil$min_cells, ": ", nrow(exclusions), " sample x cell type excluded; ", nrow(meta), " cells")

dims <- seq_len(min(sil$max_dims, ncol(dat$embedding)))
emb <- dat$embedding[meta$cell, dims, drop = FALSE]
sw <- map_dfr(seq_len(sil$n_repeats), \(r) mutate(asw_once(emb, meta$cell_type, sil$seed + r), rep = r))

# ---- Summaries ----
add_platform <- function(df) mutate(df, platform = p$label, platform_key = p$key, .before = 1)

asw_repeats <- sw |>
  group_by(rep) |>
  summarise(asw = mean(s), frac_neg = mean(s < 0), n_sampled = n(), .groups = "drop") |>
  add_platform()

asw_summary <- asw_repeats |>
  summarise(asw_sd = sd(asw), asw = mean(asw), frac_neg = mean(frac_neg), n_repeats = n()) |>
  mutate(n_cells = nrow(meta), n_samples = n_distinct(meta$sample_name), n_types = n_distinct(meta$cell_type),
         embedding = p$reductions$embedding, dims_used = length(dims)) |>
  add_platform()

asw_cluster <- sw |>
  group_by(cell_type, rep) |>
  summarise(asw = mean(s), n = n(), .groups = "drop") |>
  group_by(cell_type) |>
  summarise(asw_mean = mean(asw), asw_sd = sd(asw), n_sampled = round(mean(n)), .groups = "drop") |>
  left_join(dplyr::count(meta, cell_type, name = "n_cells"), by = "cell_type") |>
  add_platform()

print(as.data.frame(asw_summary))
saveRDS(asw_repeats, file.path(opt$out_dir, "asw_repeats.rds"))
saveRDS(asw_summary, file.path(opt$out_dir, "asw_summary.rds"))
saveRDS(asw_cluster, file.path(opt$out_dir, "asw_cluster.rds"))
saveRDS(add_platform(exclusions), file.path(opt$out_dir, "exclusions.rds"))
msg("done")
