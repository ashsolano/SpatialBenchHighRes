# Purpose: Cell type UMAP coordinates, ASW in the stored embedding, composition per sample, cell centroids (µm) with GC zones (spatial animals; all animals for GC quantification), gene detection/expression, spatial gene expression and panel gene summaries per cell type for one platform
# Inputs:  config/config.yaml (cell_type_embedding, stalign, spatial_analysis.scale_factor), annotated object (and GC zone object) for --platform
# Outputs: --out_dir/{umap_coords,asw_repeats,asw_summary,asw_cluster,exclusions,composition,spatial_coords,gc_coords,gene_detection,spatial_expression,spatial_genes,marker_expression}.rds

suppressPackageStartupMessages({
  library(optparse)
  library(yaml)
  library(dplyr)
  library(purrr)
  library(tibble)
  library(cluster)
})

source("03_benchmarking/R/utils/cell_objects.R")

# Bioconductor packages attached when SingleCellExperiment objects are read mask
# dplyr verbs; those used below are namespaced

opt <- parse_args(OptionParser(option_list = list(
  make_option("--config", type = "character", default = "config/config.yaml"),
  make_option("--platform", type = "character"),
  make_option("--out_dir", type = "character")
)))

cfg <- read_config(opt$config)
cte <- cfg$cell_type_embedding
sil <- cte$silhouette
n_threads <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1"))
dir.create(opt$out_dir, recursive = TRUE, showWarnings = FALSE)
msg <- function(...) message(format(Sys.time(), "%H:%M:%S "), ...)

p <- platform_settings(cfg, opt$platform)
spt <- cte$spatial
is_spatial <- opt$platform %in% unlist(spt$platforms)
ex <- cte$expression
has_expression <- opt$platform %in% unlist(ex$platforms)
has_markers <- opt$platform %in% unlist(cte$markers$platforms)
zones <- if (is_spatial) p$zones
msg("platform: ", p$label, "; object: ", p$object)

# ---- Loading ----
read_cell_object <- function(p) {
  own_reductions <- if (is.null(p$embedding_object)) p$reductions else p$reductions["umap"]
  own_zone <- !is.null(zones) && is.null(zones$object)
  obj <- read_object(p$object, n_threads)
  parts <- object_parts(obj, c(p$columns, if (own_zone) list(zone = zones$column)), own_reductions, p$filter_col)
  coords <- if (is_spatial) spatial_coords(obj, parts)
  gene_ct <- if (has_expression || has_markers || is_spatial) {
    genes <- if (has_markers) rownames(if (inherits(obj, "Seurat")) obj[[p$expression$assay]] else obj) else ex$gene
    if (is_spatial) genes <- union(genes, unlist(spt$genes))
    gene_counts(obj, genes, p$expression$assay, p$expression$counts)
  }
  rm(obj); gc()
  zone_tbl <- if (own_zone) {
    tibble(cell = parts$meta$cell, zone = as.character(parts$meta[[zones$column]]))
  } else if (!is.null(zones)) {
    zobj <- read_object(zones$object, n_threads)
    zparts <- object_parts(zobj, c(p$columns["sample_name"], list(zone = zones$column)), character())
    rm(zobj); gc()
    tibble(cell = zparts$meta$cell, zone = as.character(zparts$meta[[zones$column]]))
  }
  if (!is.null(p$filter_col)) msg(p$filter_col, " removes ", sum(!parts$keep), " of ", length(parts$keep), " cells")
  meta <- tidy_meta(parts$meta[parts$keep, ], p, cte$gc_labels, cte$drop_labels)
  if (!is.null(p$embedding_object)) {
    emb_obj <- read_object(p$embedding_object, n_threads)
    parts$reductions[[p$reductions$embedding]] <-
      object_parts(emb_obj, p$columns["sample_name"], p$reductions["embedding"])$reductions[[1]]
    rm(emb_obj); gc()
  }
  emb <- parts$reductions[[p$reductions$embedding]]
  missing_cells <- setdiff(meta$cell, rownames(emb))
  if (length(missing_cells)) stop(length(missing_cells), " cells have no embedding")
  idx <- match(meta$cell, parts$meta$cell)
  expression <- if (has_expression) {
    tibble(cell = meta$cell, counts = as.numeric(gene_ct$counts[idx, ex$gene]), total = gene_ct$total[idx])
  }
  panel <- if (has_markers) list(counts = gene_ct$counts[idx, , drop = FALSE], total = gene_ct$total[idx])
  map_genes <- if (is_spatial) list(counts = as.matrix(gene_ct$counts[idx, unlist(spt$genes), drop = FALSE]),
                                    total = gene_ct$total[idx])
  list(meta = meta, coords = coords, expression = expression, panel = panel, map_genes = map_genes, zones = zone_tbl,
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

# ---- Composition ----
# Cell types absent from a sample are kept with n = 0
composition <- dat$meta |>
  dplyr::count(sample_name, condition, animal_id, cell_type) |>
  tidyr::complete(tidyr::nesting(sample_name, condition, animal_id), cell_type, fill = list(n = 0L)) |>
  group_by(sample_name) |>
  mutate(n_total = sum(n), prop = n / n_total) |>
  ungroup() |>
  add_platform()
saveRDS(composition, file.path(opt$out_dir, "composition.rds"))

# ---- Spatial coordinates ----
# in_tissue: cell is in the sample's largest DBSCAN cluster
largest_cluster <- function(x, y, db) {
  cl <- dbscan::dbscan(cbind(x, y), eps = db$eps_um, minPts = db$min_pts)$cluster
  if (!any(cl > 0)) return(rep(TRUE, length(cl)))
  cl == as.integer(names(which.max(table(cl[cl > 0]))))
}

# Coordinates in full-resolution pixels are converted with the sample's microns_per_pixel
um_per_unit <- function(sample_name) {
  if (!opt$platform %in% spt$pixel_platforms) return(rep(1, length(sample_name)))
  unname(unlist(cfg$stalign$microns_per_pixel)[sample_name])
}

# gc_zone: zone_labels matched case-insensitively in the zone column, GC B cells only
gc_zone <- function(cell, cell_type) {
  if (is.null(dat$zones)) return(NA_character_)
  z <- tolower(dat$zones$zone[match(cell, dat$zones$cell)])
  labs <- unlist(spt$zone_labels)
  if_else(cell_type == "GC B cells", labs[match(z, tolower(labs))], NA_character_)
}

# Empty tables for platforms without spatial coordinates
spatial <- tibble()
spatial_genes <- tibble()
gc_coords <- tibble()
if (is_spatial) {
  all_units <- dat$meta |>
    left_join(dat$coords, by = "cell", relationship = "one-to-one") |>
    add_platform() |>
    mutate(x = x * um_per_unit(sample_name), y = y * um_per_unit(sample_name))
  if (anyNA(all_units$x)) stop(sum(is.na(all_units$x)), " cells have no coordinates (or no microns_per_pixel)")
  all_units <- all_units |>
    group_by(sample_name) |>
    mutate(in_tissue = largest_cluster(x, y, spt$dbscan)) |>
    ungroup() |>
    mutate(gc_zone = gc_zone(cell, cell_type))
  gc_coords <- dplyr::select(all_units, platform, platform_key, cell, sample_name, animal_id, condition, cell_type,
                             x, y, in_tissue, gc_zone)
  spatial <- filter(all_units, animal_id %in% spt$animals)
  print(as.data.frame(summarise(spatial, n = n(), removed = sum(!in_tissue), .by = sample_name)))
  print(as.data.frame(dplyr::count(filter(spatial, cell_type == "GC B cells"), sample_name, gc_zone)))
  keep <- dat$meta$animal_id %in% spt$animals
  m <- dat$map_genes$counts[keep, , drop = FALSE]
  spatial_genes <- tibble(cell = rep(dat$meta$cell[keep], ncol(m)), gene = rep(colnames(m), each = nrow(m)),
                          counts = as.vector(m),
                          logexpr = log1p(counts / dat$map_genes$total[keep] * cfg$spatial_analysis$scale_factor))
}
saveRDS(spatial, file.path(opt$out_dir, "spatial_coords.rds"))
saveRDS(gc_coords, file.path(opt$out_dir, "gc_coords.rds"))
saveRDS(spatial_genes, file.path(opt$out_dir, "spatial_genes.rds"))

# ---- Gene detection and expression ----
# Detected: counts >= min_count; logexpr: log1p(count / unit total * scale_factor)
# Empty tables for platforms without expression
gene_detection <- tibble()
spatial_expression <- tibble()
if (has_expression) {
  expr <- dat$meta |>
    left_join(dat$expression, by = "cell", relationship = "one-to-one") |>
    mutate(detected = counts >= ex$min_count)
  gene_detection <- expr |>
    summarise(n = n(), n_detected = sum(detected), .by = c(sample_name, condition, animal_id, cell_type)) |>
    tidyr::complete(tidyr::nesting(sample_name, condition, animal_id), cell_type, fill = list(n = 0L, n_detected = 0L)) |>
    mutate(gene = ex$gene, .before = 1) |>
    add_platform()
  spatial_expression <- expr |>
    filter(animal_id %in% spt$animals) |>
    transmute(cell, counts, logexpr = log1p(counts / total * cfg$spatial_analysis$scale_factor))
  print(as.data.frame(summarise(gene_detection, pct_detected = 100 * sum(n_detected) / sum(n), .by = sample_name)))
}
saveRDS(gene_detection, file.path(opt$out_dir, "gene_detection.rds"))
saveRDS(spatial_expression, file.path(opt$out_dir, "spatial_expression.rds"))

# ---- Marker expression ----
# All panel genes per sample x cell type: cells, cells with counts >= min_count, summed counts and
# summed log-normalised expression; empty table for platforms without markers
sum_by_group <- function(x, group) {
  ind <- Matrix::sparseMatrix(i = seq_along(group), j = as.integer(group), x = 1,
                              dims = c(length(group), nlevels(group)), dimnames = list(NULL, levels(group)))
  as.matrix(Matrix::crossprod(ind, x))
}

long_sums <- function(m, name) {
  as_tibble(m, rownames = "group") |>
    tidyr::pivot_longer(-group, names_to = "gene", values_to = name)
}

marker_expression <- tibble()
if (has_markers) {
  group <- factor(paste(dat$meta$sample_name, dat$meta$cell_type, sep = "|"))
  x <- methods::as(dat$panel$counts, "CsparseMatrix")
  detected <- x
  detected@x <- as.numeric(detected@x >= ex$min_count)
  logexpr <- x
  logexpr@x <- log1p(logexpr@x / dat$panel$total[logexpr@i + 1] * cfg$spatial_analysis$scale_factor)
  sums <- list(n_detected = detected, sum_counts = x, sum_logexpr = logexpr) |>
    imap(\(m, name) long_sums(sum_by_group(m, group), name)) |>
    reduce(left_join, by = c("group", "gene"))
  marker_expression <- dat$meta |>
    dplyr::count(sample_name, condition, animal_id, cell_type) |>
    mutate(group = paste(sample_name, cell_type, sep = "|")) |>
    inner_join(sums, by = "group", relationship = "one-to-many") |>
    dplyr::select(gene, sample_name, condition, animal_id, cell_type, n, n_detected, sum_counts, sum_logexpr) |>
    add_platform()
  msg("marker expression: ", n_distinct(marker_expression$gene), " genes x ", nrow(dplyr::distinct(marker_expression, sample_name, cell_type)), " sample x cell type")
}
saveRDS(marker_expression, file.path(opt$out_dir, "marker_expression.rds"))
msg("done")
