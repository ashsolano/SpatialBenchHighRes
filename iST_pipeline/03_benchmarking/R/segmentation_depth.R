# Purpose: Segmentation quality under binomial downsampling for one platform x method: MECR and negative-marker purity across depth fractions (curves), and at the platform's matched median depth, pooled and per cell type (matched)
# Inputs:  config segmentation_comp, segmentation_depth; annotated object; curves: results/03_benchmarking/segmentation_quality/{platform}/{method} (full-depth check); matched: --depth_dir/{platform}/*/native_depth.rds
# Outputs: --out_dir/{curves,native_depth}.rds (curves) or {matched,ct_matched}.rds (matched)

suppressPackageStartupMessages({
  library(optparse)
  library(yaml)
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(tibble)
  library(Matrix)
  library(Seurat)
})

opt <- parse_args(OptionParser(option_list = list(
  make_option("--config", type = "character", default = "config/config.yaml"),
  make_option("--platform", type = "character"),
  make_option("--method", type = "character"),
  make_option("--mode", type = "character", help = "curves or matched"),
  make_option("--quality_dir", type = "character", default = "results/03_benchmarking/segmentation_quality"),
  make_option("--depth_dir", type = "character", default = "results/03_benchmarking/segmentation_depth"),
  make_option("--out_dir", type = "character")
)))

source("03_benchmarking/R/utils/segmentation_metrics.R")
config <- read_config(opt$config)
cfg <- config$segmentation_comp
sd_cfg <- config$segmentation_depth
settings <- seg_settings(cfg, opt$platform, opt$method)
plat <- settings$plat
meth <- settings$meth
# Distinct seed offset per platform x method
obj_index <- match(opt$method, names(cfg$methods)) + 10 * match(opt$platform, names(cfg$platforms))
dir.create(opt$out_dir, recursive = TRUE, showWarnings = FALSE)
tag <- function(d) mutate(d, platform = plat$label, segmentation = settings$label, .before = 1)
save_out <- function(x, name) saveRDS(x, file.path(opt$out_dir, paste0(name, ".rds")))

# ---- Object, MECR markers, purity reference ----
message("Loading ", meth$object)
obj <- readRDS(meth$object)
obj[[plat$assay]] <- join_layers(obj[[plat$assay]])
counts <- LayerData(obj, assay = plat$assay, layer = "counts")
meta <- seg_meta(obj, meth)
rm(obj)
gc()
if (any(counts@x != round(counts@x))) stop("Non-integer counts; binomial thinning needs integer counts")

mecr <- mecr_setup(rownames(counts), cfg$mecr_markers)
message("Loading scRNA reference")
ref <- purity_reference(cfg$scrna_path, cfg$scrna_celltype_col, rownames(counts), meta$cell_type)
gc()

# ---- Metrics for one count matrix ----
depth_of <- function(x) {
  tot <- colSums(x)
  tibble(n_cells = length(tot), median_depth = median(tot), mean_depth = mean(tot),
         frac_zero = mean(tot == 0), frac_le3 = mean(tot <= 3))
}
ct_median <- function(x) {
  tibble(cell_type = meta$cell_type, total = colSums(x)) |>
    summarise(n_cells = n(), median_depth = median(total), .by = cell_type)
}
all_metrics <- function(x) {
  sp_counts <- x[ref$genes, ]
  scores <- \(cols) purity_scores(cols, sp_counts, meta$cell_type, ref, cfg$purity)
  list(
    depth         = depth_of(x),
    mecr          = mecr_by_sample(x, meta$sample, mecr),
    purity        = scores(seq_len(nrow(meta))),
    purity_sample = map(split(seq_len(nrow(meta)), meta$sample), scores) |> list_rbind(names_to = "sample")
  )
}

# Binomial thinning of each count (molecule kept with probability p); p per cell for thin_cells
thin <- function(x, p, seed) {
  set.seed(seed)
  x@x <- as.numeric(rbinom(length(x@x), size = x@x, prob = p))
  drop0(x)
}
thin_cells <- function(x, p_cell, seed) {
  set.seed(seed)
  x@x <- as.numeric(rbinom(length(x@x), size = x@x, prob = p_cell[rep(seq_len(ncol(x)), diff(x@p))]))
  drop0(x)
}
run_thinned <- function(fraction, seed) {
  message(sprintf("fraction %.4f, seed %d", fraction, seed))
  m <- all_metrics(thin(counts, fraction, 1e5 * seed + round(fraction * 1e4) + obj_index))
  gc()
  m
}
collect <- function(runs, keys) {
  map(set_names(names(runs[[1]])), \(n) map2(runs, keys, \(r, k) bind_cols(k, r[[n]])) |> list_rbind() |> tag())
}
full_key <- tibble(fraction = 1, seed = NA_integer_)
seeds <- as.integer(unlist(sd_cfg$seeds))

# ---- Curves: full depth must equal segmentation_quality outputs ----
if (opt$mode == "curves") {
  full <- all_metrics(counts)
  quality <- file.path(opt$quality_dir, opt$platform, opt$method)
  ref_out <- map(c(mecr = "mecr", purity = "purity", purity_ct = "purity_ct", purity_sample = "purity_sample"),
                 \(f) readRDS(file.path(quality, paste0(f, ".rds"))))
  checks <- c(
    mecr          = identical(tag(full$mecr), ref_out$mecr),
    purity        = identical(tag(filter(full$purity, cell_type == "All") |> select(purity, n_negative_pairs)),
                              select(ref_out$purity, -tx_assigned)),
    purity_ct     = identical(tag(filter(full$purity, cell_type %in% cfg$cell_types)), ref_out$purity_ct),
    purity_sample = identical(tag(full$purity_sample), ref_out$purity_sample)
  )
  print(checks)
  if (!all(checks)) stop("Full depth differs from segmentation_quality: ", paste(names(checks)[!checks], collapse = ", "))

  grid <- expand_grid(fraction = setdiff(unlist(sd_cfg$fractions), 1), seed = seeds)
  save_out(collect(c(list(full), pmap(grid, run_thinned)), c(list(full_key), split(grid, seq_len(nrow(grid))))), "curves")
  save_out(bind_rows(tibble(cell_type = "All", n_cells = ncol(counts), median_depth = median(colSums(counts))),
                     ct_median(counts)) |> tag(), "native_depth")
}

# ---- Matched: pooled (platform's lowest median) and per cell type (lowest method's median per type) ----
if (opt$mode == "matched") {
  native <- map(names(cfg$methods), \(m) readRDS(file.path(opt$depth_dir, opt$platform, m, "native_depth.rds"))) |>
    list_rbind()
  calibration <- sd_cfg$calibration

  pooled_native <- filter(native, cell_type == "All")
  target <- min(pooled_native$median_depth)
  own <- pooled_native$median_depth[pooled_native$segmentation == settings$label]
  p <- target / own
  message("Pooled target ", target, "; native ", own)
  if (p < 1) {
    for (i in seq_len(calibration$max_iter)) {
      achieved <- median(colSums(thin(counts, p, 1e5 + obj_index)))
      message(sprintf("calibration %d: p = %.5f, median = %.1f", i, p, achieved))
      if (abs(achieved - target) <= calibration$tolerance) break
      p <- min(1, p * target / achieved)
    }
    matched <- collect(map(seeds, \(s) run_thinned(p, s)), map(seeds, \(s) tibble(fraction = p, seed = s)))
  } else {
    matched <- collect(list(all_metrics(counts)), list(full_key))
  }
  matched$depth <- mutate(matched$depth, target_depth = target, native_depth = own)
  save_out(matched, "matched")

  ct_native <- filter(native, cell_type %in% cfg$cell_types)
  ct <- ct_native |>
    summarise(target = min(median_depth), .by = cell_type) |>
    left_join(filter(ct_native, segmentation == settings$label) |> select(cell_type, native = median_depth), by = "cell_type") |>
    mutate(p = pmin(1, target / native))
  p_of <- \(ct) setNames(ct$p, ct$cell_type)
  for (i in seq_len(calibration$max_iter)) {
    achieved <- ct_median(thin_cells(counts, coalesce(p_of(ct)[meta$cell_type], 1), 2e5 + obj_index)) |>
      select(cell_type, achieved = median_depth)
    ct <- select(ct, -any_of("achieved")) |> left_join(achieved, by = "cell_type")
    off <- ct$p < 1 & abs(ct$achieved - ct$target) > calibration$tolerance
    message(sprintf("cell type calibration %d: %d cell types off target", i, sum(off)))
    if (!any(off)) break
    ct$p[off] <- pmin(1, ct$p[off] * ct$target[off] / ct$achieved[off])
  }
  p_cell <- coalesce(p_of(ct)[meta$cell_type], 1)
  runs <- map(seeds, \(s) {
    x <- thin_cells(counts, p_cell, 1e5 * s + 777 + obj_index)
    list(purity = mutate(filter(purity_scores(seq_len(nrow(meta)), x[ref$genes, ], meta$cell_type, ref, cfg$purity),
                                cell_type %in% cfg$cell_types), seed = s),
         depth = mutate(ct_median(x), seed = s))
  })
  save_out(list(purity = map(runs, "purity") |> list_rbind() |> tag(),
                depth = map(runs, "depth") |> list_rbind() |> filter(cell_type %in% cfg$cell_types) |>
                  left_join(select(ct, cell_type, target, native, p), by = "cell_type") |> tag()),
           "ct_matched")
}
message("Done: ", opt$out_dir)
