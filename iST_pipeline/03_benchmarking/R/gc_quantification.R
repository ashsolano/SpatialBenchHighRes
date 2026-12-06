# Purpose: GC segmentation per animal (DBSCAN on GC B units, then smoothed GC B fraction mask), default and one-at-a-time sensitivity runs; KO vs WT effect sizes and Welch t-tests on animal values
# Inputs:  config/config.yaml (gc_quantification, cell_type_embedding), --input_dir/{platform}/gc_coords.rds
# Outputs: --out_dir/{gcs,animals,outlines}.rds, --out_dir/{welch_tests,ratio_ci,pct_change,sensitivity}.csv

suppressPackageStartupMessages({
  library(optparse)
  library(yaml)
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(tibble)
  library(EBImage)
})

opt <- parse_args(OptionParser(option_list = list(
  make_option("--config", type = "character", default = "config/config.yaml"),
  make_option("--input_dir", type = "character", default = "results/03_benchmarking/cell_type_embedding"),
  make_option("--out_dir", type = "character", default = "results/03_benchmarking/gc_quantification")
)))

# --config: comma-separated YAML files, merged in order (as Snakemake --configfile)
read_config <- function(paths) Reduce(modifyList, lapply(strsplit(paths, ",")[[1]], read_yaml))
cfg <- read_config(opt$config)
gcq <- cfg$gc_quantification
keys <- unlist(cfg$cell_type_embedding$spatial$platforms)
platform_levels <- map_chr(cfg$cell_type_embedding$platforms[keys], "label")
n_cores <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1"))
dir.create(opt$out_dir, recursive = TRUE, showWarnings = FALSE)

default <- gcq$default
runs <- c(list(default = default),
          list_flatten(imap(gcq$sensitivity, \(vals, k) map(set_names(vals, paste0(k, "=", vals)),
                                                             \(v) modifyList(default, set_names(list(v), k)))),
                       name_spec = "{inner}"))

# ---- Segmentation ----
denoise <- function(x, y, s) {
  if (length(x) < s$min_pts) return(integer(length(x)))
  dbscan::dbscan(cbind(x, y), eps = s$eps_um, minPts = s$min_pts)$cluster
}

# Gaussian-smoothed unit counts on a grid_um grid; GC = GC B fraction >= gc_frac within tissue support
fraction_mask <- function(d, gc, s) {
  m <- 3 * s$bandwidth_um
  gx <- seq(min(d$x) - m, max(d$x) + m, by = s$grid_um)
  gy <- seq(min(d$y) - m, max(d$y) + m, by = s$grid_um)
  ix <- findInterval(d$x, gx, all.inside = TRUE); iy <- findInterval(d$y, gy, all.inside = TRUE)
  kx <- dnorm(outer(gx, gx, "-"), sd = s$bandwidth_um); ky <- dnorm(outer(gy, gy, "-"), sd = s$bandwidth_um)
  smooth <- function(w) kx %*% as.matrix(Matrix::sparseMatrix(i = ix[w], j = iy[w], x = 1, dims = c(length(gx), length(gy)))) %*% t(ky)
  all <- smooth(rep(TRUE, nrow(d)))
  support <- all >= s$support_frac * max(all)
  tl <- bwlabel(fillHull(support))
  tissue <- tl == as.integer(names(which.max(table(tl[tl > 0]))))
  mask <- fillHull(tissue & smooth(gc) / pmax(all, 1e-12) >= s$gc_frac) > 0
  lab <- if (s$watershed) watershed(distmap(mask), tolerance = s$tolerance_um / s$grid_um, ext = 1) else bwlabel(mask)
  lab <- imageData(lab)
  px <- tabulate(lab[lab > 0], nbins = max(lab, 0))
  keep <- which(px * s$grid_um^2 >= s$min_area_um2)
  lab[] <- match(lab, keep, nomatch = 0L)
  list(gx = gx, gy = gy, label = lab, tissue = tissue, tissue_area = sum(tissue) * s$grid_um^2,
       unit_id = lab[cbind(ix, iy)])
}

# GC outlines (gc_id, part, x, y) and the tissue outline, for maps
outline <- function(gx, gy, m) {
  m[c(1, nrow(m)), ] <- 0; m[, c(1, ncol(m))] <- 0
  imap_dfr(contourLines(gx, gy, m * 1, levels = 0.5), \(p, i) tibble(part = i, x = p$x, y = p$y))
}
outline_parts <- function(r) {
  gc <- map_dfr(seq_len(max(r$label, 0)), \(i) {
    idx <- which(r$label == i, arr.ind = TRUE)
    xi <- max(1, min(idx[, 1]) - 2):min(nrow(r$label), max(idx[, 1]) + 2)
    yi <- max(1, min(idx[, 2]) - 2):min(ncol(r$label), max(idx[, 2]) + 2)
    outline(r$gx[xi], r$gy[yi], r$label[xi, yi] == i) |> mutate(gc_id = i, .before = 1)
  })
  list(gc = gc, tissue = outline(r$gx, r$gy, r$tissue))
}

segment_animal <- function(d, s, keep_outlines = FALSE) {
  d <- filter(d, in_tissue)
  is_gc <- d$cell_type == "GC B cells"
  cl <- integer(nrow(d))
  if (s$method == "hybrid") cl[is_gc] <- denoise(d$x[is_gc], d$y[is_gc], s)
  r <- fraction_mask(d, if (s$method == "mask") is_gc else cl > 0, s)
  unit_gc <- ifelse(is_gc, r$unit_id, 0L)
  lab <- r$label
  n <- max(lab, 0)
  idx <- which(lab > 0, arr.ind = TRUE)
  gcs <- tibble(gc_id = seq_len(n), area_um2 = tabulate(lab[lab > 0], nbins = n) * s$grid_um^2,
                n_gc_b = tabulate(unit_gc[unit_gc > 0], nbins = n),
                x = r$gx[as.vector(tapply(idx[, 1], lab[idx], mean))], y = r$gy[as.vector(tapply(idx[, 2], lab[idx], mean))]) |>
    mutate(diameter_um = 2 * sqrt(area_um2 / pi))
  animal <- tibble(n_units = nrow(d), n_gc_b = sum(is_gc), n_gc_b_noise = sum(is_gc & cl == 0 & s$method == "hybrid"),
                   n_gc_b_in_gc = sum(unit_gc > 0), tissue_area_mm2 = r$tissue_area / 1e6, n_gc = nrow(gcs),
                   density_mm2 = n_gc / tissue_area_mm2, mean_diameter_um = mean(gcs$diameter_um),
                   median_diameter_um = median(gcs$diameter_um), total_gc_area_mm2 = sum(gcs$area_um2) / 1e6)
  list(gcs = gcs, animal = animal, outlines = if (keep_outlines) outline_parts(r))
}

units <- map_dfr(keys, \(k) readRDS(file.path(opt$input_dir, k, "gc_coords.rds")))
groups <- split(units, units$sample_name)
rm(units); invisible(gc())

jobs <- expand.grid(run = names(runs), sample = names(groups), stringsAsFactors = FALSE)
res <- parallel::mclapply(seq_len(nrow(jobs)), \(i) {
  j <- jobs[i, ]; d <- groups[[j$sample]]
  out <- segment_animal(d, runs[[j$run]], j$run == "default" && d$animal_id[1] %in% gcq$map_animals)
  meta <- mutate(distinct(d, platform, platform_key, sample_name, animal_id, condition), run = j$run)
  list(gcs = bind_cols(meta, out$gcs), animal = bind_cols(meta, out$animal),
       outlines = map(compact(out$outlines), \(o) bind_cols(select(meta, -run), o)))
}, mc.cores = n_cores, mc.preschedule = FALSE)
failed <- map_lgl(res, \(r) inherits(r, "try-error"))
if (any(failed)) stop(res[[which(failed)[1]]])

as_platform <- \(d) mutate(d, platform = factor(platform, platform_levels))
gcs <- as_platform(map_dfr(res, "gcs"))
animals <- as_platform(map_dfr(res, "animal"))
outlines <- map(c(gc = "gc", tissue = "tissue"), \(part) as_platform(map_dfr(res, \(r) r$outlines[[part]])))
saveRDS(gcs, file.path(opt$out_dir, "gcs.rds"))
saveRDS(animals, file.path(opt$out_dir, "animals.rds"))
saveRDS(outlines, file.path(opt$out_dir, "outlines.rds"))
print(as.data.frame(filter(animals, run == "default")), digits = 3)

# ---- KO vs WT: % change of condition means and ratio of geometric means ----
pct_change <- function(d, metric) {
  d |> filter(condition %in% c("wt", "ko")) |>
    summarise(m = mean(.data[[metric]]), .by = c(platform, run, condition)) |>
    pivot_wider(names_from = condition, values_from = m) |>
    mutate(metric = metric, pct = 100 * (ko / wt - 1))
}
# Welch 95% CI on log animal values
welch_log <- function(ko, wt) {
  ko <- log(ko); wt <- log(wt)
  if (any(!is.finite(c(ko, wt))) || min(length(ko), length(wt)) < 2) return(c(ratio = NA, lo = NA, hi = NA))
  ci <- t.test(ko, wt)$conf.int
  c(ratio = exp(mean(ko) - mean(wt)), lo = exp(ci[1]), hi = exp(ci[2]))
}
ratio_ci <- function(d, metric) {
  d |> filter(condition %in% c("wt", "ko")) |>
    summarise(fit = list(welch_log(.data[[metric]][condition == "ko"], .data[[metric]][condition == "wt"])),
              n_wt = sum(condition == "wt"), n_ko = sum(condition == "ko"), .by = c(platform, run)) |>
    mutate(metric = metric, ratio = map_dbl(fit, "ratio"), lo = map_dbl(fit, "lo"), hi = map_dbl(fit, "hi"),
           descriptive = pmin(n_wt, n_ko) < 3) |>
    select(-fit)
}
metrics <- c("density_mm2", "mean_diameter_um", "median_diameter_um", "n_gc")
changes <- map_dfr(metrics, \(m) pct_change(animals, m))
ratios <- map_dfr(metrics, \(m) ratio_ci(animals, m))
write.csv(changes, file.path(opt$out_dir, "pct_change.csv"), row.names = FALSE)
write.csv(ratios, file.path(opt$out_dir, "ratio_ci.csv"), row.names = FALSE)

# ---- Sensitivity: % change per alternative, default repeated for each parameter ----
sens_metrics <- c("density_mm2", "mean_diameter_um")
default_value <- \(k) as.character(default[[k]])
sens <- changes |> filter(metric %in% sens_metrics) |>
  mutate(param = if_else(run == "default", "default", sub("=.*", "", run)), value = sub(".*=", "", run))
sens <- bind_rows(filter(sens, param != "default"),
                  map_dfr(names(gcq$sensitivity), \(k) filter(sens, param == "default") |> mutate(param = k, value = default_value(k)))) |>
  mutate(is_default = value == map_chr(param, default_value)) |>
  select(platform, param, value, is_default, metric, wt, ko, pct)
write.csv(sens, file.path(opt$out_dir, "sensitivity.csv"), row.names = FALSE)
print(as.data.frame(summarise(sens, min_pct = min(pct, na.rm = TRUE), max_pct = max(pct, na.rm = TRUE), .by = c(platform, metric))), digits = 3)

# ---- Welch t-tests on animal values (default run): KO vs WT, KO vs CTRL where present ----
welch <- function(d, metric, case, ref) {
  x <- d[[metric]][d$condition == case]; y <- d[[metric]][d$condition == ref]
  f <- t.test(x, y)
  tibble(contrast = paste(toupper(case), "vs", toupper(ref)), metric = metric, mean_case = mean(x), mean_ref = mean(y),
         difference = mean(x) - mean(y), ci_low = f$conf.int[1], ci_high = f$conf.int[2], p_value = f$p.value,
         n_case = length(x), n_ref = length(y))
}
tests <- filter(animals, run == "default") |>
  group_by(platform) |>
  group_modify(\(d, k) map_dfr(sens_metrics, \(m) bind_rows(
    welch(d, m, "ko", "wt"), if (any(d$condition == "ctrl")) welch(d, m, "ko", "ctrl")))) |>
  ungroup() |>
  mutate(note = if_else(pmin(n_case, n_ref) < 3, "n = 2 per group", NA_character_))
write.csv(tests, file.path(opt$out_dir, "welch_tests.csv"), row.names = FALSE)
print(as.data.frame(tests), digits = 3)
