# Purpose: Matched-depth targets per platform (pooled) and per platform x cell type: target, method that set it, full-depth medians and thinning fraction per method
# Inputs:  config segmentation_comp; --depth_dir/{platform}/{method}/{matched,ct_matched}.rds
# Outputs: --out_dir/{pooled_targets,targets}.csv

suppressPackageStartupMessages({
  library(optparse)
  library(yaml)
  library(dplyr)
  library(tidyr)
  library(purrr)
})

opt <- parse_args(OptionParser(option_list = list(
  make_option("--config", type = "character", default = "config/config.yaml"),
  make_option("--depth_dir", type = "character", default = "results/03_benchmarking/segmentation_depth"),
  make_option("--out_dir", type = "character", default = "results/03_benchmarking/segmentation_depth")
)))

read_config <- function(paths) Reduce(modifyList, lapply(strsplit(paths, ",")[[1]], read_yaml))
cfg <- read_config(opt$config)$segmentation_comp
seg_levels <- unlist(cfg$methods, use.names = FALSE)
ct_levels <- unlist(cfg$cell_types)

read_part <- function(file, part) {
  expand_grid(platform = names(cfg$platforms), method = names(cfg$methods)) |>
    pmap(\(platform, method) readRDS(file.path(opt$depth_dir, platform, method, paste0(file, ".rds")))[[part]]) |>
    list_rbind() |>
    mutate(segmentation = factor(segmentation, seg_levels))
}

# One column per method: full-depth median, then thinning fraction
method_cols <- function(d, value, suffix = "") {
  d |>
    select(platform, any_of("cell_type"), segmentation, value = all_of(value)) |>
    arrange(segmentation) |>
    pivot_wider(names_from = segmentation, values_from = value, names_glue = paste0("{segmentation}", suffix))
}
targets_table <- function(d, by) {
  d |>
    summarise(target_depth = first(target), set_by = paste(segmentation[native == target], collapse = " = "), .by = all_of(by)) |>
    left_join(method_cols(d, "native"), by = by) |>
    left_join(method_cols(mutate(d, p = round(p, 4)), "p", " fraction"), by = by)
}

pooled <- read_part("matched", "depth") |>
  summarise(target = first(target_depth), native = first(native_depth), p = first(fraction), .by = c(platform, segmentation))
write.csv(targets_table(pooled, "platform"), file.path(opt$out_dir, "pooled_targets.csv"), row.names = FALSE)

per_cell_type <- read_part("ct_matched", "depth") |>
  summarise(target = first(target), native = first(native), p = first(p), .by = c(platform, cell_type, segmentation))
targets_table(per_cell_type, c("platform", "cell_type")) |>
  arrange(platform, factor(cell_type, ct_levels)) |>
  write.csv(file.path(opt$out_dir, "targets.csv"), row.names = FALSE)
message("Done: ", opt$out_dir)
