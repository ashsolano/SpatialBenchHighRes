# Purpose: Per-unit counts and log-normalised expression of selected genes for selected animals, for one platform (cell_type_embedding object, units and cell ids)
# Inputs:  config/config.yaml (spatial_gene_expression, cell_type_embedding, spatial_analysis.scale_factor), annotated object for --platform
# Outputs: --out_dir/expression.rds

suppressPackageStartupMessages({
  library(optparse)
  library(dplyr)
  library(purrr)
  library(tibble)
})

source("03_benchmarking/R/utils/cell_objects.R")

opt <- parse_args(OptionParser(option_list = list(
  make_option("--config", type = "character", default = "config/config.yaml"),
  make_option("--platform", type = "character"),
  make_option("--out_dir", type = "character")
)))

cfg <- read_config(opt$config)
sge <- cfg$spatial_gene_expression
cte <- cfg$cell_type_embedding
genes <- unlist(sge$genes)
animals <- unlist(sge$animals)
n_threads <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1"))
dir.create(opt$out_dir, recursive = TRUE, showWarnings = FALSE)
msg <- function(...) message(format(Sys.time(), "%H:%M:%S "), ...)

p <- platform_settings(cfg, opt$platform)
msg("platform: ", p$label, "; object: ", p$object)
obj <- read_object(p$object, n_threads)
parts <- object_parts(obj, p$columns, character(), p$filter_col)
gene_ct <- gene_counts(obj, genes, p$expression$assay, p$expression$counts)
rm(obj); gc()

meta <- tidy_meta(parts$meta[parts$keep, ], p, cte$gc_labels, cte$drop_labels) |>
  filter(animal_id %in% animals)
missing_animals <- setdiff(animals, meta$animal_id)
if (length(missing_animals)) stop("Animals without units: ", paste(missing_animals, collapse = ", "))
idx <- match(meta$cell, parts$meta$cell)

expression <- map_dfr(genes, \(g) tibble(cell = meta$cell, animal_id = meta$animal_id, gene = g,
                                         counts = as.numeric(gene_ct$counts[idx, g]), total = gene_ct$total[idx])) |>
  mutate(logexpr = log1p(counts / total * cfg$spatial_analysis$scale_factor)) |>
  select(-total)
print(as.data.frame(summarise(expression, n = n(), pct_detected = round(100 * mean(counts >= cte$expression$min_count), 1),
                              .by = c(gene, animal_id))))
saveRDS(expression, file.path(opt$out_dir, "expression.rds"))
msg("done")
