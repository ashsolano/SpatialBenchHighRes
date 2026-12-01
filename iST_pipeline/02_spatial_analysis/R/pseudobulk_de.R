# Purpose: Pseudobulk limma-voom DE per cell type for one method: counts summed per cell type x animal, filterByExpr, TMM, voom, condition contrasts
# Inputs:  config/config.yaml (pseudobulk_de), annotated object for --method
# Outputs: --out_dir/{de_results,voom,top_tables,replicates,animals,pseudobulk_counts}.rds

suppressPackageStartupMessages({
  library(optparse)
  library(yaml)
  library(dplyr)
  library(purrr)
  library(tibble)
  library(Matrix)
  library(edgeR)
  library(limma)
})

source("03_benchmarking/R/utils/cell_objects.R")

opt <- parse_args(OptionParser(option_list = list(
  make_option("--config", type = "character", default = "config/config.yaml"),
  make_option("--method", type = "character"),
  make_option("--out_dir", type = "character")
)))

cfg <- read_config(opt$config)
pb <- cfg$pseudobulk_de
platform <- sub("_.*", "", opt$method)
dir.create(opt$out_dir, recursive = TRUE, showWarnings = FALSE)
msg <- function(...) message(format(Sys.time(), "%H:%M:%S "), ...)

p <- list(columns = pb$columns,
          object = file.path(cfg$output_dir, "02_spatial_analysis", opt$method, "annotated.rds"))
override <- pb$override[[opt$method]]
p[names(override)] <- override
msg("method: ", opt$method, "; object: ", p$object)

# ---- Pseudobulk counts ----
obj <- read_object(p$object)
parts <- object_parts(obj, p$columns, character())
counts <- SeuratObject::LayerData(obj, assay = pb$assay[[platform]], layer = "counts")
if (!identical(colnames(counts), parts$barcodes)) stop("Counts columns differ from the object's cells")
rm(obj); gc()

meta <- tidy_meta(parts$meta, p, gc_labels = NULL, drop_labels = pb$drop_labels) |>
  filter(condition %in% pb$keep_conditions)
group <- factor(paste(meta$cell_type, meta$animal_id, sep = "|"))
indicator <- sparseMatrix(i = seq_along(group), j = as.integer(group), x = 1,
                          dims = c(length(group), nlevels(group)), dimnames = list(NULL, levels(group)))
pseudobulk <- as.matrix(counts[, match(meta$cell, parts$meta$cell)] %*% indicator)
rm(counts); gc()

replicates <- meta |>
  count(cell_type, animal_id, sample_name, condition, name = "n_cells") |>
  mutate(lib_size = colSums(pseudobulk)[paste(cell_type, animal_id, sep = "|")])
animals <- distinct(meta, animal_id, condition, sample_name) |>
  mutate(platform = platform,
         batch = if_else(grepl("batch[0-9]+", sample_name), sub(".*(batch[0-9]+).*", "\\1", sample_name), NA_character_),
         .after = condition)
msg("cells per condition: ", paste(names(table(meta$condition)), table(meta$condition), collapse = ", "))
print(tidyr::pivot_wider(count(replicates, cell_type, condition), names_from = condition, values_from = n), n = Inf)

# ---- limma-voom ----
fit_cell_type <- function(reps) {
  condition <- factor(reps$condition, pb$keep_conditions)
  dge <- DGEList(pseudobulk[, paste(reps$cell_type, reps$animal_id, sep = "|"), drop = FALSE], group = condition)
  colnames(dge) <- reps$animal_id
  keep <- filterByExpr(dge, group = condition)
  dge <- calcNormFactors(dge[keep, , keep.lib.sizes = FALSE], method = "TMM")
  design <- model.matrix(~ 0 + condition)
  colnames(design) <- levels(condition)
  contrasts <- makeContrasts(contrasts = map_chr(pb$contrasts, \(x) paste(x, collapse = " - ")), levels = design)
  colnames(contrasts) <- names(pb$contrasts)
  v <- voom(dge, design, span = pb$voom_span[[platform]], save.plot = TRUE)
  fit <- lmFit(v, design) |> contrasts.fit(contrasts) |> eBayes(robust = FALSE)
  fit$cluster <- reps$cell_type[1]
  list(voom = v, fit = fit)
}

testable <- replicates |>
  count(cell_type, condition) |>
  summarise(ok = all(pb$keep_conditions %in% condition[n >= pb$min_reps]), .by = cell_type) |>
  filter(ok) |>
  pull(cell_type)
if (!length(testable)) stop("No cell type has >= ", pb$min_reps, " replicates in every condition")
skipped <- setdiff(unique(replicates$cell_type), testable)
if (length(skipped)) msg("skipped (too few replicates): ", paste(skipped, collapse = ", "))

fits <- replicates |>
  filter(cell_type %in% testable) |>
  arrange(match(condition, pb$keep_conditions), animal_id) |>
  split(~ cell_type) |>
  map(fit_cell_type)
vooms <- map(fits, "voom")
fits <- map(fits, "fit")
iwalk(fits, \(f, ct) msg(ct, ": ", nrow(f), " genes tested"))

top_tables <- imap_dfr(fits, \(fit, ct) map_dfr(names(pb$contrasts), \(con) {
  topTable(fit, coef = con, number = Inf, sort.by = "none", confint = pb$ci_level) |>
    rownames_to_column("gene") |>
    as_tibble() |>
    mutate(method = opt$method, cell_type = ct, contrast = con, .before = 1)
}))

saveRDS(fits, file.path(opt$out_dir, "de_results.rds"))
saveRDS(vooms, file.path(opt$out_dir, "voom.rds"))
saveRDS(pseudobulk, file.path(opt$out_dir, "pseudobulk_counts.rds"))
saveRDS(top_tables, file.path(opt$out_dir, "top_tables.rds"))
saveRDS(replicates, file.path(opt$out_dir, "replicates.rds"))
saveRDS(animals, file.path(opt$out_dir, "animals.rds"))
msg("saved ", length(fits), " cell type fits to ", opt$out_dir)
