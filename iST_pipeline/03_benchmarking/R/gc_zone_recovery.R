# Purpose: Joint GC B subclustering of all animals of one platform (Harmony by sample, Leiden at the resolution giving each matched k) and DZ/LZ zone calls per cluster from marker z-scores; zone marker detection
# Inputs:  config/config.yaml (cell_type_embedding, gc_zonation), annotated object for --platform
# Outputs: --out_dir/zones.rds

suppressPackageStartupMessages({
  library(optparse)
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(Seurat)
  library(harmony)
})

source("03_benchmarking/R/utils/cell_objects.R")

opt <- parse_args(OptionParser(option_list = list(
  make_option("--config", type = "character", default = "config/config.yaml"),
  make_option("--platform", type = "character"),
  make_option("--out_dir", type = "character")
)))
msg <- function(...) message(format(Sys.time(), "%H:%M:%S "), ...)
n_cores <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1"))

cfg <- read_config(opt$config)
gz <- cfg$gc_zonation
cte <- cfg$cell_type_embedding
p <- platform_settings(cfg, opt$platform)
dz_genes <- unlist(gz$markers$DZ); lz_genes <- unlist(gz$markers$LZ); markers <- c(dz_genes, lz_genes)
k_values <- unlist(gz$k)
unassigned <- gz$unassigned_label
msg("object: ", p$object)

# ---- GC B cells and marker expression ----
obj <- read_object(p$object, n_cores)
parts <- object_parts(obj, p$columns, character())
meta <- tidy_meta(parts$meta, p, cte$gc_labels, cte$drop_labels) |> filter(cell_type == "GC B cells") |>
  mutate(barcode = parts$barcodes[match(cell, parts$meta$cell)])
obj@images <- list()
gc <- subset(obj, cells = meta$barcode)
rm(obj); invisible(gc())
gc$harmony_sample <- meta$sample_name[match(colnames(gc), meta$barcode)]
msg("GC B cells: ", ncol(gc))
expr_assay <- gz$expression_assay[[opt$platform]]
missing <- setdiff(markers, rownames(gc[[expr_assay]]))
if (length(missing)) stop("Markers not on panel: ", paste(missing, collapse = ", "))
expr <- t(as.matrix(LayerData(gc, assay = expr_assay, layer = "data")[markers, meta$barcode]))

# ---- Graph ----
DefaultAssay(gc) <- gz$cluster_assay
set.seed(gz$seed)
gc <- ScaleData(gc, features = rownames(gc), verbose = FALSE)
gc <- RunPCA(gc, features = rownames(gc), npcs = gz$npcs, seed.use = gz$seed, reduction.name = "gc_pca", verbose = FALSE)
gc <- RunHarmony(gc, group.by.vars = "harmony_sample", reduction.use = "gc_pca", reduction.save = "gc_harmony", verbose = FALSE)
gc <- FindNeighbors(gc, reduction = "gc_harmony", dims = seq_len(gz$dims), graph.name = c("gc_nn", "gc_snn"), verbose = FALSE)
snn <- igraph::graph_from_adjacency_matrix(as(gc[["gc_snn"]][meta$barcode, meta$barcode], "dgCMatrix"), mode = "undirected",
                                           weighted = TRUE, diag = FALSE)
rm(gc); invisible(gc())
msg("graph: ", igraph::vcount(snn), " cells")

# ---- Leiden scan: grid, then bisection between neighbouring grid points for missing k ----
leiden <- function(res) {
  cl <- leidenbase::leiden_find_partition(snn, partition_type = "RBConfigurationVertexPartition", edge_weights = igraph::E(snn)$weight,
                                          resolution_parameter = res, seed = gz$seed, num_iter = 10)$membership
  as.character(match(cl, as.integer(names(sort(table(cl), decreasing = TRUE)))) - 1L)
}
run_all <- function(res) parallel::mclapply(res, leiden, mc.cores = n_cores, mc.preschedule = FALSE) |> set_names(sprintf("%.4f", res))
g <- gz$resolution_grid
scan <- run_all(seq(g$from, g$to, by = g$by))
for (k in k_values) {
  ks <- map_int(scan, n_distinct)
  if (k %in% ks) next
  bracket <- function(ks) c(max(c(0.001, as.numeric(names(ks))[ks < k])), min(c(1, as.numeric(names(ks))[ks > k])))
  b <- bracket(ks)
  for (step in 1:3) {
    fine <- setdiff(round(seq(b[1], b[2], length.out = 9), 5), round(as.numeric(names(scan)), 5))
    scan <- c(scan, run_all(fine))
    ks <- map_int(scan, n_distinct)
    if (k %in% ks) break
    b <- bracket(ks)
  }
}
scan <- scan[order(as.numeric(names(scan)))]
search <- tibble(resolution = as.numeric(names(scan)), k = unname(map_int(scan, n_distinct)))
# Per k: the middle resolution of those giving k
chosen <- search |> filter(k %in% k_values) |>
  summarise(res_min = min(resolution), res_max = max(resolution), n_res = n(), resolution = resolution[ceiling(n() / 2)], .by = k) |>
  arrange(k)
if (!all(k_values %in% chosen$k)) stop("No resolution gives k = ", paste(setdiff(k_values, chosen$k), collapse = ", "))
print(as.data.frame(chosen))

# ---- Zone calls: cluster mean expression, z-scored per gene across clusters ----
zone_calls <- function(lab) {
  m <- rowsum(expr, lab) / as.vector(table(lab)[sort(unique(lab))])
  z <- scale(m); z[!is.finite(z)] <- 0
  a <- tibble(cluster = rownames(z), dz = rowMeans(z[, dz_genes, drop = FALSE]), lz = rowMeans(z[, lz_genes, drop = FALSE])) |>
    mutate(zone = case_when(dz > gz$tau & lz < -gz$tau ~ "DZ", lz > gz$tau & dz < -gz$tau ~ "LZ", .default = unassigned),
           n = as.vector(table(lab)[cluster]), pct = 100 * n / length(lab)) |>
    arrange(factor(zone, c("DZ", "LZ", unassigned)), desc(n)) |> mutate(column = row_number())
  list(a = a, z = z[a$cluster, , drop = FALSE], m = m[a$cluster, , drop = FALSE], column = a$column[match(lab, a$cluster)])
}
calls <- map(set_names(chosen$k), \(k) zone_calls(scan[[sprintf("%.4f", chosen$resolution[chosen$k == k])]]))
clusters <- imap_dfr(calls, \(x, k) mutate(x$a, k = as.integer(k), resolution = chosen$resolution[chosen$k == as.integer(k)], .before = 1))
z <- imap_dfr(calls, \(x, k) as_tibble(x$z) |> mutate(k = as.integer(k), column = x$a$column, .before = 1) |>
                pivot_longer(all_of(markers), names_to = "gene", values_to = "z"))
cells <- meta |> select(cell, sample_name, animal_id, condition) |>
  bind_cols(as_tibble(set_names(map(calls, "column"), paste0("k", chosen$k))))
log2fc <- tibble(gene = markers, log2_fc = (calls[["2"]]$m[1, ] - calls[["2"]]$m[2, ]) / log(2))
detection <- tibble(gene = c(markers, "no DZ marker"),
                    pct = 100 * c(colMeans(expr > 0), mean(rowSums(expr[, dz_genes, drop = FALSE] > 0) == 0)))
print(as.data.frame(select(clusters, k, column, zone, dz, lz, pct)), digits = 3)

dir.create(opt$out_dir, recursive = TRUE, showWarnings = FALSE)
saveRDS(list(cells = cells, clusters = clusters, z = z, log2fc = log2fc, detection = detection, search = search, chosen = chosen),
        file.path(opt$out_dir, "zones.rds"))
msg("saved ", file.path(opt$out_dir, "zones.rds"))
