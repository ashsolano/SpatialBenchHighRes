# Purpose: Cross-platform pseudobulk DE: top tables and TREAT for every platform, cell type and contrast; log2 FC concordance between platform pairs and between contrast pairs within a platform; Tbet reference signature
# Inputs:  config/config.yaml (de_concordance, cell_type_embedding labels), pseudobulk_de/de_results.rds per imaging method, Visium HD fits, Tbet reference DE table
# Outputs: --out_dir/{de_tables,treat,logfc_pairs,concordance,contrast_pairs,contrast_concordance,tbet_signature}.rds

suppressPackageStartupMessages({
  library(optparse)
  library(yaml)
  library(dplyr)
  library(purrr)
  library(tibble)
  library(limma)
})

opt <- parse_args(OptionParser(option_list = list(
  make_option("--config", type = "character", default = "config/config.yaml"),
  make_option("--out_dir", type = "character")
)))

# --config: comma-separated YAML files, merged in order (as Snakemake --configfile)
read_config <- function(paths) Reduce(modifyList, lapply(strsplit(paths, ",")[[1]], read_yaml))
cfg <- read_config(opt$config)
dc <- cfg$de_concordance
labels <- map_chr(cfg$cell_type_embedding$platforms[names(dc$platforms)], "label")
dir.create(opt$out_dir, recursive = TRUE, showWarnings = FALSE)

read_fits <- function(key) {
  p <- dc$platforms[[key]]
  fits <- if (is.null(p$fits)) {
    readRDS(file.path(cfg$output_dir, "02_spatial_analysis", p$method, "pseudobulk_de", "de_results.rds"))
  } else {
    qs2::qs_read(p$fits)
  }
  if (length(p$cell_types)) names(fits) <- recode(names(fits), !!!unlist(p$cell_types))
  fits
}
fits <- map(set_names(names(dc$platforms)), read_fits)

# One row per platform x cell type x contrast x gene
tidy_fits <- function(table_fn) {
  imap_dfr(fits, \(platform_fits, key) imap_dfr(platform_fits, \(fit, ct) map_dfr(colnames(fit$coefficients), \(con) {
    table_fn(fit, con) |>
      as_tibble() |>
      mutate(platform = labels[[key]], cell_type = ct, contrast = con,
             gene = rownames(fit$coefficients), .before = 1)
  })))
}
de_cols <- c("logFC", "CI.L", "CI.R", "AveExpr", "t", "P.Value", "adj.P.Val")

de_tables <- tidy_fits(\(fit, con) {
  topTable(fit, coef = con, number = Inf, sort.by = "none", confint = dc$ci_level)[de_cols]
})
# contrasts.fit output: stored fit without its eBayes components
ebayes_fields <- c("df.prior", "s2.prior", "var.prior", "proportion", "s2.post", "t", "df.total",
                   "p.value", "lods", "F", "F.p.value")
unmoderated <- function(fit) {
  for (f in ebayes_fields) fit[[f]] <- NULL
  fit
}
treat <- map_dfr(unlist(dc$treat_fc), \(fc) {
  tidy_fits(\(fit, con) {
    topTreat(treat(unmoderated(fit), lfc = log2(fc)), coef = con, number = Inf, sort.by = "none",
             adjust.method = "BH")[c("logFC", "t", "P.Value", "adj.P.Val")]
  }) |>
    mutate(fc = fc, .after = contrast)
})

# Check: TREAT FDR at fc = 1 equals topTable adj.P.Val
check <- inner_join(filter(treat, fc == 1), de_tables, by = c("platform", "cell_type", "contrast", "gene"))
message("max |FDR(TREAT fc = 1) - adj.P.Val(topTable)|: ", signif(max(abs(check$adj.P.Val.x - check$adj.P.Val.y)), 3))

# ---- KO vs WT log2 FC between platform pairs ----
pair_tables <- filter(de_tables, contrast == dc$pair_contrast) |>
  select(platform, cell_type, gene, logFC, adj.P.Val)

pair_status <- function(d) {
  mutate(d, de_x = adj.P.Val_x < dc$fdr, de_y = adj.P.Val_y < dc$fdr,
         de_status = case_when(de_x & de_y ~ "both", de_x ~ "x", de_y ~ "y", TRUE ~ "none"))
}
logfc_pairs <- map_dfr(dc$pairs, \(pair) {
  x <- labels[[pair[1]]]; y <- labels[[pair[2]]]
  inner_join(filter(pair_tables, platform == x), filter(pair_tables, platform == y),
             by = c("cell_type", "gene"), suffix = c("_x", "_y")) |>
    pair_status() |>
    transmute(platform_x = x, platform_y = y, cell_type, gene, logFC_x, logFC_y, de_x, de_y, de_status)
})

summarise_pairs <- function(d, by = c("platform_x", "platform_y", "cell_type")) {
  summarise(d, n = n(),
            r = if (n() >= 3 && sd(logFC_x) > 0 && sd(logFC_y) > 0) cor(logFC_x, logFC_y) else NA_real_,
            DC = 100 * mean(sign(logFC_x) == sign(logFC_y)),
            .by = all_of(by))
}
concordance_by_genes <- function(pairs, ...) {
  bind_rows(DE = summarise_pairs(filter(pairs, de_status != "none"), ...), All = summarise_pairs(pairs, ...),
            .id = "genes")
}
concordance <- concordance_by_genes(logfc_pairs)
print(filter(concordance, cell_type %in% unlist(dc$plot$cell_types)), n = Inf)

# ---- log2 FC between contrast pairs within each platform ----
contrast_pairs <- map_dfr(dc$contrast_pairs, \(pair) {
  x <- pair[[1]]; y <- pair[[2]]
  inner_join(filter(de_tables, contrast == x), filter(de_tables, contrast == y),
             by = c("platform", "cell_type", "gene"), suffix = c("_x", "_y")) |>
    pair_status() |>
    transmute(contrast_x = x, contrast_y = y, platform, cell_type, gene, logFC_x, logFC_y, de_x, de_y, de_status)
})
contrast_concordance <- concordance_by_genes(contrast_pairs, by = c("contrast_x", "contrast_y", "platform", "cell_type"))
print(filter(contrast_concordance, cell_type %in% unlist(dc$plot$cell_types)), n = Inf)

# ---- Tbet reference signature: significant named genes, ranked by log2 FC, with panel membership ----
ts <- dc$tbet_signature
panel_genes <- split(de_tables$gene, de_tables$platform) |> map(unique)
tbet_signature <- readr::read_csv(ts$file, show_col_types = FALSE) |>
  filter(adj.P.Val < ts$fdr, !is.na(Symbol)) |>
  distinct(gene = Symbol, .keep_all = TRUE) |>
  arrange(desc(logFC)) |>
  transmute(gene, logFC, t, adj.P.Val, rank = row_number()) |>
  mutate(map_dfc(panel_genes, \(g) gene %in% g))
message("Tbet signature: ", nrow(tbet_signature), " genes; on panels: ",
        paste(names(panel_genes), map_int(names(panel_genes), \(p) sum(tbet_signature[[p]])), collapse = ", "))

saveRDS(de_tables, file.path(opt$out_dir, "de_tables.rds"))
saveRDS(treat, file.path(opt$out_dir, "treat.rds"))
saveRDS(logfc_pairs, file.path(opt$out_dir, "logfc_pairs.rds"))
saveRDS(concordance, file.path(opt$out_dir, "concordance.rds"))
saveRDS(contrast_pairs, file.path(opt$out_dir, "contrast_pairs.rds"))
saveRDS(contrast_concordance, file.path(opt$out_dir, "contrast_concordance.rds"))
saveRDS(tbet_signature, file.path(opt$out_dir, "tbet_signature.rds"))
message("Saved de_concordance outputs to ", opt$out_dir)
