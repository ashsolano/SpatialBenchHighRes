# GO enrichment helper for the dark zone vs light zone analysis (Fig 5H).

# for Fig 5H (adapted from S. Studniberg's VisiumHD_DZvsLZinWT.qmd)
goana_bp <- function(fit, coef = 1, direction = c("up", "down"), fdr = 0.05,
                     id_col = "EnsembleID", id_type = "ENSEMBL", universe = NULL) {
  direction <- match.arg(direction)
  tt <- limma::topTable(fit, coef = coef, number = Inf, sort.by = "none")
  tt$entrez <- AnnotationDbi::mapIds(
    org.Mm.eg.db::org.Mm.eg.db,
    keys = as.character(tt[[id_col]]),
    keytype = id_type, column = "ENTREZID", multiVals = "first"
  )
  na <- is.na(tt$entrez) # rescue unmapped ids (e.g. Ig genes) via symbol
  if (any(na) && "symbol" %in% colnames(tt)) {
    tt$entrez[na] <- AnnotationDbi::mapIds(
      org.Mm.eg.db::org.Mm.eg.db,
      keys = as.character(tt$symbol[na]),
      keytype = "SYMBOL", column = "ENTREZID", multiVals = "first"
    )
  }
  sig <- tt[!is.na(tt$adj.P.Val) & tt$adj.P.Val < fdr, ]
  de <- if (direction == "up") sig$entrez[sig$logFC > 0] else sig$entrez[sig$logFC < 0]
  de <- unique(stats::na.omit(de))
  go <- if (is.null(universe)) {
    limma::goana(de, species = "Mm") # default (genome) universe, as collaborator used
  } else {
    limma::goana(de, universe = universe, species = "Mm")
  }
  go <- limma::topGO(go, ontology = "BP", number = Inf) # BP only, ranked by P.DE
  go$adj.P.Val <- stats::p.adjust(go$P.DE, method = "BH")
  go$n_de <- length(de)
  go
}
