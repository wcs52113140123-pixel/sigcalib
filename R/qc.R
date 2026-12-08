#' Harmonise gene symbols to current HGNC symbols (unique aliases only)
#' @param X matrix with gene symbols as rownames.
#' @param fun rows collapsing onto one symbol are averaged ("mean", log data) or summed ("sum", counts).
harmonize_symbols <- function(X, fun = c("mean", "sum")) {
  fun <- match.arg(fun)
  if (!requireNamespace("org.Hs.eg.db", quietly = TRUE) || !requireNamespace("AnnotationDbi", quietly = TRUE))
    stop("harmonize_symbols() needs Bioconductor packages org.Hs.eg.db and AnnotationDbi")
  db <- org.Hs.eg.db::org.Hs.eg.db; rn <- rownames(X); cur <- AnnotationDbi::keys(db, "SYMBOL")
  nc <- unique(rn[!rn %in% cur & !is.na(rn)])
  al <- tryCatch(suppressMessages(AnnotationDbi::select(db, keys = nc, keytype = "ALIAS", columns = "SYMBOL")), error = function(e) NULL)
  if (is.null(al) || !nrow(al)) return(X)
  al <- al[!is.na(al$SYMBOL), ]; tb <- table(al$ALIAS); al <- al[al$ALIAS %in% names(tb)[tb == 1], ]
  new <- rn; hit <- match(rn, al$ALIAS); new[!is.na(hit)] <- al$SYMBOL[hit[!is.na(hit)]]
  ok <- !is.na(new); X <- X[ok, , drop = FALSE]; new <- new[ok]
  if (!anyDuplicated(new)) { rownames(X) <- new; return(X) }
  S <- rowsum(X, new, reorder = FALSE); if (fun == "mean") S <- S / as.vector(table(new)[rownames(S)]); S
}

#' Sex-label concordance from chrY / XIST expression
#' @param X genes x samples (log scale).
#' @param sex character vector ("male"/"female") or NULL.
#' @param ygenes chrY genes used for prediction.
#' @return data.frame per sample: chrY percentile, XIST percentile, predicted sex, concordant.
qc_sex_concordance <- function(X, sex = NULL, ygenes = c("RPS4Y1", "DDX3Y", "KDM5D", "UTY", "EIF1AY")) {
  R <- apply(X, 2, function(v) rank(v) / length(v)); yg <- intersect(ygenes, rownames(R))
  ys <- if (length(yg)) colMeans(R[yg, , drop = FALSE]) else NA
  xs <- if ("XIST" %in% rownames(R)) R["XIST", ] else NA
  pred <- ifelse(ys > 0.5, "male", "female")
  d <- data.frame(sample = colnames(X), chrY_pct = ys, XIST_pct = xs, predicted = pred)
  if (!is.null(sex)) d$concordant <- tolower(sex) == pred
  attr(d, "xist_chrY_cor") <- if (length(xs) > 1 && !all(is.na(xs))) stats::cor(xs, ys) else NA
  d
}

#' Marker sanity: within-sample percentile of tissue markers (e.g. MYH11/ACTA2 in aorta)
#' Values near background (< ~0.6 for highly expressed markers) flag probe/value misalignment or wrong tissue.
#' @param X genes x samples (log scale).
#' @param markers marker genes expected to be highly expressed.
qc_marker_sanity <- function(X, markers = c("MYH11", "ACTA2", "CNN1", "TAGLN")) {
  R <- apply(X, 2, function(v) rank(v) / length(v)); g <- intersect(markers, rownames(R))
  data.frame(gene = g, median_pct = apply(R[g, , drop = FALSE], 1, stats::median))
}

#' Detect gene-symbol version splits across datasets before merging
#' @param mats named list of count matrices (genes x cells) with symbol rownames.
#' @return data.frame of symbol pairs (old, current) where datasets use different versions of the same gene.
qc_symbol_split <- function(mats) {
  if (!requireNamespace("org.Hs.eg.db", quietly = TRUE)) stop("needs org.Hs.eg.db")
  allg <- unique(unlist(lapply(mats, rownames)))
  db <- org.Hs.eg.db::org.Hs.eg.db; cur <- AnnotationDbi::keys(db, "SYMBOL"); nc <- setdiff(allg, cur)
  al <- tryCatch(suppressMessages(AnnotationDbi::select(db, keys = nc, keytype = "ALIAS", columns = "SYMBOL")), error = function(e) NULL)
  if (is.null(al)) return(data.frame())
  al <- al[!is.na(al$SYMBOL), ]; tb <- table(al$ALIAS); al <- al[al$ALIAS %in% names(tb)[tb == 1] & al$SYMBOL %in% allg, ]
  if (!nrow(al)) return(data.frame())
  pres <- sapply(mats, function(m) c(al$ALIAS, al$SYMBOL) %in% rownames(m))
  n <- nrow(al)
  data.frame(old = al$ALIAS, current = al$SYMBOL,
             datasets_old = apply(pres[1:n, , drop = FALSE], 1, function(v) paste(names(mats)[v], collapse = ";")),
             datasets_current = apply(pres[(n + 1):(2 * n), , drop = FALSE], 1, function(v) paste(names(mats)[v], collapse = ";")))
}
