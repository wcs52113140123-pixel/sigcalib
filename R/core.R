#' Prepare a cohort for auditing
#'
#' @param X numeric matrix, genes x samples (log-scale expression), gene symbols as rownames.
#' @param y integer/logical vector, 1 = case, 0 = control, one per column of X.
#' @return list with X, y, R (within-sample rank percentiles), decile (expression decile per gene), smd.
prepare_cohort <- function(X, y) {
  stopifnot(is.matrix(X), ncol(X) == length(y), !is.null(rownames(X)))
  y <- as.integer(y)
  keep <- apply(X, 1, function(v) !anyNA(v) && stats::var(v) > 0)
  X <- X[keep, , drop = FALSE]
  R <- apply(X, 2, function(v) (rank(v) - 0.5) / length(v))
  decile <- cut(rank(rowMeans(X)), 10, labels = FALSE); names(decile) <- rownames(X)
  m1 <- rowMeans(X[, y == 1, drop = FALSE]); m0 <- rowMeans(X[, y == 0, drop = FALSE])
  v1 <- apply(X[, y == 1, drop = FALSE], 1, stats::var); v0 <- apply(X[, y == 0, drop = FALSE], 1, stats::var)
  sdp <- sqrt((v1 + v0) / 2); smd <- ifelse(is.finite(sdp) & sdp > 0, (m1 - m0) / sdp, 0)
  list(X = X, y = y, R = R, decile = decile, smd = smd)
}

#' Rank-based signed signature score (uncentred singscore equivalent)
#' @param R rank-percentile matrix (genes x samples) from prepare_cohort().
#' @param up,down character vectors of up- and down-regulated genes.
signed_score <- function(R, up, down = character(0)) {
  up <- intersect(up, rownames(R)); down <- intersect(down, rownames(R))
  if (!length(up) && !length(down)) return(rep(NA_real_, ncol(R)))
  su <- if (length(up)) colMeans(R[up, , drop = FALSE]) else 0
  sd <- if (length(down)) colMeans(R[down, , drop = FALSE]) else 0
  su - sd
}

#' Mann-Whitney AUC (cases = 1)
#' @param score numeric score per sample.
#' @param y 0/1 labels (1 = case).
auc_mw <- function(score, y) {
  ok <- !is.na(score); score <- score[ok]; y <- y[ok]
  n1 <- sum(y == 1); n0 <- sum(y == 0); if (!n1 || !n0) return(NA_real_)
  r <- rank(score); (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

#' Learn gene directions from training cohorts (mean standardised mean difference)
#' @param genes gene symbols.
#' @param cohorts named list of prepared cohorts.
#' @param train names of training cohorts.
learn_directions <- function(genes, cohorts, train) {
  M <- sapply(train, function(k) cohorts[[k]]$smd[genes]); if (is.null(dim(M))) M <- matrix(M, nrow = length(genes))
  s <- sign(rowMeans(M, na.rm = TRUE)); s[is.na(s)] <- 0; stats::setNames(s, genes)
}

.score_heldout <- function(genes, cohorts, h, given_dir = NULL) {
  C <- cohorts[[h]]; g <- intersect(genes, rownames(C$R)); if (!length(g)) return(NA_real_)
  d <- if (is.null(given_dir)) learn_directions(g, cohorts, setdiff(names(cohorts), h)) else given_dir[g]
  d[is.na(d)] <- 0; auc_mw(signed_score(C$R, g[d > 0], g[d < 0]), C$y)
}

#' Matched random gene-set null for one held-out cohort
#' @param genes signature genes.
#' @param cohorts named list of prepared cohorts.
#' @param heldout name of the held-out cohort.
#' @param B number of random gene sets.
#' @param seed random seed.
#' @return numeric vector of B null AUCs (random genes matched to each signature gene's expression decile).
matched_null <- function(genes, cohorts, heldout, B = 1000, seed = 1) {
  C <- cohorts[[heldout]]; g <- intersect(genes, rownames(C$R)); pool <- split(names(C$decile), C$decile)
  set.seed(seed)
  replicate(B, { rg <- unique(vapply(C$decile[g], function(k) sample(pool[[as.character(k)]], 1), ""))
    .score_heldout(rg, cohorts, heldout) })
}

#' Leave-one-cohort-out audit of one signature against matched random gene sets
#' @param genes signature genes.
#' @param cohorts named list from prepare_cohort().
#' @param discovery cohorts used to derive the signature (flagged non-external).
#' @param B number of random gene sets.
#' @param seed random seed.
#' @param min_frac minimum fraction of genes measured in a held-out cohort.
#' @param given_dir optional named vector of +1/-1 directions (otherwise learned from training cohorts).
#' @param return_null if TRUE, the null AUC vectors are attached as attr(result, "null") (named by held-out cohort).
#' @return data.frame: heldout, n_present, auc, null_median, null_q95, pct_vs_null, informative, exceeds_null, external.
loco_audit <- function(genes, cohorts, discovery = character(0), B = 1000, seed = 1, min_frac = 0.5, given_dir = NULL, return_null = FALSE) {
  nulls <- list()
  out <- lapply(names(cohorts), function(h) {
    np <- length(intersect(genes, rownames(cohorts[[h]]$R)))
    if (np < max(1, ceiling(min_frac * length(genes)))) return(NULL)
    a <- .score_heldout(genes, cohorts, h, given_dir); nul <- matched_null(genes, cohorts, h, B, seed)
    q95 <- stats::quantile(nul, 0.95, na.rm = TRUE); if (return_null) nulls[[h]] <<- nul
    data.frame(heldout = h, n_present = np, auc = a, null_median = stats::median(nul, na.rm = TRUE), null_q95 = unname(q95),
               pct_vs_null = mean(nul < a, na.rm = TRUE), informative = unname(q95) < 0.999, exceeds_null = a > unname(q95),
               external = !(h %in% discovery))
  })
  res <- do.call(rbind, out); if (return_null) attr(res, "null") <- nulls; res
}

#' Is a cohort informative for signatures of a given size?
#' @param cohorts named list of prepared cohorts.
#' @param heldout cohort to assess.
#' @param sig_size signature size.
#' @param B number of random gene sets.
#' @param seed random seed.
#' @return list(null_median, null_q95, informative) from random gene sets of size sig_size.
cohort_informativeness <- function(cohorts, heldout, sig_size = 4, B = 500, seed = 1) {
  C <- cohorts[[heldout]]; set.seed(seed)
  a <- replicate(B, .score_heldout(sample(rownames(C$R), sig_size), cohorts, heldout))
  q <- unname(stats::quantile(a, 0.95, na.rm = TRUE))
  list(null_median = stats::median(a, na.rm = TRUE), null_q95 = q, informative = q < 0.999)
}

#' Null 95th percentile as a function of per-group sample size (subsampling a large cohort)
#' @param cohorts named list of prepared cohorts.
#' @param heldout cohort to subsample.
#' @param n_grid per-group sample sizes.
#' @param sig_size signature size.
#' @param reps subsampling repetitions.
#' @param B random gene sets per repetition.
#' @param seed random seed.
informativeness_curve <- function(cohorts, heldout, n_grid = c(3, 4, 5, 6, 8, 10), sig_size = 4, reps = 20, B = 200, seed = 1) {
  C <- cohorts[[heldout]]; train <- setdiff(names(cohorts), heldout); set.seed(seed)
  res <- lapply(n_grid, function(n) {
    q <- replicate(reps, { ix <- c(sample(which(C$y == 1), min(n, sum(C$y == 1))), sample(which(C$y == 0), min(n, sum(C$y == 0))))
      a <- replicate(B, { g <- sample(rownames(C$R), sig_size); d <- learn_directions(g, cohorts, train)
        auc_mw(signed_score(C$R[, ix, drop = FALSE], g[d > 0], g[d < 0]), C$y[ix]) })
      stats::quantile(a, 0.95, na.rm = TRUE) })
    data.frame(n_per_group = n, null_q95_median = stats::median(q), frac_uninformative = mean(q >= 0.999)) })
  do.call(rbind, res)
}

#' Unfitted single-variable composition baseline AUC (direction pre-specified)
#' @param fraction estimated cell-type fraction per sample.
#' @param y 0/1 labels.
#' @param direction +1 if cases are expected higher, -1 if lower.
composition_baseline <- function(fraction, y, direction = -1) auc_mw(direction * fraction, y)
