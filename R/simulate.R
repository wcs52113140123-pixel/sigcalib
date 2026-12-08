#' Simulate a set of training cohorts and one held-out cohort with composition shift and specific signal
#'
#' G genes with an expression gradient; a fraction of non-signal genes load on a latent composition factor whose
#' case-control mean difference is `shift` (latent SD 1); signal genes (G1..Gk) get +/- delta in cases (noise SD 1).
#' @param n_case,n_ctrl held-out cohort sizes.
#' @param k number of signal genes.
#' @param delta specific effect size of signal genes (0 = no specific signal).
#' @param shift composition shift between cases and controls.
#' @param G number of genes.
#' @param n_train per-group size of each training cohort.
#' @param n_train_cohorts number of training cohorts.
#' @param comp_frac fraction of non-signal genes loading on the composition factor.
#' @param seed random seed.
#' @return list(cohorts = named list of prepared cohorts with held-out cohort "H", signal = signal genes,
#'   composition = composition genes ordered by |loading|).
simulate_cohorts <- function(n_case, n_ctrl, k = 4, delta = 0, shift = 1, G = 1000, n_train = 20, n_train_cohorts = 3, comp_frac = 0.4, seed = 1) {
  set.seed(seed); base <- seq(6, 10, length.out = G) + stats::rnorm(G, 0, 0.2); sig <- seq_len(k); nonsig <- setdiff(seq_len(G), sig)
  cg <- sample(nonsig, round(comp_frac * length(nonsig))); load <- numeric(G); load[cg] <- sample(c(-1, 1), length(cg), TRUE) * stats::runif(length(cg), 0.3, 1)
  sgn <- sample(c(-1, 1), k, TRUE)
  one <- function(n1, n0) { y <- c(rep(1L, n1), rep(0L, n0)); X <- matrix(stats::rnorm(G * (n1 + n0)), G) + base
    X <- X + outer(load, stats::rnorm(n1 + n0, shift * y, 1)); if (delta != 0) X[sig, y == 1] <- X[sig, y == 1] + delta * sgn
    rownames(X) <- paste0("G", seq_len(G)); prepare_cohort(X, y) }
  cs <- lapply(seq_len(n_train_cohorts), function(i) one(n_train, n_train)); names(cs) <- paste0("T", seq_len(n_train_cohorts))
  cs$H <- one(n_case, n_ctrl)
  list(cohorts = cs, signal = paste0("G", sig), composition = paste0("G", cg[order(-abs(load[cg]))]))
}

#' Operating characteristics of the replication decision for a planned validation cohort
#'
#' Repeats simulate_cohorts() and records how often the held-out AUC exceeds the matched-null q95 (and the cohort
#' is informative, q95 < 0.999). With delta = 0 and signature = "random" this is the false-positive rate; with
#' delta > 0 it is power; signature = "composition" uses composition-loaded genes (delta 0), i.e. a signature that
#' tracks tissue composition rather than disease-specific biology.
#' @inheritParams simulate_cohorts
#' @param signature "signal", "random" or "composition".
#' @param reps replicates.
#' @param B null gene sets per replicate.
#' @return data.frame with the rate of exceedance, rate of exceedance in informative cohorts, fraction informative,
#'   median AUC and median null q95, with exact binomial 95\% CIs.
simulate_operating_characteristics <- function(n_case, n_ctrl, k = 4, delta = 0, shift = 1, signature = c("signal", "random", "composition"),
                                               reps = 100, B = 200, G = 1000, seed = 1) {
  signature <- match.arg(signature)
  M <- t(sapply(seq_len(reps), function(r) { sm <- simulate_cohorts(n_case, n_ctrl, k, delta, shift, G = G, seed = seed * 1e5 + r)
    g <- switch(signature, signal = sm$signal, random = sample(rownames(sm$cohorts$H$R), k), composition = sm$composition[seq_len(k)])
    a <- .score_heldout(g, sm$cohorts, "H"); nul <- matched_null(g, sm$cohorts, "H", B = B, seed = seed * 1e5 + r)
    q <- unname(stats::quantile(nul, 0.95, na.rm = TRUE)); c(auc = a, q95 = q, exceed = a > q, informative = q < 0.999) }))
  ci <- function(x) { b <- stats::binom.test(sum(x), length(x))$conf.int; c(b[1], b[2]) }
  e <- M[, "exceed"] == 1; ei <- e & M[, "informative"] == 1
  data.frame(n_case = n_case, n_ctrl = n_ctrl, k = k, delta = delta, shift = shift, signature = signature, reps = reps,
             rate_exceed = mean(e), rate_exceed_lo = ci(e)[1], rate_exceed_hi = ci(e)[2], rate_exceed_informative = mean(ei),
             frac_informative = mean(M[, "informative"]), median_auc = stats::median(M[, "auc"]), median_q95 = stats::median(M[, "q95"]))
}
