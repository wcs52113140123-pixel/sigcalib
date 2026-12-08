#' Empirical one-sided p-value against a null sample
#'
#' p = (1 + #(null >= obs)) / (B + 1), with B the number of non-missing null values (never zero).
#' @param obs observed statistic (e.g. held-out AUC).
#' @param null numeric vector of null statistics (e.g. matched random gene-set AUCs).
#' @return numeric p-value in (0, 1].
empirical_p <- function(obs, null) { null <- null[!is.na(null)]; if (is.na(obs) || !length(null)) return(NA_real_); (1 + sum(null >= obs)) / (length(null) + 1) }

#' Combine independent one-sided p-values
#' @param p numeric vector of p-values (one per informative cohort).
#' @param method "fisher" (-2 sum log p ~ chi-square, 2k df) or "stouffer" (unweighted z).
#' @return combined p-value (equals p when length(p) == 1).
combine_p <- function(p, method = c("fisher", "stouffer")) {
  method <- match.arg(method); p <- p[!is.na(p)]; if (!length(p)) return(NA_real_)
  if (method == "fisher") stats::pchisq(-2 * sum(log(p)), 2 * length(p), lower.tail = FALSE)
  else stats::pnorm(sum(stats::qnorm(1 - p)) / sqrt(length(p)), lower.tail = FALSE)
}

#' Per-signature replication calls with multiplicity control
#'
#' @param audits named list of loco_audit() results run with return_null = TRUE (one per signature).
#' @param informative_only restrict to cohorts whose matched-null q95 < 0.999 (the 'informative' flag).
#' @param external_only restrict to cohorts not used for discovery.
#' @return data.frame per signature: n_cohorts, n_exceed, rule_lenient (exceed in >= half), rule_strict (all),
#'   p_fisher, p_stouffer and their Benjamini-Hochberg q-values across signatures.
replication_calls <- function(audits, informative_only = TRUE, external_only = TRUE) {
  rows <- lapply(names(audits), function(s) { a <- audits[[s]]; nl <- attr(a, "null"); if (is.null(a) || is.null(nl)) stop("run loco_audit(..., return_null = TRUE)")
    k <- !is.na(a$auc); if (informative_only) k <- k & a$informative; if (external_only) k <- k & a$external; a <- a[k, , drop = FALSE]
    if (!nrow(a)) return(NULL)
    p <- mapply(function(x, h) empirical_p(x, nl[[h]]), a$auc, a$heldout)
    data.frame(signature = s, n_cohorts = nrow(a), n_exceed = sum(a$exceeds_null), rule_lenient = sum(a$exceeds_null) >= ceiling(nrow(a) / 2),
               rule_strict = all(a$exceeds_null), p_fisher = combine_p(p, "fisher"), p_stouffer = combine_p(p, "stouffer")) })
  d <- do.call(rbind, rows); if (is.null(d)) return(d)
  d$q_fisher <- stats::p.adjust(d$p_fisher, "BH"); d$q_stouffer <- stats::p.adjust(d$p_stouffer, "BH"); d
}

#' Number of signatures expected to pass a replication rule by chance (replicate-corpus null)
#'
#' Each signature is replaced by a pseudo-signature: one draw from its own matched null in each evaluable cohort,
#' judged against the remaining null draws (leave-that-draw-out q95 and empirical p). The identical rules are then
#' counted across the corpus, R times. Pseudo-signatures are independent across cohorts and across signatures
#' (gene overlap between signatures is not modelled).
#' @param audits as for replication_calls().
#' @param R number of replicate corpora.
#' @param seed random seed.
#' @param q_threshold BH threshold for the FDR-based count.
#' @param informative_only,external_only as for replication_calls().
#' @return list(observed, null = matrix R x rules, summary = data.frame with expected count, P(null >= observed),
#'   excess and its 95\% permutation interval).
null_replication_count <- function(audits, R = 1000, seed = 1, q_threshold = 0.10, informative_only = TRUE, external_only = TRUE) {
  obs <- replication_calls(audits, informative_only, external_only)
  NL <- lapply(stats::setNames(obs$signature, obs$signature), function(s) { a <- audits[[s]]; k <- !is.na(a$auc)
    if (informative_only) k <- k & a$informative; if (external_only) k <- k & a$external
    lapply(stats::setNames(a$heldout[k], a$heldout[k]), function(h) { v <- attr(a, "null")[[h]]; v[!is.na(v)] }) })
  count <- function(n, ne, pf, ps) c(lenient = sum(ne >= ceiling(n / 2)), strict = sum(ne == n),
    fisher_fdr = sum(stats::p.adjust(pf, "BH") < q_threshold), stouffer_fdr = sum(stats::p.adjust(ps, "BH") < q_threshold))
  o <- count(obs$n_cohorts, obs$n_exceed, obs$p_fisher, obs$p_stouffer)
  set.seed(seed)
  N <- t(replicate(R, { z <- lapply(NL, function(L) sapply(L, function(v) { b <- sample.int(length(v), 1); x <- v[b]; w <- v[-b]
      c(ex = x > stats::quantile(w, 0.95), p = (1 + sum(w >= x)) / length(v)) }))
    count(sapply(z, ncol), sapply(z, function(m) sum(m[1, ])), sapply(z, function(m) combine_p(m[2, ], "fisher")), sapply(z, function(m) combine_p(m[2, ], "stouffer"))) }))
  s <- data.frame(rule = names(o), observed = as.numeric(o), expected = colMeans(N), p_null_ge_obs = (1 + colSums(sweep(N, 2, o, ">="))) / (R + 1),
                  excess = as.numeric(o) - colMeans(N), excess_lo = as.numeric(o) - apply(N, 2, stats::quantile, 0.975), excess_hi = as.numeric(o) - apply(N, 2, stats::quantile, 0.025))
  list(observed = obs, null = N, summary = s)
}
