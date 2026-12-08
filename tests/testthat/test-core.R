sim_cohort <- function(n1, n0, G = 400, effect_genes = 1:20, eff = 1.5, seed = 1) {
  set.seed(seed); X <- matrix(rnorm(G * (n1 + n0), 8, 1), G); rownames(X) <- paste0("G", 1:G)
  X <- X + seq(0, 3, length.out = G)            # expression-level gradient
  y <- c(rep(1, n1), rep(0, n0)); X[effect_genes, y == 1] <- X[effect_genes, y == 1] + eff
  # global composition shift (as in diseased tissue): 40% of genes move with a per-sample latent factor
  comp <- rnorm(n1 + n0, ifelse(y == 1, 1.5, -1.5), 0.5); cg <- sample(21:G, 0.4 * G)
  X[cg, ] <- X[cg, ] + outer(sample(c(-1, 1), length(cg), TRUE) * runif(length(cg), 0.3, 1), comp)
  prepare_cohort(X, y)
}

test_that("AUC and score behave", {
  expect_equal(auc_mw(c(1, 2, 3, 4), c(0, 0, 1, 1)), 1)
  expect_equal(auc_mw(c(4, 3, 2, 1), c(0, 0, 1, 1)), 0)
  C <- sim_cohort(20, 20); s <- signed_score(C$R, paste0("G", 1:5))
  expect_gt(auc_mw(s, C$y), 0.9)
})

test_that("true signature exceeds matched null in informative cohorts; small cohorts are uninformative", {
  cohorts <- list(A = sim_cohort(30, 30, seed = 1), B = sim_cohort(30, 30, seed = 2), C = sim_cohort(4, 4, seed = 3))
  res <- loco_audit(paste0("G", 1:5), cohorts, B = 200)
  expect_true(all(res$exceeds_null[res$heldout %in% c("A", "B")]))
  expect_false(cohort_informativeness(cohorts, "C", sig_size = 5, B = 200)$informative)
  expect_true(cohort_informativeness(cohorts, "A", sig_size = 5, B = 200)$informative)
  rnd <- loco_audit(paste0("G", 300:304), cohorts, B = 200)
  expect_false(any(rnd$exceeds_null[rnd$heldout %in% c("A", "B")]))
})

test_that("sex concordance flags swapped labels", {
  X <- matrix(5, 3, 4, dimnames = list(c("RPS4Y1", "XIST", "GAPDH"), paste0("s", 1:4)))
  X["RPS4Y1", ] <- c(9, 9, 1, 1); X["XIST", ] <- c(1, 1, 9, 9)
  d <- qc_sex_concordance(X, c("male", "female", "female", "female"))
  expect_equal(d$concordant, c(TRUE, FALSE, TRUE, TRUE))
})
