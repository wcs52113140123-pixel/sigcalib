test_that("empirical p and combination behave", {
  expect_equal(empirical_p(1, c(0.2, 0.5, 0.9)), 1 / 4)
  expect_equal(empirical_p(0, c(0.2, 0.5, 0.9)), 1)
  expect_equal(combine_p(0.03, "fisher"), 0.03)
  expect_equal(combine_p(0.03, "stouffer"), 0.03, tolerance = 1e-12)
  expect_lt(combine_p(c(0.01, 0.01), "fisher"), 0.01)
  expect_equal(combine_p(c(0.5, 0.5), "stouffer"), 0.5)
})

test_that("return_null does not change loco_audit output", {
  sm <- simulate_cohorts(15, 15, k = 4, delta = 1, shift = 1, G = 300, seed = 3)
  a <- loco_audit(sm$signal, sm$cohorts, B = 50, seed = 2); b <- loco_audit(sm$signal, sm$cohorts, B = 50, seed = 2, return_null = TRUE)
  attr(b, "null") <- NULL; expect_identical(a, b)
})

test_that("replication calls and replicate-corpus null run end to end", {
  sm <- simulate_cohorts(20, 20, k = 4, delta = 1.5, shift = 1, G = 300, seed = 4)
  aud <- list(sig = loco_audit(sm$signal, sm$cohorts, B = 100, seed = 1, return_null = TRUE),
              rnd = loco_audit(paste0("G", 200:203), sm$cohorts, B = 100, seed = 1, return_null = TRUE))
  rc <- replication_calls(aud)
  expect_true(all(c("p_fisher", "q_fisher", "rule_lenient") %in% names(rc)))
  expect_true(rc$rule_lenient[rc$signature == "sig"])
  nr <- null_replication_count(aud, R = 50, seed = 1)
  expect_true(all(nr$summary$expected >= 0)); expect_equal(nrow(nr$null), 50)
})

test_that("decision is approximately calibrated for random signatures (simulation)", {
  skip_on_cran()
  oc <- simulate_operating_characteristics(20, 20, k = 4, delta = 0, shift = 1, signature = "random", reps = 60, B = 100, G = 300, seed = 7)
  expect_lt(oc$rate_exceed, 0.2)
  pw <- simulate_operating_characteristics(20, 20, k = 4, delta = 1.5, shift = 1, signature = "signal", reps = 30, B = 100, G = 300, seed = 8)
  expect_gt(pw$rate_exceed, 0.5)
})
