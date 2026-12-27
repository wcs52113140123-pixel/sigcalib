# 37_simulation_benchmark.R - Estimate operating characteristics of the replication decision.
# (held-out AUC > q95 of the size- and expression-decile-matched null, B = 200) and of the informativeness flag
# (matched-null q95 < 0.999), using the package code path (prepare_cohort, matched_null, .score_heldout).
# World per replicate: G = 1000 genes with an expression gradient; 40% of non-signal genes load on a latent
# composition factor whose case-control mean difference is `shift` (latent SD 1; loadings U(0.3, 1) x random sign);
# signal genes get +/- delta (noise SD 1) in cases. Three training cohorts (20 + 20) learn directions; the held-out
# cohort has n_ctrl controls and ratio x n_ctrl cases. Scenarios: null_random (random genes, delta 0), null_composition
# (top-|loading| composition genes, delta 0 — composition-driven, not disease-specific), signal_d (delta = d on
# non-composition genes). 200 replicates per cell.
suppressPackageStartupMessages({ library(data.table); library(parallel) })
D <- Sys.getenv("AAA_AUDIT_ROOT", ".")
.libPaths(c(file.path(D, "Rlib_sigcalib"), .libPaths()))
library(sigcalib)
cores <- as.integer(Sys.getenv("NCORES", "1"))
stopifnot(is.finite(cores), cores >= 1L)
if (.Platform$OS.type == "windows") cores <- 1L
OUT <- file.path(D, "processed", "audit", "secondary")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
G <- 1000L; B <- 200L; REPS <- as.integer(Sys.getenv("SIM_REPS", "200"))
grid <- CJ(n_ctrl = c(3, 5, 8, 10, 15, 20, 30, 50), ratio = c(1, 3), k = c(2, 4, 10, 20), shift = c(0, 1, 2),
           scenario = c("null_random", "null_composition", "signal_0.25", "signal_0.5", "signal_1.0"))
world <- function(k, scenario, seed) { set.seed(seed)
  base <- seq(6, 10, length.out = G) + rnorm(G, 0, 0.2); sig <- 1:k; nonsig <- setdiff(seq_len(G), sig)
  cg <- sample(nonsig, round(0.4 * length(nonsig))); load <- numeric(G); load[cg] <- sample(c(-1, 1), length(cg), TRUE) * runif(length(cg), 0.3, 1)
  delta <- if (grepl("^signal", scenario)) as.numeric(sub("signal_", "", scenario)) else 0
  sgn <- sample(c(-1, 1), k, TRUE)
  genes <- switch(sub("_.*", "", scenario), null = if (scenario == "null_random") sample(seq_len(G), k) else cg[order(-abs(load[cg]))][1:k], signal = sig)
  list(base = base, load = load, sig = sig, sgn = sgn, delta = delta, genes = paste0("G", genes)) }
cohort <- function(w, n1, n0, shift) { n <- n1 + n0; y <- c(rep(1L, n1), rep(0L, n0))
  X <- matrix(rnorm(G * n), G) + w$base; comp <- rnorm(n, shift * y, 1); X <- X + outer(w$load, comp)
  if (w$delta != 0) X[w$sig, y == 1] <- X[w$sig, y == 1] + w$delta * w$sgn
  rownames(X) <- paste0("G", seq_len(G)); prepare_cohort(X, y) }
run_cell <- function(i) { gi <- grid[i]; out <- vector("list", REPS)
  for (r in seq_len(REPS)) { sd <- 1e6 * i + r; w <- world(gi$k, gi$scenario, sd)
    cs <- list(T1 = cohort(w, 20, 20, gi$shift), T2 = cohort(w, 20, 20, gi$shift), T3 = cohort(w, 20, 20, gi$shift),
               H = cohort(w, gi$ratio * gi$n_ctrl, gi$n_ctrl, gi$shift))
    a <- sigcalib:::.score_heldout(w$genes, cs, "H"); nul <- matched_null(w$genes, cs, "H", B = B, seed = sd)
    q <- unname(quantile(nul, .95, na.rm = TRUE))
    out[[r]] <- c(auc = a, q95 = q, exceed = a > q, informative = q < 0.999, p_emp = (1 + sum(nul >= a, na.rm = TRUE)) / (sum(!is.na(nul)) + 1)) }
  M <- do.call(rbind, out); data.table(gi, rep = seq_len(REPS), M) }
t0 <- Sys.time(); raw <- rbindlist(mclapply(seq_len(nrow(grid)), run_cell, mc.cores = cores, mc.preschedule = FALSE)); cat("simulation", format(Sys.time() - t0), "\n")
fwrite(raw, file.path(OUT, "simulation_raw.csv.gz"))
cp <- function(x, n) { if (n == 0) return(c(NA, NA)); b <- binom.test(x, n)$conf.int; c(b[1], b[2]) }
s <- raw[, { e <- sum(exceed); inf <- sum(informative); ei <- sum(exceed & informative); c1 <- cp(e, .N); c2 <- cp(ei, .N)
  .(reps = .N, rate_exceed = e / .N, rate_exceed_lo = c1[1], rate_exceed_hi = c1[2], frac_informative = inf / .N,
    rate_exceed_and_informative = ei / .N, rate_ei_lo = c2[1], rate_ei_hi = c2[2], rate_p_le_0.05 = mean(p_emp <= 0.05), median_auc = median(auc), median_q95 = median(q95)) },
  by = .(scenario, shift, k, ratio, n_ctrl)]
fwrite(s, file.path(OUT, "simulation_summary.csv"))
print(s[scenario %in% c("null_random", "null_composition") & ratio == 1 & k == 4, .(scenario, shift, n_ctrl, rate_exceed = round(rate_exceed, 3), lo = round(rate_exceed_lo, 3), hi = round(rate_exceed_hi, 3), frac_inf = round(frac_informative, 2))])
print(s[grepl("signal", scenario) & ratio == 1 & k == 4 & shift == 1, .(scenario, n_ctrl, power = round(rate_exceed_and_informative, 3), frac_inf = round(frac_informative, 2), med_auc = round(median_auc, 3))])
cat("overall null_random FPR (exceed):", round(raw[scenario == "null_random", mean(exceed)], 4), " (exceed & informative):", round(raw[scenario == "null_random", mean(exceed & informative)], 4), "\n")
cat("null_random FPR by shift:\n"); print(raw[scenario == "null_random", .(fpr = round(mean(exceed), 4), n = .N), by = shift])
