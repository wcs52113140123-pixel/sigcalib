# 36_package_reproduction.R - Reproduce held-out AUCs for the six primary cohorts.
# Compare sigcalib against the published audit results. Cohorts are rebuilt with
# sigcalib::prepare_cohort() from the same harmonised matrices. Also compares package matched-null q95 (package
# seeding: set.seed(seed) per held-out cohort) with engine q95 and the replication decisions they imply.
suppressPackageStartupMessages({ library(data.table); library(parallel) })
D <- Sys.getenv("AAA_AUDIT_ROOT", ".")
.libPaths(c(file.path(D, "Rlib_sigcalib"), .libPaths()))
library(sigcalib)
cores <- as.integer(Sys.getenv("NCORES", "1"))
stopifnot(is.finite(cores), cores >= 1L)
if (.Platform$OS.type == "windows") cores <- 1L
OUT <- file.path(D, "processed", "audit", "secondary")
input <- file.path(OUT, "cohorts_primary_publication.rds")
if (!file.exists(input)) input <- file.path(D, "aaa_data", "expression", "loco_cohorts_prepared.rds")
coh <- readRDS(input)
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
pc <- lapply(coh, function(c) prepare_cohort(c$X, c$y))
stopifnot(all(sapply(names(pc), function(k) identical(rownames(pc[[k]]$R), rownames(coh[[k]]$R)))))
sa <- fread(file.path(D, "meta/signature_atlas_full.csv"))[eligible == "yes"]
gl <- fread(file.path(D, "meta/signature_genes_long.csv"))[stage == "final" & hgnc_symbol != "" & hgnc_mapping != "ambiguous_alias"]
sigs <- lapply(split(gl, gl$pmid), function(d) unique(d$hgnc_symbol)); sigs <- sigs[names(sigs) %in% as.character(sa$pmid)]
disc_of <- function(pm) { r <- sa[pmid == as.integer(pm)]; unique(regmatches(r$training_datasets, gregexpr("GSE[0-9]+", r$training_datasets))[[1]]) }
eng <- fread(file.path(D, "results", "audit_primary_loco.csv"))
t0 <- Sys.time()
pk <- rbindlist(mclapply(names(sigs), function(pm) { r <- loco_audit(sigs[[pm]], pc, discovery = disc_of(pm), B = 1000, seed = as.integer(pm) %% 100000L)
  if (is.null(r)) NULL else data.table(sig_id = as.integer(pm), r) }, mc.cores = cores, mc.preschedule = FALSE))
cat("package run", format(Sys.time() - t0), "\n")
m <- merge(eng[, .(sig_id, heldout, auc_engine = auc, q95_engine = null_q95, ext_engine = external)], pk[, .(sig_id, heldout, auc_pkg = auc, q95_pkg = null_q95, external)], by = c("sig_id", "heldout"), all = TRUE)
m[, d_auc := abs(auc_engine - auc_pkg)]
fwrite(m, file.path(OUT, "package_vs_engine_loco.csv"))
cat("signatures:", uniqueN(m$sig_id), " evaluations (engine non-NA):", sum(!is.na(m$auc_engine)), " (package):", sum(!is.na(m$auc_pkg)),
    " both:", sum(!is.na(m$auc_engine) & !is.na(m$auc_pkg)), "\n")
cat("max |AUC_engine - AUC_package| =", format(max(m$d_auc, na.rm = TRUE), digits = 3), "; n with diff > 1e-12:", sum(m$d_auc > 1e-12, na.rm = TRUE), "\n")
cat("evaluations present in only one implementation:", sum(xor(is.na(m$auc_engine), is.na(m$auc_pkg))), "\n")
cat("external flag disagreements:", sum(m$ext_engine != m$external, na.rm = TRUE), "\n")
inf <- c("GSE57691", "GSE232911"); x <- m[heldout %in% inf & ext_engine == TRUE & !is.na(auc_engine)]
cat("q95 (engine vs package RNG): median |diff|", round(median(abs(x$q95_engine - x$q95_pkg)), 4), " max", round(max(abs(x$q95_engine - x$q95_pkg)), 4), "\n")
ps <- x[, .(n = .N, ex_e = sum(auc_engine > q95_engine), ex_p = sum(auc_pkg > q95_pkg)), by = sig_id][, .(rep_e = ex_e >= ceiling(n / 2), rep_p = ex_p >= ceiling(n / 2), sig_id)]
cat("replicating (lenient): engine", sum(ps$rep_e), " package", sum(ps$rep_p), " both", sum(ps$rep_e & ps$rep_p), " discordant:", paste(ps[rep_e != rep_p, sig_id], collapse = ","), "\n")
fwrite(ps, file.path(OUT, "package_vs_engine_replication_decision.csv"))
