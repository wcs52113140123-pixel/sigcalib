# sigcalib

Null-calibrated benchmarking and quality control of transcriptomic gene signatures (R package, version 0.2.0).

**Status:** public release v0.2.0. A Zenodo DOI will be added after the tagged release is archived.

## What the package does

| Function | Purpose |
|---|---|
| `prepare_cohort()` | rank percentiles, expression deciles and per-gene SMD for one cohort |
| `signed_score()`, `auc_mw()`, `learn_directions()` | rank-based signed score; Mann-Whitney AUC; directions learned on training cohorts only |
| `matched_null()` | AUCs of random gene sets matched on size and expression decile |
| `loco_audit()` | leave-one-cohort-out audit of one signature vs its matched null (optionally returns the null) |
| `cohort_informativeness()`, `informativeness_curve()` | can a cohort distinguish any signature from random gene sets? |
| `empirical_p()`, `combine_p()`, `replication_calls()` | per-cohort empirical p, Fisher/Stouffer combination, BH across signatures |
| `null_replication_count()` | number of signatures expected to pass a replication rule by chance (replicate-corpus null) |
| `simulate_cohorts()`, `simulate_operating_characteristics()` | false-positive rate and power of the decision for planned designs |
| `composition_baseline()` | unfitted single cell-fraction AUC (e.g. low SMC fraction) |
| `harmonize_symbols()`, `qc_symbol_split()`, `qc_sex_concordance()`, `qc_marker_sanity()` | data-integrity checks |

## What the package does **not** do

The genetic-anchoring components of the accompanying study (MAGMA, coloc, catalogue tiering), the single-cell
atlas construction, deconvolution (NNLS, BayesPrism) and the Geneformer analysis are **not** implemented here. The
scripts used for those steps are listed in `inst/audit_scripts/README.md` and are deposited with the analysis
workflow, not with this package.

## Installation

```r
# from GitHub
# install.packages("remotes")
remotes::install_github("wcs52113140123-pixel/sigcalib")
# optional, for symbol harmonisation
BiocManager::install(c("org.Hs.eg.db", "AnnotationDbi"))
```

## Minimal example

```r
library(sigcalib)
sm <- simulate_cohorts(n_case = 20, n_ctrl = 20, k = 4, delta = 1, shift = 1, G = 500)
a  <- loco_audit(sm$signal, sm$cohorts, B = 200, return_null = TRUE)
replication_calls(list(my_signature = a))
```

See `vignette("sigcalib")`.

## Reproduction of the study's audit

Version 0.1.0 functions are unchanged in 0.2.0 except that `loco_audit()` gained `return_null = FALSE` (default
output identical). Phase-2 check (`inst/audit_scripts/36_k13_package_reproduction.R`): all 104 signatures x 6
cohorts (622 evaluable held-out evaluations) reproduce the audit engine's LOCO AUCs with max |difference| 5.6e-16;
replication decisions are identical (17/17) even though null draws differ (different seeding). Matched-null q95
differs between implementations by a median 0.002 (max 0.016) because of RNG seeding.

## Simulation benchmark

`inst/benchmark/37_k14_simulation_benchmark.R` reproduces the operating-characteristics grid (n per group 3-50,
case:control 1:1 and 3:1, signature size 2-20, composition shift 0-2, specific effect 0-1 SD; 200 replicates per
cell). Results: `k14_simulation_summary.csv` in the study's analysis outputs.

## Tests

`testthat` suite in `tests/testthat` (unit tests for scoring/AUC, calibration of the decision on simulated null
signatures, power on simulated signal, invariance of `loco_audit()` to `return_null`).

## Licence

MIT (see `LICENSE`).
