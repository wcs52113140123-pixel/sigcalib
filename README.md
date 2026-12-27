# sigcalib

Null-calibrated benchmarking and quality control of transcriptomic gene signatures in R.

[Archived software](https://doi.org/10.5281/zenodo.25148308) · [Study scripts and verification data](https://github.com/wcs52113140123-pixel/AAA-signature-audit-study) · [Derived AAA data](https://doi.org/10.5281/zenodo.25148312)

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

The companion [study repository](https://github.com/wcs52113140123-pixel/AAA-signature-audit-study) contains the genetics, single-cell, deconvolution and Geneformer analyses. See the [study script guide](inst/audit_scripts/README.md) for scope and input requirements.

For the study implementation, use the [archived package](https://doi.org/10.5281/zenodo.25148308) or its [matching source snapshot](https://github.com/wcs52113140123-pixel/sigcalib/tree/33dd00178f6c254df4f28d4121fb1784593389ac). Both include the portable companion scripts. The original release tag predates those path updates. The [study verification instructions](https://github.com/wcs52113140123-pixel/AAA-signature-audit-study#verify-the-study-in-a-temporary-working-directory) cover the deposited AAA and IPF results.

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

## Reproduction of the study audit

Across 104 signatures and six cohorts, the package and the study engine produced 622 evaluable AUCs with a maximum absolute difference of 5.6 × 10⁻¹⁶. Both identified the same 17 signatures under the lenient rule. The random number seeds differ between implementations, so their null quantiles can differ.

See the [study script guide](inst/audit_scripts/README.md) for the comparison. The companion scripts in this checkout use portable paths. The archived software DOI identifies the release used in the study. The R functions are unchanged. The two companion scripts and their documentation have been updated since the original GitHub release to use portable paths and descriptive filenames.

## Simulation benchmark

The [simulation script](inst/benchmark/37_simulation_benchmark.R) evaluates 960 combinations of sample size, case-to-control ratio, signature size, composition shift and effect size, with 200 replicates per combination by default. The study benchmark generates its own cohorts and uses prepare_cohort, .score_heldout and matched_null with 200 null sets per replicate. Table S4 reports exact binomial intervals within design cells. The plotting script computes Wilson intervals for pooled proportions in Figure 2a and c. The study repository provides scripts/check_simulation.py to verify these results from the archived data.

## Tests

`testthat` suite in `tests/testthat` (unit tests for scoring/AUC, calibration of the decision on simulated null
signatures, power on simulated signal, invariance of `loco_audit()` to `return_null`).

## Licence

MIT (see `LICENSE`).
