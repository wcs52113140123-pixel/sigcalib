# Study scripts

The [study repository](https://github.com/wcs52113140123-pixel/AAA-signature-audit-study) provides scoring (03, 04, 06), deconvolution (12a, 12), genetic analyses (20–28), Geneformer analysis (05) and sensitivity analyses. Its README lists the required inputs and the limits of reconstruction.

## Running the companion scripts

Install sigcalib from the current checkout and install data.table. Run the following R commands in a fresh copy of the study repository, with the [derived AAA data](https://doi.org/10.5281/zenodo.25148312) extracted so that `aaa_data/expression/loco_cohorts_prepared.rds` exists. Alternatively, stage the verified cohorts with the study repository's staging script.

```r
Sys.setenv(AAA_AUDIT_ROOT = getwd(), NCORES = "1")
source(system.file("audit_scripts", "36_package_reproduction.R", package = "sigcalib", mustWork = TRUE))
source(system.file("benchmark", "37_simulation_benchmark.R", package = "sigcalib", mustWork = TRUE))
```

The first script reads the signature tables in `meta/`, prepared cohorts and `results/audit_primary_loco.csv`. It compares AUCs, null quantiles and replication decisions. The second script simulates its own inputs. Both write under `processed/audit/secondary/` and replace their own output files on repeated runs. Use one worker on Windows. `SIM_REPS` defaults to 200. Lower values are suitable for testing only.
