# Permutation test for equality of generalized variances with a count-adjusted MCD

Code and results for a robust test of H0: |Σ1| = ... = |Σk| by H. Bulut and Ü. Gürlen.

The test is a single-stage permutation test based on the reweighted minimum covariance determinant (MCD) estimator. The consistency factor of the MCD is computed for each group, and again in every permuted group, from the number of distant rows. The distant rows are only counted; no observation is deleted.

## Use the test

In R, with the [MVTests](https://github.com/hsnbulut/MVTests) package, version 2.4.0 or later:

```r
# install.packages("remotes"); remotes::install_github("hsnbulut/MVTests")
library(MVTests)
data(crabs, package = "MASS")
g <- paste0(crabs$sp, crabs$sex)
keep <- g %in% c("BM", "BF", "OM")
X <- as.matrix(crabs[keep, c("FL", "RW", "CL", "CW", "BD")])

fit <- RobPer_GVTest(X, g[keep], B = 4999, B.cut = 4999, alpha = 0.75,
                     companion = TRUE, seed = 20261223)
summary(fit)
```

Or with the single file `gv_perm_test.R` of this repository, which needs only the package robustbase:

```r
source("gv_perm_test.R")
fit <- gv_perm_test(X, g[keep], B = 4999, Bcut = 4999, gamma = 0.75,
                    companion = TRUE, seed = 20261223)
fit$p.value; fit$count; fit$distant; fit$pairs
```

Both give the same results for the same seed and settings. `alpha` in the package and `gamma` in the file are the MCD coverage, not the significance level. `companion = TRUE` adds a Monte Carlo version of the test and pairwise comparisons, which assume Gaussian data.

## Contents

| Path | Content |
|---|---|
| `gv_perm_test.R` | The test as a single R function |
| `simulations/` | Code, seeds and CSV files with the results of every replication for the current method, and scripts that check their reproducibility; its README has step-by-step instructions in Turkish and English |
| `code/`, `data/` | Earlier experiments with the usual, fixed consistency factor, described below |

# Earlier experiments with the usual factor

The sections below describe experiments made with the earlier version of the test. It is available as `RobPer_GVTest(..., adjust = FALSE)` in MVTests 2.4.0 and is the default in version 2.3.6 and earlier. The last three experiments are also given in one CSV file each in `simulations/results/additional/`.

## Original main simulation and crab example

- `data/final_R2000_B1999/`: original 50-scenario experiment, 2,000 Monte Carlo replications and 1,999 permutations per scenario. Existing files are preserved.
- `data/realdata_crabs_results.csv`: original and perturbed crab-data analyses (R package `MASS`). Existing file is preserved.
- `code/`: original run and analysis scripts, preserved.

## Second-revision experiments

- `data/coverage_sensitivity/full/`: 45 experiment cells, 90,000 replication records (2,000 per cell; 1,999 permutations). `summary_by_coverage.csv` contains selected descriptive means across heterogeneous scenarios.
- `data/additional_18_scenarios/full/`: 18 additional covariance-shape, unequal-group-size and row-shift scenarios, 36,000 replication records in total (2,000 per scenario; 1,999 permutations). `derived/` includes validated summaries.
- `data/group_count_k2_k5/results/full/`: 12 group-count configurations for k=2,3,4,5, each with 1,000 replications and 999 permutations. The accompanying `R/`, `manifest/` and `summaries/full/` directories contain recorded source scripts, manifests and numerical summaries.

**Key distinctions:** Under contaminated sampling, clean-target rejection is not ordinary Type-I error for the observed contaminated distribution. Coverage results for 0.60, 0.75 and 0.90 document a power–stability tradeoff, not an optimal tuning rule. The k-sensitivity experiment holds group size 60, so total n increases with k and does not identify the isolated effect of k. The mathematical Gaussian calibration theorem is for the ideal exact-global reweighted-MCD procedure and does not cover numerical optimization errors.

The main experiment, coverage study, additional study and group-count study use different designs; do not pool their replication records as if they came from one homogeneous experiment.

## Data integrity and use

`SHA256SUMS.txt` contains SHA-256 checksums for newly added reproducibility files; run `shasum -a 256 -c SHA256SUMS.txt` from the repository root on macOS. For details, see `REPRODUCIBILITY_REVISION2.md`.

Raw data behind the crab example are distributed by the R package `MASS`, not duplicated here:

```r
data(crabs, package = "MASS")
```
