# MCD-Based Permutation Calibration for Generalized Variance Equality

**Manuscript:** Bulut, H.; Gürlen, Ü. *MCD-Based Permutation Calibration for Generalized Variance Equality: Gaussian Models and Rowwise Contamination.* Manuscript mathematics-4629376, under revision for *Mathematics* (2026).

This public repository provides the results and reproducibility files for the MCD-based generalized-variance equality procedure. The implementation is supplied in the separate [MVTests](https://github.com/hsnbulut/MVTests) repository (`RobPer_GVTest`).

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

### Install and call the test

```r
# Install MVTests from GitHub using your usual package-management method.
library(MVTests)
fit <- RobPer_GVTest(x = X, group = group, B = 1999, alpha = 0.75, seed = 123)
fit$statistic
fit$p.value
```

The `alpha` argument is MCD coverage rather than test significance level. Theoretical assumptions, finite-sample limitations and failure handling are detailed in the manuscript.
