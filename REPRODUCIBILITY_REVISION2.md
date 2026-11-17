# Second-revision reproducibility extension (17 November 2026)

This extension supplements the existing 50-scenario main archive without replacing it.

## Added full-run results

- `data/coverage_sensitivity/full/`: 45 coverage-by-scenario cells, 2,000 replications and 1,999 permutations per cell, 90,000 records total. The separate `summary_by_coverage.csv` records scenario-averaged descriptive rates and is not a substitute for the raw CSVs.
- `data/additional_18_scenarios/full/`: 18 additional covariance-shape/sample-size/rowwise-shift configurations, 2,000 replications and 1,999 permutations per scenario, 36,000 records total. Derived audit summaries are in `derived/`.
- `data/group_count_k2_k5/results/full/`: 12 full-run configurations for k=2,3,4,5, each 1,000 replications and 999 permutations, 12,000 records total. Corresponding original run manifests, source R scripts and summary outputs are preserved under `data/group_count_k2_k5/`. Smoke/pilot outputs are excluded.

## Scope and caveats

Clean Gaussian null rejection, clean-alternative power and rejection relative to an underlying uncontaminated target under rowwise contamination are different quantities. The latter is not ordinary Type-I error of the observed contaminated distribution. Coverage effects are evaluated for gamma=0.60/0.75/0.90. In the group-count experiment, group size stays 60 and hence total n increases with k; this is not a pure fixed-total-n k experiment. The Gaussian theorem applies to the ideal exact-global reweighted MCD, not automatically to finite numerical optimization.

The main manuscript's numerical results have not been edited. `SHA256SUMS.txt` contains source-file integrity digests for this extension.

## Sources

Full-run CSVs were copied without numerical modification from the approved first-revision reproducibility archive and the completed TRUBA group-count archive. For provenance, preserve the original source archives alongside project records. The new package excludes smoke/pilot and transient cluster index files.
