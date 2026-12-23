# Simulation code for the count-adjusted MCD permutation test

R packages: robustbase, rrcov, MASS, parallel. Environment variables: `GVW` (absolute path of this folder), `GVM` (output folder with the subfolders `tables` and `figures`, used by `24_tables_adj.R`), `GVNC` (cores).

| File | Purpose |
|---|---|
| `../gv_perm_test.R` | User function `gv_perm_test()`: A-MCD, companion test, pairwise comparisons |
| `R/amcd.R` | Fast estimator used in the simulations |
| `R/17_full.R`, `run_full.sh`, `run_second.sh` | Full study; one file per configuration in `results/full` |
| `R/23_pairs_adj.R`, `R/25_timing_adj.R` | Pairwise comparisons, computing time |
| `R/22_realdata.R`, `R/26_realdata_pmcd.R` | Real data (4999 permutations with the user function; reported p-values with 19,999) |
| `R/27_recheck_p10.R` | Repetition of one configuration with 3000 new data sets |
| `R/18_limits.R`, `R/19_theory_check.R`, `R/20_limit_table.R` | Constants of the limit theorems and their check |
| `R/21_test_perm_function.R` | Tests of the user function |
| `R/24_tables_adj.R` | All tables and the figure, `results/summary_full.csv` |
| `R/03_new.R`, `R/core.R`, `R/archive_*.R` | Configurations, common functions, code of the earlier study |

The configurations `center` and shifts `M1`, `M2` are defined in the scripts but are outside the design of the paper. Their result files are not included here; limitation 3 of the paper quotes their highest rates.

Seeds are set per replication. Simulated reference tables are written to `cache/` on first use.

`../data/final_R2000_B1999` holds the results of the earlier 50-scenario study. `17_full.R` (family `arch`) and `24_tables_adj.R` read the scenario definitions from it.

To rebuild all tables and the figure from the stored results, run this in the present folder:

```sh
export GVW="$PWD" GVM=/tmp/gv_output
mkdir -p "$GVM/tables" "$GVM/figures"
Rscript R/24_tables_adj.R
```
