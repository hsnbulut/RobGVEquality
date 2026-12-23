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
| `R/28_check_reproduction.R` | Compares a new run with the stored results, replication by replication |
| `R/24_tables_adj.R` | All tables and the figure, `results/summary_full.csv` |
| `R/03_new.R`, `R/core.R`, `R/archive_*.R` | Configurations, common functions, code of the earlier study |

The configurations `center` and shifts `M1`, `M2` are defined in the scripts but are outside the design of the paper. Their result files are not included here; limitation 3 of the paper quotes their highest rates.

Seeds are set per replication. Simulated reference tables are written to `cache/` on first use.

`../data/final_R2000_B1999` holds the results of the earlier 50-scenario study. `17_full.R` (family `arch`) and `24_tables_adj.R` read the scenario definitions from it.

## Check that the code reproduces the results

Every replication has its own seed, so single replications can be repeated without the others. The commands below repeat the first `GVR` replications of every configuration into a new folder and compare them with the stored results. Run them in the present folder. `GVB` and `GVNS` must stay at 199 permutations and 100 starting subsets, the values used in the paper.

```sh
export GVW="$PWD" GVNC=4 GVB=199 GVNS=100 GVR=25 GVOUT=rerun
for f in arch contam ell extra drift cover groups dim exact stress; do
  Rscript R/17_full.R $f
done
Rscript R/28_check_reproduction.R rerun
```

Without `GVR` the full study is repeated. `run_full.sh` does this in `results/full` and skips finished configurations, so use `GVOUT` for a new run.

The stored results were computed on macOS. The check above was made on 23 December 2026 on Linux (x86_64, R 4.3.3, robustbase 0.99-2) for all 204 configurations, 25 replications each:

- LRT and BMLRT p-values and the counts of distant rows: all equal.
- Permutation p-values: 5093 of 5100 (A-MCD) and 5092 of 5100 (P-MCD) equal. The differences are at most 0.01, except for one data set in `dim_p2_null_e0.0` (0.065 and 0.075).
- Gaussian Monte Carlo p-values: 4912 of 5100 (MC-A) and 4916 of 5100 (MC-P) equal. Nearly all differences are 0.0002, one reference draw out of 5000. For the same data set in `dim_p2_null_e0.0` they are 0.097 and 0.103.
- No decision at the 0.05 level changed.
- One configuration was repeated with all 2000 replications (`contam_pos_e0.2_M10`): all values equal.
- The pairwise comparisons (`23_pairs_adj.R`) and the real-data analyses (`22_realdata.R`, `26_realdata_pmcd.R`) gave the stored results.

Small differences between computers are possible because FastMCD compares determinants in floating-point arithmetic. Computing times (`25_timing_adj.R`) depend on the machine.

## Rebuild the tables

To rebuild all tables and the figure from the stored results, run this in the present folder:

```sh
export GVW="$PWD" GVM=/tmp/gv_output
mkdir -p "$GVM/tables" "$GVM/figures"
Rscript R/24_tables_adj.R
Rscript R/20_limit_table.R
```
