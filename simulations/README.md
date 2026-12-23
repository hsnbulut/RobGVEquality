# Reproducing the results / Sonuçların yeniden üretilmesi

R code, seeds and replication-level results for "A Permutation Test for Equality of Generalized Variances with a Count-Adjusted MCD Estimator under Gaussian Models and Separated Rowwise Contamination" (H. Bulut, Ü. Gürlen).

## Türkçe: adım adım

1. R'yi açın ve gerekli paketleri bir kez kurun: `install.packages(c("robustbase", "rrcov", "MASS"))`
2. RStudio'da `Session > Set Working Directory > Choose Directory` ile bu dosyanın bulunduğu klasörü seçin.
3. Hızlı kontrol: `source("1_quick_check.R")`. Makaledeki 205 senaryonun her birinden rastgele 20 tekrarı yeniden hesaplar ve her p-değerini kayıtlı CSV ile karşılaştırır. Son tabloda `identical` ile `of` sütunları eşit olmalıdır.
4. Gerçek veriler: `source("3_real_data.R")`. İkili karşılaştırmalar: `source("4_pairwise.R")`.
5. Tablolar ve şekil, kayıtlı sonuçlardan: `source("5_tables.R")` ve `source("7_limit_tables.R")`. Çıktılar `tables_new` klasörüne yazılır.
6. Bütün simülasyonu baştan çalıştırmak için: `source("2_full_study.R")`. Durdurulup yeniden başlatılabilir; kaldığı yerden devam eder.
7. Bir veri setini CSV olarak görmek için: `source("6_make_data.R")` ve ardından `make_data("contam", "pos_e0.2_M10", 1:5)`.

Aynı kurulumda (macOS, Apple M2, R 4.6.1, robustbase 0.99.7) p-değerleri birebir aynı çıkar. Başka bir işletim sistemi, işlemci veya paket sürümünde tek tük küçük farklar görülebilir. Her tekrarın kendi tohumu (seed) vardır. Bu nedenle sonuç çekirdek sayısına bağlı değildir.

## English

| Script | What it does | Time |
|---|---|---|
| `1_quick_check.R` | reruns 20 random replications of each of the 205 configurations, compares each p-value with the stored one | 18 min |
| `2_full_study.R` | complete simulation study (303,000 replications), can be interrupted and restarted | roughly 12 to 20 hours |
| `3_real_data.R` | Section 4, compared with the stored results | 7 min |
| `4_pairwise.R` | pairwise comparisons, 12,000 replications, compared with the stored results | 1 to 2 min |
| `5_tables.R` | simulation tables and Figure 1 from the CSV files | 1 min |
| `6_make_data.R` | writes the simulated observations of chosen replications as CSV | seconds |
| `7_limit_tables.R` | tables of the limiting level and of the asymptotic efficiency | 1 min |
| `8_additional_experiments.R` | Supplementary Sections S3 to S5: stored counts, reruns of sampled replications | 8 min |
| `9_other_checks.R` | variance and drift check, repeated runs for the perturbed crab data, computing times | 4 min |

Times were measured with 6 cores of an Apple M2. Run all scripts with this folder as working directory. `R/gv_perm_test.R` is the function for users.

**Folders.** `results/`: p-values of every replication, one CSV file per part of the study. `reference_tables/`: simulated reference values. `R/`: functions and designs. All columns are explained in `DATA_DICTIONARY.csv`. Scripts write to `results_new/`, `reference_tables_new/`, `tables_new/` and `raw_data/` and never change the stored files.

**Seeds.** Replication *r* of a configuration calls `set.seed(seed0 + r)`, generates the data and then draws the FastMCD starts and permutations. Results therefore do not depend on the number of cores. The simulated observations themselves (201,550,000 numbers, about 3.6 GB as CSV) are not stored; `6_make_data.R` regenerates them exactly.

**Versions.** The stored results of Sections 3 and 4 were computed with R 4.6.1, robustbase 0.99.7, rrcov 1.7.7 and MASS 7.3.65 on macOS (Apple M2); Supplementary Sections S3 to S5 with R 4.5.2, robustbase 0.99.7 and rrcov 1.7.7 on Linux. 

**Check of reproducibility (23 December 2026).** In an empty folder and without stored reference tables, `1_quick_check.R` recomputed 4100 replications (20 per configuration). All p-values of all tests were identical to the stored ones (differences below 1e-15). The real data analyses and all 12,000 pairwise replications were also identical. For Supplementary Sections S3 to S5, computed originally on Linux with another R version, 75 replications were rerun on macOS: all test statistics agreed (relative rounding differences only), and 72 of 75 permutation p-values were identical; the other three differed by 0.0005, that is, one of 1999 permutations was counted differently.

The same scripts were also run from a clean copy of this repository on Linux (x86_64, R 4.3.3, robustbase 0.99-2), a different system from the one that produced the stored results. The table shows `1_quick_check.R`, 4100 replications:

| Result | Identical | Largest difference |
|---|---|---|
| LRT and BMLRT p-values, counts of distant rows | 4100 of 4100 | none beyond rounding |
| P-MCD p-values | 4094 of 4100 | 0.005 |
| A-MCD p-values | 4091 of 4100 | 0.005 |
| MC-P p-values | 3951 of 4100 | 0.0002 |
| MC-A p-values | 3953 of 4100 | 0.0002 |

No decision at level 0.05 changed. The real data analyses and all pairwise replications were identical. An earlier run with the first 25 replications of 204 configurations gave 5093 of 5100 identical p-values for A-MCD and 5092 of 5100 for P-MCD. There one data set differed more (0.065 for A-MCD, 0.075 for P-MCD, 0.097 for MC-A and 0.103 for MC-P), the other permutation p-values by at most 0.01, and again no decision changed. Such isolated differences can occur on another operating system or processor, because FastMCD may end in a different local solution after rounding.

On Windows R uses one core here, so the quick check and the full study take several times longer.
