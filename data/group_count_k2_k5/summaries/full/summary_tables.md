# K sensitivity — FULL
12 scenarios; 12000 replication records; R= 1000  B= 999  strict p < 0.05.
These are empirical rejection rates; no permutation exactness proof.
N_total=60*k varies with k; group 1 contamination and group 2 signal remain fixed.
Contaminated-null rates concern the original clean target, not the observed mixture null.

| k | Condition | MCD Reject/valid | Rate | Wilson 95% | Failed perms | Median sec/rep |
|---:|---|---:|---:|---|---:|---:|
| 2 | clean_null | 53/1000 | 0.0530 | [0.0407, 0.0687] | 0 | 18.42 |
| 3 | clean_null | 49/1000 | 0.0490 | [0.0373, 0.0642] | 0 | 27.14 |
| 4 | clean_null | 42/1000 | 0.0420 | [0.0312, 0.0563] | 0 | 36.63 |
| 5 | clean_null | 41/1000 | 0.0410 | [0.0304, 0.0551] | 0 | 45.32 |
| 2 | clean_power | 993/1000 | 0.9930 | [0.9856, 0.9966] | 0 | 18.32 |
| 3 | clean_power | 999/1000 | 0.9990 | [0.9944, 0.9998] | 0 | 29.87 |
| 4 | clean_power | 999/1000 | 0.9990 | [0.9944, 0.9998] | 0 | 36.32 |
| 5 | clean_power | 1000/1000 | 1.0000 | [0.9962, 1.0000] | 0 | 45.57 |
| 2 | contaminated_clean_target_null | 80/1000 | 0.0800 | [0.0647, 0.0985] | 0 | 18.30 |
| 3 | contaminated_clean_target_null | 78/1000 | 0.0780 | [0.0629, 0.0963] | 0 | 29.81 |
| 4 | contaminated_clean_target_null | 63/1000 | 0.0630 | [0.0495, 0.0798] | 0 | 36.55 |
| 5 | contaminated_clean_target_null | 60/1000 | 0.0600 | [0.0469, 0.0765] | 0 | 45.38 |
