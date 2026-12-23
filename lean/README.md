# Lean 4 verification

`GVExact.lean` and `GVAdjusted.lean` compile with Lean 4.36.0 and Mathlib v4.36.0 without `sorry`. `#print axioms` reports only `propext`, `Classical.choice` and `Quot.sound`.

Check: `lake env lean GVExact.lean` and `lake env lean GVAdjusted.lean` inside a project that has this Mathlib version.

| Lean statement | Paper | What it says |
|---|---|---|
| `algo_det_aff` (with `wscat_aff`, `maha_aff`, `run_aff`) | Lemma 1 | An iterative algorithm that sees the data only through labels, weighted scatter determinants and Mahalanobis distances selects the same labels on `Ax+b`; its scatter determinant is multiplied by `det(A)^2` |
| `mc_valid`, `exact_level` | Theorem 3 | Level at most `α` of the companion test, with ties and with failures coded as `+∞` |
| `card_rk_eq` | remark on Theorem 3 | Counting step for equality without ties |
| `simultaneous_level` | Theorem 4 | The probability that some pair has its true log ratio rejected is at most `α` |
| `det_add_outer` | Theorem 1, Step 1 | `det(W + c v vᵀ) = det W (1 + c vᵀ W⁻¹ v)` |
| `proj_idem`, `equal_fraction` | Theorem 1, Step 4 | `1 - s sᵀ` is idempotent for a unit vector `s`; `P (v I) P = v P` for idempotent `P` |
| `stat_pos` | Theorem 2, Step 5 | `log Σ w a - Σ w log a > 0` unless all `a` agree |

`screened_level` and `mmc_valid` in `GVExact.lean` are additional results that the paper does not use.

## Hypotheses and gaps
- **Not verified in Lean:** Theorems 1 and 2 as a whole. Consistency of the MCD, the linearization, the bounded number of miscounted rows and both central limit theorems are proved on paper only (Supplementary Part II).
- The algorithm is an abstract label-driven algorithm. The R and Fortran code and floating-point arithmetic are not verified.
- The scalar factor of a scatter matrix is an arbitrary function of its weight vector. The count of distant rows is covered because it can be encoded in the scale of the weights, which does not change the weighted mean.
- Weights must have non-zero sums, and the statistic must be measurable (hypotheses).
- `simultaneous_level` assumes no failed fits.
