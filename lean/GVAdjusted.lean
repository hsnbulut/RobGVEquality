/-
  Additional finite-sample facts used for the count-adjusted MCD permutation test
  (deterministic steps in the proofs of the limit theorems).  Lean 4.36.0 / Mathlib v4.36.0.
-/
import Mathlib

open Matrix
open scoped BigOperators

namespace GVAdjusted

/-- Matrix determinant lemma, as used in the separation step. -/
theorem det_add_outer {m : Type*} [Fintype m] [DecidableEq m] (W : Matrix m m ℝ)
    (hW : IsUnit W.det) (c : ℝ) (v : m → ℝ) :
    (W + c • vecMulVec v v).det = W.det * (1 + c * (v ⬝ᵥ (W⁻¹ *ᵥ v))) := by
  have e : W + c • vecMulVec v v
      = W * (1 + replicateCol Unit (W⁻¹ *ᵥ (c • v)) * replicateRow Unit v) := by
    have hh : replicateCol Unit (W⁻¹ *ᵥ (c • v)) * replicateRow Unit v
        = W⁻¹ * (c • vecMulVec v v) := by
      rw [← vecMulVec_eq Unit, ← mul_vecMulVec, smul_vecMulVec]
    rw [hh, Matrix.mul_add, Matrix.mul_one, ← Matrix.mul_assoc, Matrix.mul_nonsing_inv _ hW,
      Matrix.one_mul]
  rw [e, det_mul, det_one_add_replicateCol_mul_replicateRow, mulVec_smul, dotProduct_smul,
    smul_eq_mul]

/-- Weighted log-mean minus mean-log is positive unless all scales agree. -/
theorem stat_pos {k : ℕ} (w a : Fin k → ℝ) (hw : ∀ i, 0 < w i) (h1 : ∑ i, w i = 1)
    (ha : ∀ i, 0 < a i) (hne : ∃ i j, a i ≠ a j) :
    0 < Real.log (∑ i, w i * a i) - ∑ i, w i * Real.log (a i) := by
  obtain ⟨i, j, hij⟩ := hne
  have := strictConcaveOn_log_Ioi.lt_map_sum (t := Finset.univ) (w := w) (p := a)
    (fun i _ => hw i) h1 (fun i _ => ha i) ⟨i, Finset.mem_univ i, j, Finset.mem_univ j, hij⟩
  simpa [smul_eq_mul, sub_pos] using this

/-- With equal contamination fractions the observed and reference quadratic forms agree. -/
theorem equal_fraction {m : Type*} [Fintype m] [DecidableEq m] (P : Matrix m m ℝ)
    (hP : P * P = P) (v : ℝ) : P * (diagonal fun _ => v) * P = v • P := by
  rw [← smul_one_eq_diagonal, Matrix.mul_smul, Matrix.smul_mul, Matrix.mul_one, hP]

/-- The matrix `1 - s sᵀ` is idempotent when `s` has unit length. -/
theorem proj_idem {m : Type*} [Fintype m] [DecidableEq m] (s : m → ℝ) (hs : s ⬝ᵥ s = 1) :
    (1 - vecMulVec s s) * (1 - vecMulVec s s) = 1 - vecMulVec s s := by
  have : vecMulVec s s * vecMulVec s s = vecMulVec s s := by
    rw [vecMulVec_mul_vecMulVec, hs]; simp
  rw [Matrix.sub_mul, Matrix.mul_sub, Matrix.mul_sub, this]; simp

end GVAdjusted
#print axioms GVAdjusted.det_add_outer
#print axioms GVAdjusted.stat_pos
#print axioms GVAdjusted.equal_fraction
#print axioms GVAdjusted.proj_idem
