/-
  Finite-sample theory for "Exact Monte Carlo calibration of MCD-based tests for
  equality of generalized variances".  Lean 4.36.0 / Mathlib v4.36.0.
-/
import Mathlib

open Matrix MeasureTheory
open scoped BigOperators ENNReal

noncomputable section
namespace GVExact

/-! ## Part A. Affine equivariance of label-driven scatter algorithms (FastMCD) -/
section Equivariance
variable {ι m : Type*} [Fintype ι] [Fintype m] [DecidableEq m]

/-- affine image of a data set (rows are observations) -/
def aff (A : Matrix m m ℝ) (b : m → ℝ) (x : ι → m → ℝ) : ι → m → ℝ := fun j => A *ᵥ x j + b

/-- weighted mean -/
def wmean (w : ι → ℝ) (x : ι → m → ℝ) : m → ℝ := (∑ j, w j)⁻¹ • ∑ j, w j • x j

/-- weighted scatter; the divisor `c w` depends on the labels only -/
def wscat (c : (ι → ℝ) → ℝ) (w : ι → ℝ) (x : ι → m → ℝ) : Matrix m m ℝ :=
  c w • ∑ j, w j • vecMulVec (x j - wmean w x) (x j - wmean w x)

/-- squared Mahalanobis distance of row `j` from the fit with weights `w` -/
def maha (c : (ι → ℝ) → ℝ) (w : ι → ℝ) (x : ι → m → ℝ) (j : ι) : ℝ :=
  (x j - wmean w x) ⬝ᵥ ((wscat c w x)⁻¹ *ᵥ (x j - wmean w x))

omit [DecidableEq m] in
lemma wmean_aff (A : Matrix m m ℝ) (b : m → ℝ) (w : ι → ℝ) (x : ι → m → ℝ)
    (hw : ∑ j, w j ≠ 0) : wmean w (aff A b x) = A *ᵥ wmean w x + b := by
  unfold wmean aff
  simp only [smul_add, Finset.sum_add_distrib, ← Finset.sum_smul]
  rw [smul_smul, inv_mul_cancel₀ hw, one_smul, mulVec_smul, mulVec_sum]
  simp only [mulVec_smul]

omit [DecidableEq m] in
lemma resid_aff (A : Matrix m m ℝ) (b : m → ℝ) (w : ι → ℝ) (x : ι → m → ℝ)
    (hw : ∑ j, w j ≠ 0) (j : ι) :
    aff A b x j - wmean w (aff A b x) = A *ᵥ (x j - wmean w x) := by
  rw [wmean_aff A b w x hw, mulVec_sub]; simp [aff]

omit [DecidableEq m] in
lemma wscat_aff (c : (ι → ℝ) → ℝ) (A : Matrix m m ℝ) (b : m → ℝ) (w : ι → ℝ)
    (x : ι → m → ℝ) (hw : ∑ j, w j ≠ 0) :
    wscat c w (aff A b x) = A * wscat c w x * Aᵀ := by
  unfold wscat
  simp only [resid_aff A b w x hw]
  rw [Matrix.mul_smul, Matrix.smul_mul, Matrix.mul_sum, Matrix.sum_mul]
  congr 1
  refine Finset.sum_congr rfl fun j _ => ?_
  rw [Matrix.mul_smul, Matrix.smul_mul, mul_vecMulVec, vecMulVec_mul, vecMul_transpose]

lemma det_wscat_aff (c : (ι → ℝ) → ℝ) (A : Matrix m m ℝ) (b : m → ℝ) (w : ι → ℝ)
    (x : ι → m → ℝ) (hw : ∑ j, w j ≠ 0) :
    (wscat c w (aff A b x)).det = A.det ^ 2 * (wscat c w x).det := by
  rw [wscat_aff c A b w x hw, det_mul, det_mul, det_transpose]; ring

lemma maha_aff (c : (ι → ℝ) → ℝ) (A : Matrix m m ℝ) (hA : A.det ≠ 0) (b : m → ℝ)
    (w : ι → ℝ) (x : ι → m → ℝ) (hw : ∑ j, w j ≠ 0) (j : ι) :
    maha c w (aff A b x) j = maha c w x j := by
  have hu : IsUnit A.det := isUnit_iff_ne_zero.mpr hA
  have hut : IsUnit Aᵀ.det := by rwa [det_transpose]
  unfold maha
  rw [resid_aff A b w x hw, wscat_aff c A b w x hw, Matrix.mul_inv_rev, Matrix.mul_inv_rev]
  set u := x j - wmean w x
  have h1 : (Aᵀ⁻¹ * ((wscat c w x)⁻¹ * A⁻¹)) *ᵥ (A *ᵥ u) = Aᵀ⁻¹ *ᵥ ((wscat c w x)⁻¹ *ᵥ u) := by
    rw [mulVec_mulVec, mulVec_mulVec, Matrix.mul_assoc, Matrix.mul_assoc, nonsing_inv_mul A hu,
      Matrix.mul_one]
  rw [h1, ← vecMul_transpose, dotProduct_mulVec, vecMul_vecMul, mul_nonsing_inv _ hut, vecMul_one]

/-- What a label-driven algorithm may look at: the current candidate label weights, all their
Mahalanobis distances, all comparisons between candidate determinants, and which are zero. -/
structure View (ι : Type*) (r : ℕ) where
  W : Fin r → ι → ℝ
  dist : Fin r → ι → ℝ
  le : Fin r → Fin r → Prop
  zero : Fin r → Prop

def view (c : (ι → ℝ) → ℝ) {r : ℕ} (W : Fin r → ι → ℝ) (x : ι → m → ℝ) : View ι r where
  W := W
  dist := fun s j => maha c (W s) x j
  le := fun s t => (wscat c (W s) x).det ≤ (wscat c (W t) x).det
  zero := fun s => (wscat c (W s) x).det = 0

/-- `T` steps of a label-driven algorithm with internal randomness `υ` (random starts,
C-steps, "keep the best", final reweighting are all of this form). -/
def run (c : (ι → ℝ) → ℝ) {r : ℕ} {Υ : Type*} (step : ℕ → Υ → View ι r → Fin r → ι → ℝ)
    (start : Υ → Fin r → ι → ℝ) (υ : Υ) (x : ι → m → ℝ) : ℕ → Fin r → ι → ℝ
  | 0 => start υ
  | t + 1 => step t υ (view c (run c step start υ x t) x)

lemma view_aff (c : (ι → ℝ) → ℝ) {r : ℕ} (W : Fin r → ι → ℝ) (hW : ∀ s, ∑ j, W s j ≠ 0)
    (A : Matrix m m ℝ) (hA : A.det ≠ 0) (b : m → ℝ) (x : ι → m → ℝ) :
    view c W (aff A b x) = view c W x := by
  have hp : 0 < A.det ^ 2 := by positivity
  have h1 : ∀ s j, maha c (W s) (aff A b x) j = maha c (W s) x j :=
    fun s j => maha_aff c A hA b (W s) x (hW s) j
  have h2 : ∀ s, (wscat c (W s) (aff A b x)).det = A.det ^ 2 * (wscat c (W s) x).det :=
    fun s => det_wscat_aff c A b _ x (hW s)
  have h3 : ∀ u v : ℝ, (A.det ^ 2 * u ≤ A.det ^ 2 * v) = (u ≤ v) :=
    fun u v => propext ⟨fun h => le_of_mul_le_mul_left h hp, fun h => mul_le_mul_of_nonneg_left h hp.le⟩
  have h4 : ∀ u : ℝ, (A.det ^ 2 * u = 0) = (u = 0) :=
    fun u => propext ⟨fun h => (mul_eq_zero.mp h).resolve_left hp.ne', fun h => by rw [h, mul_zero]⟩
  simp only [view, h1, h2, h3, h4]

/-- **Selected labels are affine invariant**, for the same internal randomness. -/
theorem run_aff (c : (ι → ℝ) → ℝ) {r : ℕ} {Υ : Type*}
    (step : ℕ → Υ → View ι r → Fin r → ι → ℝ) (start : Υ → Fin r → ι → ℝ)
    (h0 : ∀ υ s, ∑ j, start υ s j ≠ 0) (h1 : ∀ t υ V s, ∑ j, step t υ V s j ≠ 0)
    (A : Matrix m m ℝ) (hA : A.det ≠ 0) (b : m → ℝ) (υ : Υ) (x : ι → m → ℝ) (t : ℕ) :
    run c step start υ (aff A b x) t = run c step start υ x t := by
  induction t with
  | zero => rfl
  | succ t ih =>
    have hW : ∀ s, ∑ j, run c step start υ x t s j ≠ 0 := by
      cases t with
      | zero => exact h0 υ
      | succ t => exact fun s => h1 t υ _ s
    simp only [run]
    rw [ih, view_aff c _ hW A hA b x]

/-- **Theorem A.** The determinant of the scatter returned by any label-driven algorithm is
multiplied by `det A ^ 2` under `x ↦ A x + b`. No optimality of the algorithm is used. -/
theorem algo_det_aff (c : (ι → ℝ) → ℝ) {r : ℕ} {Υ : Type*}
    (step : ℕ → Υ → View ι r → Fin r → ι → ℝ) (start : Υ → Fin r → ι → ℝ)
    (h0 : ∀ υ s, ∑ j, start υ s j ≠ 0) (h1 : ∀ t υ V s, ∑ j, step t υ V s j ≠ 0)
    (A : Matrix m m ℝ) (hA : A.det ≠ 0) (b : m → ℝ) (υ : Υ) (x : ι → m → ℝ) (t : ℕ) (s : Fin r) :
    (wscat c (run c step start υ (aff A b x) t s) (aff A b x)).det
      = A.det ^ 2 * (wscat c (run c step start υ x t s) x).det := by
  rw [run_aff c step start h0 h1 A hA b υ x t]
  apply det_wscat_aff
  cases t with
  | zero => exact h0 υ s
  | succ t => exact h1 t υ _ s

end Equivariance

/-! ## Part B. The Monte Carlo rank argument -/
section Rank
variable {E : Type*} [LinearOrder E]

/-- number of entries at least as large as entry `i` (entry `i` included): `1 + #{b : T_b ≥ T_i}` -/
def rk {n : ℕ} (t : Fin n → E) (i : Fin n) : ℕ := (Finset.univ.filter fun b => t i ≤ t b).card

/-- at most `r` entries have upper rank `≤ r`, with ties handled conservatively -/
lemma card_rk_le {n : ℕ} (t : Fin n → E) (r : ℕ) :
    (Finset.univ.filter fun i => rk t i ≤ r).card ≤ r := by
  classical
  by_cases hne : (Finset.univ.filter fun i => rk t i ≤ r).Nonempty
  · obtain ⟨i, hi, hmin⟩ := Finset.exists_min_image _ t hne
    have hi' : rk t i ≤ r := (Finset.mem_filter.mp hi).2
    refine le_trans (Finset.card_le_card ?_) hi'
    intro j hj
    exact Finset.mem_filter.mpr ⟨Finset.mem_univ _, hmin j hj⟩
  · rw [Finset.not_nonempty_iff_eq_empty.mp hne]; simp

/-- Monte Carlo p-value with the plus-one correction: `(1 + #{b ≥ 1 : T_b ≥ T_0}) / (B+1)` -/
def pval {B : ℕ} (t : Fin (B + 1) → E) : ℝ := (rk t 0 : ℝ) / (B + 1)

lemma rk_perm {n : ℕ} (t : Fin n → E) (σ : Equiv.Perm (Fin n)) (i : Fin n) :
    rk (fun b => t (σ b)) i = rk t (σ i) := by
  unfold rk
  refine Finset.card_bij (fun b _ => σ b) ?_ ?_ ?_
  · intro b hb; simpa using hb
  · intro a _ b _ h; exact σ.injective h
  · intro b hb; exact ⟨σ.symm b, by simpa using hb, by simp⟩
end Rank

section Exchangeable
variable {Z : Type*} [MeasurableSpace Z] (ν : Measure Z) [IsProbabilityMeasure ν]

/-- **Theorem B (validity).** Let `ω 0, …, ω B` be iid from an arbitrary law `ν` and `T_b = g (ω b)`.
Then the Monte Carlo p-value satisfies `P(p ≤ α) ≤ α`. Ties and `±∞` values are allowed. -/
theorem mc_valid {B : ℕ} (g : Z → EReal) (hg : Measurable g) {α : ℝ} (hα : 0 ≤ α) :
    (Measure.pi fun _ : Fin (B + 1) => ν).real {ω | pval (fun b => g (ω b)) ≤ α} ≤ α := by
  classical
  set P := Measure.pi fun _ : Fin (B + 1) => ν
  set r := ⌊α * (B + 1)⌋₊
  have hB : (0 : ℝ) < B + 1 := by positivity
  let S : Fin (B + 1) → Set (Fin (B + 1) → Z) := fun i => {ω | rk (fun b => g (ω b)) i ≤ r}
  have hS : ∀ i, MeasurableSet (S i) := by
    intro i
    have hm : Measurable fun ω : Fin (B + 1) → Z => rk (fun b => g (ω b)) i := by
      unfold rk
      simp only [Finset.card_filter]
      refine Finset.measurable_sum _ fun b _ => ?_
      exact Measurable.ite (measurableSet_le (hg.comp (measurable_pi_apply i))
        (hg.comp (measurable_pi_apply b))) measurable_const measurable_const
    exact hm (Set.finite_Iic r).measurableSet
  have hset : {ω : Fin (B + 1) → Z | pval (fun b => g (ω b)) ≤ α} = S 0 := by
    ext ω
    simp only [pval, S, Set.mem_ofPred_eq, div_le_iff₀ hB]
    exact (Nat.le_floor_iff (by positivity)).symm
  have heq : ∀ i, P.real (S i) = P.real (S 0) := by
    intro i
    have hmp := measurePreserving_piCongrLeft (fun _ : Fin (B + 1) => ν) (Equiv.swap 0 i)
    have hpre : (MeasurableEquiv.piCongrLeft (fun _ => Z) (Equiv.swap 0 i)) ⁻¹' (S i) = S 0 := by
      ext ω
      have hfun : (fun b => g ((MeasurableEquiv.piCongrLeft (fun _ => Z) (Equiv.swap 0 i)) ω b))
          = fun b => (fun a => g (ω a)) ((Equiv.swap 0 i) b) := by
        funext b
        have := MeasurableEquiv.piCongrLeft_apply_apply (β := fun _ => Z) (Equiv.swap 0 i) ω
          ((Equiv.swap 0 i) b)
        simp only [Equiv.swap_apply_self] at this
        rw [this]
      simp only [S, Set.mem_preimage, Set.mem_ofPred_eq]
      rw [hfun, rk_perm (fun a => g (ω a)) (Equiv.swap 0 i) i, Equiv.swap_apply_right]
    have := hmp.measureReal_preimage (hS i).nullMeasurableSet
    rw [← this]; exact congrArg P.real hpre
  have hsum : ∑ i, P.real (S i) ≤ r := by
    have h1 : ∀ i, P.real (S i) = ∫ ω, (S i).indicator (fun _ => (1 : ℝ)) ω ∂P := by
      intro i; rw [integral_indicator (hS i)]; simp [Measure.real]
    simp only [h1]
    rw [← integral_finsetSum _ fun i _ => (integrable_const (1 : ℝ)).indicator (hS i)]
    calc ∫ ω, ∑ i, (S i).indicator (fun _ => (1 : ℝ)) ω ∂P ≤ ∫ _ω, (r : ℝ) ∂P := by
          refine integral_mono (integrable_finsetSum _ fun i _ =>
            (integrable_const (1 : ℝ)).indicator (hS i)) (integrable_const _) fun ω => ?_
          have : ∑ i, (S i).indicator (fun _ => (1 : ℝ)) ω
              = ((Finset.univ.filter fun i => rk (fun b => g (ω b)) i ≤ r).card : ℝ) := by
            simp [S, Set.indicator_apply, Finset.sum_boole]
          simp only [this]
          exact_mod_cast card_rk_le _ r
      _ = r := by simp
  simp only [heq, Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul] at hsum
  rw [hset]
  have hr : (r : ℝ) ≤ α * (B + 1) := Nat.floor_le (by positivity)
  push_cast at hsum
  nlinarith

/-- Any p-value that is never smaller than a valid one is valid (used for the failure
convention "observed failure ⇒ p = 1" and for maximized p-values). -/
theorem valid_of_le {Ω : Type*} [MeasurableSpace Ω] (P : Measure Ω) [IsProbabilityMeasure P]
    {p q : Ω → ℝ} {α : ℝ} (hpq : ∀ ω, p ω ≤ q ω) (hp : P.real {ω | p ω ≤ α} ≤ α) :
    P.real {ω | q ω ≤ α} ≤ α :=
  le_trans (measureReal_mono fun ω h => le_trans (hpq ω) h) hp

/-- **Theorem D (screening bound).** If the reported p-value `q` coincides on an event `G` with a
valid p-value `p`, its level is at most `α + P(Gᶜ)`. -/
theorem screened_level {Ω : Type*} [MeasurableSpace Ω] (P : Measure Ω) [IsProbabilityMeasure P]
    {p q : Ω → ℝ} {α : ℝ} (G : Set Ω) (hpq : ∀ ω ∈ G, q ω = p ω)
    (hp : P.real {ω | p ω ≤ α} ≤ α) : P.real {ω | q ω ≤ α} ≤ α + P.real Gᶜ := by
  have hsub : {ω | q ω ≤ α} ⊆ {ω | p ω ≤ α} ∪ Gᶜ := by
    intro ω h
    by_cases hG : ω ∈ G
    · left; have h' : q ω ≤ α := h; rw [hpq ω hG] at h'; exact h'
    · right; exact hG
  calc P.real {ω | q ω ≤ α} ≤ P.real ({ω | p ω ≤ α} ∪ Gᶜ) := measureReal_mono hsub
    _ ≤ P.real {ω | p ω ≤ α} + P.real Gᶜ := measureReal_union_le _ _
    _ ≤ α + P.real Gᶜ := by linarith

/-- **Theorem E (maximized Monte Carlo p-value).** Over a finite set `Θ` of radial laws, the
maximum of the individually calibrated p-values is valid under every law in `Θ`. -/
theorem mmc_valid {Ω Θ : Type*} [MeasurableSpace Ω] (P : Θ → Measure Ω)
    [∀ θ, IsProbabilityMeasure (P θ)] (S : Finset Θ) (hS : S.Nonempty) (p : Θ → Ω → ℝ) {α : ℝ}
    (hp : ∀ θ ∈ S, (P θ).real {ω | p θ ω ≤ α} ≤ α) :
    ∀ θ ∈ S, (P θ).real {ω | S.sup' hS (fun η => p η ω) ≤ α} ≤ α :=
  fun θ hθ => valid_of_le (P θ) (fun ω => Finset.le_sup' (fun η => p η ω) hθ) (hp θ hθ)
end Exchangeable

/-! ## Part C. Pivotality of the generalized-variance statistic -/
section Statistic
variable {κ : Type*} [Fintype κ]

/-- the statistic as a function of the group determinants `d i` -/
def gvStat (p : ℝ) (n d : κ → ℝ) : ℝ :=
  p * ((∑ i, n i) * Real.log ((∑ i, n i * d i ^ (1 / p)) / ∑ i, n i)
        - ∑ i, n i * Real.log (d i ^ (1 / p)))

lemma gvStat_smul [Nonempty κ] (p : ℝ) (n d : κ → ℝ) (hn : ∀ i, 0 < n i) (hd : ∀ i, 0 < d i)
    {c : ℝ} (hc : 0 < c) : gvStat p n (fun i => c * d i) = gvStat p n d := by
  have hN : 0 < ∑ i, n i := Finset.sum_pos (fun i _ => hn i) Finset.univ_nonempty
  have hS : 0 < ∑ i, n i * d i ^ (1 / p) :=
    Finset.sum_pos (fun i _ => mul_pos (hn i) (Real.rpow_pos_of_pos (hd i) _)) Finset.univ_nonempty
  have hcp : 0 < c ^ (1 / p) := Real.rpow_pos_of_pos hc _
  have h1 : ∀ i, (c * d i) ^ (1 / p) = c ^ (1 / p) * d i ^ (1 / p) :=
    fun i => Real.mul_rpow hc.le (hd i).le
  have h2 : ∀ i, Real.log (c ^ (1 / p) * d i ^ (1 / p))
      = Real.log (c ^ (1 / p)) + Real.log (d i ^ (1 / p)) :=
    fun i => Real.log_mul hcp.ne' (Real.rpow_pos_of_pos (hd i) _).ne'
  have h3 : ∑ i, n i * (c ^ (1 / p) * d i ^ (1 / p))
      = c ^ (1 / p) * ∑ i, n i * d i ^ (1 / p) := by
    rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun i _ => by ring
  unfold gvStat
  simp only [h1, h2, h3, mul_add, Finset.sum_add_distrib, ← Finset.sum_mul]
  rw [mul_div_assoc, Real.log_mul hcp.ne' (div_pos hS hN).ne']
  ring

open Classical in
/-- the statistic with the failure convention: any non-positive determinant gives `⊤` -/
def gvStatE (p : ℝ) (n d : κ → ℝ) : EReal := if ∀ i, 0 < d i then ((gvStat p n d : ℝ) : EReal) else ⊤

lemma gvStatE_smul [Nonempty κ] (p : ℝ) (n d : κ → ℝ) (hn : ∀ i, 0 < n i) {c : ℝ} (hc : 0 < c) :
    gvStatE p n (fun i => c * d i) = gvStatE p n d := by
  unfold gvStatE
  have : (∀ i, 0 < c * d i) ↔ ∀ i, 0 < d i :=
    forall_congr' fun i => ⟨fun h => (mul_pos_iff_of_pos_left hc).mp h, fun h => mul_pos hc h⟩
  by_cases h : ∀ i, 0 < d i
  · rw [if_pos (this.mpr h), if_pos h, gvStat_smul p n d hn h hc]
  · rw [if_neg (fun h' => h (this.mp h')), if_neg h]
end Statistic

section Main
variable {κ m : Type*} [Fintype κ] [Nonempty κ] [Fintype m] [DecidableEq m]
variable {ι : κ → Type*} [∀ i, Fintype (ι i)] {Υ : κ → Type*} [∀ i, MeasurableSpace (Υ i)]

/-- one simulated or observed experiment: for each group a data matrix and algorithm randomness -/
abbrev Exper (m : Type*) (ι Υ : κ → Type*) := ∀ i, (ι i → m → ℝ) × Υ i

/-- **Theorem 1 (exact finite-sample level).** `D i x υ` is the determinant returned by the fitted
scatter in group `i`; the only property used is `D(Ax+b) = det(A)² D(x)`, proved for label-driven
algorithms in `algo_det_aff`. The standardized rows have an arbitrary joint law `ν` (Gaussian:
`N(0,I)`), and under `H₀` all `det(A i)²` equal a common `η`. -/
theorem exact_level (ν : Measure (Exper m ι Υ)) [IsProbabilityMeasure ν]
    (D : ∀ i, (ι i → m → ℝ) → Υ i → ℝ)
    (hD : ∀ i (A : Matrix m m ℝ) (b : m → ℝ) x υ, A.det ≠ 0 →
      D i (aff A b x) υ = A.det ^ 2 * D i x υ)
    (p : ℝ) (n : κ → ℝ) (hn : ∀ i, 0 < n i)
    (hmeas : Measurable fun z : Exper m ι Υ => gvStatE p n fun i => D i (z i).1 (z i).2)
    (A : κ → Matrix m m ℝ) (b : κ → m → ℝ) (η : ℝ) (hη : 0 < η) (hH0 : ∀ i, (A i).det ^ 2 = η)
    (B : ℕ) {α : ℝ} (hα : 0 ≤ α) :
    let T : Exper m ι Υ → EReal := fun z => gvStatE p n fun i => D i (z i).1 (z i).2
    let obs : Exper m ι Υ → Exper m ι Υ := fun z i => (aff (A i) (b i) (z i).1, (z i).2)
    (Measure.pi fun _ : Fin (B + 1) => ν).real
      {ω | pval (fun s => if s = 0 then T (obs (ω 0)) else T (ω s)) ≤ α} ≤ α := by
  intro T obs
  have hA : ∀ i, (A i).det ≠ 0 := fun i h => by
    have := hH0 i; rw [h] at this; simp at this; exact hη.ne this
  have hpiv : ∀ z, T (obs z) = T z := by
    intro z
    have : (fun i => D i (obs z i).1 (obs z i).2) = fun i => η * D i (z i).1 (z i).2 := by
      funext i; simp only [obs]; rw [hD i _ _ _ _ (hA i), hH0 i]
    simp only [T]; rw [this, gvStatE_smul p n _ hn hη]
  have hfun : ∀ ω : Fin (B + 1) → Exper m ι Υ,
      (fun s => if s = 0 then T (obs (ω 0)) else T (ω s)) = fun s => T (ω s) := by
    intro ω; funext s; by_cases h : s = 0
    · simp only [h, if_true, hpiv]
    · simp only [h, if_false]
  simp only [hfun]
  exact mc_valid ν T hmeas hα

/-- **Theorem 2 (simultaneous pairwise inference).** `s i j > 0` are fixed scales and `θ i j` is the
true log-ratio of generalized variances. The probability that *some* pair has its true value
rejected by the max-statistic Monte Carlo p-value is at most `α`, whatever the covariances. -/
theorem simultaneous_level (ν : Measure (Exper m ι Υ)) [IsProbabilityMeasure ν]
    (D : ∀ i, (ι i → m → ℝ) → Υ i → ℝ) (hpos : ∀ i x υ, 0 < D i x υ)
    (hD : ∀ i (A : Matrix m m ℝ) (b : m → ℝ) x υ, A.det ≠ 0 →
      D i (aff A b x) υ = A.det ^ 2 * D i x υ)
    (hDm : ∀ i, Measurable fun z : (ι i → m → ℝ) × Υ i => D i z.1 z.2)
    (s : κ → κ → ℝ) (hs : ∀ i j, 0 < s i j)
    (A : κ → Matrix m m ℝ) (b : κ → m → ℝ) (hA : ∀ i, (A i).det ≠ 0)
    (B : ℕ) {α : ℝ} (hα : 0 ≤ α) :
    let piv : Exper m ι Υ → κ × κ → ℝ := fun z q =>
      |Real.log (D q.1 (z q.1).1 (z q.1).2) - Real.log (D q.2 (z q.2).1 (z q.2).2)| / s q.1 q.2
    let M : Exper m ι Υ → EReal := fun z => ⨆ q, ((piv z q : ℝ) : EReal)
    let θ : κ → κ → ℝ := fun i j => Real.log ((A i).det ^ 2) - Real.log ((A j).det ^ 2)
    let X : Exper m ι Υ → Exper m ι Υ := fun z i => (aff (A i) (b i) (z i).1, (z i).2)
    let stat : Exper m ι Υ → κ × κ → ℝ := fun z q =>
      |Real.log (D q.1 (X z q.1).1 (X z q.1).2) - Real.log (D q.2 (X z q.2).1 (X z q.2).2)
        - θ q.1 q.2| / s q.1 q.2
    (Measure.pi fun _ : Fin (B + 1) => ν).real
      {ω | ∃ q, pval (fun r => if r = 0 then ((stat (ω 0) q : ℝ) : EReal) else M (ω r)) ≤ α} ≤ α := by
  intro piv M θ X stat
  have hM : Measurable M := by
    refine Measurable.iSup fun q => measurable_coe_real_ereal.comp ?_
    have h1 : ∀ i, Measurable fun z : Exper m ι Υ => Real.log (D i (z i).1 (z i).2) :=
      fun i => Real.measurable_log.comp ((hDm i).comp (measurable_pi_apply i))
    exact (((h1 q.1).sub (h1 q.2)).abs).div_const _
  have hstat : ∀ z q, stat z q = piv z q := by
    intro z q
    have hl : ∀ i, Real.log (D i (X z i).1 (X z i).2)
        = Real.log ((A i).det ^ 2) + Real.log (D i (z i).1 (z i).2) := by
      intro i; simp only [X]; rw [hD i _ _ _ _ (hA i)]
      exact Real.log_mul (pow_ne_zero 2 (hA i)) (hpos i _ _).ne'
    simp only [stat, piv, θ, hl]; congr 2; ring
  refine le_trans (measureReal_mono ?_) (mc_valid ν M hM hα)
  rintro ω ⟨q, hq⟩
  refine le_trans ?_ hq
  unfold pval
  refine div_le_div_of_nonneg_right ?_ (by positivity)
  have : rk (fun r => M (ω r)) 0
      ≤ rk (fun r => if r = 0 then ((stat (ω 0) q : ℝ) : EReal) else M (ω r)) 0 := by
    refine Finset.card_le_card fun r hr => ?_
    have hr' : M (ω 0) ≤ M (ω r) := (Finset.mem_filter.mp hr).2
    refine Finset.mem_filter.mpr ⟨Finset.mem_univ _, ?_⟩
    have hle : ((stat (ω 0) q : ℝ) : EReal) ≤ M (ω 0) := by
      rw [hstat]; exact le_iSup (fun q => ((piv (ω 0) q : ℝ) : EReal)) q
    by_cases h : r = 0
    · simp [h]
    · simp only [if_true, h, if_false]; exact hle.trans hr'
  exact_mod_cast this
end Main

/-! ## No-ties case: the level is attained exactly -/
section Attained
/-- without ties exactly `r` of the `n` entries have upper rank `≤ r` -/
lemma card_rk_eq {n : ℕ} {E : Type*} [LinearOrder E] (t : Fin n → E) (ht : Function.Injective t)
    {r : ℕ} (hr : r ≤ n) : (Finset.univ.filter fun i => rk t i ≤ r).card = r := by
  classical
  have hinj : Function.Injective (rk t) := by
    intro i j hij
    by_contra hne
    rcases lt_or_gt_of_ne (fun h => hne (ht h)) with h | h
    · refine absurd hij (ne_of_gt (Finset.card_lt_card ?_))
      refine ⟨fun b hb => ?_, fun hsub => ?_⟩
      · exact Finset.mem_filter.mpr ⟨Finset.mem_univ _, h.le.trans (Finset.mem_filter.mp hb).2⟩
      · have := (Finset.mem_filter.mp (hsub (Finset.mem_filter.mpr ⟨Finset.mem_univ i, le_refl _⟩))).2
        exact absurd this (not_le.mpr h)
    · refine absurd hij (ne_of_lt (Finset.card_lt_card ?_))
      refine ⟨fun b hb => ?_, fun hsub => ?_⟩
      · exact Finset.mem_filter.mpr ⟨Finset.mem_univ _, h.le.trans (Finset.mem_filter.mp hb).2⟩
      · have := (Finset.mem_filter.mp (hsub (Finset.mem_filter.mpr ⟨Finset.mem_univ j, le_refl _⟩))).2
        exact absurd this (not_le.mpr h)
  have himg : Finset.univ.image (rk t) = Finset.Icc 1 n := by
    refine Finset.eq_of_subset_of_card_le (fun a ha => ?_) ?_
    · obtain ⟨i, -, rfl⟩ := Finset.mem_image.mp ha
      refine Finset.mem_Icc.mpr ⟨Finset.card_pos.mpr ⟨i, by simp⟩, ?_⟩
      exact (Finset.card_le_univ _).trans (by simp)
    · rw [Finset.card_image_of_injective _ hinj]; simp
  have h2 : ((Finset.univ.filter fun i => rk t i ≤ r).image (rk t)) = Finset.Icc 1 r := by
    ext a
    simp only [Finset.mem_image, Finset.mem_filter, Finset.mem_univ, true_and, Finset.mem_Icc]
    constructor
    · rintro ⟨i, hi, rfl⟩
      exact ⟨(Finset.mem_Icc.mp (himg ▸ Finset.mem_image_of_mem _ (Finset.mem_univ i))).1, hi⟩
    · rintro ⟨h1, h2⟩
      have : a ∈ Finset.univ.image (rk t) := himg ▸ Finset.mem_Icc.mpr ⟨h1, h2.trans hr⟩
      obtain ⟨i, -, rfl⟩ := Finset.mem_image.mp this
      exact ⟨i, h2, rfl⟩
  rw [← Finset.card_image_of_injective _ hinj, h2]; simp
end Attained

end GVExact

#print axioms GVExact.algo_det_aff
#print axioms GVExact.exact_level
#print axioms GVExact.simultaneous_level
#print axioms GVExact.screened_level
#print axioms GVExact.mmc_valid
#print axioms GVExact.card_rk_eq
