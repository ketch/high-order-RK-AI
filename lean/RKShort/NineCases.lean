import RKShort.OpeningCor
import RKShort.Reflect
import RKShort.Algebra.Order9
import RKShort.EndOpening
import RKShort.NineSetup

/-!
# `thm:nine`, Step 3: the two cases (TeX 889–925)

`writeup/proof/short_proofs.tex`, Section "Order 9". For a minimal generalized tableau of order 9
with `n = 12` stages, each of the two cases `a₇₆ = 0` and `c₆ = c₇ = z` of Step 3 gives two quartics
orthogonal to `ℙ₂` for the weight `t (1 - t)`; `RKShort.Algebra.Order9` shows that no field of
characteristic 0 admits both.

* The "half" lemmas `nine_half_a76`, `nine_half_c67` (TeX 898–901, 906–910): from the row `v` of
  Step 2 (supported on stages `1, …, 7`, row polynomial `(σ²)'`, `σ = (1 - t)(t - ξ')`), the row
  `v A` (resp. `v (C - z I)`) lies in `Ê_4`, is supported on stages `1, …, 5`, and has row polynomial
  `J^*(σ²)' = -σ²` (resp. `(t - z)(σ²)'`); `cor:five-stage-orthogonality` (`five_stage_orth`,
  `k = 4`) gives orthogonality for the weight `t (t - ξ)`, which is the stated orthogonality for
  `t (1 - t)` after moving the factor `1 - t` of `σ` (resp. the factor `-4 (1 - t)` of `(σ²)'`).
* The reflection (TeX 889–890, "Both cases are unchanged by the reflection"):
  `IsMinimal.nine_orth_a76`, `IsMinimal.nine_orth_c67` apply the half lemma to `T` and to
  `T.refl hD`, whose data are `(ξ̃, ξ̃') = (1 - ξ', 1 - ξ)`, `ã₇₆ = a₇₆`, `c̃₆ = 1 - c₇`,
  `c̃₇ = 1 - c₆`, and substitute `t ↦ 1 - t`.

Indices are 0-based (`Fin 12`): TeX stage `i` is index `i - 1`, so `ξ = c₄` is `T.c 3`,
`ξ' = c₈` is `T.c 7`, `a₇₆` is `T.A 6 5`, `c₆, c₇` are `T.c 5, T.c 6`.

Blueprint: `lean/notes/short/nineb_blueprint.md`. Helper prefix `nineb_`.
-/

open Matrix Module Polynomial

noncomputable section

namespace RKShort

open RK (Word Letter)

variable {K : Type*} [Field K]

/-! ## Helpers -/

/-- `J^* f' = f(1) - f`. -/
theorem nineb_Jstar_derivative [CharZero K] (f : K[X]) :
    Jstar (derivative f) = Polynomial.C (f.eval 1) - f := by
  unfold Jstar
  rw [← refl_eval_one_polyJ, open_polyJ_derivative]
  simp only [eval_sub, eval_C, map_sub]
  ring

/-- Orthogonality moves along a polynomial identity `w f = κ (w' f')`, `κ ≠ 0`. -/
theorem nineb_orthTo_transfer {w f w' f' : K[X]} {k : ℕ} {κ : K} (hκ : κ ≠ 0)
    (he : w * f = Polynomial.C κ * (w' * f')) (h : OrthTo w k f) : OrthTo w' k f' := by
  intro r hr
  have h1 := h r hr
  rw [he, mul_assoc, alg_ang_C_mul] at h1
  exact (mul_eq_zero.mp h1).resolve_left hκ

/-- `deg (σ²)' ≤ 3` for `σ = (1 - t)(t - a)`. -/
theorem nineb_natDegree_omega (a : K) :
    (derivative (((1 - X) * (X - Polynomial.C a)) ^ 2)).natDegree ≤ 3 := by
  have h4 : (((1 - X) * (X - Polynomial.C a)) ^ 2 : K[X]).natDegree ≤ 4 := by compute_degree
  exact (natDegree_derivative_le _).trans (by omega)

/-- `(σ²)' = 2 σ (1 + a - 2t)` for `σ = (1 - t)(t - a)`. -/
theorem nineb_omega_eq (a : K) :
    derivative (((1 - X) * (X - Polynomial.C a)) ^ 2) =
      2 * ((1 - X) * (X - Polynomial.C a)) * (1 + Polynomial.C a - 2 * X) := by
  rw [derivative_sq, map_ofNat Polynomial.C 2]
  simp only [derivative_mul, derivative_sub, derivative_one, derivative_X, derivative_C]
  ring

namespace GTab

/-! ## The half lemmas (TeX 898–901, 906–910) -/

/-- **Case `a₇₆ = 0`, one half** (TeX 898–901). Let `T` be minimal of order 9 with 12 stages and
`dim F_j = j - 1` for `1 ≤ j ≤ 4`, `ξ = c₄`, and let `v` be a row supported on stages `1, …, 7` with
row polynomial `(σ²)'`, `σ = (1 - t)(t - ξ')` (`v - b (σ²)'(C) ∈ F̂₃`). If `a₇₆ = 0`, then
`(t - 1)(t - ξ')²(t - ξ)` is orthogonal to `ℙ₂` for the weight `t (1 - t)`. -/
theorem IsMinimal.nine_half_a76 [CharZero K] {T : GTab K 12} (hT : T.IsMinimal 9)
    (hdim : ∀ j, 1 ≤ j → j ≤ 4 → finrank K (T.F j) + 1 = j) {ξ ξ' : K} (hξ : T.c 3 = ξ)
    {v : Fin 12 → K} (hv : SupportedOn v 1 7)
    (hvω : v - T.b ᵥ* aeval T.C (derivative (((1 - X) * (X - Polynomial.C ξ')) ^ 2)) ∈ T.Fhat 3)
    (ha : T.A 6 5 = 0) :
    OrthTo wt01 2 ((X - 1) * (X - Polynomial.C ξ') ^ 2 * (X - Polynomial.C ξ)) := by
  have hω3 := nineb_natDegree_omega ξ'
  have hJ : Jstar (derivative (((1 - X) * (X - Polynomial.C ξ')) ^ 2)) =
      -((1 - X) * (X - Polynomial.C ξ')) ^ 2 := by
    rw [nineb_Jstar_derivative]
    simp
  -- the row `v A` has row polynomial `J^* ω = -σ²` (TeX 898–899)
  have hrow : v ᵥ* T.A - T.b ᵥ* aeval T.C (-((1 - X) * (X - Polynomial.C ξ')) ^ 2) ∈
      T.Fhat 4 := by
    have h1 := T.vecMul_A_mem_Fhat hvω
    have h2 := T.pair_aeval_A_sub_mem_Fhat hω3
    rw [hJ] at h2
    have h3 := add_mem h1 h2
    rw [sub_vecMul] at h3
    convert h3 using 1
    abel
  -- `v A` is supported on stages `1, …, 5`
  have hsupp : SupportedOn (v ᵥ* T.A) 1 5 := by
    intro i hi
    simp only [vecMul, dotProduct]
    refine Finset.sum_eq_zero fun j _ => ?_
    by_cases hji : j ≤ i
    · rw [T.strictLower j i hji, mul_zero]
    · rw [not_le, Fin.lt_def] at hji
      by_cases hj7 : (j : ℕ) + 1 ≤ 7
      · obtain rfl : j = 6 := by ext; simp; omega
        obtain rfl : i = 5 := by ext; simp; omega
        rw [ha, mul_zero]
      · rw [hv j (by omega), zero_mul]
  have hdeg : (-((1 - X) * (X - Polynomial.C ξ')) ^ 2 : K[X]).natDegree ≤ 4 := by
    rw [natDegree_neg]
    compute_degree
  have horth := hT.five_stage_orth (ξ := ξ) (by norm_num) hdim
    (fun i hi => by rw [← hξ]; congr 1; exact Fin.ext hi) (k := 4) (by norm_num) hsupp hdeg hrow
  -- `t (t - ξ) · (-σ²) = t (1 - t) · (t - 1)(t - ξ')²(t - ξ)`
  refine nineb_orthTo_transfer (κ := 1) one_ne_zero ?_ horth
  rw [map_one, wt01]
  ring

/-- **Case `c₆ = c₇ = z`, one half** (TeX 906–910). With `T`, `ξ`, `v` as in `nine_half_a76`: if
`c₆ = c₇ = z`, then `(t - ξ)(t - ξ')(t - z)(t - (1 + ξ')/2)` is orthogonal to `ℙ₂` for the weight
`t (1 - t)`. -/
theorem IsMinimal.nine_half_c67 [CharZero K] {T : GTab K 12} (hT : T.IsMinimal 9)
    (hdim : ∀ j, 1 ≤ j → j ≤ 4 → finrank K (T.F j) + 1 = j) {ξ ξ' : K} (hξ : T.c 3 = ξ)
    {v : Fin 12 → K} (hv : SupportedOn v 1 7)
    (hvω : v - T.b ᵥ* aeval T.C (derivative (((1 - X) * (X - Polynomial.C ξ')) ^ 2)) ∈ T.Fhat 3)
    {z : K} (hz6 : T.c 5 = z) (hz7 : T.c 6 = z) :
    OrthTo wt01 2 ((X - Polynomial.C ξ) * (X - Polynomial.C ξ') * (X - Polynomial.C z) * (X - Polynomial.C ((1 + ξ') / 2))) := by
  have hω3 := nineb_natDegree_omega ξ'
  -- the row `v (C - z I)` has row polynomial `(t - z) ω` (TeX 906–907)
  have hrow : v ᵥ* T.C - z • v - T.b ᵥ* aeval T.C ((X - Polynomial.C z) *
      derivative (((1 - X) * (X - Polynomial.C ξ')) ^ 2)) ∈ T.Fhat 4 := by
    have e : v ᵥ* T.C - z • v - T.b ᵥ* aeval T.C ((X - Polynomial.C z) *
        derivative (((1 - X) * (X - Polynomial.C ξ')) ^ 2)) =
        (v - T.b ᵥ* aeval T.C (derivative (((1 - X) * (X - Polynomial.C ξ')) ^ 2))) ᵥ* T.C -
          z • (v - T.b ᵥ* aeval T.C (derivative (((1 - X) * (X - Polynomial.C ξ')) ^ 2))) := by
      rw [mul_comm (X - Polynomial.C z), map_mul, map_sub, aeval_X, aeval_C,
        Algebra.algebraMap_eq_smul_one, Matrix.mul_sub, Matrix.mul_smul, Matrix.mul_one,
        vecMul_sub, vecMul_smul, ← vecMul_vecMul, sub_vecMul, smul_sub]
      abel
    rw [e]
    exact sub_mem (T.vecMul_C_mem_Fhat hvω)
      (Submodule.smul_mem _ z (T.pair_Fhat_mono (by norm_num) hvω))
  -- `v (C - z I)` is supported on stages `1, …, 5`
  have hsupp : SupportedOn (v ᵥ* T.C - z • v) 1 5 := by
    intro i hi
    rw [Pi.sub_apply, T.vecMul_C, Pi.smul_apply, smul_eq_mul]
    by_cases h7 : (i : ℕ) + 1 ≤ 7
    · have hc : T.c i = z := by
        rcases (show (i : ℕ) = 5 ∨ (i : ℕ) = 6 by omega) with h | h
        · obtain rfl : i = 5 := Fin.ext h
          exact hz6
        · obtain rfl : i = 6 := Fin.ext h
          exact hz7
      rw [hc]
      ring
    · rw [hv i (by omega)]
      ring
  have hdeg : ((X - Polynomial.C z) *
      derivative (((1 - X) * (X - Polynomial.C ξ')) ^ 2)).natDegree ≤ 4 :=
    natDegree_mul_le.trans (by have := natDegree_X_sub_C_le z; omega)
  have horth := hT.five_stage_orth (ξ := ξ) (by norm_num) hdim
    (fun i hi => by rw [← hξ]; congr 1; exact Fin.ext hi) (k := 4) (by norm_num) hsupp hdeg hrow
  -- `t (t - ξ)(t - z)(σ²)' = -4 · t (1 - t) · (t - ξ)(t - ξ')(t - z)(t - (1 + ξ')/2)`
  have h2 : (2 : K[X]) * Polynomial.C ((1 + ξ') / 2) = 1 + Polynomial.C ξ' := by
    rw [← map_ofNat Polynomial.C 2, ← C_mul, ← C_1, ← C_add]
    congr 1
    ring
  refine nineb_orthTo_transfer (κ := -4) (by norm_num) ?_ horth
  rw [nineb_omega_eq, wt01, show (Polynomial.C (-4 : K)) = -4 by rw [map_neg, map_ofNat]]
  linear_combination (-2 * X * (X - Polynomial.C ξ) * (X - Polynomial.C z) * (1 - X) *
    (X - Polynomial.C ξ')) * h2

/-! ## Both halves, by reflection (TeX 889–890, 898–910) -/

/-- **Case `a₇₆ = 0`** (TeX 898–901, with the reflection of 889–890). For a minimal generalized
tableau of order 9 with 12 stages, `ξ = c₄`, `ξ' = c₈`: if `a₇₆ = 0`, then both
`(t - 1)(t - ξ')²(t - ξ)` and `t (t - ξ)²(t - ξ')` are orthogonal to `ℙ₂` for the weight
`t (1 - t)`. -/
theorem IsMinimal.nine_orth_a76 [CharZero K] {T : GTab K 12} (hT : T.IsMinimal 9) {ξ ξ' : K}
    (hξ : T.c 3 = ξ) (hξ' : T.c 7 = ξ') (ha : T.A 6 5 = 0) :
    OrthTo wt01 2 ((X - 1) * (X - Polynomial.C ξ') ^ 2 * (X - Polynomial.C ξ)) ∧
      OrthTo wt01 2 (X * (X - Polynomial.C ξ) ^ 2 * (X - Polynomial.C ξ')) := by
  have hD := hT.nine_D1 rfl
  obtain ⟨ξ₀, ξ₀', x, v, h⟩ := hT.nine_setup rfl
  have e0 : ξ₀ = ξ := by rw [← hξ, h.c45 3 (Or.inl rfl)]
  have e0' : ξ₀' = ξ' := by rw [← hξ', h.c89 7 (Or.inl rfl)]
  have hvp := h.v_poly
  rw [e0'] at hvp
  refine ⟨hT.nine_half_a76 (hT.nine_dims rfl).1 hξ h.v_supp hvp ha, ?_⟩
  -- the reflected tableau: `ξ̃ = 1 - ξ'`, `ξ̃' = 1 - ξ`, `ã₇₆ = a₇₆` (TeX 889–890)
  have hT' := T.refl_isMinimal hD hT
  obtain ⟨η₀, η₀', x', v', h'⟩ := hT'.nine_setup rfl
  have h'3 : (T.refl hD).c 3 = 1 - ξ' := by
    rw [refl_c_apply, h.c89 _ (Or.inr (by decide)), e0']
  have e1' : η₀' = 1 - ξ := by
    rw [← h'.c89 7 (Or.inl rfl), refl_c_apply, h.c45 _ (Or.inr (by decide)), e0]
  have hvp' := h'.v_poly
  rw [e1'] at hvp'
  have ha' : (T.refl hD).A 6 5 = 0 := by
    rw [refl_A_apply]
    exact ha
  have hr := (orthTo_wt01_comp 2 _).1
    (hT'.nine_half_a76 (hT'.nine_dims rfl).1 h'3 h'.v_supp hvp' ha')
  have hcomp : ((X - 1) * (X - Polynomial.C (1 - ξ)) ^ 2 * (X - Polynomial.C (1 - ξ'))).comp
      (1 - X) = X * (X - Polynomial.C ξ) ^ 2 * (X - Polynomial.C ξ') := by
    simp only [mul_comp, pow_comp, sub_comp, X_comp, one_comp, C_comp, map_sub, map_one]
    ring
  rwa [hcomp] at hr

/-- **Case `c₆ = c₇ = z`** (TeX 906–910, with the reflection of 889–890). For a minimal
generalized tableau of order 9 with 12 stages, `ξ = c₄`, `ξ' = c₈`: if `c₆ = c₇ = z`, then both
`(t - ξ)(t - ξ')(t - z)(t - (1 + ξ')/2)` and `(t - ξ)(t - ξ')(t - z)(t - ξ/2)` are orthogonal to
`ℙ₂` for the weight `t (1 - t)`. -/
theorem IsMinimal.nine_orth_c67 [CharZero K] {T : GTab K 12} (hT : T.IsMinimal 9) {ξ ξ' z : K}
    (hξ : T.c 3 = ξ) (hξ' : T.c 7 = ξ') (hz6 : T.c 5 = z) (hz7 : T.c 6 = z) :
    OrthTo wt01 2 ((X - Polynomial.C ξ) * (X - Polynomial.C ξ') * (X - Polynomial.C z) * (X - Polynomial.C ((1 + ξ') / 2))) ∧
      OrthTo wt01 2 ((X - Polynomial.C ξ) * (X - Polynomial.C ξ') * (X - Polynomial.C z) * (X - Polynomial.C (ξ / 2))) := by
  have hD := hT.nine_D1 rfl
  obtain ⟨ξ₀, ξ₀', x, v, h⟩ := hT.nine_setup rfl
  have e0 : ξ₀ = ξ := by rw [← hξ, h.c45 3 (Or.inl rfl)]
  have e0' : ξ₀' = ξ' := by rw [← hξ', h.c89 7 (Or.inl rfl)]
  have hvp := h.v_poly
  rw [e0'] at hvp
  refine ⟨hT.nine_half_c67 (hT.nine_dims rfl).1 hξ h.v_supp hvp hz6 hz7, ?_⟩
  -- the reflected tableau: `ξ̃ = 1 - ξ'`, `ξ̃' = 1 - ξ`, `c̃₆ = c̃₇ = 1 - z` (TeX 889–890)
  have hT' := T.refl_isMinimal hD hT
  obtain ⟨η₀, η₀', x', v', h'⟩ := hT'.nine_setup rfl
  have h'3 : (T.refl hD).c 3 = 1 - ξ' := by
    rw [refl_c_apply, h.c89 _ (Or.inr (by decide)), e0']
  have e1' : η₀' = 1 - ξ := by
    rw [← h'.c89 7 (Or.inl rfl), refl_c_apply, h.c45 _ (Or.inr (by decide)), e0]
  have hvp' := h'.v_poly
  rw [e1'] at hvp'
  have h'6 : (T.refl hD).c 5 = 1 - z := by
    rw [refl_c_apply, ← hz7]
    rfl
  have h'7 : (T.refl hD).c 6 = 1 - z := by
    rw [refl_c_apply, ← hz6]
    rfl
  have hr := (orthTo_wt01_comp 2 _).1
    (hT'.nine_half_c67 (hT'.nine_dims rfl).1 h'3 h'.v_supp hvp' h'6 h'7)
  rw [show ((1 + (1 - ξ)) / 2 : K) = 1 - ξ / 2 by ring] at hr
  have hcomp : ((X - Polynomial.C (1 - ξ')) * (X - Polynomial.C (1 - ξ)) *
      (X - Polynomial.C (1 - z)) * (X - Polynomial.C (1 - ξ / 2))).comp (1 - X) =
      (X - Polynomial.C ξ) * (X - Polynomial.C ξ') * (X - Polynomial.C z) *
        (X - Polynomial.C (ξ / 2)) := by
    simp only [mul_comp, sub_comp, X_comp, one_comp, C_comp, map_sub, map_one]
    ring
  rwa [hcomp] at hr

end GTab

end RKShort

end
