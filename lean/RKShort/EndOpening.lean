import RKShort.Reflect
import RKShort.OpeningCor

/-!
# `lem:opening` and `cor:g` at the last stages, by reflection (TeX 580–625, 663–734, 763–768)

Blueprint: `lean/notes/short/eight_blueprint.md`.

`thm:eight` (TeX 763–768), `thm:nine` (TeX 859–866) and `thm:ten` apply `lem:opening` and `cor:g` to
the reflected tableau `T.refl hD` (`lem:reflection`, `RKShort/Reflect.lean`) and read the results
back on the original stages. Reflected stage `i` is original stage `n + 1 - i` (index `i ↦ i.rev`),
with node `1 - c`. This file does that once:

* `IsMinimal.end_opening`: `10 ≤ n` and `c_{n-3} = c_{n-4} = ξ' ≠ 1` (TeX stages; indices `n - 4`,
  `n - 5`), the reflected `c₄ = c₅ = ξ ≠ 0`.
* `IsMinimal.end_exists_row`: a nonzero `v ∈ Ê₃` vanishing on the last five stages
  (`SupportedOn v 1 (n - 5)`), the reflected TeX 746–747.
* `IsMinimal.end_row_poly`: the reflected `cor:g`: such a row has row polynomial
  `a (σ²)'`, `σ = (1 - t)(t - ξ')`, `a ≠ 0`.
* `orthTo_wt01_comp`: `OrthTo wt01 k f ↔ OrthTo wt01 k (f (1 - t))`; `orthTo_smul_iff`.
* Small API for the reflection: the entries of `T.refl hD` (`refl_c_apply`, ...),
  `finrank_refl_F`, `finrank_refl_E`, `reflVec_vecMul_aeval`.

Hypotheses: `T` minimal of order `p ≥ 8` with `D(1)` (`hD : T.b ᵥ* T.muHat 1 = 0`, needed for the
reflection) and the reflected dimension hypothesis of `lem:opening`,
`hdim : ∀ j, 1 ≤ j → j ≤ 4 → finrank K (T.Fhat j) + 1 = j` (`dim F̂_j = j - 1`; by
`finrank_refl_F` this is `dim F̃_j = j - 1` for the reflection).

Helper lemmas carry the prefix `eight_`.
-/

open Matrix Module Polynomial

noncomputable section

namespace RKShort

open RK (Word Letter)

variable {K : Type*} [Field K]

/-! ## Polynomials: the substitution `t ↦ 1 - t` -/

/-- `OrthTo w k` is unchanged by a nonzero factor. -/
theorem orthTo_smul_iff {w : K[X]} {k : ℕ} {a : K} (ha : a ≠ 0) (f : K[X]) :
    OrthTo w k (a • f) ↔ OrthTo w k f := by
  have e : ∀ r : K[X], ang (w * (a • f) * r) = a * ang (w * f * r) := by
    intro r
    rw [mul_smul_comm, smul_mul_assoc, map_smul, smul_eq_mul]
  constructor
  · intro h r hr
    have h' := h r hr
    rw [e] at h'
    exact (mul_eq_zero.mp h').resolve_left ha
  · intro h r hr
    rw [e, h r hr, mul_zero]

/-- `deg (r (1 - t)) ≤ deg r`. -/
theorem eight_natDegree_comp_le (r : K[X]) : (r.comp (1 - X)).natDegree ≤ r.natDegree := by
  have h1 : (1 - X : K[X]).natDegree ≤ 1 :=
    (natDegree_sub_le _ _).trans (by simp)
  calc (r.comp (1 - X)).natDegree ≤ r.natDegree * (1 - X : K[X]).natDegree := natDegree_comp_le
    _ ≤ r.natDegree * 1 := Nat.mul_le_mul_left _ h1
    _ = r.natDegree := mul_one _

/-- One direction of `orthTo_wt01_comp`. -/
theorem eight_orth_comp [CharZero K] {k : ℕ} {f : K[X]} (h : OrthTo wt01 k f) :
    OrthTo wt01 k (f.comp (1 - X)) := by
  intro r hr
  have hw : (wt01 : K[X]).comp (1 - X) = wt01 := by
    simp only [wt01, mul_comp, X_comp, sub_comp, one_comp]
    ring
  have e : wt01 * f.comp (1 - X) * r = (wt01 * f * r.comp (1 - X)).comp (1 - X) := by
    rw [mul_comp, mul_comp, hw, refl_comp_comp]
  rw [e, refl_ang_comp]
  exact h _ ((eight_natDegree_comp_le r).trans hr)

/-- The weight `t (1 - t)` and `⟨·⟩` are symmetric under `t ↦ 1 - t`, so orthogonality to `ℙ_k` for
`t (1 - t)` is unchanged by the substitution (used in TeX 788–790 and in `thm:nine`). -/
theorem orthTo_wt01_comp [CharZero K] (k : ℕ) (f : K[X]) :
    OrthTo wt01 k f ↔ OrthTo wt01 k (f.comp (1 - X)) := by
  refine ⟨eight_orth_comp, fun h => ?_⟩
  have h' := eight_orth_comp h
  rwa [refl_comp_comp] at h'

namespace GTab

variable {n : ℕ} (T : GTab K n) (hD : T.b ᵥ* T.muHat 1 = 0)

/-! ## The entries of the reflection (eq:reflection, TeX 586–590) -/

@[simp] theorem refl_c_apply (i : Fin n) : (T.refl hD).c i = 1 - T.c i.rev := rfl

@[simp] theorem refl_A_apply (i j : Fin n) : (T.refl hD).A i j = T.A j.rev i.rev := rfl

@[simp] theorem refl_eta_apply (i : Fin n) : (T.refl hD).η i = T.b i.rev := rfl

@[simp] theorem refl_b_apply (i : Fin n) : (T.refl hD).b i = T.η i.rev := rfl

/-- `dim F̃_k = dim F̂_k` (`lem:reflection`, `map_Fhat_refl`). -/
theorem finrank_refl_F [CharZero K] (k : ℕ) :
    finrank K ((T.refl hD).F k) = finrank K (T.Fhat k) := by
  rw [← T.map_Fhat_refl hD k, LinearEquiv.finrank_map_eq]

/-- `dim Ẽ_k = dim Ê_k` (`lem:reflection`, `map_Ehat_refl`). -/
theorem finrank_refl_E (k : ℕ) : finrank K ((T.refl hD).E k) = finrank K (T.Ehat k) := by
  rw [← T.map_Ehat_refl hD k, LinearEquiv.finrank_map_eq]

/-- `P(C) = diag(P(c₁), …, P(cₙ))`. -/
theorem eight_aeval_C (S : GTab K n) (P : K[X]) :
    aeval S.C P = diagonal (fun i => P.eval (S.c i)) := by
  induction P using Polynomial.induction_on' with
  | add p q hp hq =>
    rw [map_add, hp, hq, diagonal_add]
    congr 1
    funext i
    simp
  | monomial k a =>
    rw [aeval_monomial, GTab.C, diagonal_pow, algebraMap_eq_diagonal, diagonal_mul_diagonal]
    congr 1
    funext i
    simp [eval_monomial]

/-- The row `b ω(C)` reflects to the column `ω(1 - C̃) η̃` (TeX 600–601 for polynomial rows):
`Π (b ω(C))ᵀ = (ω ∘ (1 - t))(C̃) η̃`. -/
theorem reflVec_vecMul_aeval (ω : K[X]) :
    reflVec n (T.b ᵥ* aeval T.C ω) = aeval (T.refl hD).C (ω.comp (1 - X)) *ᵥ (T.refl hD).η := by
  rw [eight_aeval_C, eight_aeval_C]
  funext i
  simp [reflVec_apply, vecMul_diagonal, mulVec_diagonal, eval_comp, mul_comm]

end GTab

/-! ## `lem:opening` and `cor:g` at the last stages -/

namespace GTab

variable {n p : ℕ}

/-- The dimension hypothesis for the reflection: `dim F̃_j = dim F̂_j = j - 1`. -/
theorem eight_dimS [CharZero K] {T : GTab K n} (hD : T.b ᵥ* T.muHat 1 = 0)
    (hdim : ∀ j, 1 ≤ j → j ≤ 4 → finrank K (T.Fhat j) + 1 = j) :
    ∀ j, 1 ≤ j → j ≤ 4 → finrank K ((T.refl hD).F j) + 1 = j := fun j h1 h4 => by
  rw [T.finrank_refl_F hD]
  exact hdim j h1 h4

/-- **`lem:opening` at the last stages** (the reflected `c₄ = c₅ = ξ ≠ 0`; TeX 765–768). Let `T` be
minimal of order `p ≥ 8` with `D(1)` and `dim F̂_j = j - 1` for `1 ≤ j ≤ 4`. Then `n ≥ 10`, and the
nodes at TeX stages `n - 3` and `n - 4` (indices `n - 4`, `n - 5`) are equal to some `ξ' ≠ 1`. -/
theorem IsMinimal.end_opening [CharZero K] {T : GTab K n} (hT : T.IsMinimal p) (hp : 8 ≤ p)
    (hD : T.b ᵥ* T.muHat 1 = 0)
    (hdim : ∀ j, 1 ≤ j → j ≤ 4 → finrank K (T.Fhat j) + 1 = j) :
    10 ≤ n ∧ ∃ ξ' : K, ξ' ≠ 1 ∧ ∀ i : Fin n, (i : ℕ) + 4 = n ∨ (i : ℕ) + 5 = n → T.c i = ξ' := by
  have hS := T.refl_isMinimal hD hT
  have hdimS := eight_dimS hD hdim
  have h10 := hS.open_ten_le hp
  obtain ⟨-, ξ, hξ0, hc, -⟩ := hS.opening hp hdimS
  refine ⟨h10, 1 - ξ, fun h => hξ0 (by linear_combination -h), fun i hi => ?_⟩
  have hri : ((i.rev : Fin n) : ℕ) = 3 ∨ ((i.rev : Fin n) : ℕ) = 4 := by
    have := i.isLt
    simp only [Fin.val_rev]
    omega
  have h := hc i.rev hri
  rw [refl_c_apply, Fin.rev_rev] at h
  linear_combination -h

/-- **A row on the first `n - 5` stages** (the reflected TeX 746–747, used in TeX 770 and 865):
under the hypotheses of `end_opening`, some nonzero `v ∈ Ê₃` vanishes on the last five stages. -/
theorem IsMinimal.end_exists_row [CharZero K] {T : GTab K n} (hT : T.IsMinimal p) (hp : 8 ≤ p)
    (hD : T.b ᵥ* T.muHat 1 = 0)
    (hdim : ∀ j, 1 ≤ j → j ≤ 4 → finrank K (T.Fhat j) + 1 = j) :
    ∃ v ∈ T.Ehat 3, v ≠ 0 ∧ SupportedOn v 1 (n - 5) := by
  have hS := T.refl_isMinimal hD hT
  have hdimS := eight_dimS hD hdim
  have h10 := hS.open_ten_le hp
  obtain ⟨x, hxE, hx0, hx5⟩ := hS.open_exists_col hp (hdimS 3 (by norm_num) (by norm_num))
  refine ⟨reflVec n x, ?_, ?_, ?_⟩
  · rw [← T.map_Ehat_refl hD] at hxE
    obtain ⟨u, hu, rfl⟩ := hxE
    rwa [LinearEquiv.coe_coe, refl_reflVec_reflVec]
  · intro h
    apply hx0
    have h' := congrArg (reflVec n) h
    rwa [refl_reflVec_reflVec, map_zero] at h'
  · intro i hi
    rw [reflVec_apply]
    apply hx5
    have := i.isLt
    simp only [Fin.val_rev]
    omega

/-- `g(1 - t) = -(σ²)'` for `g = (ϑ²)'`, `ϑ = t (t - (1 - ξ'))`, `σ = (1 - t)(t - ξ')`. -/
theorem eight_g_comp (ξ' : K) :
    (derivative ((X * (X - Polynomial.C (1 - ξ'))) ^ 2)).comp (1 - X) =
      -derivative (((1 - X) * (X - Polynomial.C ξ')) ^ 2) := by
  have hQ : ((X * (X - Polynomial.C (1 - ξ'))) ^ 2).comp (1 - X) =
      ((1 - X) * (X - Polynomial.C ξ')) ^ 2 := by
    simp only [pow_comp, mul_comp, sub_comp, X_comp, C_comp, one_comp, map_sub, map_one]
    ring
  have h := derivative_comp (p := (X * (X - Polynomial.C (1 - ξ'))) ^ 2) (q := 1 - X)
  rw [hQ, derivative_sub, derivative_one, derivative_X] at h
  rw [h]
  ring

/-- **`cor:g` at the last stages** (TeX 770–774, 865–866). Under the hypotheses of `end_opening`,
with `ξ' = c_{n-3}` (index `n - 4`), let `v` be a nonzero row vanishing on the last five stages with
row polynomial `ω` (`deg ω ≤ 3`, `v - b ω(C) ∈ F̂₃`; this implies `v ∈ Ê₃`). Then
`ω = a (σ²)'` with `σ = (1 - t)(t - ξ')` and `a ≠ 0`. -/
theorem IsMinimal.end_row_poly [CharZero K] {T : GTab K n} (hT : T.IsMinimal p) (hp : 8 ≤ p)
    (hD : T.b ᵥ* T.muHat 1 = 0)
    (hdim : ∀ j, 1 ≤ j → j ≤ 4 → finrank K (T.Fhat j) + 1 = j) {ξ' : K}
    (hξ' : ∀ i : Fin n, (i : ℕ) + 4 = n → T.c i = ξ') {v : Fin n → K} (hv0 : v ≠ 0)
    (hv5 : SupportedOn v 1 (n - 5)) {ω : K[X]} (hω : ω.natDegree ≤ 3)
    (hvω : v - T.b ᵥ* aeval T.C ω ∈ T.Fhat 3) :
    ∃ a : K, a ≠ 0 ∧ ω = a • derivative (((1 - X) * (X - Polynomial.C ξ')) ^ 2) := by
  have hS := T.refl_isMinimal hD hT
  have hdimS := eight_dimS hD hdim
  have h10 := hS.open_ten_le hp
  have hvE : v ∈ T.Ehat 3 := by
    have h := add_mem (T.Fhat_le_Ehat 3 hvω) (T.open_vecMul_aeval_mem_Ehat hω)
    rwa [sub_add_cancel] at h
  have hxE : reflVec n v ∈ (T.refl hD).E 3 := by
    rw [← T.map_Ehat_refl hD]
    exact ⟨v, hvE, rfl⟩
  have hx0 : reflVec n v ≠ 0 := by
    intro h
    apply hv0
    have h' := congrArg (reflVec n) h
    rwa [refl_reflVec_reflVec, map_zero] at h'
  have hx5 : ∀ i : Fin n, (i : ℕ) + 1 ≤ 5 → reflVec n v i = 0 := by
    intro i hi
    rw [reflVec_apply]
    apply hv5
    have := i.isLt
    simp only [Fin.val_rev]
    omega
  have hxP : reflVec n v - aeval (T.refl hD).C (ω.comp (1 - X)) *ᵥ (T.refl hD).η ∈
      (T.refl hD).F 3 := by
    rw [← T.reflVec_vecMul_aeval hD, ← map_sub, ← T.map_Fhat_refl hD]
    exact ⟨_, hvω, rfl⟩
  have hξ : ∀ i : Fin n, (i : ℕ) = 3 → (T.refl hD).c i = 1 - ξ' := by
    intro i hi
    have := i.isLt
    rw [refl_c_apply, hξ' i.rev (by simp only [Fin.val_rev]; omega)]
  obtain ⟨a, ha, hPa⟩ := hS.cor_g hp hdimS hξ hxE hx0 hx5
    ((eight_natDegree_comp_le ω).trans hω) hxP
  refine ⟨-a, neg_ne_zero.mpr ha, ?_⟩
  calc ω = (ω.comp (1 - X)).comp (1 - X) := (refl_comp_comp ω).symm
    _ = -a • derivative (((1 - X) * (X - Polynomial.C ξ')) ^ 2) := by
      rw [hPa, smul_comp, eight_g_comp, smul_neg, neg_smul]

end GTab

end RKShort

end
