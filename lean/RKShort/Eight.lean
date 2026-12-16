import RKShort.EndOpening
import RKShort.Algebra.Order8

/-!
# Order 8 needs at least 11 stages (`thm:eight`, TeX 756–795)

Blueprint: `lean/notes/short/eight_blueprint.md`.

Route (TeX 768–795): by `thm:count` (`count_even`, `q = 4`) a minimal tableau of order 8 has
`n ≥ 10`; if `n = 10`, the count is tight, so `D(1)` holds and `dim F_4 = 3`, hence
`dim F_j = j - 1` for `1 ≤ j ≤ 4` (`lem:growth`; `eight_dims`). The same holds for the reflection,
which is minimal of order 8 with 10 stages (`refl_isMinimal`), and gives `dim F̂_j = j - 1`
(`finrank_refl_F`). For such a tableau `S` with `ξ = c₄`, `ξ' = c₇` (`eight_half`):
`end_exists_row` and `end_row_poly` give a row `v ∈ Ê₃` on the first five stages with row polynomial
`a (σ²)' = -4a (1 - t)(t - ξ')(t - (1 + ξ')/2)`, and `five_stage_orth` (`k = 3`) makes
`(t - ξ)(t - ξ')(t - (1 + ξ')/2)` orthogonal to `ℙ₂` for `t (1 - t)`. Applied to the reflection
(nodes `1 - ξ'`, `1 - ξ`) and substituted `t ↦ 1 - t` (`orthTo_wt01_comp`), the same argument makes
`(t - ξ)(t - ξ')(t - ξ/2)` orthogonal; `order8_closing` gives the contradiction.

Helper lemmas carry the prefix `eight_`.
-/

open Matrix Module Polynomial

noncomputable section

namespace RKShort

variable {K : Type*} [Field K]

namespace GTab

variable {n : ℕ}

/-- A minimal tableau of order 8 with 10 stages: the count of `thm:count` is tight, so `D(1)` holds
and `dim F_j = j - 1` for `1 ≤ j ≤ 4` (TeX 768–770). -/
theorem IsMinimal.eight_dims [CharZero K] {S : GTab K 10} (hS : S.IsMinimal 8) :
    S.b ᵥ* S.muHat 1 = 0 ∧ ∀ j, 1 ≤ j → j ≤ 4 → finrank K (S.F j) + 1 = j := by
  have hc := (hS.count_even (q := 4) rfl (by norm_num)).1
  have h4 := hS.finrank_F_ge (j := 4) (by norm_num) (by norm_num)
  have hD : S.b ᵥ* S.muHat 1 = 0 := by
    by_contra h
    simp only [ne_eq, h, not_false_eq_true, ↓reduceIte] at hc
    omega
  simp only [ne_eq, hD, not_true_eq_false, ↓reduceIte] at hc
  have lt : ∀ j, 1 ≤ j → j ≤ 3 → finrank K (S.F j) < finrank K (S.F (j + 1)) := fun j h1 h3 =>
    Submodule.finrank_lt_finrank_of_lt
      (lt_of_le_of_ne (S.pair_F_mono (by omega)) (hS.F_ne_F_succ h1 (by omega)))
  have l1 : finrank K (S.F 1) < finrank K (S.F 2) := lt 1 le_rfl (by norm_num)
  have l2 : finrank K (S.F 2) < finrank K (S.F 3) := lt 2 (by norm_num) (by norm_num)
  have l3 : finrank K (S.F 3) < finrank K (S.F 4) := lt 3 (by norm_num) le_rfl
  refine ⟨hD, fun j h1 h4' => ?_⟩
  interval_cases j <;> omega

/-- One half of the proof of `thm:eight` (TeX 770–784): for a minimal tableau of order 8 with 10
stages, `ξ = c₄` and `ξ' = c₇` (indices `3`, `6`), the cubic `(t - ξ)(t - ξ')(t - (1 + ξ')/2)` is
orthogonal to `ℙ₂` for the weight `t (1 - t)`. -/
theorem IsMinimal.eight_half [CharZero K] {S : GTab K 10} (hS : S.IsMinimal 8) :
    OrthTo wt01 2 ((X - Polynomial.C (S.c 3)) * (X - Polynomial.C (S.c 6)) *
      (X - Polynomial.C ((1 + S.c 6) / 2))) := by
  obtain ⟨hD, hdimF⟩ := hS.eight_dims
  have hSr := S.refl_isMinimal hD hS
  have hdimH : ∀ j, 1 ≤ j → j ≤ 4 → finrank K (S.Fhat j) + 1 = j := fun j h1 h4 => by
    rw [← S.finrank_refl_F hD]
    exact hSr.eight_dims.2 j h1 h4
  obtain ⟨v, hvE, hv0, hv5⟩ := hS.end_exists_row (by norm_num) hD hdimH
  obtain ⟨x, hx, rfl⟩ := S.mem_Ehat_iff.1 hvE
  have hω := natDegree_rowPoly_le hx
  have hvω := S.row_sub_aeval_mem_Fhat hx
  obtain ⟨a, ha, hωa⟩ := hS.end_row_poly (by norm_num) hD hdimH (ξ' := S.c 6)
    (fun i hi => congrArg S.c (Fin.ext (by simp; omega))) hv0 hv5 hω hvω
  have horth := hS.five_stage_orth (by norm_num) hdimF (ξ := S.c 3)
    (fun i hi => congrArg S.c (Fin.ext (by simp; omega))) (k := 3) (by norm_num) hv5 hω hvω
  rw [hωa] at horth
  set ξ := S.c 3
  set ξ' := S.c 6
  set q : K[X] := Polynomial.C ((1 + ξ') / 2) with hqdef
  have hq : 2 * q = 1 + Polynomial.C ξ' := by
    rw [hqdef, ← map_ofNat Polynomial.C 2, ← Polynomial.C_mul, mul_div_cancel₀ _ two_ne_zero,
      Polynomial.C_add, Polynomial.C_1]
  intro r hr
  have key : X * (X - Polynomial.C ξ) *
      (a • derivative (((1 - X) * (X - Polynomial.C ξ')) ^ 2)) * r =
      Polynomial.C (-4 * a) * (wt01 * ((X - Polynomial.C ξ) * (X - Polynomial.C ξ') * (X - q)) * r) := by
    simp only [derivative_sq, derivative_mul, derivative_X, derivative_sub, derivative_C,
      derivative_one, smul_eq_C_mul, map_mul, map_neg, map_ofNat, wt01]
    linear_combination (-2 * Polynomial.C a * X * (1 - X) * (X - Polynomial.C ξ) *
      (X - Polynomial.C ξ') * r) * hq
  have h := horth r hr
  rw [key, ← smul_eq_C_mul, map_smul, smul_eq_mul] at h
  exact (mul_eq_zero.mp h).resolve_left (mul_ne_zero (by norm_num) ha)

/-- **`thm:eight`** (TeX 756–795): a minimal generalized tableau of order 8 over a field of
characteristic 0 has at least 11 stages. -/
theorem IsMinimal.eight [CharZero K] {T : GTab K n} (hT : T.IsMinimal 8) : 11 ≤ n := by
  have h10 := hT.open_ten_le (le_refl 8)
  by_contra hlt
  obtain rfl : n = 10 := by omega
  obtain ⟨hD, -⟩ := hT.eight_dims
  have h1 := hT.eight_half
  have h2 := (T.refl_isMinimal hD hT).eight_half
  have r3 : (T.refl hD).c 3 = 1 - T.c 6 := rfl
  have r6 : (T.refl hD).c 6 = 1 - T.c 3 := rfl
  rw [r3, r6, orthTo_wt01_comp] at h2
  have e : ((X - Polynomial.C (1 - T.c 6)) * (X - Polynomial.C (1 - T.c 3)) *
      (X - Polynomial.C ((1 + (1 - T.c 3)) / 2))).comp (1 - X) =
      (-1 : K) • ((X - Polynomial.C (T.c 3)) * (X - Polynomial.C (T.c 6)) *
        (X - Polynomial.C (T.c 3 / 2))) := by
    rw [show (1 + (1 - T.c 3)) / 2 = 1 - T.c 3 / 2 by ring, neg_one_smul]
    simp only [mul_comp, sub_comp, X_comp, C_comp, one_comp, map_sub, map_one]
    ring
  rw [e, orthTo_smul_iff (by norm_num)] at h2
  exact order8_closing K _ _ h1 h2

/-- **`thm:eight`** for every generalized tableau of order 8 with `s` stages: `s ≥ 11`. -/
theorem HasOrder.eight [CharZero K] {s : ℕ} {T : GTab K s} (hT : T.HasOrder 8) : 11 ≤ s := by
  obtain ⟨m, hm, T', hT'⟩ := exists_isMinimal T hT
  have := hT'.eight
  omega

end GTab

/-- **`thm:eight`** for classical explicit methods (TeX 756–762): a strictly lower triangular `M`
with weights `b` satisfying the caterpillar conditions through order 8 has at least 11 stages. -/
theorem classical_eight [CharZero K] {s : ℕ} {M : Matrix (Fin s) (Fin s) K}
    (hM : RK.StrictLower M) {b : Fin s → K} (h : RK.MCaterpillarOrder M b 8) : 11 ≤ s :=
  ((hasOrder_classicalTab_iff M hM b 8).2 h).eight

end RKShort

end
