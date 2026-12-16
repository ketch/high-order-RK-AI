import RKShort.NineSetup
import RKShort.NineCases
import RKShort.TenDefs

/-!
# `thm:ten`, Steps 1–4 (TeX 950–1032)

`writeup/proof/short_proofs.tex`, Section "Order 10", over any field of characteristic 0: for a
minimal generalized tableau of order 10 with `n = 14` stages,

* the equality case of eq:fourteen (TeX 956–958): `D(1)` (`IsMinimal.ten_D1`) and
  `dim F_j = dim F̂_j = j - 1` for `1 ≤ j ≤ 4` (`IsMinimal.ten_dims`);
* Step 1 (TeX 961–967): nodes `ξ = c₄ = c₅`, `ξ' = c₁₀ = c₁₁`, the column `x` and the row `v`
  (`IsMinimal.ten_setup`, packaged in the structure `TenSetup`); `v A² x = -N`
  (`HasOrder.ten_vA2x`) and `v A³ x = -E` (`HasOrder.ten_vA3x`);
* Step 2 (TeX 990–1016): eq:noshort (`IsMinimal.ten_noshort`, reflected
  `IsMinimal.ten_noshort_col`), the path formula `v A³ x = v₉ a₉₈ a₈₇ a₇₆ x₆` (`ten_path`), and, if `E ≠ 0`, `c₆ = c₇`
  (`IsMinimal.ten_c67`) and `c₈ = c₉` (`IsMinimal.ten_c89`, by reflection, with
  `E(1 - ξ', 1 - ξ) = E(ξ, ξ')`, `tenA_tenE_refl`); the supports of `V = v (C - β)` and
  `X = (C - α) x` (`ten_V_supp`, `ten_X_supp`);
* Step 3 (TeX 1018–1026): eq:quintics (`IsMinimal.ten_quintic_half`, `IsMinimal.ten_quintics`);
* Step 4 (TeX 1028–1032): eq:ba, `(β - α) N = 2 E` (`HasOrder.ten_ba`);
* Steps 1–4 together: `IsMinimal.ten_steps`.

The hypothesis `E ≠ 0` (TeX 966: `E > 0` over `ℝ`) is used only where Step 2 needs it.

Indices are 0-based (`Fin 14`): TeX stage `i` is index `i - 1`, so `ξ = c₄` is `T.c 3`,
`ξ' = c₁₀` is `T.c 9`, `a₇₆` is `T.A 6 5`, `c₆, c₇, c₈, c₉` are `T.c 5, T.c 6, T.c 7, T.c 8`, and
`x₆` is `x 5`. Supports use `SupportedOn` (stages from 1).

Blueprint: `lean/notes/short/tenA_blueprint.md`. Helper lemmas carry the prefix `tenA_`.
-/

open Matrix Module Polynomial

noncomputable section

namespace RKShort

variable {K : Type*} [Field K]

/-- The reflection preserves `E`: `E(1 - ξ', 1 - ξ) = E(ξ, ξ')` (used for "by reflection
`c₈ = c₉`", TeX 1015; substitute `t ↦ 1 - t` and use `⟨σ² J ϑ²⟩ = ⟨(J^* σ²) ϑ²⟩`). -/
theorem tenA_tenE_refl [CharZero K] (ξ ξ' : K) : tenE (1 - ξ') (1 - ξ) = tenE ξ ξ' := by
  have hs : (tenSigma (1 - ξ)).comp (1 - X) = -tenTheta ξ := by
    simp only [tenSigma, tenTheta, mul_comp, sub_comp, one_comp, X_comp, C_comp, map_sub, map_one]
    ring
  have ht : (tenTheta (1 - ξ')).comp (1 - X) = -tenSigma ξ' := by
    simp only [tenSigma, tenTheta, mul_comp, sub_comp, one_comp, X_comp, C_comp, map_sub, map_one]
    ring
  unfold tenE
  rw [← refl_ang_comp, mul_comp, pow_comp, hs, ← refl_Jstar_comp, pow_comp, ht, neg_sq, neg_sq,
    ang_mul_polyJ, mul_comm]

/-- `x - P(C) η ∈ F_m`, `deg P ≤ m` ⇒ `A x - (J P)(C) η ∈ F_{m+1}`. -/
theorem tenA_A_step {n : ℕ} (T : GTab K n) {m : ℕ} {y : Fin n → K} {P : K[X]}
    (hP : P.natDegree ≤ m) (hy : y - aeval T.C P *ᵥ T.η ∈ T.F m) :
    T.A *ᵥ y - aeval T.C (RK.polyJ P) *ᵥ T.η ∈ T.F (m + 1) := by
  have e : T.A *ᵥ y - aeval T.C (RK.polyJ P) *ᵥ T.η =
      T.A *ᵥ (y - aeval T.C P *ᵥ T.η) +
        (T.A *ᵥ (aeval T.C P *ᵥ T.η) - aeval T.C (RK.polyJ P) *ᵥ T.η) := by
    rw [mulVec_sub]; abel
  rw [e]
  exact add_mem (T.A_mulVec_mem_F hy) (T.pair_A_aeval_sub_mem_F hP)

/-- `t J - J t = J²` on columns, degree `m` version of `ninea_comm_mem_F`:
`(C A - A C - A²) y ∈ F_{m+2}` for `y - P(C) η ∈ F_m`, `deg P ≤ m`. -/
theorem tenA_comm_mem_F [CharZero K] {n : ℕ} (T : GTab K n) {m : ℕ} {y : Fin n → K} {P : K[X]}
    (hP : P.natDegree ≤ m) (hy : y - aeval T.C P *ᵥ T.η ∈ T.F m) :
    T.C *ᵥ (T.A *ᵥ y) - T.A *ᵥ (T.C *ᵥ y) - T.A *ᵥ (T.A *ᵥ y) ∈ T.F (m + 2) := by
  obtain ⟨f, hf, rfl⟩ : ∃ f ∈ T.F m, y = f + aeval T.C P *ᵥ T.η := ⟨_, hy, by abel⟩
  have hJP : (RK.polyJ P).natDegree ≤ m + 1 := (pair_natDegree_polyJ_le P).trans (by omega)
  have hXP : (X * P).natDegree ≤ m + 1 := (pair_natDegree_X_mul_le P).trans (by omega)
  have h1 := T.pair_A_aeval_sub_mem_F hP
  have h2 := T.pair_A_aeval_sub_mem_F hJP
  have h3 := T.pair_A_aeval_sub_mem_F hXP
  have hCz : T.C *ᵥ (aeval T.C P *ᵥ T.η) = aeval T.C (X * P) *ᵥ T.η := by
    rw [map_mul, aeval_X, mulVec_mulVec]
  have hpoly : T.C *ᵥ (aeval T.C (RK.polyJ P) *ᵥ T.η) - aeval T.C (RK.polyJ (X * P)) *ᵥ T.η -
      aeval T.C (RK.polyJ (RK.polyJ P)) *ᵥ T.η = 0 := by
    have hCX : T.C *ᵥ (aeval T.C (RK.polyJ P) *ᵥ T.η) = aeval T.C (X * RK.polyJ P) *ᵥ T.η := by
      rw [map_mul, aeval_X, mulVec_mulVec]
    rw [hCX, RK.polyJ_X_mul, map_sub, sub_mulVec]
    abel
  have key : T.C *ᵥ (T.A *ᵥ (f + aeval T.C P *ᵥ T.η)) -
      T.A *ᵥ (T.C *ᵥ (f + aeval T.C P *ᵥ T.η)) - T.A *ᵥ (T.A *ᵥ (f + aeval T.C P *ᵥ T.η)) =
      (T.C *ᵥ (T.A *ᵥ f) - T.A *ᵥ (T.C *ᵥ f) - T.A *ᵥ (T.A *ᵥ f)) +
        T.C *ᵥ (T.A *ᵥ (aeval T.C P *ᵥ T.η) - aeval T.C (RK.polyJ P) *ᵥ T.η) -
        (T.A *ᵥ (aeval T.C (X * P) *ᵥ T.η) - aeval T.C (RK.polyJ (X * P)) *ᵥ T.η) -
        T.A *ᵥ (T.A *ᵥ (aeval T.C P *ᵥ T.η) - aeval T.C (RK.polyJ P) *ᵥ T.η) -
        (T.A *ᵥ (aeval T.C (RK.polyJ P) *ᵥ T.η) - aeval T.C (RK.polyJ (RK.polyJ P)) *ᵥ T.η) +
        (T.C *ᵥ (aeval T.C (RK.polyJ P) *ᵥ T.η) - aeval T.C (RK.polyJ (X * P)) *ᵥ T.η -
          aeval T.C (RK.polyJ (RK.polyJ P)) *ᵥ T.η) := by
    simp only [mulVec_add, mulVec_sub, hCz]
    abel
  rw [key, hpoly, add_zero]
  refine sub_mem (sub_mem (sub_mem (add_mem ?_ (T.C_mulVec_mem_F h1)) h3)
    (T.A_mulVec_mem_F h1)) h2
  exact sub_mem (sub_mem (T.C_mulVec_mem_F (T.A_mulVec_mem_F hf))
    (T.A_mulVec_mem_F (T.C_mulVec_mem_F hf))) (T.A_mulVec_mem_F (T.A_mulVec_mem_F hf))

/-- A shifted row: `u - b P(C) ∈ F̂_k` ⇒ `(u C - z u) - b ((t - z) P)(C) ∈ F̂_{k+1}`. -/
theorem tenA_row_shift {n : ℕ} (T : GTab K n) {k : ℕ} {u : Fin n → K} {P : K[X]} (z : K)
    (hu : u - T.b ᵥ* aeval T.C P ∈ T.Fhat k) :
    u ᵥ* T.C - z • u - T.b ᵥ* aeval T.C ((X - Polynomial.C z) * P) ∈ T.Fhat (k + 1) := by
  have e : u ᵥ* T.C - z • u - T.b ᵥ* aeval T.C ((X - Polynomial.C z) * P) =
      (u - T.b ᵥ* aeval T.C P) ᵥ* T.C - z • (u - T.b ᵥ* aeval T.C P) := by
    rw [mul_comm (X - Polynomial.C z), map_mul, map_sub, aeval_X, aeval_C,
      Algebra.algebraMap_eq_smul_one, Matrix.mul_sub, Matrix.mul_smul, Matrix.mul_one,
      vecMul_sub, vecMul_smul, ← vecMul_vecMul, sub_vecMul, smul_sub]
    abel
  rw [e]
  exact sub_mem (T.vecMul_C_mem_Fhat hu) (Submodule.smul_mem _ z (T.pair_Fhat_mono (by omega) hu))

/-- `(A y)_{m+1} = a_{m+1,m} y_m` if `y` vanishes below index `m` (indices from 0). -/
theorem tenA_A_entry {n : ℕ} (T : GTab K n) {y : Fin n → K} {m : ℕ} (hm : m + 1 < n)
    (hy : ∀ j : Fin n, (j : ℕ) < m → y j = 0) :
    (T.A *ᵥ y) ⟨m + 1, hm⟩ = T.A ⟨m + 1, hm⟩ ⟨m, by omega⟩ * y ⟨m, by omega⟩ := by
  simp only [mulVec, dotProduct]
  rw [Finset.sum_eq_single ⟨m, by omega⟩]
  · intro j _ hj
    have hj' : (j : ℕ) ≠ m := fun h => hj (Fin.ext h)
    by_cases hjm : (j : ℕ) < m
    · rw [hy j hjm, mul_zero]
    · rw [T.strictLower _ _ (Fin.le_iff_val_le_val.mpr (show m + 1 ≤ (j : ℕ) by omega)),
        zero_mul]
  · simp

/-- A row of `Ê₄` (order 10) that vanishes off stage 1 is zero (as `ninea_e1`, TeX 994–996). -/
theorem tenA_e1 [CharZero K] {n : ℕ} {T : GTab K n} (hT : T.IsMinimal 10) {v : Fin n → K}
    (hv : v ∈ T.Ehat 4) (hv1 : ∀ i : Fin n, (i : ℕ) ≠ 0 → v i = 0) : v = 0 := by
  have hn : 0 < n := hT.pos (by norm_num)
  have hc := hT.c_first hn
  have hη := hT.eta_first_ne hn
  obtain ⟨y, hy, rfl⟩ := (T.mem_Ehat_iff).1 hv
  have hω := natDegree_rowPoly_le hy
  have hvω := T.row_sub_aeval_mem_Fhat hy
  have hpair : ∀ P : K[X], P.natDegree ≤ 5 →
      T.row y ⬝ᵥ (aeval T.C P *ᵥ T.η) = ang (rowPoly y * P) := fun P hP =>
    hT.1.open_row_pair (k := 4) (ℓ := 5) (by norm_num) hω hvω hP
      (by rw [sub_self]; exact zero_mem _)
  have hdot : ∀ z : Fin n → K, T.row y ⬝ᵥ z = T.row y ⟨0, hn⟩ * z ⟨0, hn⟩ := by
    intro z
    rw [dotProduct, Finset.sum_eq_single ⟨0, hn⟩]
    · intro b _ hb
      rw [hv1 b (fun h => hb (Fin.ext h)), zero_mul]
    · simp
  have hω0 : rowPoly y = 0 := by
    refine orthTo_eq_zero 1 0 4 hω fun r hr => ?_
    have h := hpair (X * r) ((pair_natDegree_X_mul_le r).trans (by omega))
    rw [hdot, map_mul, aeval_X, ← mulVec_mulVec, T.C_mulVec, hc, zero_mul, mul_zero] at h
    rw [show X ^ 1 * (1 - X) ^ 0 * rowPoly y * r = rowPoly y * (X * r) by ring]
    exact h.symm
  have h1 := hpair 1 (by simp)
  rw [hdot, hω0, zero_mul, map_zero, map_one, one_mulVec] at h1
  have h0 : T.row y ⟨0, hn⟩ = 0 := (mul_eq_zero.mp h1).resolve_right hη
  funext i
  by_cases hi : (i : ℕ) = 0
  · rw [show i = ⟨0, hn⟩ from Fin.ext hi, h0]; rfl
  · exact hv1 i hi

/-- A zero row of `Ê₄` has zero row polynomial (order 10): `⟨P Q⟩ = 0` for `deg Q ≤ 5`. -/
theorem tenA_rowpoly_zero [CharZero K] {n : ℕ} {T : GTab K n} (hT : T.HasOrder 10) {P : K[X]}
    (hP : P.natDegree ≤ 4) (h : 0 - T.b ᵥ* aeval T.C P ∈ T.Fhat 4) : P = 0 := by
  refine orthTo_eq_zero 0 0 4 hP fun r hr => ?_
  have e := hT.open_row_pair (k := 4) (ℓ := 5) (by norm_num) hP h (z := aeval T.C r *ᵥ T.η)
    (hr.trans (by norm_num)) (by rw [sub_self]; exact zero_mem _)
  rw [zero_dotProduct] at e
  rw [show X ^ 0 * (1 - X) ^ 0 * P * r = P * r by ring]
  exact e.symm

/-- The row polynomials `-σ²` and `(t - c)(σ²)'` are linearly independent when `ξ' ≠ 1`
(TeX 1001–1002). -/
theorem tenA_indep [CharZero K] {ξ' c a₁ a₂ : K} (hξ' : ξ' ≠ 1)
    (h : a₁ • (-tenSigma ξ' ^ 2) + a₂ • ((X - Polynomial.C c) * derivative (tenSigma ξ' ^ 2)) = 0) :
    a₁ = 0 ∧ a₂ = 0 := by
  have hσ : tenSigma ξ' ≠ 0 := by
    unfold tenSigma
    refine mul_ne_zero (fun h0 => ?_) (X_sub_C_ne_zero ξ')
    have := congrArg (eval 0) h0
    simp at this
  have hd : derivative (tenSigma ξ' ^ 2) =
      2 * tenSigma ξ' * (1 + Polynomial.C ξ' - 2 * X) := nineb_omega_eq ξ'
  rw [hd, smul_eq_C_mul, smul_eq_C_mul] at h
  have hcof : Polynomial.C a₁ * (-tenSigma ξ') + Polynomial.C a₂ * ((X - Polynomial.C c) *
      (2 * (1 + Polynomial.C ξ' - 2 * X))) = 0 := by
    have h' : tenSigma ξ' * (Polynomial.C a₁ * (-tenSigma ξ') + Polynomial.C a₂ *
        ((X - Polynomial.C c) * (2 * (1 + Polynomial.C ξ' - 2 * X)))) = 0 := by
      rw [← h]; ring
    exact (mul_eq_zero.mp h').resolve_left hσ
  have e1 := congrArg (eval 1) hcof
  have e2 := congrArg (eval ξ') hcof
  simp only [tenSigma, eval_add, eval_mul, eval_neg, eval_C, eval_X, eval_sub, eval_one,
    eval_ofNat, eval_zero] at e1 e2
  have k1 : (2 * a₂) * ((1 - c) * (ξ' - 1)) = 0 := by linear_combination e1
  have k2 : (2 * a₂) * ((ξ' - c) * (1 - ξ')) = 0 := by linear_combination e2
  have ha₂ : a₂ = 0 := by
    by_contra hne
    have h2 : (2 * a₂) ≠ 0 := mul_ne_zero two_ne_zero hne
    have hx1 : ξ' - 1 ≠ 0 := sub_ne_zero.mpr hξ'
    have hx2 : 1 - ξ' ≠ 0 := sub_ne_zero.mpr (Ne.symm hξ')
    have hc1 : 1 - c = 0 :=
      (mul_eq_zero.mp ((mul_eq_zero.mp k1).resolve_left h2)).resolve_right hx1
    have hc2 : ξ' - c = 0 :=
      (mul_eq_zero.mp ((mul_eq_zero.mp k2).resolve_left h2)).resolve_right hx2
    exact hξ' (by linear_combination hc2 - hc1)
  refine ⟨?_, ha₂⟩
  rw [ha₂, map_zero] at hcof
  have h3 : Polynomial.C a₁ * tenSigma ξ' = 0 := by linear_combination -hcof
  exact Polynomial.C_eq_zero.mp ((mul_eq_zero.mp h3).resolve_right hσ)

namespace GTab

/-- `dim F₄ ≤ 3` ⇒ `dim F_j = j - 1` for `1 ≤ j ≤ 4` (order 10; strict growth, as `ninea_dimsF`). -/
theorem tenA_dims_of_F4 [CharZero K] {n : ℕ} {T : GTab K n} (hT : T.IsMinimal 10)
    (h4 : finrank K (T.F 4) ≤ 3) : ∀ j, 1 ≤ j → j ≤ 4 → finrank K (T.F j) + 1 = j := by
  have hlt : ∀ j, 1 ≤ j → j ≤ 3 → finrank K (T.F j) < finrank K (T.F (j + 1)) := fun j h1 h3 =>
    Submodule.finrank_lt_finrank_of_lt
      (lt_of_le_of_ne (T.pair_F_mono (by omega)) (hT.F_ne_F_succ h1 (by omega)))
  have l1 : finrank K (T.F 1) < finrank K (T.F 2) := hlt 1 (by norm_num) (by norm_num)
  have l2 : finrank K (T.F 2) < finrank K (T.F 3) := hlt 2 (by norm_num) (by norm_num)
  have l3 : finrank K (T.F 3) < finrank K (T.F 4) := hlt 3 (by norm_num) (by norm_num)
  intro j h1 h4'
  interval_cases j <;> omega

/-! ## The equality case of eq:fourteen (TeX 956–958) -/

/-- **`thm:ten`, equality in eq:fourteen** (TeX 956–957): a minimal generalized tableau of order 10
with 14 stages satisfies `D(1)`, `b μ̂₁ = 0`. -/
theorem IsMinimal.ten_D1 [CharZero K] {T : GTab K 14} (hT : T.IsMinimal 10) :
    T.b ᵥ* T.muHat 1 = 0 := by
  obtain ⟨h1, h2, h3⟩ := hT.fourteen_count
  by_contra h
  simp only [ne_eq, h, not_false_eq_true, ite_true] at h3
  omega

/-- **`thm:ten`, dimensions** (TeX 956–958): for a minimal generalized tableau of order 10 with 14
stages, `dim F_j = j - 1` and `dim F̂_j = j - 1` for `1 ≤ j ≤ 4` (the hypotheses of `lem:opening`,
`cor:g`, `lem:six` and of their reflected forms). -/
theorem IsMinimal.ten_dims [CharZero K] {T : GTab K 14} (hT : T.IsMinimal 10) :
    (∀ j, 1 ≤ j → j ≤ 4 → finrank K (T.F j) + 1 = j) ∧
      ∀ j, 1 ≤ j → j ≤ 4 → finrank K (T.Fhat j) + 1 = j := by
  have hD := hT.ten_D1
  obtain ⟨c1, c2, -⟩ := hT.fourteen_count
  have hS := T.refl_isMinimal hD hT
  obtain ⟨s1, s2, -⟩ := hS.fourteen_count
  have hD' := T.refl_D1 hD
  have eF : finrank K ((T.refl hD).Fhat 4) = finrank K (T.F 4) := by
    have := (T.refl hD).finrank_refl_F hD' 4
    rw [ninea_refl_refl T hD hD'] at this
    exact this.symm
  have eS : ∀ j, finrank K ((T.refl hD).F j) = finrank K (T.Fhat j) := fun j =>
    T.finrank_refl_F hD j
  refine ⟨tenA_dims_of_F4 hT (by omega), fun j h1 h4 => ?_⟩
  have := tenA_dims_of_F4 hS (by rw [eS]; omega) j h1 h4
  rwa [eS] at this

/-! ## Step 1: the row and the column (TeX 960–967) -/

/-- The data of Step 1 of `thm:ten` (TeX 958–963) for nodes `ξ`, `ξ'`, a column `x` and a row `v`
(stages from 1, indices one less):

* `ξ = c₄ = c₅`, `ξ ≠ 0` (`lem:opening`); `ξ' = c₁₀ = c₁₁`, `ξ' ≠ 1` (reflected `lem:opening`);
* `x ≠ 0` in `E₃` on stages `6, …, 14`, with polynomial `(ϑ²)'`, `ϑ = t (t - ξ)` (`tenTheta ξ`);
* `v ≠ 0` in `Ê₃` on stages `1, …, 9`, with row polynomial `(σ²)'`, `σ = (1 - t)(t - ξ')`
  (`tenSigma ξ'`). -/
structure TenSetup (T : GTab K 14) (ξ ξ' : K) (x v : Fin 14 → K) : Prop where
  /-- `c₄ = ξ`. -/
  c4 : T.c 3 = ξ
  /-- `c₅ = ξ`. -/
  c5 : T.c 4 = ξ
  /-- `ξ ≠ 0`. -/
  xi_ne : ξ ≠ 0
  /-- `c₁₀ = ξ'`. -/
  c10 : T.c 9 = ξ'
  /-- `c₁₁ = ξ'`. -/
  c11 : T.c 10 = ξ'
  /-- `ξ' ≠ 1`. -/
  xi'_ne : ξ' ≠ 1
  /-- `x ∈ E₃`. -/
  x_mem : x ∈ T.E 3
  /-- `x ≠ 0`. -/
  x_ne : x ≠ 0
  /-- `x` vanishes on stages `1, …, 5`. -/
  x_supp : SupportedOn x 6 14
  /-- `x` has polynomial `(ϑ²)'`. -/
  x_poly : x - aeval T.C (derivative (tenTheta ξ ^ 2)) *ᵥ T.η ∈ T.F 3
  /-- `v ∈ Ê₃`. -/
  v_mem : v ∈ T.Ehat 3
  /-- `v ≠ 0`. -/
  v_ne : v ≠ 0
  /-- `v` vanishes on stages `10, …, 14`. -/
  v_supp : SupportedOn v 1 9
  /-- `v` has row polynomial `(σ²)'`. -/
  v_poly : v - T.b ᵥ* aeval T.C (derivative (tenSigma ξ' ^ 2)) ∈ T.Fhat 3

/-- **`thm:ten`, Step 1** (TeX 958–963): a minimal generalized tableau of order 10 with 14 stages
has nodes `ξ`, `ξ'`, a column `x` and a row `v` as in `TenSetup`. -/
theorem IsMinimal.ten_setup [CharZero K] {T : GTab K 14} (hT : T.IsMinimal 10) :
    ∃ (ξ ξ' : K) (x v : Fin 14 → K), T.TenSetup ξ ξ' x v := by
  obtain ⟨hdF, hdFh⟩ := hT.ten_dims
  have hD := hT.ten_D1
  obtain ⟨-, ξ, hξ0, hc45, -⟩ := hT.opening (by norm_num) hdF
  obtain ⟨-, ξ', hξ'1, hc1011⟩ := hT.end_opening (by norm_num) hD hdFh
  -- the column (TeX 961)
  obtain ⟨x0, hx0E, hx00, hx05⟩ :=
    hT.open_exists_col (by norm_num) (hdF 3 (by norm_num) (by norm_num))
  obtain ⟨y, hy, hyx⟩ := (T.mem_E_iff).1 hx0E
  have hP := natDegree_colPoly_le hy
  have hxP : x0 - aeval T.C (colPoly y) *ᵥ T.η ∈ T.F 3 := hyx ▸ T.col_sub_aeval_mem_F hy
  obtain ⟨a, ha, hPa⟩ :=
    hT.cor_g (by norm_num) hdF (fun i hi => hc45 i (Or.inl hi)) hx0E hx00 hx05 hP hxP
  have hx_poly : a⁻¹ • x0 - aeval T.C (derivative ((X * (X - Polynomial.C ξ)) ^ 2)) *ᵥ T.η ∈
      T.F 3 := by
    have e : a⁻¹ • (x0 - aeval T.C (colPoly y) *ᵥ T.η) =
        a⁻¹ • x0 - aeval T.C (derivative ((X * (X - Polynomial.C ξ)) ^ 2)) *ᵥ T.η := by
      rw [hPa, map_smul, smul_mulVec, smul_sub, smul_smul, inv_mul_cancel₀ ha, one_smul]
    rw [← e]
    exact Submodule.smul_mem _ _ hxP
  -- the row (TeX 962)
  obtain ⟨v0, hv0E, hv00, hv05⟩ := hT.end_exists_row (by norm_num) hD hdFh
  obtain ⟨z, hz, hzv⟩ := (T.mem_Ehat_iff).1 hv0E
  have hω := natDegree_rowPoly_le hz
  have hvω : v0 - T.b ᵥ* aeval T.C (rowPoly z) ∈ T.Fhat 3 := hzv ▸ T.row_sub_aeval_mem_Fhat hz
  obtain ⟨b, hb, hωb⟩ :=
    hT.end_row_poly (by norm_num) hD hdFh (fun i hi => hc1011 i (Or.inl hi)) hv00 hv05 hω hvω
  have hv_poly : b⁻¹ • v0 -
      T.b ᵥ* aeval T.C (derivative (((1 - X) * (X - Polynomial.C ξ')) ^ 2)) ∈ T.Fhat 3 := by
    have e : b⁻¹ • (v0 - T.b ᵥ* aeval T.C (rowPoly z)) =
        b⁻¹ • v0 - T.b ᵥ* aeval T.C (derivative (((1 - X) * (X - Polynomial.C ξ')) ^ 2)) := by
      rw [hωb, map_smul, vecMul_smul, smul_sub, smul_smul, inv_mul_cancel₀ hb, one_smul]
    rw [← e]
    exact Submodule.smul_mem _ _ hvω
  exact ⟨ξ, ξ', a⁻¹ • x0, b⁻¹ • v0,
    { c4 := hc45 3 (Or.inl rfl)
      c5 := hc45 4 (Or.inr rfl)
      xi_ne := hξ0
      c10 := hc1011 9 (Or.inr rfl)
      c11 := hc1011 10 (Or.inl rfl)
      xi'_ne := hξ'1
      x_mem := Submodule.smul_mem _ _ hx0E
      x_ne := smul_ne_zero (inv_ne_zero ha) hx00
      x_supp := fun i hi => by
        have := i.isLt
        simp [hx05 i (by omega)]
      x_poly := hx_poly
      v_mem := Submodule.smul_mem _ _ hv0E
      v_ne := smul_ne_zero (inv_ne_zero hb) hv00
      v_supp := fun i hi => by simp [hv05 i (by omega)]
      v_poly := hv_poly }⟩

/-- **`v A² x = -N`** (TeX 1030, "as in eq:square"; `3 + 2 + 3 ≤ 9`). -/
theorem HasOrder.ten_vA2x [CharZero K] {T : GTab K 14} (hT : T.HasOrder 10) {ξ ξ' : K}
    {x v : Fin 14 → K} (h : T.TenSetup ξ ξ' x v) :
    v ⬝ᵥ (T.A *ᵥ (T.A *ᵥ x)) = -tenN ξ ξ' := by
  have hx : x - aeval T.C (derivative ((X * (X - Polynomial.C ξ)) ^ 2)) *ᵥ T.η ∈ T.F 3 :=
    h.x_poly
  have hv : v - T.b ᵥ* aeval T.C (derivative (((1 - X) * (X - Polynomial.C ξ')) ^ 2)) ∈
      T.Fhat 3 := h.v_poly
  have hJg : RK.polyJ (derivative ((X * (X - Polynomial.C ξ)) ^ 2)) =
      (X * (X - Polynomial.C ξ)) ^ 2 := by
    rw [open_polyJ_derivative]; simp
  have h1 := tenA_A_step T (ninea_deg_g ξ) hx
  rw [hJg] at h1
  have h2 := tenA_A_step T (ninea_deg_sq ξ) h1
  have hJ5 : (RK.polyJ ((X * (X - Polynomial.C ξ)) ^ 2)).natDegree ≤ 5 :=
    (pair_natDegree_polyJ_le _).trans (by have := ninea_deg_sq ξ; omega)
  rw [hT.open_row_pair (k := 3) (ℓ := 5) (by norm_num) (ninea_deg_omega ξ') hv hJ5 h2, ninea_ibp,
    open_derivative_polyJ]
  simp [ninea_polyJ_eval_zero, tenN, tenSigma, tenTheta]

/-- **`v A³ x = -E`** (TeX 1010): `v A³ x = ⟨(σ²)' J²(ϑ²)⟩ = -⟨σ² J(ϑ²)⟩` (`3 + 3 + 3 ≤ 9`). -/
theorem HasOrder.ten_vA3x [CharZero K] {T : GTab K 14} (hT : T.HasOrder 10) {ξ ξ' : K}
    {x v : Fin 14 → K} (h : T.TenSetup ξ ξ' x v) :
    v ⬝ᵥ (T.A *ᵥ (T.A *ᵥ (T.A *ᵥ x))) = -tenE ξ ξ' := by
  have hx : x - aeval T.C (derivative ((X * (X - Polynomial.C ξ)) ^ 2)) *ᵥ T.η ∈ T.F 3 :=
    h.x_poly
  have hv : v - T.b ᵥ* aeval T.C (derivative (((1 - X) * (X - Polynomial.C ξ')) ^ 2)) ∈
      T.Fhat 3 := h.v_poly
  have hJg : RK.polyJ (derivative ((X * (X - Polynomial.C ξ)) ^ 2)) =
      (X * (X - Polynomial.C ξ)) ^ 2 := by
    rw [open_polyJ_derivative]; simp
  have h1 := tenA_A_step T (ninea_deg_g ξ) hx
  rw [hJg] at h1
  have h2 := tenA_A_step T (ninea_deg_sq ξ) h1
  have hJ5 : (RK.polyJ ((X * (X - Polynomial.C ξ)) ^ 2)).natDegree ≤ 5 :=
    (pair_natDegree_polyJ_le _).trans (by have := ninea_deg_sq ξ; omega)
  have h3 := tenA_A_step T hJ5 h2
  have hJ6 : (RK.polyJ (RK.polyJ ((X * (X - Polynomial.C ξ)) ^ 2))).natDegree ≤ 6 :=
    (pair_natDegree_polyJ_le _).trans (by omega)
  rw [hT.open_row_pair (k := 3) (ℓ := 6) (by norm_num) (ninea_deg_omega ξ') hv hJ6 h3, ninea_ibp,
    open_derivative_polyJ]
  simp [ninea_polyJ_eval_zero, tenE, tenSigma, tenTheta]

/-! ## Step 2: the nodes come in pairs (TeX 990–1016) -/

/-- **eq:noshort** (TeX 992–997): for a minimal generalized tableau of order 10 with 14 stages, a
row in `Ê₄` that lives on stages `1, …, 6` is zero. -/
theorem IsMinimal.ten_noshort [CharZero K] {T : GTab K 14} (hT : T.IsMinimal 10) {u : Fin 14 → K}
    (hu : u ∈ T.Ehat 4) (hs : SupportedOn u 1 6) : u = 0 := by
  have hn0 : 0 < 14 := by norm_num
  have hc := hT.c_first hn0
  have hr : restrH u = 0 := by
    refine hT.six_eq_zero (by norm_num) hT.ten_dims.1 (fun i hi => ?_) (fun x hx => ?_)
    · unfold restrH
      split_ifs with h
      · rfl
      · exact hs i (fun h' => hi ⟨by omega, h'.2⟩)
    · rw [open_restrH_dot hn0 (T.F_apply_zero hn0 hc hx)]
      exact hT.1.Ehat_orth_F (k := 4) (ℓ := 5) (by norm_num) u hu x hx
  refine tenA_e1 hT hu fun i hi => ?_
  have := congrFun hr i
  simpa [restrH, hi] using this

/-- **eq:noshort, reflected** (TeX 997): a column in `E₄` that lives on stages `9, …, 14` is
zero. -/
theorem IsMinimal.ten_noshort_col [CharZero K] {T : GTab K 14} (hT : T.IsMinimal 10)
    {y : Fin 14 → K} (hy : y ∈ T.E 4) (hs : SupportedOn y 9 14) : y = 0 := by
  have hD := hT.ten_D1
  have hS := T.refl_isMinimal hD hT
  have h0 := hS.ten_noshort (ninea_reflVec_mem_Ehat T hD hy) (fun i hi => by
    rw [reflVec_apply]
    exact hs _ (by have := i.isLt; rw [Fin.val_rev]; omega))
  rw [← refl_reflVec_reflVec y, h0, map_zero]

/-- **The single path** (TeX 1008–1010): for `x` on stages `6, …, 14` and `v` on stages `1, …, 9`,
`v A³ x = v₉ a₉₈ a₈₇ a₇₆ x₆`. -/
theorem ten_path (T : GTab K 14) {x v : Fin 14 → K} (hx : SupportedOn x 6 14)
    (hv : SupportedOn v 1 9) :
    v ⬝ᵥ (T.A *ᵥ (T.A *ᵥ (T.A *ᵥ x))) = v 8 * T.A 8 7 * T.A 7 6 * T.A 6 5 * x 5 := by
  have hx5 : ∀ j : Fin 14, (j : ℕ) < 5 → x j = 0 := fun j hj => hx j (by omega)
  have z1 := T.open_A_vanish (m := 5) hx5
  have z2 := T.open_A_vanish (m := 6) (fun j hj => z1 j (by omega))
  have z3 := T.open_A_vanish (m := 7) (fun j hj => z2 j (by omega))
  have e1 : (T.A *ᵥ x) 6 = T.A 6 5 * x 5 := tenA_A_entry T (m := 5) (by norm_num) hx5
  have e2 : (T.A *ᵥ (T.A *ᵥ x)) 7 = T.A 7 6 * (T.A *ᵥ x) 6 :=
    tenA_A_entry T (m := 6) (by norm_num) (fun j hj => z1 j (by omega))
  have e3 : (T.A *ᵥ (T.A *ᵥ (T.A *ᵥ x))) 8 = T.A 8 7 * (T.A *ᵥ (T.A *ᵥ x)) 7 :=
    tenA_A_entry T (m := 7) (by norm_num) (fun j hj => z2 j (by omega))
  rw [dotProduct, Finset.sum_eq_single (8 : Fin 14)]
  · rw [e3, e2, e1]; ring
  · intro i _ hi
    have hi8 : (i : ℕ) ≠ 8 := fun h' => hi (Fin.ext h')
    by_cases h9 : 9 ≤ (i : ℕ)
    · rw [hv i (by omega), zero_mul]
    · rw [z3 i (by omega), mul_zero]
  · simp

/-- The row `V₀` of Step 2 (TeX 1000–1003): from two rows `R₁`, `R₂` of `Ê₄` (order 10), on stages
`1, …, 8`, with linearly independent row polynomials of degree `≤ 4`, a combination `V₀ ∈ Ê₄` on
stages `1, …, 7` with `(V₀)₇ ≠ 0` (by `ten_noshort`). -/
theorem tenA_V0 [CharZero K] {T : GTab K 14} (hT : T.IsMinimal 10) {R₁ R₂ : Fin 14 → K}
    {P₁ P₂ : K[X]} (hP₁ : P₁.natDegree ≤ 4) (hP₂ : P₂.natDegree ≤ 4)
    (h₁ : R₁ - T.b ᵥ* aeval T.C P₁ ∈ T.Fhat 4) (h₂ : R₂ - T.b ᵥ* aeval T.C P₂ ∈ T.Fhat 4)
    (hs₁ : ∀ i : Fin 14, 8 ≤ (i : ℕ) → R₁ i = 0) (hs₂ : ∀ i : Fin 14, 8 ≤ (i : ℕ) → R₂ i = 0)
    (hind : ∀ a₁ a₂ : K, a₁ • P₁ + a₂ • P₂ = 0 → a₁ = 0 ∧ a₂ = 0) :
    ∃ V₀ ∈ T.Ehat 4, (∀ i : Fin 14, 7 ≤ (i : ℕ) → V₀ i = 0) ∧ V₀ 6 ≠ 0 := by
  have hdeg : ∀ a₁ a₂ : K, (a₁ • P₁ + a₂ • P₂).natDegree ≤ 4 := fun a₁ a₂ =>
    (natDegree_add_le _ _).trans
      (max_le ((natDegree_smul_le _ _).trans hP₁) ((natDegree_smul_le _ _).trans hP₂))
  have hF : ∀ a₁ a₂ : K,
      a₁ • R₁ + a₂ • R₂ - T.b ᵥ* aeval T.C (a₁ • P₁ + a₂ • P₂) ∈ T.Fhat 4 := by
    intro a₁ a₂
    have e : a₁ • R₁ + a₂ • R₂ - T.b ᵥ* aeval T.C (a₁ • P₁ + a₂ • P₂) =
        a₁ • (R₁ - T.b ᵥ* aeval T.C P₁) + a₂ • (R₂ - T.b ᵥ* aeval T.C P₂) := by
      rw [map_add, map_smul, map_smul, vecMul_add, vecMul_smul, vecMul_smul, smul_sub, smul_sub]
      abel
    rw [e]
    exact add_mem (Submodule.smul_mem _ a₁ h₁) (Submodule.smul_mem _ a₂ h₂)
  have hmem : ∀ a₁ a₂ : K, a₁ • R₁ + a₂ • R₂ ∈ T.Ehat 4 := by
    intro a₁ a₂
    have := add_mem (T.Fhat_le_Ehat 4 (hF a₁ a₂)) (T.open_vecMul_aeval_mem_Ehat (hdeg a₁ a₂))
    rwa [sub_add_cancel] at this
  have hL : ∀ a₁ a₂ : K, (a₁ • R₁ + a₂ • R₂) 6 = 0 → (a₁ • R₁ + a₂ • R₂) 7 = 0 →
      a₁ = 0 ∧ a₂ = 0 := by
    intro a₁ a₂ h6 h7
    have hz : a₁ • R₁ + a₂ • R₂ = 0 := hT.ten_noshort (hmem a₁ a₂) (fun i hi => by
      by_cases hi6 : (i : ℕ) = 6
      · rw [show i = 6 from Fin.ext hi6]; exact h6
      by_cases hi7 : (i : ℕ) = 7
      · rw [show i = 7 from Fin.ext hi7]; exact h7
      simp [hs₁ i (by omega), hs₂ i (by omega)])
    have h0 := hF a₁ a₂
    rw [hz] at h0
    exact hind _ _ (tenA_rowpoly_zero hT.1 (hdeg a₁ a₂) h0)
  have hsupp : ∀ a₁ a₂ : K, (a₁ • R₁ + a₂ • R₂) 7 = 0 →
      ∀ i : Fin 14, 7 ≤ (i : ℕ) → (a₁ • R₁ + a₂ • R₂) i = 0 := by
    intro a₁ a₂ h7 i hi
    by_cases hi7 : (i : ℕ) = 7
    · rw [show i = 7 from Fin.ext hi7]; exact h7
    · simp [hs₁ i (by omega), hs₂ i (by omega)]
  by_cases hz : R₁ 7 = 0 ∧ R₂ 7 = 0
  · have h7 : ((1 : K) • R₁ + (0 : K) • R₂) 7 = 0 := by simp [hz.1]
    exact ⟨_, hmem 1 0, hsupp 1 0 h7, fun h6 => one_ne_zero (hL 1 0 h6 h7).1⟩
  · have h7 : (R₂ 7 • R₁ + (-R₁ 7) • R₂) 7 = 0 := by
      simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul]; ring
    refine ⟨_, hmem _ _, hsupp _ _ h7, fun h6 => hz ?_⟩
    obtain ⟨e1, e2⟩ := hL _ _ h6 h7
    exact ⟨neg_eq_zero.mp e2, e1⟩

/-- **`c₆ = c₇`** (TeX 999–1013): in the situation of `TenSetup`, if `E ≠ 0`, then `c₆ = c₇`. -/
theorem IsMinimal.ten_c67 [CharZero K] {T : GTab K 14} (hT : T.IsMinimal 10) {ξ ξ' : K}
    {x v : Fin 14 → K} (h : T.TenSetup ξ ξ' x v) (hE : tenE ξ ξ' ≠ 0) : T.c 5 = T.c 6 := by
  -- `a₇₆ ≠ 0` and `x₆ ≠ 0` (TeX 1008–1011)
  have hpath := ten_path T h.x_supp h.v_supp
  rw [hT.1.ten_vA3x h] at hpath
  have hA : T.A 6 5 ≠ 0 := fun h0 => hE (by
    rw [h0, mul_zero, zero_mul, neg_eq_zero] at hpath; exact hpath)
  have hx5 : x 5 ≠ 0 := fun h0 => hE (by
    rw [h0, mul_zero, neg_eq_zero] at hpath; exact hpath)
  -- the rows `v A` and `v (C - c₉)` (TeX 1000–1002)
  have hω3 : (derivative (tenSigma ξ' ^ 2)).natDegree ≤ 3 := nineb_natDegree_omega ξ'
  have hJ : Jstar (derivative (tenSigma ξ' ^ 2)) = -tenSigma ξ' ^ 2 := by
    rw [nineb_Jstar_derivative]; simp [tenSigma]
  have hR1 : v ᵥ* T.A - T.b ᵥ* aeval T.C (-tenSigma ξ' ^ 2) ∈ T.Fhat 4 := by
    have h1 := T.vecMul_A_mem_Fhat h.v_poly
    have h2 := T.pair_aeval_A_sub_mem_Fhat hω3
    rw [hJ] at h2
    have h3 := add_mem h1 h2
    rw [sub_vecMul] at h3
    convert h3 using 1
    abel
  have hR2 := tenA_row_shift T (T.c 8) h.v_poly
  have hd1 : (-tenSigma ξ' ^ 2 : K[X]).natDegree ≤ 4 := by
    rw [natDegree_neg]; unfold tenSigma; compute_degree
  have hd2 : ((X - Polynomial.C (T.c 8)) * derivative (tenSigma ξ' ^ 2)).natDegree ≤ 4 :=
    natDegree_mul_le.trans (by have := natDegree_X_sub_C_le (T.c 8); omega)
  have hs1 : ∀ i : Fin 14, 8 ≤ (i : ℕ) → (v ᵥ* T.A) i = 0 := by
    intro i hi
    simp only [vecMul, dotProduct]
    refine Finset.sum_eq_zero fun j _ => ?_
    by_cases hji : j ≤ i
    · rw [T.strictLower j i hji, mul_zero]
    · rw [h.v_supp j (by rw [not_le, Fin.lt_def] at hji; omega), zero_mul]
  have hs2 : ∀ i : Fin 14, 8 ≤ (i : ℕ) → (v ᵥ* T.C - T.c 8 • v) i = 0 := by
    intro i hi
    rw [Pi.sub_apply, T.vecMul_C, Pi.smul_apply, smul_eq_mul]
    by_cases h8 : (i : ℕ) = 8
    · rw [show i = 8 from Fin.ext h8]; ring
    · rw [h.v_supp i (by omega)]; ring
  obtain ⟨V₀, hV₀, hV₀z, hV₀6⟩ := tenA_V0 hT hd1 hd2 hR1 hR2 hs1 hs2
    (fun a₁ a₂ hh => tenA_indep h.xi'_ne hh)
  -- `V₀ (C A - A C - A²) x = 0` and `V₀ A² x = 0` (TeX 1004–1007)
  have hxp : x - aeval T.C (derivative ((X * (X - Polynomial.C ξ)) ^ 2)) *ᵥ T.η ∈ T.F 3 :=
    h.x_poly
  have hF := ninea_comm_mem_F T (ninea_deg_g ξ) hxp
  have h0 := hT.1.Ehat_orth_F (k := 4) (ℓ := 5) (by norm_num) _ hV₀ _ hF
  have hxz : ∀ j : Fin 14, (j : ℕ) < 5 → x j = 0 := fun j hj => h.x_supp j (by omega)
  have hAA : V₀ ⬝ᵥ (T.A *ᵥ (T.A *ᵥ x)) = 0 := by
    have hA1 := T.open_A_vanish (m := 5) hxz
    have hA2 := T.open_A_vanish (m := 6) (fun j hj => hA1 j (by omega))
    refine Finset.sum_eq_zero fun i _ => ?_
    by_cases hi : (i : ℕ) ≤ 6
    · rw [hA2 i hi, mul_zero]
    · rw [hV₀z i (by omega), zero_mul]
  rw [dotProduct_sub, dotProduct_sub, hAA, sub_zero,
    ninea_comm_entry T (by norm_num) hV₀z hxz] at h0
  have e1 := (mul_eq_zero.mp h0).resolve_left hV₀6
  have e2 := (mul_eq_zero.mp e1).resolve_right hx5
  have e3 := (mul_eq_zero.mp e2).resolve_right hA
  exact (sub_eq_zero.mp e3).symm

/-- **`c₈ = c₉`** (TeX 1013, "by reflection"): in the situation of `TenSetup`, if `E ≠ 0`, then
`c₈ = c₉`. -/
theorem IsMinimal.ten_c89 [CharZero K] {T : GTab K 14} (hT : T.IsMinimal 10) {ξ ξ' : K}
    {x v : Fin 14 → K} (h : T.TenSetup ξ ξ' x v) (hE : tenE ξ ξ' ≠ 0) : T.c 7 = T.c 8 := by
  have hD := hT.ten_D1
  have hS := T.refl_isMinimal hD hT
  obtain ⟨η, η', x', v', h'⟩ := hS.ten_setup
  have e1 : η = 1 - ξ' := by
    rw [← h'.c4, refl_c_apply]; show 1 - T.c 10 = 1 - ξ'; rw [h.c11]
  have e2 : η' = 1 - ξ := by
    rw [← h'.c10, refl_c_apply]; show 1 - T.c 4 = 1 - ξ; rw [h.c5]
  have hE' : tenE η η' ≠ 0 := by rw [e1, e2, tenA_tenE_refl]; exact hE
  have h56 := hS.ten_c67 h' hE'
  rw [refl_c_apply, refl_c_apply] at h56
  change 1 - T.c 8 = 1 - T.c 7 at h56
  linear_combination h56

/-- **The support of `V`** (TeX 1015–1016): if `v` lives on stages `1, …, 9` and `c₈ = c₉ = β`,
then `V = v (C - β I)` vanishes on stages `8, …, 14`. -/
theorem ten_V_supp (T : GTab K 14) {v : Fin 14 → K} (hv : SupportedOn v 1 9) {β : K}
    (h8 : T.c 7 = β) (h9 : T.c 8 = β) : SupportedOn (v ᵥ* T.C - β • v) 1 7 := by
  intro i hi
  rw [Pi.sub_apply, T.vecMul_C, Pi.smul_apply, smul_eq_mul]
  by_cases h9' : (i : ℕ) + 1 ≤ 9
  · have hc : T.c i = β := by
      rcases (show (i : ℕ) = 7 ∨ (i : ℕ) = 8 by omega) with h' | h'
      · obtain rfl : i = 7 := Fin.ext h'; exact h8
      · obtain rfl : i = 8 := Fin.ext h'; exact h9
    rw [hc]; ring
  · rw [hv i (by omega)]; ring

/-- **The support of `X`** (TeX 1015–1016): if `x` lives on stages `6, …, 14` and `c₆ = c₇ = α`,
then `X = (C - α I) x` vanishes on stages `1, …, 7`. -/
theorem ten_X_supp (T : GTab K 14) {x : Fin 14 → K} (hx : SupportedOn x 6 14) {α : K}
    (h6 : T.c 5 = α) (h7 : T.c 6 = α) : SupportedOn (T.C *ᵥ x - α • x) 8 14 := by
  intro i hi
  have hlt := i.isLt
  rw [Pi.sub_apply, T.C_mulVec, Pi.smul_apply, smul_eq_mul]
  by_cases h6' : 6 ≤ (i : ℕ) + 1
  · have hc : T.c i = α := by
      rcases (show (i : ℕ) = 5 ∨ (i : ℕ) = 6 by omega) with h' | h'
      · obtain rfl : i = 5 := Fin.ext h'; exact h6
      · obtain rfl : i = 6 := Fin.ext h'; exact h7
    rw [hc]; ring
  · rw [hx i (by omega)]; ring

/-! ## Step 3: orthogonality (TeX 1018–1026) -/

/-- **eq:quintics, first quintic** (TeX 1019–1026): in the situation of `TenSetup`, if
`c₆ = c₇ = α` and `c₈ = c₉ = β`, then `M (t - (1 + ξ')/2)`, `M = (t - α)(t - β)(t - ξ)(t - ξ')`,
is orthogonal to `ℙ₂` for the weight `t (1 - t)`. -/
theorem IsMinimal.ten_quintic_half [CharZero K] {T : GTab K 14} (hT : T.IsMinimal 10) {ξ ξ' : K}
    {x v : Fin 14 → K} (h : T.TenSetup ξ ξ' x v) {α β : K} (h6 : T.c 5 = α) (h7 : T.c 6 = α)
    (h8 : T.c 7 = β) (h9 : T.c 8 = β) :
    OrthTo wt01 2 (tenM α β ξ ξ' * (X - Polynomial.C ((1 + ξ') / 2))) := by
  have hω3 : (derivative (tenSigma ξ' ^ 2)).natDegree ≤ 3 := nineb_natDegree_omega ξ'
  have hV := tenA_row_shift T β h.v_poly
  have hW := tenA_row_shift T α hV
  have hVs := ten_V_supp T h.v_supp h8 h9
  have hsupp : SupportedOn ((v ᵥ* T.C - β • v) ᵥ* T.C - α • (v ᵥ* T.C - β • v)) 1 5 := by
    intro i hi
    rw [Pi.sub_apply, T.vecMul_C, Pi.smul_apply, smul_eq_mul]
    by_cases h7' : (i : ℕ) + 1 ≤ 7
    · have hc : T.c i = α := by
        rcases (show (i : ℕ) = 5 ∨ (i : ℕ) = 6 by omega) with h' | h'
        · obtain rfl : i = 5 := Fin.ext h'; exact h6
        · obtain rfl : i = 6 := Fin.ext h'; exact h7
      rw [hc]; ring
    · rw [hVs i (by omega)]; ring
  have hdeg : ((X - Polynomial.C α) * ((X - Polynomial.C β) *
      derivative (tenSigma ξ' ^ 2))).natDegree ≤ 5 := by
    have h1 : ((X - Polynomial.C β) * derivative (tenSigma ξ' ^ 2)).natDegree ≤ 4 :=
      natDegree_mul_le.trans (by have := natDegree_X_sub_C_le β; omega)
    exact natDegree_mul_le.trans (by have := natDegree_X_sub_C_le α; omega)
  have horth := hT.five_stage_orth (ξ := ξ) (by norm_num) hT.ten_dims.1
    (fun i hi => by obtain rfl : i = 3 := Fin.ext hi; exact h.c4) (k := 5) (by norm_num)
    hsupp hdeg hW
  -- `t (t - ξ)(t - α)(t - β)(σ²)' = -4 · t (1 - t) · M · (t - (1 + ξ')/2)` (TeX 1022–1025)
  have h2 : (2 : K[X]) * Polynomial.C ((1 + ξ') / 2) = 1 + Polynomial.C ξ' := by
    rw [← map_ofNat Polynomial.C 2, ← C_mul, ← C_1, ← C_add]
    congr 1
    ring
  refine nineb_orthTo_transfer (κ := -4) (by norm_num) ?_ horth
  have hd : derivative (tenSigma ξ' ^ 2) =
      2 * tenSigma ξ' * (1 + Polynomial.C ξ' - 2 * X) := nineb_omega_eq ξ'
  rw [hd, tenSigma, tenM, wt01, show (Polynomial.C (-4 : K)) = -4 by rw [map_neg, map_ofNat]]
  linear_combination (-2 * X * (1 - X) * (X - Polynomial.C α) * (X - Polynomial.C β) *
    (X - Polynomial.C ξ) * (X - Polynomial.C ξ')) * h2

/-- **eq:quintics** (TeX 1019–1026, the second quintic by the reflection): in the situation of
`TenSetup`, if `c₆ = c₇ = α` and `c₈ = c₉ = β`, then `M (t - (1 + ξ')/2)` and `M (t - ξ/2)` are
orthogonal to `ℙ₂` for the weight `t (1 - t)`. -/
theorem IsMinimal.ten_quintics [CharZero K] {T : GTab K 14} (hT : T.IsMinimal 10) {ξ ξ' : K}
    {x v : Fin 14 → K} (h : T.TenSetup ξ ξ' x v) {α β : K} (h6 : T.c 5 = α) (h7 : T.c 6 = α)
    (h8 : T.c 7 = β) (h9 : T.c 8 = β) :
    OrthTo wt01 2 (tenM α β ξ ξ' * (X - Polynomial.C ((1 + ξ') / 2))) ∧
      OrthTo wt01 2 (tenM α β ξ ξ' * (X - Polynomial.C (ξ / 2))) := by
  refine ⟨hT.ten_quintic_half h h6 h7 h8 h9, ?_⟩
  -- the reflected tableau: `ξ̃ = 1 - ξ'`, `ξ̃' = 1 - ξ`, `α̃ = 1 - β`, `β̃ = 1 - α` (TeX 1026)
  have hD := hT.ten_D1
  have hS := T.refl_isMinimal hD hT
  obtain ⟨η, η', x', v', h'⟩ := hS.ten_setup
  have e1 : η = 1 - ξ' := by
    rw [← h'.c4, refl_c_apply]; show 1 - T.c 10 = 1 - ξ'; rw [h.c11]
  have e2 : η' = 1 - ξ := by
    rw [← h'.c10, refl_c_apply]; show 1 - T.c 4 = 1 - ξ; rw [h.c5]
  subst e1 e2
  have s6 : (T.refl hD).c 5 = 1 - β := by
    rw [refl_c_apply]; show 1 - T.c 8 = 1 - β; rw [h9]
  have s7 : (T.refl hD).c 6 = 1 - β := by
    rw [refl_c_apply]; show 1 - T.c 7 = 1 - β; rw [h8]
  have s8 : (T.refl hD).c 7 = 1 - α := by
    rw [refl_c_apply]; show 1 - T.c 6 = 1 - α; rw [h7]
  have s9 : (T.refl hD).c 8 = 1 - α := by
    rw [refl_c_apply]; show 1 - T.c 5 = 1 - α; rw [h6]
  have hr := (orthTo_wt01_comp 2 _).1 (hS.ten_quintic_half h' s6 s7 s8 s9)
  have hcomp : (tenM (1 - β) (1 - α) (1 - ξ') (1 - ξ) *
      (X - Polynomial.C ((1 + (1 - ξ)) / 2))).comp (1 - X) =
      (-1 : K) • (tenM α β ξ ξ' * (X - Polynomial.C (ξ / 2))) := by
    rw [show ((1 + (1 - ξ)) / 2 : K) = 1 - ξ / 2 by ring]
    simp only [tenM, mul_comp, sub_comp, X_comp, one_comp, C_comp, map_sub, map_one,
      smul_eq_C_mul, map_neg]
    ring
  rw [hcomp] at hr
  exact (orthTo_smul_iff (by norm_num) _).1 hr

/-! ## Step 4: one more relation (TeX 1028–1032) -/

/-- **eq:ba** (TeX 1028–1032): in the situation of `TenSetup`, if `c₆ = c₇ = α` and
`c₈ = c₉ = β`, then `(β - α) N = 2 E` (from `t J² - J² t = 2 J³`, the supports of `V` and `X`,
`v A² x = -N` and `v A³ x = -E`). -/
theorem HasOrder.ten_ba [CharZero K] {T : GTab K 14} (hT : T.HasOrder 10) {ξ ξ' : K}
    {x v : Fin 14 → K} (h : T.TenSetup ξ ξ' x v) {α β : K} (h6 : T.c 5 = α) (h7 : T.c 6 = α)
    (h8 : T.c 7 = β) (h9 : T.c 8 = β) :
    (β - α) * tenN ξ ξ' = 2 * tenE ξ ξ' := by
  have hx : x - aeval T.C (derivative ((X * (X - Polynomial.C ξ)) ^ 2)) *ᵥ T.η ∈ T.F 3 :=
    h.x_poly
  have hJg : RK.polyJ (derivative ((X * (X - Polynomial.C ξ)) ^ 2)) =
      (X * (X - Polynomial.C ξ)) ^ 2 := by
    rw [open_polyJ_derivative]; simp
  have h1 := tenA_A_step T (ninea_deg_g ξ) hx
  rw [hJg] at h1
  -- `v (C A² - A² C - 2 A³) x = 0` from `t J² - J² t = 2 J³` (TeX 1028–1032)
  have hF1 := tenA_comm_mem_F T (ninea_deg_g ξ) hx
  have hF2 := tenA_comm_mem_F T (ninea_deg_sq ξ) h1
  have hsum := add_mem hF2 (T.A_mulVec_mem_F hF1)
  have key := hT.Ehat_orth_F (k := 3) (ℓ := 6) (by norm_num) v h.v_mem _ hsum
  simp only [mulVec_sub, dotProduct_add, dotProduct_sub] at key
  -- supports: `V A² x = 0`, `v A² X = 0`
  have hxz : ∀ j : Fin 14, (j : ℕ) < 5 → x j = 0 := fun j hj => h.x_supp j (by omega)
  have hA1 := T.open_A_vanish (m := 5) hxz
  have hA2 := T.open_A_vanish (m := 6) (fun j hj => hA1 j (by omega))
  have hVs := ten_V_supp T h.v_supp h8 h9
  have hVA : (v ᵥ* T.C - β • v) ⬝ᵥ (T.A *ᵥ (T.A *ᵥ x)) = 0 := by
    refine Finset.sum_eq_zero fun i _ => ?_
    by_cases hi : (i : ℕ) ≤ 6
    · rw [hA2 i hi, mul_zero]
    · rw [hVs i (by omega), zero_mul]
  have hXs := ten_X_supp T h.x_supp h6 h7
  have hB1 := T.open_A_vanish (m := 7) (fun j hj => hXs j (by omega))
  have hB2 := T.open_A_vanish (m := 8) (fun j hj => hB1 j (by omega))
  have hXA : v ⬝ᵥ (T.A *ᵥ (T.A *ᵥ (T.C *ᵥ x - α • x))) = 0 := by
    refine Finset.sum_eq_zero fun i _ => ?_
    by_cases hi : (i : ℕ) ≤ 8
    · rw [hB2 i hi, mul_zero]
    · rw [h.v_supp i (by omega), zero_mul]
  rw [sub_dotProduct, smul_dotProduct, ← dotProduct_mulVec, smul_eq_mul] at hVA
  rw [mulVec_sub, mulVec_smul, mulVec_sub, mulVec_smul, dotProduct_sub, dotProduct_smul,
    smul_eq_mul] at hXA
  have vA2 := hT.ten_vA2x h
  have vA3 := hT.ten_vA3x h
  linear_combination hVA - hXA - key + (β - α) * vA2 - 2 * vA3

/-! ## Steps 1–4 together -/

/-- **`thm:ten`, Steps 1–4** (TeX 954–1032), over any field of characteristic 0: a minimal
generalized tableau of order 10 with 14 stages has nodes `ξ = c₄`, `ξ' = c₁₀` such that, if
`E(ξ, ξ') ≠ 0`, then `c₆ = c₇ = α`, `c₈ = c₉ = β`, eq:quintics and eq:ba hold. -/
theorem IsMinimal.ten_steps [CharZero K] {T : GTab K 14} (hT : T.IsMinimal 10) :
    ∃ ξ ξ' : K, T.c 3 = ξ ∧ T.c 9 = ξ' ∧ (tenE ξ ξ' ≠ 0 →
      ∃ α β : K, T.c 5 = α ∧ T.c 6 = α ∧ T.c 7 = β ∧ T.c 8 = β ∧
        OrthTo wt01 2 (tenM α β ξ ξ' * (X - Polynomial.C ((1 + ξ') / 2))) ∧
        OrthTo wt01 2 (tenM α β ξ ξ' * (X - Polynomial.C (ξ / 2))) ∧
        (β - α) * tenN ξ ξ' = 2 * tenE ξ ξ') := by
  obtain ⟨ξ, ξ', x, v, h⟩ := hT.ten_setup
  refine ⟨ξ, ξ', h.c4, h.c10, fun hE => ?_⟩
  have h67 := hT.ten_c67 h hE
  have h89 := hT.ten_c89 h hE
  obtain ⟨q1, q2⟩ := hT.ten_quintics h rfl h67.symm rfl h89.symm
  exact ⟨T.c 5, T.c 7, rfl, h67.symm, rfl, h89.symm, q1, q2,
    hT.1.ten_ba h rfl h67.symm rfl h89.symm⟩

end GTab

end RKShort

end
