import RKShort.Cut
import RKShort.Pair
import RKShort.Sep
import RKShort.Growth
import RKShort.Count
import RKShort.Reflect
import RKShort.Opening
import RKShort.OpeningCor
import RKShort.Support
import RKShort.Six
import RKShort.EndOpening

/-!
# `thm:nine`, Steps 1–3 up to the case split (TeX 845–889)

`writeup/proof/short_proofs.tex`, Section "Order 9": for a minimal generalized tableau of order 9
with `n = 12` stages,

* Step 1 (TeX 851–857): `D(1)`, i.e. `b μ̂₁ = 0` (`IsMinimal.nine_D1`);
* the dimension hypotheses of `lem:opening` and of its reflected form (TeX 847–849, 859–860)
  (`IsMinimal.nine_dims`);
* Steps 2–3 (TeX 859–889): the row `v`, the column `x`, the nodes `ξ = c₄ = c₅`, `ξ' = c₈ = c₉`,
  `x₆ ≠ 0`, `v₇ ≠ 0`, and the case split `a₇₆ = 0 ∨ c₆ = c₇` (`IsMinimal.nine_setup`, packaged in
  the structure `NineSetup`);
* eq:square (TeX 877–881), `v A² x = -⟨σ² ϑ²⟩` (`HasOrder.nine_square`).

The two cases and the theorem itself are in `RKShort/NineCases.lean` and `RKShort/Nine.lean`.

Stages are numbered as in the TeX, from 1 (`SupportedOn v a b`, `RKShort/Support.lean`): TeX stage
`i` is the index `i - 1`, so `c₄ = T.c ⟨3, _⟩`, `a₇₆ = T.A ⟨6, _⟩ ⟨5, _⟩`. Entries at fixed stages
are stated in the form `∀ i : Fin n, (i : ℕ) = 3 → …` (as in `IsMinimal.opening`), so that no
proof of `3 < n` appears in a statement.

Blueprint: `lean/notes/short/ninea_blueprint.md`. Helper lemmas carry the prefix `ninea_`.
-/

open Matrix Module Polynomial

noncomputable section

namespace RKShort

open RK (Word Letter)

variable {K : Type*} [Field K]

namespace GTab

variable {n p : ℕ}

/-! ## Helpers -/

/-- Reflecting twice gives the original tableau. -/
theorem ninea_refl_refl (T : GTab K n) (hD : T.b ᵥ* T.muHat 1 = 0)
    (hD' : (T.refl hD).b ᵥ* (T.refl hD).muHat 1 = 0) : (T.refl hD).refl hD' = T := by
  cases T with
  | mk A c η b sl e =>
    simp only [GTab.refl, GTab.mk.injEq]
    refine ⟨?_, ?_, ?_, ?_⟩
    · ext i j; simp
    · funext i; simp
    · funext i; simp
    · funext i; simp

/-- Columns of `E_k` reflect to rows of the reflected `Ê_k`. -/
theorem ninea_reflVec_mem_Ehat (T : GTab K n) (hD : T.b ᵥ* T.muHat 1 = 0) {k : ℕ}
    {x : Fin n → K} (hx : x ∈ T.E k) : reflVec n x ∈ (T.refl hD).Ehat k := by
  have hD' := T.refl_D1 hD
  have h := (T.refl hD).map_Ehat_refl hD' k
  rw [ninea_refl_refl T hD hD'] at h
  rw [← h] at hx
  obtain ⟨y, hy, rfl⟩ := Submodule.mem_map.1 hx
  simpa [refl_reflVec_reflVec] using hy

/-- `dim F_j = j - 1` for `1 ≤ j ≤ 4` (TeX 847–849): `thm:count` and `lem:growth`. -/
theorem ninea_dimsF [CharZero K] {T : GTab K n} (hT : T.IsMinimal 9) (hn : n = 12) :
    ∀ j, 1 ≤ j → j ≤ 4 → finrank K (T.F j) + 1 = j := by
  have hc := (hT.count_odd (q := 4) rfl (by norm_num)).1
  have hlt : ∀ j, 1 ≤ j → j ≤ 3 → finrank K (T.F j) < finrank K (T.F (j + 1)) := fun j h1 h3 =>
    Submodule.finrank_lt_finrank_of_lt
      (lt_of_le_of_ne (T.pair_F_mono (by omega)) (hT.F_ne_F_succ h1 (by omega)))
  have l1 : finrank K (T.F 1) < finrank K (T.F 2) := hlt 1 (by norm_num) (by norm_num)
  have l2 : finrank K (T.F 2) < finrank K (T.F 3) := hlt 2 (by norm_num) (by norm_num)
  have l3 : finrank K (T.F 3) < finrank K (T.F 4) := hlt 3 (by norm_num) (by norm_num)
  have g1 : 1 ≤ finrank K (T.F 1) + 1 := hT.finrank_F_ge (j := 1) (by norm_num) (by norm_num)
  intro j h1 h4
  interval_cases j <;> omega

/-- Step 1, first part (TeX 852–855): a row of `Ê₃` that vanishes off stage 1 is zero. -/
theorem ninea_e1 [CharZero K] {T : GTab K n} (hT : T.IsMinimal 9) {v : Fin n → K}
    (hv : v ∈ T.Ehat 3) (hv1 : ∀ i : Fin n, (i : ℕ) ≠ 0 → v i = 0) : v = 0 := by
  have hn : 0 < n := hT.pos (by norm_num)
  have hc := hT.c_first hn
  have hη := hT.eta_first_ne hn
  obtain ⟨y, hy, rfl⟩ := (T.mem_Ehat_iff).1 hv
  have hω := natDegree_rowPoly_le hy
  have hvω := T.row_sub_aeval_mem_Fhat hy
  have hpair : ∀ P : K[X], P.natDegree ≤ 5 →
      T.row y ⬝ᵥ (aeval T.C P *ᵥ T.η) = ang (rowPoly y * P) := fun P hP =>
    hT.1.open_row_pair (k := 3) (ℓ := 5) (by norm_num) hω hvω hP
      (by rw [sub_self]; exact zero_mem _)
  have hdot : ∀ z : Fin n → K, T.row y ⬝ᵥ z = T.row y ⟨0, hn⟩ * z ⟨0, hn⟩ := by
    intro z
    rw [dotProduct, Finset.sum_eq_single ⟨0, hn⟩]
    · intro b _ hb
      rw [hv1 b (fun h => hb (Fin.ext h)), zero_mul]
    · simp
  have hω0 : rowPoly y = 0 := by
    refine orthTo_eq_zero 1 0 3 hω fun r hr => ?_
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

/-- TeX 883–884: a row of `Ê₃` supported on stages `1, …, 6` is zero (`lem:six` and Step 1). -/
theorem ninea_row6 [CharZero K] {T : GTab K n} (hT : T.IsMinimal 9) (hn : n = 12)
    {v : Fin n → K} (hv : v ∈ T.Ehat 3) (hs : SupportedOn v 1 6) : v = 0 := by
  have hn0 : 0 < n := by omega
  have hc := hT.c_first hn0
  have hr : restrH v = 0 := by
    refine hT.six_eq_zero (by norm_num) (ninea_dimsF hT hn) (fun i hi => ?_) (fun x hx => ?_)
    · unfold restrH
      split_ifs with h
      · rfl
      · exact hs i (fun h' => hi ⟨by omega, h'.2⟩)
    · rw [open_restrH_dot hn0 (T.F_apply_zero hn0 hc hx)]
      exact hT.1.Ehat_orth_F (k := 3) (ℓ := 5) (by norm_num) v hv x hx
  refine ninea_e1 hT hv fun i hi => ?_
  have := congrFun hr i
  simpa [restrH, hi] using this

/-- `x₆ ≠ 0` by reflection (TeX 884): a column of `E₃` supported on stages `7, …, 12` is zero. -/
theorem ninea_col7 [CharZero K] {T : GTab K n} (hT : T.IsMinimal 9) (hn : n = 12)
    (hD : T.b ᵥ* T.muHat 1 = 0) {x : Fin n → K} (hx : x ∈ T.E 3) (hs : SupportedOn x 7 12) :
    x = 0 := by
  have hS := T.refl_isMinimal hD hT
  have h0 := ninea_row6 hS hn (ninea_reflVec_mem_Ehat T hD hx) (fun i hi => by
    rw [reflVec_apply]
    exact hs _ (by have := i.isLt; rw [Fin.val_rev]; omega))
  rw [← refl_reflVec_reflVec x, h0, map_zero]

/-- `t J - J t = J²` on columns (TeX 885): `(C A - A C - A²) x ∈ F₅` for a column `x` with
polynomial of degree `≤ 3`. -/
theorem ninea_comm_mem_F [CharZero K] (T : GTab K n) {x : Fin n → K} {P : K[X]}
    (hP : P.natDegree ≤ 3) (hx : x - aeval T.C P *ᵥ T.η ∈ T.F 3) :
    T.C *ᵥ (T.A *ᵥ x) - T.A *ᵥ (T.C *ᵥ x) - T.A *ᵥ (T.A *ᵥ x) ∈ T.F 5 := by
  obtain ⟨f, hf, rfl⟩ : ∃ f ∈ T.F 3, x = f + aeval T.C P *ᵥ T.η := ⟨_, hx, by abel⟩
  have hJP : (RK.polyJ P).natDegree ≤ 4 := (pair_natDegree_polyJ_le P).trans (by omega)
  have hXP : (X * P).natDegree ≤ 4 := (pair_natDegree_X_mul_le P).trans (by omega)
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

/-- TeX 886–887: for `v` on stages `1, …, 7` and `x` vanishing on stages `1, …, 5`, only the entry
`a₇₆` contributes to `v (C A - A C) x`. -/
theorem ninea_comm_entry (T : GTab K n) (h6 : 6 < n) {v x : Fin n → K}
    (hv : ∀ i : Fin n, 7 ≤ (i : ℕ) → v i = 0) (hx : ∀ j : Fin n, (j : ℕ) < 5 → x j = 0) :
    v ⬝ᵥ (T.C *ᵥ (T.A *ᵥ x)) - v ⬝ᵥ (T.A *ᵥ (T.C *ᵥ x)) =
      v ⟨6, h6⟩ * ((T.c ⟨6, h6⟩ - T.c ⟨5, by omega⟩) * T.A ⟨6, h6⟩ ⟨5, by omega⟩ *
        x ⟨5, by omega⟩) := by
  have e : T.C *ᵥ (T.A *ᵥ x) - T.A *ᵥ (T.C *ᵥ x) =
      fun i => ∑ j, (T.c i - T.c j) * T.A i j * x j := by
    funext i
    rw [Pi.sub_apply, T.C_mulVec]
    show T.c i * (∑ j, T.A i j * x j) - ∑ j, T.A i j * (T.C *ᵥ x) j = _
    simp only [T.C_mulVec, Finset.mul_sum, ← Finset.sum_sub_distrib]
    exact Finset.sum_congr rfl fun j _ => by ring
  rw [← dotProduct_sub, e, dotProduct, Finset.sum_eq_single ⟨6, h6⟩]
  · rw [Finset.sum_eq_single ⟨5, by omega⟩]
    · intro j _ hj
      have hj5 : (j : ℕ) ≠ 5 := fun h => hj (Fin.ext h)
      by_cases hj4 : (j : ℕ) < 5
      · rw [hx j hj4, mul_zero]
      · rw [T.strictLower _ _ (Fin.le_iff_val_le_val.mpr (by simp; omega)), mul_zero, zero_mul]
    · simp
  · intro i _ hi
    have hi6 : (i : ℕ) ≠ 6 := fun h => hi (Fin.ext h)
    by_cases hi7 : 7 ≤ (i : ℕ)
    · rw [hv i hi7, zero_mul]
    · rw [Finset.sum_eq_zero, mul_zero]
      intro j _
      by_cases hj4 : (j : ℕ) < 5
      · rw [hx j hj4, mul_zero]
      · rw [T.strictLower _ _ (Fin.le_iff_val_le_val.mpr (by omega)), mul_zero, zero_mul]
  · simp

/-- `(J P)(0) = 0`. -/
theorem ninea_polyJ_eval_zero [CharZero K] (f : K[X]) : (RK.polyJ f).eval 0 = 0 := by
  have h := (open_polyJ_derivative (RK.polyJ f)).symm
  rw [open_derivative_polyJ, sub_eq_self, Polynomial.C_eq_zero] at h
  exact h

/-- Integration by parts: `⟨P' Q⟩ = (P Q)(1) - (P Q)(0) - ⟨P Q'⟩`. -/
theorem ninea_ibp [CharZero K] (P Q : K[X]) :
    ang (derivative P * Q) = (P * Q).eval 1 - (P * Q).eval 0 - ang (P * derivative Q) := by
  have h := refl_eval_one_polyJ (derivative (P * Q))
  rw [open_polyJ_derivative, eval_sub, eval_C, derivative_mul, map_add] at h
  linear_combination -h

/-- `deg (ϑ²)' ≤ 3` for `ϑ = t (t - ξ)`. -/
theorem ninea_deg_g (ξ : K) : (derivative ((X * (X - Polynomial.C ξ)) ^ 2)).natDegree ≤ 3 := by
  have h1 : (X * (X - Polynomial.C ξ) : K[X]).natDegree ≤ 2 :=
    natDegree_mul_le.trans (by have := natDegree_X_le (R := K); have := natDegree_X_sub_C_le (R := K) ξ; omega)
  have h2 : ((X * (X - Polynomial.C ξ)) ^ 2 : K[X]).natDegree ≤ 4 :=
    natDegree_pow_le.trans (by omega)
  exact (natDegree_derivative_le _).trans (by omega)

/-- `deg ϑ² ≤ 4` for `ϑ = t (t - ξ)`. -/
theorem ninea_deg_sq (ξ : K) : ((X * (X - Polynomial.C ξ)) ^ 2 : K[X]).natDegree ≤ 4 := by
  have h1 : (X * (X - Polynomial.C ξ) : K[X]).natDegree ≤ 2 :=
    natDegree_mul_le.trans (by have := natDegree_X_le (R := K); have := natDegree_X_sub_C_le (R := K) ξ; omega)
  exact natDegree_pow_le.trans (by omega)

/-- `deg (σ²)' ≤ 3` for `σ = (1 - t)(t - ξ')`. -/
theorem ninea_deg_omega (ξ' : K) :
    (derivative (((1 - X) * (X - Polynomial.C ξ')) ^ 2)).natDegree ≤ 3 := by
  have h0 : ((1 : K[X]) - X).natDegree ≤ 1 := (natDegree_sub_le _ _).trans (by simp)
  have h1 : ((1 - X) * (X - Polynomial.C ξ') : K[X]).natDegree ≤ 2 :=
    natDegree_mul_le.trans (by have := natDegree_X_sub_C_le (R := K) ξ'; omega)
  have h2 : (((1 - X) * (X - Polynomial.C ξ')) ^ 2 : K[X]).natDegree ≤ 4 :=
    natDegree_pow_le.trans (by omega)
  exact (natDegree_derivative_le _).trans (by omega)

/-! ## Public statements -/

/-- **`thm:nine`, Step 1** (TeX 851–857): a minimal generalized tableau of order 9 with 12 stages
satisfies `D(1)`, `b μ̂₁ = 0`. -/
theorem IsMinimal.nine_D1 [CharZero K] {T : GTab K n} (hT : T.IsMinimal 9) (hn : n = 12) :
    T.b ᵥ* T.muHat 1 = 0 := by
  have hdF := ninea_dimsF hT hn
  have h5 := hT.six_finrank (by norm_num) hdF
  have hn0 : 0 < n := by omega
  have hc := hT.c_first hn0
  set e1 : Fin n → K := Pi.single ⟨0, hn0⟩ 1 with he1
  have he10 : e1 ≠ 0 := fun h => (one_ne_zero : (1 : K) ≠ 0) (by simpa [he1] using congrFun h ⟨0, hn0⟩)
  have horth : ∀ v ∈ T.Ehat 3 ⊔ K ∙ e1, ∀ x ∈ T.F 5, v ⬝ᵥ x = 0 := by
    intro v hv x hx
    obtain ⟨a, ha, b, hb, rfl⟩ := Submodule.mem_sup.1 hv
    obtain ⟨t, rfl⟩ := Submodule.mem_span_singleton.1 hb
    rw [add_dotProduct, hT.1.Ehat_orth_F (k := 3) (ℓ := 5) (by norm_num) a ha x hx,
      smul_dotProduct, he1, single_dotProduct, one_mul, T.F_apply_zero hn0 hc hx, smul_zero,
      zero_add]
  have hdis : T.Ehat 3 ⊓ K ∙ e1 = ⊥ := by
    rw [eq_bot_iff]
    intro v hv
    obtain ⟨hv, hv'⟩ := Submodule.mem_inf.1 hv
    obtain ⟨t, rfl⟩ := Submodule.mem_span_singleton.1 hv'
    rw [Submodule.mem_bot]
    exact ninea_e1 hT hv fun i hi => by
      simp [he1, Fin.ext_iff, hi]
  have hV := Submodule.finrank_sup_add_finrank_inf_eq (T.Ehat 3) (K ∙ e1)
  rw [hdis, finrank_bot, finrank_span_singleton he10] at hV
  have hcut := finrank_add_finrank_le_of_orth (T.F 5) _ horth
  have hE := hT.1.finrank_Ehat (k := 3) (by norm_num)
  have hg := hT.finrank_Fhat_ge (j := 3) (by norm_num) (by norm_num)
  by_contra h
  simp only [ne_eq, h, not_false_eq_true, ite_true] at hg
  omega

/-- **`thm:nine`, dimensions** (TeX 847–849 and 859–860): for a minimal generalized tableau of order
9 with 12 stages, `dim F_j = j - 1` and `dim F̂_j = j - 1` for `1 ≤ j ≤ 4`, the hypotheses of
`IsMinimal.opening` and of its reflected form (the `end_*` lemmas of `RKShort/EndOpening.lean`). -/
theorem IsMinimal.nine_dims [CharZero K] {T : GTab K n} (hT : T.IsMinimal 9) (hn : n = 12) :
    (∀ j, 1 ≤ j → j ≤ 4 → finrank K (T.F j) + 1 = j) ∧
      ∀ j, 1 ≤ j → j ≤ 4 → finrank K (T.Fhat j) + 1 = j := by
  refine ⟨ninea_dimsF hT hn, fun j h1 h4 => ?_⟩
  have hD := hT.nine_D1 hn
  have := ninea_dimsF (T.refl_isMinimal hD hT) hn j h1 h4
  rwa [T.finrank_refl_F hD j] at this

/-- The conclusions of Steps 2–3 of `thm:nine` (TeX 859–889) for nodes `ξ`, `ξ'`, a column `x`
and a row `v` (stages from 1, indices one less):

* `ξ = c₄ = c₅`, `ξ ≠ 0` (`lem:opening`); `ξ' = c₈ = c₉`, `ξ' ≠ 1` (reflected `lem:opening`);
* `x ∈ E₃` vanishes on stages `1, …, 5`, has polynomial `g = (ϑ²)'`, `ϑ = t (t - ξ)`
  (`x - g(C) η ∈ F₃`), and `x₆ ≠ 0`;
* `v ∈ Ê₃` vanishes on stages `8, …, 12`, has row polynomial `ω = (σ²)'`, `σ = (1 - t)(t - ξ')`
  (`v - b ω(C) ∈ F̂₃`), and `v₇ ≠ 0`;
* `a₇₆ = 0` or `c₆ = c₇`.

The supports are stated for `n = 12` (`SupportedOn x 6 12`, `SupportedOn v 1 7`). -/
structure NineSetup (T : GTab K n) (ξ ξ' : K) (x v : Fin n → K) : Prop where
  /-- `c₄ = c₅ = ξ`. -/
  c45 : ∀ i : Fin n, (i : ℕ) = 3 ∨ (i : ℕ) = 4 → T.c i = ξ
  /-- `ξ ≠ 0`. -/
  xi_ne : ξ ≠ 0
  /-- `c₈ = c₉ = ξ'`. -/
  c89 : ∀ i : Fin n, (i : ℕ) = 7 ∨ (i : ℕ) = 8 → T.c i = ξ'
  /-- `ξ' ≠ 1`. -/
  xi'_ne : ξ' ≠ 1
  /-- `x ∈ E₃`. -/
  x_mem : x ∈ T.E 3
  /-- `x` vanishes on stages `1, …, 5`. -/
  x_supp : SupportedOn x 6 12
  /-- `x` has polynomial `g = (ϑ²)'`, `ϑ = t (t - ξ)`. -/
  x_poly : x - aeval T.C (derivative ((X * (X - Polynomial.C ξ)) ^ 2)) *ᵥ T.η ∈ T.F 3
  /-- `x₆ ≠ 0`. -/
  x6 : ∀ i : Fin n, (i : ℕ) = 5 → x i ≠ 0
  /-- `v ∈ Ê₃`. -/
  v_mem : v ∈ T.Ehat 3
  /-- `v` vanishes on stages `8, …, 12`. -/
  v_supp : SupportedOn v 1 7
  /-- `v` has row polynomial `ω = (σ²)'`, `σ = (1 - t)(t - ξ')`. -/
  v_poly : v - T.b ᵥ* aeval T.C (derivative (((1 - X) * (X - Polynomial.C ξ')) ^ 2)) ∈ T.Fhat 3
  /-- `v₇ ≠ 0`. -/
  v7 : ∀ i : Fin n, (i : ℕ) = 6 → v i ≠ 0
  /-- `a₇₆ = 0` or `c₆ = c₇`. -/
  split : (∀ i j : Fin n, (i : ℕ) = 6 → (j : ℕ) = 5 → T.A i j = 0) ∨
    ∀ i j : Fin n, (i : ℕ) = 5 → (j : ℕ) = 6 → T.c i = T.c j

/-- **`thm:nine`, Steps 2–3** (TeX 859–889): a minimal generalized tableau of order 9 with 12
stages has nodes `ξ`, `ξ'`, a column `x` and a row `v` as in `NineSetup`; in particular
`a₇₆ = 0` or `c₆ = c₇`. -/
theorem IsMinimal.nine_setup [CharZero K] {T : GTab K n} (hT : T.IsMinimal 9) (hn : n = 12) :
    ∃ (ξ ξ' : K) (x v : Fin n → K), T.NineSetup ξ ξ' x v := by
  obtain ⟨hdF, hdFh⟩ := hT.nine_dims hn
  have hD := hT.nine_D1 hn
  subst hn
  obtain ⟨-, ξ, hξ0, hc45, -⟩ := hT.opening (by norm_num) hdF
  obtain ⟨-, ξ', hξ'1, hc89⟩ := hT.end_opening (by norm_num) hD hdFh
  -- the column (TeX 863–864)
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
  have hx_mem : a⁻¹ • x0 ∈ T.E 3 := Submodule.smul_mem _ _ hx0E
  have hx_supp : SupportedOn (a⁻¹ • x0) 6 12 := fun i hi => by
    have := i.isLt
    simp [hx05 i (by omega)]
  have hx6 : ∀ i : Fin 12, (i : ℕ) = 5 → (a⁻¹ • x0) i ≠ 0 := by
    intro i hi h
    apply hx00
    have h0 := ninea_col7 hT rfl hD hx_mem (fun j hj => by
      by_cases hj5 : (j : ℕ) = 5
      · rw [show j = i from Fin.ext (hj5.trans hi.symm)]; exact h
      · have := j.isLt
        simp [hx05 j (by omega)])
    exact (smul_eq_zero.mp h0).resolve_left (inv_ne_zero ha)
  -- the row (TeX 864–866)
  obtain ⟨v0, hv0E, hv00, hv05⟩ := hT.end_exists_row (by norm_num) hD hdFh
  obtain ⟨z, hz, hzv⟩ := (T.mem_Ehat_iff).1 hv0E
  have hω := natDegree_rowPoly_le hz
  have hvω : v0 - T.b ᵥ* aeval T.C (rowPoly z) ∈ T.Fhat 3 := hzv ▸ T.row_sub_aeval_mem_Fhat hz
  obtain ⟨b, hb, hωb⟩ :=
    hT.end_row_poly (by norm_num) hD hdFh (fun i hi => hc89 i (Or.inl hi)) hv00 hv05 hω hvω
  have hv_poly : b⁻¹ • v0 -
      T.b ᵥ* aeval T.C (derivative (((1 - X) * (X - Polynomial.C ξ')) ^ 2)) ∈ T.Fhat 3 := by
    have e : b⁻¹ • (v0 - T.b ᵥ* aeval T.C (rowPoly z)) =
        b⁻¹ • v0 - T.b ᵥ* aeval T.C (derivative (((1 - X) * (X - Polynomial.C ξ')) ^ 2)) := by
      rw [hωb, map_smul, vecMul_smul, smul_sub, smul_smul, inv_mul_cancel₀ hb, one_smul]
    rw [← e]
    exact Submodule.smul_mem _ _ hvω
  have hv_mem : b⁻¹ • v0 ∈ T.Ehat 3 := Submodule.smul_mem _ _ hv0E
  have hv_supp : SupportedOn (b⁻¹ • v0) 1 7 := fun i hi => by
    simp [hv05 i (by omega)]
  have hv7 : ∀ i : Fin 12, (i : ℕ) = 6 → (b⁻¹ • v0) i ≠ 0 := by
    intro i hi h
    apply hv00
    have h0 := ninea_row6 hT rfl hv_mem (fun j hj => by
      by_cases hj6 : (j : ℕ) = 6
      · rw [show j = i from Fin.ext (hj6.trans hi.symm)]; exact h
      · simp [hv05 j (by omega)])
    exact (smul_eq_zero.mp h0).resolve_left (inv_ne_zero hb)
  -- the case split (TeX 885–887)
  have hsplit : (∀ i j : Fin 12, (i : ℕ) = 6 → (j : ℕ) = 5 → T.A i j = 0) ∨
      ∀ i j : Fin 12, (i : ℕ) = 5 → (j : ℕ) = 6 → T.c i = T.c j := by
    set x := a⁻¹ • x0 with hxdef
    set v := b⁻¹ • v0 with hvdef
    have hF := ninea_comm_mem_F T (ninea_deg_g ξ) hx_poly
    have h0 := hT.1.Ehat_orth_F (k := 3) (ℓ := 5) (by norm_num) _ hv_mem _ hF
    have hxz : ∀ j : Fin 12, (j : ℕ) < 5 → x j = 0 := fun j hj => hx_supp j (by omega)
    have hvz : ∀ i : Fin 12, 7 ≤ (i : ℕ) → v i = 0 := fun i hi => hv_supp i (by omega)
    have hAA : v ⬝ᵥ (T.A *ᵥ (T.A *ᵥ x)) = 0 := by
      have hA1 := T.open_A_vanish (m := 5) (fun j hj => hxz j hj)
      have hA2 := T.open_A_vanish (m := 6) (fun j hj => hA1 j (by omega))
      refine Finset.sum_eq_zero fun i _ => ?_
      by_cases hi : (i : ℕ) ≤ 6
      · rw [hA2 i hi, mul_zero]
      · rw [hvz i (by omega), zero_mul]
    rw [dotProduct_sub, dotProduct_sub, hAA, sub_zero,
      ninea_comm_entry T (by norm_num) hvz hxz] at h0
    have hv6 := hv7 ⟨6, by norm_num⟩ rfl
    have hx5 := hx6 ⟨5, by norm_num⟩ rfl
    rcases mul_eq_zero.mp h0 with h | h
    · exact absurd h hv6
    rcases mul_eq_zero.mp h with h | h
    · rcases mul_eq_zero.mp h with h | h
      · right
        intro i j hi hj
        rw [show i = ⟨5, by norm_num⟩ from Fin.ext hi, show j = ⟨6, by norm_num⟩ from Fin.ext hj]
        exact (sub_eq_zero.mp h).symm
      · left
        intro i j hi hj
        rw [show i = ⟨6, by norm_num⟩ from Fin.ext hi, show j = ⟨5, by norm_num⟩ from Fin.ext hj]
        exact h
    · exact absurd h hx5
  exact ⟨ξ, ξ', a⁻¹ • x0, b⁻¹ • v0,
    { c45 := hc45
      xi_ne := hξ0
      c89 := fun i hi => hc89 i (by omega)
      xi'_ne := hξ'1
      x_mem := hx_mem
      x_supp := hx_supp
      x_poly := hx_poly
      x6 := hx6
      v_mem := hv_mem
      v_supp := hv_supp
      v_poly := hv_poly
      v7 := hv7
      split := hsplit }⟩

/-- **eq:square** (TeX 877–881): for the row and column of `NineSetup` (of a tableau of order 9),
`v A² x = ⟨ω J² g⟩ = -⟨σ² ϑ²⟩`, `σ = (1 - t)(t - ξ')`, `ϑ = t (t - ξ)`. (By supports `v A² x = 0`,
TeX 874–876.) -/
theorem HasOrder.nine_square [CharZero K] {T : GTab K n} (hT : T.HasOrder 9) {ξ ξ' : K}
    {x v : Fin n → K} (h : T.NineSetup ξ ξ' x v) :
    v ⬝ᵥ (T.A *ᵥ (T.A *ᵥ x)) =
      -ang (((1 - X) * (X - Polynomial.C ξ')) ^ 2 * (X * (X - Polynomial.C ξ)) ^ 2) := by
  have hg := ninea_deg_g ξ
  have hϑ := ninea_deg_sq ξ
  have hJg : RK.polyJ (derivative ((X * (X - Polynomial.C ξ)) ^ 2)) =
      (X * (X - Polynomial.C ξ)) ^ 2 := by
    rw [open_polyJ_derivative]; simp
  obtain ⟨f, hf, hxe⟩ : ∃ f ∈ T.F 3,
      x = f + aeval T.C (derivative ((X * (X - Polynomial.C ξ)) ^ 2)) *ᵥ T.η :=
    ⟨_, h.x_poly, by abel⟩
  have h1 := T.pair_A_aeval_sub_mem_F hg
  rw [hJg] at h1
  have h2 := T.pair_A_aeval_sub_mem_F hϑ
  have hz : T.A *ᵥ (T.A *ᵥ x) -
      aeval T.C (RK.polyJ ((X * (X - Polynomial.C ξ)) ^ 2)) *ᵥ T.η ∈ T.F 5 := by
    have e : T.A *ᵥ (T.A *ᵥ x) -
        aeval T.C (RK.polyJ ((X * (X - Polynomial.C ξ)) ^ 2)) *ᵥ T.η =
        T.A *ᵥ (T.A *ᵥ f) +
          T.A *ᵥ (T.A *ᵥ (aeval T.C (derivative ((X * (X - Polynomial.C ξ)) ^ 2)) *ᵥ T.η) -
            aeval T.C ((X * (X - Polynomial.C ξ)) ^ 2) *ᵥ T.η) +
          (T.A *ᵥ (aeval T.C ((X * (X - Polynomial.C ξ)) ^ 2) *ᵥ T.η) -
            aeval T.C (RK.polyJ ((X * (X - Polynomial.C ξ)) ^ 2)) *ᵥ T.η) := by
      rw [hxe]
      simp only [mulVec_add, mulVec_sub]
      abel
    rw [e]
    exact add_mem (add_mem (T.A_mulVec_mem_F (T.A_mulVec_mem_F hf)) (T.A_mulVec_mem_F h1)) h2
  have hJ5 : (RK.polyJ ((X * (X - Polynomial.C ξ)) ^ 2)).natDegree ≤ 5 :=
    (pair_natDegree_polyJ_le _).trans (by omega)
  rw [hT.open_row_pair (k := 3) (ℓ := 5) (by norm_num) (ninea_deg_omega ξ') h.v_poly hJ5 hz,
    ninea_ibp, open_derivative_polyJ]
  simp [ninea_polyJ_eval_zero]

end GTab

end RKShort

end
