import RKShort.Growth

/-!
# The last stage when `D(1)` holds (`lem:end`, TeX 500–519)

Blueprint: `lean/notes/short/cnt_blueprint.md`.

* `IsMinimal.end_a` (`lem:end` (a)): if `b μ̂₁ = 0` then `c_n = 1`, `A e_n = 0`, `C e_n = e_n`,
  with `e_n = Pi.single ⟨n - 1, _⟩ 1` (stage `n` is index `n - 1`).
* `IsMinimal.end_b` (`lem:end` (b)): if `x ≠ 0`, `A x = 0`, `C x = x` and `2q ≤ p - 1` (written
  `2q + 1 ≤ p`), then `x ∉ E_q` and every row of `F̂_q` annihilates `E_q ⊕ span {x}` (the sum is
  direct because `x ∉ E_q`; the dimension of the sum is `cnt_finrank_sup_span`).
-/

open Matrix Module Polynomial

noncomputable section

namespace RKShort

open RK (Word Letter)

variable {K : Type*} [Field K]

/-- If `x ∉ U`, then `dim (U ⊔ span {x}) = dim U + 1`. -/
theorem cnt_finrank_sup_span {n : ℕ} {U : Submodule K (Fin n → K)} {x : Fin n → K} (hx : x ∉ U) :
    finrank K (U ⊔ Submodule.span K {x} : Submodule K (Fin n → K)) = finrank K U + 1 := by
  have hx0 : x ≠ 0 := fun h => hx (h ▸ U.zero_mem)
  have hinf : U ⊓ Submodule.span K {x} = ⊥ := by
    rw [eq_bot_iff]
    intro y hy
    rw [Submodule.mem_inf] at hy
    obtain ⟨hyU, hyx⟩ := hy
    obtain ⟨a, rfl⟩ := Submodule.mem_span_singleton.1 hyx
    by_cases ha : a = 0
    · simp [ha]
    · exfalso
      apply hx
      have := U.smul_mem a⁻¹ hyU
      rwa [smul_smul, inv_mul_cancel₀ ha, one_smul] at this
  have h := Submodule.finrank_sup_add_finrank_inf_eq U (Submodule.span K {x})
  rw [hinf, finrank_bot, finrank_span_singleton hx0] at h
  omega

namespace GTab

variable {n p : ℕ}

/-- `C^i x = x` when `C x = x`. -/
theorem cnt_C_pow_mulVec (T : GTab K n) {x : Fin n → K} (hC : T.C *ᵥ x = x) (i : ℕ) :
    T.C ^ i *ᵥ x = x := by
  induction i with
  | zero => simp
  | succ i ih => rw [pow_succ, ← mulVec_mulVec, hC, ih]

/-- Every row of `F̂_k` annihilates a column `x` with `A x = 0`, `C x = x` (any tableau, any `k`):
`μ̂_j x = C^(j-1) A x - (1/j)(x - C^j x) = 0`, and `w x` is a multiple of `x`. -/
theorem cnt_Fhat_orth_eigen (T : GTab K n) {x : Fin n → K} (hA : T.A *ᵥ x = 0)
    (hC : T.C *ᵥ x = x) (k : ℕ) : ∀ v ∈ T.Fhat k, v ⬝ᵥ x = 0 := by
  have hword : ∀ w : Word, ∃ a : K, T.word w *ᵥ x = a • x := by
    intro w
    induction w with
    | nil => exact ⟨1, by simp⟩
    | cons Z w ih =>
      obtain ⟨a, ha⟩ := ih
      cases Z with
      | A => exact ⟨0, by rw [word_cons, ← mulVec_mulVec, ha, mulVec_smul, letter_A, hA,
                            smul_zero, zero_smul]⟩
      | C => exact ⟨a, by rw [word_cons, ← mulVec_mulVec, ha, mulVec_smul, letter_C, hC]⟩
  have hmu : ∀ j, T.muHat j *ᵥ x = 0 := by
    intro j
    rw [muHat, sub_mulVec, ← mulVec_mulVec, hA, mulVec_zero, smul_mulVec, sub_mulVec,
      one_mulVec, cnt_C_pow_mulVec T hC, sub_self, smul_zero, sub_zero]
  have key : ∀ v ∈ Fhat T k, ∀ y ∈ Submodule.span K ({x} : Set (Fin n → K)), v ⬝ᵥ y = 0 := by
    apply base_orth_span
    rintro v ⟨j, w, hj, hl, rfl⟩ y rfl
    obtain ⟨a, ha⟩ := hword w
    rw [← dotProduct_mulVec, ← mulVec_mulVec, ha, mulVec_smul, hmu j, smul_zero, dotProduct_zero]
  exact fun v hv => key v hv x (Submodule.mem_span_singleton_self x)

/-- **`lem:end` (a)** (TeX 504, 509): if `b μ̂₁ = 0`, then `c_n = 1`, and the last coordinate
vector `e_n` satisfies `A e_n = 0` and `C e_n = e_n`. -/
theorem IsMinimal.end_a {T : GTab K n} (hT : T.IsMinimal p) (hn : 0 < n)
    (h : T.b ᵥ* T.muHat 1 = 0) :
    T.c ⟨n - 1, by omega⟩ = 1 ∧
      T.A *ᵥ Pi.single (⟨n - 1, by omega⟩ : Fin n) (1 : K) = 0 ∧
      T.C *ᵥ Pi.single (⟨n - 1, by omega⟩ : Fin n) (1 : K) =
        Pi.single (⟨n - 1, by omega⟩ : Fin n) (1 : K) := by
  have hbl := hT.b_last_ne hn
  have hcol : ∀ i : Fin n, T.A i ⟨n - 1, by omega⟩ = 0 := fun i =>
    T.strictLower i _ (by rw [Fin.le_iff_val_le_val]; have := i.isLt; simp only; omega)
  have h1 : T.muHat 1 = T.A - (1 - T.C) := by simp [muHat]
  have hl := congrFun h ⟨n - 1, by omega⟩
  rw [h1, vecMul_sub, vecMul_sub, vecMul_one] at hl
  have hbA : (T.b ᵥ* T.A) ⟨n - 1, by omega⟩ = 0 := by
    simp only [vecMul, dotProduct, hcol, mul_zero, Finset.sum_const_zero]
  simp only [Pi.sub_apply, Pi.zero_apply, vecMul_C, hbA] at hl
  have hc : T.c ⟨n - 1, by omega⟩ = 1 := by
    have h' : T.b ⟨n - 1, by omega⟩ * (1 - T.c ⟨n - 1, by omega⟩) = 0 := by
      linear_combination -hl
    rcases mul_eq_zero.1 h' with h'' | h''
    · exact absurd h'' hbl
    · linear_combination -h''
  refine ⟨hc, ?_, ?_⟩
  · funext i
    simp [mulVec, dotProduct, Pi.single_apply, hcol]
  · funext i
    rw [C_mulVec]
    by_cases hi : i = ⟨n - 1, by omega⟩
    · subst hi; simp [hc]
    · simp [hi]

/-- **`lem:end` (b)** (TeX 505, 511–519): if `x ≠ 0`, `A x = 0`, `C x = x` and `2q ≤ p - 1`, then
`x ∉ E_q` and every row in `F̂_q` annihilates `E_q ⊕ span {x}`. -/
theorem IsMinimal.end_b [CharZero K] {T : GTab K n} (hT : T.IsMinimal p) {q : ℕ}
    (hq : 2 * q + 1 ≤ p) {x : Fin n → K} (hx : x ≠ 0) (hA : T.A *ᵥ x = 0) (hC : T.C *ᵥ x = x) :
    x ∉ T.E q ∧ ∀ v ∈ T.Fhat q, ∀ y ∈ T.E q ⊔ Submodule.span K {x}, v ⬝ᵥ y = 0 := by
  have horth : ∀ v ∈ T.Fhat q, ∀ y ∈ T.E q ⊔ Submodule.span K {x}, v ⬝ᵥ y = 0 := by
    intro v hv y hy
    obtain ⟨e, he, z, hz, rfl⟩ := Submodule.mem_sup.1 hy
    obtain ⟨a, rfl⟩ := Submodule.mem_span_singleton.1 hz
    rw [dotProduct_add, dotProduct_smul, hT.1.Fhat_orth_E (k := q) (ℓ := q) (by omega) v hv e he,
      T.cnt_Fhat_orth_eigen hA hC q v hv, smul_zero, add_zero]
  have hn : 0 < n := by
    rcases Nat.eq_zero_or_pos n with h | h
    · subst h; exact absurd (funext fun i => Fin.elim0 i) hx
    · exact h
  have hbx : T.b ⬝ᵥ x ≠ 0 := fun h =>
    hx (hT.col_eigen_eq_zero (lam := 1) hA (by rw [one_smul]; exact hC) h)
  refine ⟨fun hxE => hbx ?_, horth⟩
  obtain ⟨y, hy, rfl⟩ := (T.mem_E_iff).1 hxE
  have hpair : ∀ a, a ≤ q → ang (X ^ a * colPoly y) = T.b ⬝ᵥ T.col y := by
    intro a ha
    have h := hT.1.eq_pair (k := a) (ℓ := q)
      (x := Finsupp.single (List.replicate a Letter.C) 1) (y := y)
      (single_mem_exprLE (by simp) 1) hy (by omega)
    rw [T.row_single, rowPoly_single, rpoly_replicate_C, word_replicate_C, one_smul, one_smul] at h
    rw [← h, ← dotProduct_mulVec, cnt_C_pow_mulVec T hC]
  have hc0 := hT.c_first hn
  have hx1 : T.col y ⟨0, hn⟩ = 0 := by
    have h := congrFun hC ⟨0, hn⟩
    rw [C_mulVec, hc0, zero_mul] at h
    exact h.symm
  have hP0 : (colPoly y).eval 0 = 0 := by
    have h := T.col_apply_zero hn hc0 y
    rw [hx1] at h
    exact (mul_eq_zero.1 h.symm).resolve_right (hT.eta_first_ne hn)
  have hdeg := natDegree_colPoly_le hy
  obtain ⟨Q, hQ⟩ : X ∣ colPoly y :=
    Polynomial.X_dvd_iff.2 (by rwa [Polynomial.coeff_zero_eq_eval_zero])
  have hQ0 : Q = 0 := by
    by_contra hQne
    have hdQ : Q.natDegree + 1 ≤ q := by
      rw [hQ, Polynomial.natDegree_X_mul hQne] at hdeg; exact hdeg
    apply hQne
    refine orthTo_eq_zero 1 1 (q - 1) (by omega) ?_
    rw [alg_orthTo_iff]
    intro j hj
    rw [show (X ^ 1 * (1 - X) ^ 1) * Q * X ^ j = X ^ j * colPoly y - X ^ (j + 1) * colPoly y by
        rw [hQ]; ring,
      map_sub, hpair j (by omega), hpair (j + 1) (by omega), sub_self]
  rw [← hpair 0 (Nat.zero_le _), hQ, hQ0, mul_zero, mul_zero, map_zero]

-- Count

end GTab

end RKShort

end
