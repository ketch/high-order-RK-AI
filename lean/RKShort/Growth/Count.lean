import RKShort.Growth.Thm
import RKShort.Higher

/-!
# Growth bounds: instances and the count (skeleton, `sorry` proofs)

Blueprint: `lean/notes/growth/blueprint.md`, Sections 4 (instances) and 5.6 (count). With [G10] Theorem 1
(`GSit.growth_five`) the count of `RKShort/Higher.lean` gives `6q - 21` stages for `p = 2q ≥ 20` and
`6q - 18 + (q mod 2)` for `p = 2q + 1 ≥ 19` (checked in `lean/notes/growth/count_check.py`).
-/

open Matrix Module Polynomial

open RK (Word Letter)

noncomputable section

namespace RKShort

variable {K : Type*} [Field K]

namespace GTab

variable {n p : ℕ}

/-- `P(diag d) = diag(P(d₁), …, P(dₙ))`. -/
theorem gr_aeval_diagonal (d : Fin n → K) (P : K[X]) :
    aeval (diagonal d) P = diagonal (fun i => P.eval (d i)) := by
  induction P using Polynomial.induction_on' with
  | add p q hp hq =>
    rw [map_add, hp, hq, diagonal_add]
    congr 1
    funext i
    simp
  | monomial k a =>
    rw [aeval_monomial, diagonal_pow, algebraMap_eq_diagonal, diagonal_mul_diagonal]
    congr 1
    funext i
    simp [Polynomial.eval_monomial]

/-- Every `b ω(C)` with `deg ω ≤ k` is the row of an expression of lengths `≤ k` with row
polynomial `ω`. -/
theorem gr_exists_rowExpr (T : GTab K n) {k : ℕ} {ω : K[X]} (hω : ω.natDegree ≤ k) :
    ∃ x ∈ exprLE K k, rowPoly x = ω ∧ T.row x = T.b ᵥ* aeval T.C ω := by
  refine pair_poly_induction (fun P : K[X] =>
    ∃ x ∈ exprLE K k, rowPoly x = P ∧ T.row x = T.b ᵥ* aeval T.C P) ?_ ?_ ?_ ?_ hω
  · exact ⟨0, zero_mem _, map_zero _, by simp⟩
  · rintro P Q ⟨y, hy, h1, h2⟩ ⟨y', hy', h1', h2'⟩
    exact ⟨y + y', add_mem hy hy', by rw [map_add, h1, h1'],
      by rw [map_add, h2, h2', map_add, vecMul_add]⟩
  · rintro a P ⟨y, hy, h1, h2⟩
    exact ⟨a • y, Submodule.smul_mem _ a hy, by rw [map_smul, h1],
      by rw [map_smul, h2, map_smul, vecMul_smul]⟩
  · intro i hi
    refine ⟨Finsupp.single (List.replicate i Letter.C) 1,
      single_mem_exprLE (by simpa using hi) 1, ?_, ?_⟩
    · rw [rowPoly_single, one_smul, rpoly_replicate_C]
    · rw [T.row_single, one_smul, T.word_replicate_C, aeval_X_pow]

/-- Separation in situation (i): `f(C) η ∈ F_j`, `deg f ≤ j`, `2j + 1 ≤ p` give `f = 0`. -/
theorem IsMinimal.gr_sep_col [CharZero K] {T : GTab K n} (hT : T.IsMinimal p) {j : ℕ}
    (hj : 2 * j + 1 ≤ p) (f : K[X]) (hf : f.natDegree ≤ j)
    (hmem : aeval (diagonal T.c) f *ᵥ T.η ∈ T.F j) : f = 0 := by
  have hn := hT.pos (by omega)
  have hη := hT.eta_first_ne hn
  obtain ⟨y, hy, hy1, hy2⟩ := T.open_exists_expr hf
  obtain ⟨y', hy', hy'0, hy'2⟩ := T.mem_F_iff.1 hmem
  have h := hT.1.colPoly_unique hn hη (by omega) hy hy' (by rw [hy2, hy'2]; rfl)
  rw [← hy1, h, hy'0]

/-- Separation in the transposed and reversed coordinates (situations (ii), (iii)):
`f(D) z ∈ Π F̂_jᵀ` with `D = Π(I - C)Π`, `z = Π bᵀ`, `deg f ≤ j`, `2j + 1 ≤ p` give `f = 0`. -/
theorem HasOrder.gr_sep_row [CharZero K] {T : GTab K n} (hT : T.HasOrder p) {j : ℕ}
    (hj : 2 * j + 1 ≤ p) (f : K[X]) (hf : f.natDegree ≤ j)
    (hmem : aeval (diagonal (fun i => 1 - T.c i.rev)) f *ᵥ (fun i => T.b i.rev) ∈
      (T.Fhat j).map (reflVec (K := K) n).toLinearMap) : f = 0 := by
  set g : K[X] := f.comp (1 - X) with hg
  have hdeg1 : (1 - X : K[X]).natDegree ≤ 1 :=
    (natDegree_sub_le _ _).trans (by simp)
  have hgdeg : g.natDegree ≤ j :=
    natDegree_comp_le.trans ((Nat.mul_le_mul hf hdeg1).trans (by omega))
  have hvec : aeval (diagonal (fun i => 1 - T.c i.rev)) f *ᵥ (fun i => T.b i.rev) =
      reflVec (K := K) n (T.b ᵥ* aeval T.C g) := by
    funext i
    rw [gr_aeval_diagonal, refl_vec_apply, GTab.C, gr_aeval_diagonal, mulVec_diagonal,
      vecMul_diagonal, hg, eval_comp]
    simp [mul_comm]
  rw [hvec] at hmem
  obtain ⟨v, hv, hv2⟩ := Submodule.mem_map.1 hmem
  have hv3 : v = T.b ᵥ* aeval T.C g := (reflVec (K := K) n).injective hv2
  obtain ⟨x, hx, hx1, hx2⟩ := gr_exists_rowExpr T hgdeg
  obtain ⟨x', hx', hx'0, hx'2⟩ := T.mem_Fhat_iff.1 hv
  have h := hT.rowPoly_unique hj hx hx' (by rw [hx2, hx'2, hv3])
  have hg0 : g = 0 := by rw [← hx1, h, hx'0]
  have hff : f = g.comp (1 - X) := by
    rw [hg, comp_assoc]
    simp
  rw [hff, hg0, zero_comp]

/-- Situation (i) with separation: `sep` from `HasOrder.colPoly_unique`. -/
theorem IsMinimal.exists_gsit [CharZero K] {T : GTab K n} (hT : T.IsMinimal p) :
    ∃ S : GSit K n, S.p = p ∧ ∀ k, S.F k = T.F k := by
  obtain ⟨S, hSp, -, -, hSd, hSz, hSF⟩ := hT.exists_sit
  refine ⟨⟨S, fun j hj f hf _ hmem => ?_⟩, hSp, hSF⟩
  rw [hSd, hSz, hSF] at hmem
  exact hT.gr_sep_col (by omega) f hf hmem

/-- Situations (ii) and (iii) with separation: `sep` from `HasOrder.rowPoly_unique`. -/
theorem IsMinimal.exists_gsit_hat [CharZero K] {T : GTab K n} (hT : T.IsMinimal p)
    (hb : T.b ᵥ* T.muHat 1 ≠ 0) :
    ∃ S : GSit K n, S.p = p ∧ ∀ k, finrank K (S.F k) = finrank K (T.Fhat k) := by
  by_cases hx : ∃ x : Fin n → K, x ≠ 0 ∧ T.A *ᵥ x = 0 ∧ T.C *ᵥ x = x
  · obtain ⟨x, hx0, hA, hC⟩ := hx
    obtain ⟨T', hn, hT', hA', hc', -, hfin⟩ := hT.exists_moved hx0 hA hC
    obtain ⟨S, hSp, -, -, hSd, hSz, hSF⟩ := hT'.exists_sit_last hn hA' hc'
    refine ⟨⟨S, fun j hj f hf _ hmem => ?_⟩, hSp, fun k => ?_⟩
    · rw [hSd, hSz, hSF] at hmem
      exact hT'.1.gr_sep_row (by omega) f hf hmem
    · rw [hSF, LinearEquiv.finrank_map_eq, hfin]
  · have hker : ∀ x, T.A *ᵥ x = 0 → T.C *ᵥ x = x → x = 0 := fun x hA hC => by
      by_contra h
      exact hx ⟨x, h, hA, hC⟩
    obtain ⟨S, hSp, -, -, hSd, hSz, hSF, hfin⟩ := hT.exists_sit_noEig hb hker
    refine ⟨⟨S, fun j hj f hf _ hmem => ?_⟩, hSp, hfin⟩
    rw [hSd, hSz, hSF] at hmem
    exact hT.1.gr_sep_row (by omega) f hf hmem

/-- [G10] Theorem 1 iterated in one situation: from `dim F₅ ≥ a`,
`5k + (k mod 2) + 2a ≤ 2 dim F_k + 30` for `9 ≤ k`, `2k ≤ p + 1`. -/
theorem _root_.RKShort.GSit.gr_iter [CharZero K] (S : GSit K n) {a : ℕ}
    (h5 : a ≤ finrank K (S.F 5)) : ∀ k : ℕ, 9 ≤ k → 2 * k ≤ S.p + 1 →
      5 * k + k % 2 + 2 * a ≤ 2 * finrank K (S.F k) + 30 := by
  intro k
  induction k using Nat.strong_induction_on with
  | _ k ih =>
    intro hk hkp
    by_cases hk11 : 11 ≤ k
    · have h1 := ih (k - 2) (by omega) (by omega) (by omega)
      have h2 := S.growth_five (k - 2) (by omega) (by omega)
      rw [show k - 2 + 2 = k by omega] at h2
      have : (k - 2) % 2 = k % 2 := by omega
      omega
    · have := S.toSit.tz_iter (a := a) (k := k) h5 (by omega) (by omega)
      have hk' : k = 9 ∨ k = 10 := by omega
      rcases hk' with rfl | rfl <;> simp at this ⊢ <;> omega

/-- The rows: `5k + (k mod 2) ≤ 2 dim F̂_k + 20` for `9 ≤ k`, `2k ≤ p + 1`. -/
theorem IsMinimal.gr_Fhat [CharZero K] {T : GTab K n} (hT : T.IsMinimal p) {k : ℕ}
    (hk : 9 ≤ k) (hkp : 2 * k ≤ p + 1) : 5 * k + k % 2 ≤ 2 * finrank K (T.Fhat k) + 20 := by
  by_cases hb : T.b ᵥ* T.muHat 1 = 0
  · obtain ⟨S, hSp, hSF⟩ := (T.refl_isMinimal hb hT).exists_gsit
    have h5 := ((T.refl_isMinimal hb hT).surplus (by omega)).1
    have := S.gr_iter (a := 5) (by rw [hSF]; exact h5) k hk (by omega)
    rw [hSF, T.finrank_refl_F hb] at this
    omega
  · have h5 : 5 ≤ finrank K (T.Fhat 5) := by
      have := hT.finrank_Fhat_ge (j := 5) (by norm_num) (by omega)
      simp only [hb, ne_eq, not_false_eq_true, ite_true] at this
      omega
    obtain ⟨S, hSp, hSF⟩ := hT.exists_gsit_hat hb
    have := S.gr_iter (a := 5) (by rw [hSF]; exact h5) k hk (by omega)
    rw [hSF] at this
    omega

/-- The rows in situation (iii): `5k + (k mod 2) ≤ 2 dim F̂_k + 18`. -/
theorem IsMinimal.gr_Fhat_noEig [CharZero K] {T : GTab K n} (hT : T.IsMinimal p)
    (hb : T.b ᵥ* T.muHat 1 ≠ 0) (hker : ∀ x, T.A *ᵥ x = 0 → T.C *ᵥ x = x → x = 0) {k : ℕ}
    (hk : 9 ≤ k) (hkp : 2 * k ≤ p + 1) : 5 * k + k % 2 ≤ 2 * finrank K (T.Fhat k) + 18 := by
  have h4 := hT.typezero (by omega) hb hker
  have h5 : 6 ≤ finrank K (T.Fhat 5) := by
    have := hT.tz_Fhat_chain (j := 4) (k := 5) (by norm_num) (by norm_num) (by omega) h4
    omega
  obtain ⟨S, hSp, hSF⟩ := hT.exists_gsit_hat hb
  have := S.gr_iter (a := 6) (by rw [hSF]; exact h5) k hk (by omega)
  rw [hSF] at this
  omega

/-- The count with [G10] Theorem 1, even order: `6q - 21` stages for `p = 2q ≥ 20`. -/
theorem IsMinimal.growth_even [CharZero K] {T : GTab K n} (hT : T.IsMinimal p) {q : ℕ}
    (hpq : p = 2 * q) (hp : 20 ≤ p) : 6 * q ≤ n + 21 := by
  subst hpq
  have hn := hT.pos (by omega)
  have hη := hT.eta_first_ne hn
  have hE := hT.1.finrank_E hn hη (ℓ := q) (by omega)
  obtain ⟨S, hSp, hSF⟩ := hT.exists_gsit
  have hF := S.gr_iter (a := 5) (by rw [hSF]; exact (hT.surplus (by omega)).1) q (by omega)
    (by omega)
  rw [hSF] at hF
  have hFh := hT.gr_Fhat (k := q - 1) (by omega) (by omega)
  have hcut := hT.1.cut_E (k := q - 1) (ℓ := q) (by omega)
  have : (q - 1) % 2 + q % 2 = 1 := by omega
  omega

/-- The count with [G10] Theorem 1, odd order: `6q - 18 + (q mod 2)` stages for `p = 2q + 1 ≥ 19`. -/
theorem IsMinimal.growth_odd [CharZero K] {T : GTab K n} (hT : T.IsMinimal p) {q : ℕ}
    (hpq : p = 2 * q + 1) (hp : 19 ≤ p) : 6 * q + q % 2 ≤ n + 18 := by
  subst hpq
  have hn := hT.pos (by omega)
  have hη := hT.eta_first_ne hn
  have hE := hT.1.finrank_E hn hη (ℓ := q) (by omega)
  obtain ⟨S, hSp, hSF⟩ := hT.exists_gsit
  have hF := S.gr_iter (a := 5) (by rw [hSF]; exact (hT.surplus (by omega)).1) q (by omega)
    (by omega)
  rw [hSF] at hF
  by_cases hx : ∃ x : Fin n → K, x ≠ 0 ∧ T.A *ᵥ x = 0 ∧ T.C *ᵥ x = x
  · obtain ⟨x, hx0, hA, hC⟩ := hx
    obtain ⟨hnot, horth⟩ := hT.end_b (q := q) (by omega) hx0 hA hC
    have h1 := finrank_add_finrank_le_of_orth _ _ horth
    rw [cnt_finrank_sup_span hnot] at h1
    have hFh := hT.gr_Fhat (k := q) (by omega) (by omega)
    omega
  · have hker : ∀ x, T.A *ᵥ x = 0 → T.C *ᵥ x = x → x = 0 := fun x hA hC => by
      by_contra h
      exact hx ⟨x, h, hA, hC⟩
    have hb : T.b ᵥ* T.muHat 1 ≠ 0 := by
      intro hb
      obtain ⟨-, hA, hC⟩ := hT.end_a hn hb
      have := congrFun (hker _ hA hC) ⟨n - 1, by omega⟩
      simp at this
    have hFh := hT.gr_Fhat_noEig hb hker (k := q) (by omega) (by omega)
    have hcut := hT.1.cut_E (k := q) (ℓ := q) (by omega)
    omega

/-- Every generalized tableau of order `p = 2q ≥ 20` has at least `6q - 21` stages. -/
theorem HasOrder.growth_even [CharZero K] {s : ℕ} {T : GTab K s} (hT : T.HasOrder p) {q : ℕ}
    (hpq : p = 2 * q) (hp : 20 ≤ p) : 6 * q ≤ s + 21 := by
  obtain ⟨m, hm, T', hT'⟩ := exists_isMinimal T hT
  have := hT'.growth_even hpq hp
  omega

/-- Every generalized tableau of order `p = 2q + 1 ≥ 19` has at least `6q - 18 + (q mod 2)` stages. -/
theorem HasOrder.growth_odd [CharZero K] {s : ℕ} {T : GTab K s} (hT : T.HasOrder p) {q : ℕ}
    (hpq : p = 2 * q + 1) (hp : 19 ≤ p) : 6 * q + q % 2 ≤ s + 18 := by
  obtain ⟨m, hm, T', hT'⟩ := exists_isMinimal T hT
  have := hT'.growth_odd hpq hp
  omega

end GTab

/-- Classical explicit methods, even order `p = 2q ≥ 20`: at least `6q - 21` stages. -/
theorem classical_growth_even [CharZero K] {s p : ℕ} {M : Matrix (Fin s) (Fin s) K}
    (hM : RK.StrictLower M) {b : Fin s → K} (h : RK.MCaterpillarOrder M b p) {q : ℕ}
    (hpq : p = 2 * q) (hp : 20 ≤ p) : 6 * q ≤ s + 21 :=
  ((hasOrder_classicalTab_iff M hM b p).2 h).growth_even hpq hp

/-- Classical explicit methods, odd order `p = 2q + 1 ≥ 19`: at least `6q - 18 + (q mod 2)` stages. -/
theorem classical_growth_odd [CharZero K] {s p : ℕ} {M : Matrix (Fin s) (Fin s) K}
    (hM : RK.StrictLower M) {b : Fin s → K} (h : RK.MCaterpillarOrder M b p) {q : ℕ}
    (hpq : p = 2 * q + 1) (hp : 19 ≤ p) : 6 * q + q % 2 ≤ s + 18 :=
  ((hasOrder_classicalTab_iff M hM b p).2 h).growth_odd hpq hp

end RKShort

end
