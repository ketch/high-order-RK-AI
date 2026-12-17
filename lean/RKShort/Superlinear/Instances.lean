import RKShort.Superlinear.Thm1
import RKShort.Sep
import RKShort.Reflect

/-!
# Superlinear bound: Theorem 1 for the columns and rows of a generalized tableau

Blueprint: `lean/notes/superlinear/blueprint.md`, Sections 1 and 5. Source: `realization/superlinear/PROOF.md`,
Setting and Theorem 1 (columns for `2(j+2) ≤ p`, rows for `2(j+2) ≤ p - 1`).

Columns: `E_i = T.E i`, `F_i = T.F i`, `φ` from `HasOrder.exists_polyE` (`lem:sep`). Rows: transpose,
reverse the stages (`reflVec`), replace `C` by `I - C` and `t` by `1 - t`; `φ̂` from
`HasOrder.exists_polyEhat`. Neither needs `b μ̂₁ = 0`.
-/

open Matrix Polynomial Module

noncomputable section

namespace RKShort

variable {K : Type*} [Field K]

/-! ## Helpers: prepending a letter to an expression -/

/-- Prepend the letter `Z` to every word of an expression. -/
def slPre (Z : RK.Letter) : (RK.Word →₀ K) →ₗ[K] (RK.Word →₀ K) :=
  Finsupp.lmapDomain K K (List.cons Z)

theorem sl_pre_single (Z : RK.Letter) (w : RK.Word) (a : K) :
    slPre Z (Finsupp.single w a) = Finsupp.single (Z :: w) a := by
  simp [slPre, Finsupp.mapDomain_single]

theorem sl_pre_mem (Z : RK.Letter) {k : ℕ} {y : RK.Word →₀ K} (hy : y ∈ exprLE K k) :
    slPre Z y ∈ exprLE K (k + 1) := by
  refine pair_exprLE_induction (fun y => slPre Z y ∈ exprLE K (k + 1)) ?_ ?_ ?_ ?_ hy
  · rw [map_zero]; exact zero_mem _
  · intro y y' h h'; rw [map_add]; exact add_mem h h'
  · intro a y h; rw [map_smul]; exact Submodule.smul_mem _ a h
  · intro w hw
    rw [sl_pre_single]
    exact single_mem_exprLE (by simp; omega) 1

theorem sl_colPoly_pre_A (y : RK.Word →₀ K) :
    colPoly (slPre RK.Letter.A y) = RK.polyJ (colPoly y) := by
  induction y using Finsupp.induction_linear with
  | zero => simp
  | add y y' h h' => simp only [map_add, h, h']
  | single w a =>
    rw [sl_pre_single, colPoly_single, colPoly_single, map_smul]
    rfl

theorem sl_colPoly_pre_C (y : RK.Word →₀ K) :
    colPoly (slPre RK.Letter.C y) = X * colPoly y := by
  induction y using Finsupp.induction_linear with
  | zero => simp
  | add y y' h h' => simp only [map_add, h, h', mul_add]
  | single w a =>
    rw [sl_pre_single, colPoly_single, colPoly_single, mul_smul_comm]
    rfl

/-- `P ↦ P(1 - t)` as a linear map. -/
def slComp : K[X] →ₗ[K] K[X] where
  toFun P := P.comp (1 - X)
  map_add' _ _ := add_comp
  map_smul' a P := smul_comp a P (1 - X)

theorem sl_comp_apply (P : K[X]) : slComp P = P.comp (1 - X) := rfl

theorem sl_natDegree_comp_le (P : K[X]) : (P.comp (1 - X)).natDegree ≤ P.natDegree := by
  refine natDegree_comp_le.trans ?_
  have h : (1 - X : K[X]).natDegree ≤ 1 :=
    (natDegree_sub_le _ _).trans (by simp)
  calc P.natDegree * (1 - X : K[X]).natDegree ≤ P.natDegree * 1 := Nat.mul_le_mul_left _ h
    _ = P.natDegree := mul_one _

namespace GTab

variable {n : ℕ} {T : GTab K n}

theorem sl_col_pre (T : GTab K n) (Z : RK.Letter) (y : RK.Word →₀ K) :
    T.col (slPre Z y) = T.letter Z *ᵥ T.col y := by
  induction y using Finsupp.induction_linear with
  | zero => simp
  | add y y' h h' => simp only [map_add, h, h', mulVec_add]
  | single w a =>
    rw [sl_pre_single, col_single, col_single, word_cons, mulVec_smul, mulVec_mulVec]

theorem sl_row_reflAppend (T : GTab K n) (Z : RK.Letter) (x : RK.Word →₀ K) :
    T.row (reflAppend Z x) = T.row x ᵥ* refl_letterR T Z := by
  rw [refl_row_eq, refl_row_eq, refl_wmat_reflAppend, vecMul_vecMul]

theorem sl_E_mono (T : GTab K n) (i : ℕ) : T.E i ≤ T.E (i + 1) := by
  intro x hx
  obtain ⟨y, hy, rfl⟩ := T.mem_E_iff.1 hx
  exact T.col_mem_E (exprLE_mono (Nat.le_succ i) hy)

theorem sl_Ehat_mono (T : GTab K n) (i : ℕ) : T.Ehat i ≤ T.Ehat (i + 1) := by
  intro x hx
  obtain ⟨y, hy, rfl⟩ := T.mem_Ehat_iff.1 hx
  exact T.row_mem_Ehat (exprLE_mono (Nat.le_succ i) hy)

/-- The columns of a generalized tableau of order `p ≥ 2(j+2)` (with `η₁ ≠ 0`) give the data of
Theorem 1, with `F_i = T.F i`. -/
theorem HasOrder.sl_exists_colData [CharZero K] {p j : ℕ} (hT : T.HasOrder p) (hn : 0 < n)
    (hη : T.η ⟨0, hn⟩ ≠ 0) (hj : 2 * (j + 2) ≤ p) : ∃ D : SLData K n j, D.F = T.F := by
  obtain ⟨φ0, hφ0, -, -⟩ := hT.exists_polyE hn hη (ℓ := j + 2) hj
  obtain ⟨g, hg⟩ := LinearMap.exists_extend φ0
  have hgc : ∀ y ∈ exprLE K (j + 2), g (T.col y) = colPoly y := by
    intro y hy
    rw [← hφ0 y hy, ← hg]
    rfl
  refine ⟨⟨T.A, T.c, T.E, T.F, g, T.strictLower, fun i _ _ => T.sl_E_mono i,
    fun i _ _ => T.F_le_E i, ?_, ?_, ?_, ?_, ?_⟩, rfl⟩
  · intro i _ h2 x hx
    obtain ⟨y, hy, rfl⟩ := T.mem_E_iff.1 hx
    rw [hgc y (exprLE_mono h2 hy)]
    constructor
    · intro hF
      obtain ⟨y', hy', h0', he⟩ := T.mem_F_iff.1 hF
      rw [← hT.colPoly_unique hn hη (ℓ := i) (by omega) hy' hy he, h0']
    · intro h0
      exact T.mem_F_iff.2 ⟨y, hy, h0, rfl⟩
  · intro i _ h2 x hx
    obtain ⟨y, hy, rfl⟩ := T.mem_E_iff.1 hx
    rw [hgc y (exprLE_mono h2 hy)]
    exact natDegree_colPoly_le hy
  · intro i _ h2 P hP
    obtain ⟨φi, hφi, -, hrange⟩ := hT.exists_polyE hn hη (ℓ := i) (by omega)
    have hmem : P ∈ LinearMap.range φi := by
      rw [hrange, Polynomial.mem_degreeLE]
      exact degree_le_of_natDegree_le hP
    obtain ⟨⟨x, hx⟩, hxP⟩ := hmem
    obtain ⟨y, hy, rfl⟩ := T.mem_E_iff.1 hx
    refine ⟨T.col y, hx, ?_⟩
    rw [hgc y (exprLE_mono h2 hy), ← hφi y hy]
    exact hxP
  · intro i _ h2 x hx
    obtain ⟨y, hy, rfl⟩ := T.mem_E_iff.1 hx
    have hmem := sl_pre_mem RK.Letter.A hy
    have e : T.A *ᵥ T.col y = T.col (slPre RK.Letter.A y) := by rw [sl_col_pre]; rfl
    rw [e, hgc _ (exprLE_mono (by omega) hmem), hgc y (exprLE_mono (by omega) hy),
      sl_colPoly_pre_A]
    exact ⟨T.col_mem_E hmem, rfl⟩
  · intro i _ h2 x hx
    obtain ⟨y, hy, rfl⟩ := T.mem_E_iff.1 hx
    have hmem := sl_pre_mem RK.Letter.C hy
    have e : diagonal T.c *ᵥ T.col y = T.col (slPre RK.Letter.C y) := by rw [sl_col_pre]; rfl
    rw [e, hgc _ (exprLE_mono (by omega) hmem), hgc y (exprLE_mono (by omega) hy),
      sl_colPoly_pre_C]
    exact ⟨T.col_mem_E hmem, rfl⟩

/-- The rows of a generalized tableau of order `p ≥ 2(j+2) + 1`, stages reversed, give the data of
Theorem 1, with `dim F_i = dim F̂_i`. -/
theorem HasOrder.sl_exists_rowData [CharZero K] {p j : ℕ} (hT : T.HasOrder p) (hj : 2 * (j + 2) + 1 ≤ p) :
    ∃ D : SLData K n j, ∀ i, finrank K (D.F i) = finrank K (T.Fhat i) := by
  obtain ⟨φ0, hφ0, -, -⟩ := hT.exists_polyEhat (k := j + 2) hj
  obtain ⟨g, hg⟩ := LinearMap.exists_extend φ0
  set R : (Fin n → K) →ₗ[K] (Fin n → K) := (reflVec n (K := K)).toLinearMap with hR
  set φ : (Fin n → K) →ₗ[K] K[X] :=
    slComp ∘ₗ g ∘ₗ ((reflVec n).symm : (Fin n → K) ≃ₗ[K] (Fin n → K)).toLinearMap with hφ
  have hgr : ∀ x ∈ exprLE K (j + 2), φ (R (T.row x)) = (rowPoly x).comp (1 - X) := by
    intro x hx
    simp only [hφ, hR, LinearMap.comp_apply, LinearEquiv.coe_coe, LinearEquiv.coe_toLinearMap,
      LinearEquiv.symm_apply_apply,
      sl_comp_apply]
    rw [← hφ0 x hx, ← hg]
    rfl
  have hmemE : ∀ i x', x' ∈ (T.Ehat i).map R ↔ ∃ x ∈ exprLE K i, R (T.row x) = x' := by
    intro i x'
    constructor
    · rintro ⟨v, hv, rfl⟩
      obtain ⟨x, hx, rfl⟩ := T.mem_Ehat_iff.1 hv
      exact ⟨x, hx, rfl⟩
    · rintro ⟨x, hx, rfl⟩
      exact ⟨_, T.row_mem_Ehat hx, rfl⟩
  have hRinj : Function.Injective R := (reflVec n).injective
  have hcompinj : ∀ P : K[X], P.comp (1 - X) = 0 → P = 0 := fun P h => by
    rw [← refl_comp_comp P, h, zero_comp]
  refine ⟨⟨refl_tr T.A, fun i => 1 - T.c i.rev, fun i => (T.Ehat i).map R,
    fun i => (T.Fhat i).map R, φ, fun a b hab => T.strictLower _ _ (Fin.rev_le_rev.mpr hab),
    fun i _ _ => Submodule.map_mono (T.sl_Ehat_mono i),
    fun i _ _ => Submodule.map_mono (T.Fhat_le_Ehat i), ?_, ?_, ?_, ?_, ?_⟩, fun i => ?_⟩
  · intro i _ h2 x' hx'
    obtain ⟨x, hx, rfl⟩ := (hmemE i x').1 hx'
    rw [hgr x (exprLE_mono (by omega) hx)]
    constructor
    · rintro ⟨v, hv, hve⟩
      have hv' : v = T.row x := hRinj hve
      rw [hv'] at hv
      obtain ⟨x', hx'', h0', he⟩ := T.mem_Fhat_iff.1 hv
      rw [← hT.rowPoly_unique (k := i) (by omega) hx'' hx he, h0', zero_comp]
    · intro h0
      exact ⟨_, T.mem_Fhat_iff.2 ⟨x, hx, hcompinj _ h0, rfl⟩, rfl⟩
  · intro i _ h2 x' hx'
    obtain ⟨x, hx, rfl⟩ := (hmemE i x').1 hx'
    rw [hgr x (exprLE_mono (by omega) hx)]
    exact (sl_natDegree_comp_le _).trans (natDegree_rowPoly_le hx)
  · intro i _ h2 P hP
    obtain ⟨φi, hφi, -, hrange⟩ := hT.exists_polyEhat (k := i) (by omega)
    have hmem : P.comp (1 - X) ∈ LinearMap.range φi := by
      rw [hrange, Polynomial.mem_degreeLE]
      exact degree_le_of_natDegree_le ((sl_natDegree_comp_le _).trans hP)
    obtain ⟨⟨v, hv⟩, hvP⟩ := hmem
    obtain ⟨x, hx, rfl⟩ := T.mem_Ehat_iff.1 hv
    refine ⟨R (T.row x), (hmemE i _).2 ⟨x, hx, rfl⟩, ?_⟩
    rw [hgr x (exprLE_mono (by omega) hx), ← hφi x hx]
    rw [show φi ⟨T.row x, T.row_mem_Ehat hx⟩ = P.comp (1 - X) from hvP, refl_comp_comp]
  · intro i _ h2 x' hx'
    obtain ⟨x, hx, rfl⟩ := (hmemE i x').1 hx'
    have hmem := refl_reflAppend_mem RK.Letter.A hx
    have e : refl_tr T.A *ᵥ R (T.row x) = R (T.row (reflAppend RK.Letter.A x)) := by
      rw [sl_row_reflAppend]
      exact refl_tr_mulVec T.A (T.row x)
    rw [e, hgr _ (exprLE_mono (by omega) hmem), hgr x (exprLE_mono (by omega) hx),
      refl_rowPoly_reflAppend_A, refl_polyJ_comp]
    exact ⟨(hmemE (i + 1) _).2 ⟨_, hmem, rfl⟩, rfl⟩
  · intro i _ h2 x' hx'
    obtain ⟨x, hx, rfl⟩ := (hmemE i x').1 hx'
    have hmem := refl_reflAppend_mem RK.Letter.C hx
    have e : diagonal (fun i => 1 - T.c i.rev) *ᵥ R (T.row x) =
        R (T.row (reflAppend RK.Letter.C x)) := by
      rw [sl_row_reflAppend]
      funext a
      simp only [hR, LinearEquiv.coe_coe, LinearEquiv.coe_toLinearMap, refl_vec_apply, mulVec_diagonal, refl_letterR,
        vecMul_sub, vecMul_one, Pi.sub_apply, T.vecMul_C]
      ring
    rw [e, hgr _ (exprLE_mono (by omega) hmem), hgr x (exprLE_mono (by omega) hx),
      refl_rowPoly_reflAppend_C, mul_comp, sub_comp, one_comp, X_comp]
    refine ⟨(hmemE (i + 1) _).2 ⟨_, hmem, rfl⟩, ?_⟩
    ring
  · exact LinearEquiv.finrank_map_eq (reflVec n) (T.Fhat i)

/-- **Theorem 1, columns** (PROOF.md): for a generalized tableau of order `p` with `η₁ ≠ 0`,
`2(j+2) ≤ p` and `d_{j+2} = d_j + δ` (`d_k = dim F_k`), `j + 1 ≤ δ² + 3δ + 1`. -/
theorem HasOrder.sl_thm1_cols [CharZero K] {p j δ : ℕ} (hT : T.HasOrder p) (hn : 0 < n)
    (hη : T.η ⟨0, hn⟩ ≠ 0) (hj : 2 * (j + 2) ≤ p)
    (hδ : finrank K (T.F (j + 2)) = finrank K (T.F j) + δ) : j + 1 ≤ δ ^ 2 + 3 * δ + 1 := by
  obtain ⟨D, hD⟩ := hT.sl_exists_colData hn hη hj
  exact D.thm1 (by rw [hD]; exact hδ)

/-- **Theorem 1, rows** (PROOF.md): for a generalized tableau of order `p` with `2(j+2) ≤ p - 1` and
`dim F̂_{j+2} = dim F̂_j + δ`, `j + 1 ≤ δ² + 3δ + 1`. -/
theorem HasOrder.sl_thm1_rows [CharZero K] {p j δ : ℕ} (hT : T.HasOrder p) (hj : 2 * (j + 2) + 1 ≤ p)
    (hδ : finrank K (T.Fhat (j + 2)) = finrank K (T.Fhat j) + δ) : j + 1 ≤ δ ^ 2 + 3 * δ + 1 := by
  obtain ⟨D, hD⟩ := hT.sl_exists_rowData hj
  exact D.thm1 (by rw [hD, hD]; exact hδ)

end GTab

end RKShort

end
