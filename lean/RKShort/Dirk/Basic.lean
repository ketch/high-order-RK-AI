import RKShort.Dirk.ReflPort

/-!
# DIRK tableaux: spaces, residuals, orthogonality, reflection (TeX 93–106)

Blueprint: `lean/notes/dirk/blueprint.md`, step B. Helper prefix `dk_`.

* `DTab.mem_F_iff`, `F_le_E`, `F_mono`, `E_mono`.
* `DTab.resid_mem_F` (eq. `eq:resid`, TeX 104–106): `(j+1) A C^j η - C^(j+1) η ∈ F_{j+1}`.
* `DTab.A_mulVec_mem_F`, `C_mulVec_mem_F` (TeX 103): `A F_k + C F_k ⊆ F_{k+1}`.
* `DTab.E_eq_F_sup`: `E_k = F_k ⊔ span {C^i η : i ≤ k}`.
* `DTab.HasOrder.Ehat_orth_F`, `HasOrder.Fhat_orth_E` (TeX 103): rows `b w` with `|w| ≤ k` are
  orthogonal to `F_l`, and `F̂_k` is orthogonal to `E_l`, if `k + l ≤ p - 1`.
* `DTab.refl_refl`, `DTab.HasOrder.refl` (TeX 93–97): the reflection is an involution and
  preserves the order conditions.
-/

open Matrix Module Polynomial

noncomputable section

namespace RKShort

open RK (Word Letter RTree)

variable {K : Type*} [Field K]

/-! ## Helpers: prepending a letter, the pairing -/

/-- Prepend the letter `Z` to every word of an expression. -/
def dkPre (Z : Letter) : (Word →₀ K) →ₗ[K] (Word →₀ K) :=
  Finsupp.lmapDomain K K (List.cons Z)

theorem dk_pre_single (Z : Letter) (w : Word) (a : K) :
    dkPre Z (Finsupp.single w a) = Finsupp.single (Z :: w) a := by
  simp [dkPre, Finsupp.mapDomain_single]

theorem dk_pre_mem (Z : Letter) {k : ℕ} {y : Word →₀ K} (hy : y ∈ exprLE K k) :
    dkPre Z y ∈ exprLE K (k + 1) := by
  refine pair_exprLE_induction (fun y => dkPre Z y ∈ exprLE K (k + 1)) ?_ ?_ ?_ ?_ hy
  · rw [map_zero]; exact zero_mem _
  · intro y y' h h'; rw [map_add]; exact add_mem h h'
  · intro a y h; rw [map_smul]; exact Submodule.smul_mem _ a h
  · intro w hw
    rw [dk_pre_single]
    exact single_mem_exprLE (by simp; omega) 1

theorem dk_colPoly_pre_A (y : Word →₀ K) :
    colPoly (dkPre Letter.A y) = RK.polyJ (colPoly y) := by
  induction y using Finsupp.induction_linear with
  | zero => simp
  | add y y' h h' => simp only [map_add, h, h']
  | single w a =>
    rw [dk_pre_single, colPoly_single, colPoly_single, map_smul]
    rfl

theorem dk_colPoly_pre_C (y : Word →₀ K) :
    colPoly (dkPre Letter.C y) = X * colPoly y := by
  induction y using Finsupp.induction_linear with
  | zero => simp
  | add y y' h h' => simp only [map_add, h, h', mul_add]
  | single w a =>
    rw [dk_pre_single, colPoly_single, colPoly_single, mul_smul_comm]
    rfl

namespace DTab

variable {n : ℕ} (T : DTab K n)

theorem dk_col_pre (Z : Letter) (y : Word →₀ K) :
    T.col (dkPre Z y) = T.letter Z *ᵥ T.col y := by
  induction y using Finsupp.induction_linear with
  | zero => simp
  | add y y' h h' => simp only [map_add, h, h', mulVec_add]
  | single w a =>
    rw [dk_pre_single, col_single, col_single, word_cons, mulVec_smul, mulVec_mulVec]

/-- `E_k` consists of the columns of the expressions of lengths `≤ k`. -/
theorem mem_E_iff {k : ℕ} {x : Fin n → K} : x ∈ T.E k ↔ ∃ y ∈ exprLE K k, T.col y = x := by
  show x ∈ Submodule.span K ((fun w => T.word w *ᵥ T.η) '' {w : Word | w.length ≤ k}) ↔ _
  exact Finsupp.mem_span_image_iff_linearCombination K

theorem col_mem_E {k : ℕ} {y : Word →₀ K} (hy : y ∈ exprLE K k) : T.col y ∈ T.E k :=
  (T.mem_E_iff).2 ⟨y, hy, rfl⟩

/-- `(b u)(w η) = ⟨rpoly u · Q_w⟩` (`eq:pair` for single words). -/
theorem dk_pair_single [CharZero K] {p : ℕ} {T : DTab K n} (hT : T.HasOrder p) (u w : Word)
    (h : u.length + w.length + 1 ≤ p) :
    (T.b ᵥ* T.word u) ⬝ᵥ (T.word w *ᵥ T.η) = ang (rpoly u * RK.wpoly w 1) := by
  rw [← dotProduct_mulVec, mulVec_mulVec, ← T.word_append,
    hT (u ++ w) (by simp only [List.length_append]; omega), ← ang_wpoly_one, RK.wpoly_append,
    rpoly, ang_rpolyAux_mul, one_mul]

/-- `(b u)(col y) = ⟨rpoly u · colPoly y⟩`. -/
theorem dk_pair_col [CharZero K] {p : ℕ} {T : DTab K n} (hT : T.HasOrder p) (u : Word) {l : ℕ}
    (h : u.length + l + 1 ≤ p) {y : Word →₀ K} (hy : y ∈ exprLE K l) :
    (T.b ᵥ* T.word u) ⬝ᵥ T.col y = ang (rpoly u * colPoly y) := by
  refine pair_exprLE_induction
    (fun y => (T.b ᵥ* T.word u) ⬝ᵥ T.col y = ang (rpoly u * colPoly y)) ?_ ?_ ?_ ?_ hy
  · simp
  · intro y y' h1 h2
    simp only [map_add, dotProduct_add, mul_add, h1, h2]
  · intro a y h1
    simp only [map_smul, dotProduct_smul, mul_smul_comm, h1, smul_eq_mul]
  · intro w hw
    rw [col_single, one_smul, colPoly_single, one_smul]
    exact dk_pair_single hT u w (by omega)

/-- `eq:pair`: `(row x)(col y) = ⟨rowPoly x · colPoly y⟩` for lengths `k + l ≤ p - 1`. -/
theorem dk_pair_row_col [CharZero K] {p : ℕ} {T : DTab K n} (hT : T.HasOrder p) {k l : ℕ}
    (h : k + l + 1 ≤ p) {x y : Word →₀ K} (hx : x ∈ exprLE K k) (hy : y ∈ exprLE K l) :
    T.row x ⬝ᵥ T.col y = ang (rowPoly x * colPoly y) := by
  refine pair_exprLE_induction
    (fun x => T.row x ⬝ᵥ T.col y = ang (rowPoly x * colPoly y)) ?_ ?_ ?_ ?_ hx
  · simp
  · intro x x' h1 h2
    simp only [map_add, add_dotProduct, add_mul, h1, h2]
  · intro a x h1
    simp only [map_smul, smul_dotProduct, smul_mul_assoc, h1, smul_eq_mul]
  · intro u hu
    rw [row_single, one_smul, rowPoly_single, one_smul]
    exact dk_pair_col hT u (by omega) hy

end DTab

namespace DTab

variable {n : ℕ} (T : DTab K n)

theorem mem_F_iff {k : ℕ} {x : Fin n → K} :
    x ∈ T.F k ↔ ∃ y ∈ exprLE K k, colPoly y = 0 ∧ T.col y = x := by
  simp only [F, Submodule.mem_map, Submodule.mem_inf, LinearMap.mem_ker]
  constructor
  · rintro ⟨y, ⟨hy, hy0⟩, rfl⟩; exact ⟨y, hy, hy0, rfl⟩
  · rintro ⟨y, hy, hy0, rfl⟩; exact ⟨y, ⟨hy, hy0⟩, rfl⟩

theorem F_mono {k l : ℕ} (h : k ≤ l) : T.F k ≤ T.F l := by
  exact Submodule.map_mono (inf_le_inf_right _ (exprLE_mono h))

theorem E_mono {k l : ℕ} (h : k ≤ l) : T.E k ≤ T.E l := by
  exact Submodule.span_mono fun x ⟨w, hw, hx⟩ => ⟨w, hw.trans h, hx⟩

theorem F_le_E (k : ℕ) : T.F k ≤ T.E k := by
  intro x hx
  obtain ⟨y, hy, -, rfl⟩ := (T.mem_F_iff).1 hx
  exact T.col_mem_E hy

/-- **eq. `eq:resid`** (TeX 104–106): `(j+1) A C^j η - C^(j+1) η ∈ F_{j+1}`. -/
theorem resid_mem_F [CharZero K] (j : ℕ) :
    ((j : K) + 1) • (T.A *ᵥ (T.C ^ j *ᵥ T.η)) - T.C ^ (j + 1) *ᵥ T.η ∈ T.F (j + 1) := by
  refine (T.mem_F_iff).2 ⟨((j : K) + 1) • Finsupp.single (Letter.A :: List.replicate j Letter.C) 1 -
    Finsupp.single (List.replicate (j + 1) Letter.C) 1, ?_, ?_, ?_⟩
  · exact sub_mem (Submodule.smul_mem _ _ (single_mem_exprLE (by simp) 1))
      (single_mem_exprLE (by simp) 1)
  · have hj : ((j : K) + 1) ≠ 0 := Nat.cast_add_one_ne_zero j
    simp only [map_sub, map_smul, colPoly_single, one_smul, wpoly_replicate_C_one]
    show ((j : K) + 1) • RK.polyJ (RK.wpoly (List.replicate j Letter.C) 1) - X ^ (j + 1) = 0
    rw [wpoly_replicate_C_one, RK.polyJ_X_pow, smul_eq_C_mul, ← mul_assoc, ← Polynomial.C_mul,
      mul_inv_cancel₀ hj, Polynomial.C_1, one_mul, sub_self]
  · simp only [map_sub, map_smul, col_single, one_smul, word_cons, letter_A, word_replicate_C,
      mulVec_mulVec]

/-- `A F_k ⊆ F_{k+1}` (TeX 103). -/
theorem A_mulVec_mem_F {k : ℕ} {x : Fin n → K} (hx : x ∈ T.F k) : T.A *ᵥ x ∈ T.F (k + 1) := by
  obtain ⟨y, hy, hy0, rfl⟩ := (T.mem_F_iff).1 hx
  exact (T.mem_F_iff).2 ⟨dkPre Letter.A y, dk_pre_mem _ hy, by rw [dk_colPoly_pre_A, hy0, map_zero],
    by rw [dk_col_pre, letter_A]⟩

/-- `C F_k ⊆ F_{k+1}` (TeX 103). -/
theorem C_mulVec_mem_F {k : ℕ} {x : Fin n → K} (hx : x ∈ T.F k) : T.C *ᵥ x ∈ T.F (k + 1) := by
  obtain ⟨y, hy, hy0, rfl⟩ := (T.mem_F_iff).1 hx
  exact (T.mem_F_iff).2 ⟨dkPre Letter.C y, dk_pre_mem _ hy, by rw [dk_colPoly_pre_C, hy0, mul_zero],
    by rw [dk_col_pre, letter_C]⟩

/-- `E_k = F_k ⊔ span {C^i η : i ≤ k}`. -/
theorem E_eq_F_sup [CharZero K] (k : ℕ) :
    T.E k = T.F k ⊔ Submodule.span K {x | ∃ i : ℕ, i ≤ k ∧ T.C ^ i *ᵥ T.η = x} := by
  apply le_antisymm
  · rw [E, Submodule.span_le]
    rintro _ ⟨w, hw, rfl⟩
    set a : K := ((w.length : K) + 1) / ((tau w).gamma : K)
    have hF : T.word w *ᵥ T.η - a • (T.C ^ w.length *ᵥ T.η) ∈ T.F k := by
      refine (T.mem_F_iff).2 ⟨Finsupp.single w 1 - a • Finsupp.single
        (List.replicate w.length Letter.C) 1, sub_mem (single_mem_exprLE hw 1)
        (Submodule.smul_mem _ _ (single_mem_exprLE (by simpa using hw) 1)), ?_, ?_⟩
      · simp only [map_sub, map_smul, colPoly_single, one_smul]
        rw [wpoly_replicate_C_one, wpoly_one_eq, smul_eq_C_mul]
        exact sub_self _
      · simp only [map_sub, map_smul, col_single, one_smul, word_replicate_C]
    have hC : a • (T.C ^ w.length *ᵥ T.η) ∈
        Submodule.span K {x | ∃ i : ℕ, i ≤ k ∧ T.C ^ i *ᵥ T.η = x} :=
      Submodule.smul_mem _ a (Submodule.subset_span ⟨w.length, hw, rfl⟩)
    have := Submodule.add_mem_sup hF hC
    rwa [sub_add_cancel] at this
  · refine sup_le (T.F_le_E k) ?_
    rw [Submodule.span_le]
    rintro _ ⟨i, hi, rfl⟩
    exact Submodule.subset_span ⟨List.replicate i Letter.C, by simpa using hi,
      by rw [word_replicate_C]⟩

/-- Rows `b w`, `|w| ≤ k`, are orthogonal to `F_l` if `k + l ≤ p - 1` (TeX 103). -/
theorem HasOrder.Ehat_orth_F [CharZero K] {p : ℕ} {T : DTab K n} (hT : T.HasOrder p) {k l : ℕ}
    (h : k + l + 1 ≤ p) {v x : Fin n → K} (hv : v ∈ T.Ehat k) (hx : x ∈ T.F l) : v ⬝ᵥ x = 0 := by
  induction hv using Submodule.span_induction with
  | mem v hv =>
    obtain ⟨u, hu, rfl⟩ := hv
    obtain ⟨y, hy, hy0, rfl⟩ := (T.mem_F_iff).1 hx
    rw [DTab.dk_pair_col hT u (by omega) hy, hy0, mul_zero, map_zero]
  | zero => simp
  | add v v' _ _ h1 h2 => rw [add_dotProduct, h1, h2, add_zero]
  | smul a v _ h1 => rw [smul_dotProduct, h1, smul_zero]

/-- The reflection is an involution. -/
theorem refl_refl : T.refl.refl = T := by
  cases T with
  | mk A c η b h =>
    simp only [refl, DTab.mk.injEq]
    refine ⟨?_, ?_, ?_, ?_⟩
    · ext i j; simp
    · ext i; simp
    · ext i; simp
    · ext i; simp

/-- The reflected tableau has the same order (TeX 93–97). -/
theorem HasOrder.refl [CharZero K] {p : ℕ} {T : DTab K n} (hT : T.HasOrder p) :
    T.refl.HasOrder p := by
  intro w hw
  have hc : T.refl.word w *ᵥ T.refl.η = reflVec n (T.row (reflExpr (Finsupp.single w 1))) := by
    rw [DTab.dk_row_reflExpr, refl_reflVec_reflVec, DTab.col_single, one_smul]
  have hx : reflExpr (Finsupp.single w (1 : K)) ∈ exprLE K w.length :=
    reflExpr_mem_exprLE (single_mem_exprLE le_rfl 1)
  have hy : Finsupp.single ([] : Word) (1 : K) ∈ exprLE K 0 := single_mem_exprLE (le_refl 0) 1
  have hpair := DTab.dk_pair_row_col hT (by omega) hx hy
  have hη : T.col (Finsupp.single [] 1) = T.η := by
    rw [DTab.col_single, one_smul, DTab.word_nil, one_mulVec]
  have hw1 : RK.wpoly ([] : Word) (1 : K[X]) = 1 := rfl
  rw [hη, rowPoly_reflExpr, colPoly_single, colPoly_single, one_smul, one_smul, hw1,
    mul_one, refl_ang_comp, ang_wpoly_one] at hpair
  rw [hc, show T.refl.b = reflVec n T.η from rfl, refl_dot_reflVec, dotProduct_comm, hpair]

/-- `F̂_k` is orthogonal to `E_l` if `k + l ≤ p - 1` (TeX 103). -/
theorem HasOrder.Fhat_orth_E [CharZero K] {p : ℕ} {T : DTab K n} (hT : T.HasOrder p) {k l : ℕ}
    (h : k + l + 1 ≤ p) {v x : Fin n → K} (hv : v ∈ T.Fhat k) (hx : x ∈ T.E l) : v ⬝ᵥ x = 0 := by
  obtain ⟨v', hv', rfl⟩ := Submodule.mem_map.1 hv
  obtain ⟨y, hy, hy0, rfl⟩ := (T.refl.mem_F_iff).1 hv'
  obtain ⟨z, hz, rfl⟩ := (T.mem_E_iff).1 hx
  rw [LinearEquiv.coe_coe, ← DTab.dk_row_reflExpr, DTab.dk_pair_row_col hT h
    (reflExpr_mem_exprLE hy) hz, rowPoly_reflExpr, hy0, zero_comp, zero_mul, map_zero]

theorem finrank_Fhat (k : ℕ) : finrank K (T.Fhat k) = finrank K (T.refl.F k) := by
  exact (reflVec (K := K) n).finrank_map_eq (T.refl.F k)

/-- `ι̂ = 1` iff some column `x ≠ 0` has `A x = 0` and `C x = x` (TeX 121). -/
theorem refl_hasFirstRow_iff :
    T.refl.HasFirstRow ↔ ∃ x : Fin n → K, x ≠ 0 ∧ T.A *ᵥ x = 0 ∧ T.C *ᵥ x = x := by
  have hA : ∀ x : Fin n → K, reflVec n x ᵥ* T.refl.A = reflVec n (T.A *ᵥ x) := fun x =>
    refl_vecMul_tr x T.A
  have hC : ∀ (x : Fin n → K) (i : Fin n),
      (reflVec n x ᵥ* T.refl.C) i = x i.rev - (T.C *ᵥ x) i.rev := by
    intro x i
    rw [T.refl.vecMul_C, T.C_mulVec]
    simp only [refl_vec_apply, DTab.refl]
    ring
  constructor
  · rintro ⟨u, hu0, huA, huC⟩
    refine ⟨reflVec n u, fun h => hu0 ?_, ?_, ?_⟩
    · rw [← refl_reflVec_reflVec u, h, map_zero]
    · have := hA (reflVec n u)
      rw [refl_reflVec_reflVec, huA] at this
      exact ((reflVec (K := K) n).map_eq_zero_iff).1 this.symm
    · funext j
      have := hC (reflVec n u) j.rev
      rw [refl_reflVec_reflVec, huC, Fin.rev_rev] at this
      simp only [Pi.zero_apply] at this
      linear_combination this
  · rintro ⟨x, hx0, hxA, hxC⟩
    refine ⟨reflVec n x, fun h => hx0 ?_, ?_, ?_⟩
    · rw [← refl_reflVec_reflVec x, h, map_zero]
    · rw [hA, hxA, map_zero]
    · funext i
      rw [hC, hxC, sub_self, Pi.zero_apply]

end DTab

end RKShort

end
