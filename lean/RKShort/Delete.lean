import RKShort.Defs

/-!
# Stage deletion and change of coordinates for generalized tableaux (TeX 348–353, 371–389)

* `GTab.delete T j h`: delete stage `j` of a `GTab K (n+1)` (rows and columns `j.succAbove i`).
  The hypothesis `h` says that the term `A_{ij} η_j` that is lost from `(A η)_i` vanishes, so that
  `A η = C η` survives. Two situations of the TeX give `h`:
  (i) `η j = 0` (TeX 348–351 for `j = 1`; 382–384 after conjugation), and
  (ii) column `j` of `A` is zero (TeX 351–352 for `j = n`; 386–389 after conjugation).
  Products `b w η` are preserved when, in addition, (i) row `j` of `A` is zero, or (ii) `b j = 0`
  (`delete_dot_of_row`, `delete_dot_of_col`).
* `GTab.conj T S`: the change of coordinates `(S A S⁻¹, C, S η, b S⁻¹)` for an invertible lower
  triangular `S` commuting with `C` (TeX 373–380, and 386–388 with `S = T⁻¹`). It preserves every
  product `b w η` (`conj_dot_word`).

No order conditions and no assumption on the characteristic are needed in this file.
-/

open Matrix

noncomputable section

namespace RKShort

open RK (Word Letter)

variable {K : Type*} [Field K]

namespace GTab

/-! ## Stage deletion -/

theorem min_delete_strictLower {n : ℕ} (T : GTab K (n + 1)) (j : Fin (n + 1)) :
    RK.StrictLower (T.A.submatrix j.succAbove j.succAbove) := fun _ _ hik =>
  T.strictLower _ _ ((Fin.strictMono_succAbove j).monotone hik)

theorem min_delete_eta {n : ℕ} (T : GTab K (n + 1)) (j : Fin (n + 1))
    (h : ∀ i : Fin n, T.A (j.succAbove i) j * T.η j = 0) :
    T.A.submatrix j.succAbove j.succAbove *ᵥ (T.η ∘ j.succAbove) =
      diagonal (T.c ∘ j.succAbove) *ᵥ (T.η ∘ j.succAbove) := by
  funext i
  have e := congrFun T.eta (j.succAbove i)
  rw [mulVec_diagonal] at e
  rw [mulVec_diagonal]
  simp only [mulVec, dotProduct, Function.comp_apply, submatrix_apply] at e ⊢
  rw [Fin.sum_univ_succAbove _ j, h i, zero_add] at e
  exact e

/-- Deletion of stage `j` (TeX 348–352, 382–389): keep the rows and columns `j.succAbove i`,
`i : Fin n`. The hypothesis `h` (the lost terms `A_{ij} η_j` vanish) keeps `A η = C η`. -/
def delete {n : ℕ} (T : GTab K (n + 1)) (j : Fin (n + 1))
    (h : ∀ i : Fin n, T.A (j.succAbove i) j * T.η j = 0) : GTab K n where
  A := T.A.submatrix j.succAbove j.succAbove
  c := T.c ∘ j.succAbove
  η := T.η ∘ j.succAbove
  b := T.b ∘ j.succAbove
  strictLower := min_delete_strictLower T j
  eta := min_delete_eta T j h


/-- The letters of the deleted tableau are the submatrices of the letters. -/
theorem min_delete_letter {n : ℕ} (T : GTab K (n + 1)) (j : Fin (n + 1))
    (h : ∀ i : Fin n, T.A (j.succAbove i) j * T.η j = 0) (Z : Letter) :
    (T.delete j h).letter Z = (T.letter Z).submatrix j.succAbove j.succAbove := by
  cases Z with
  | A => rfl
  | C => exact (submatrix_diagonal T.c j.succAbove Fin.succAbove_right_injective).symm

/-- If no product `letter Z · word w` picks up a term through stage `j`, the words of the deleted
tableau are the submatrices of the words. -/
theorem min_delete_word {n : ℕ} (T : GTab K (n + 1)) (j : Fin (n + 1))
    (h : ∀ i : Fin n, T.A (j.succAbove i) j * T.η j = 0)
    (hx : ∀ (Z : Letter) (w : Word) (i k : Fin n),
      T.letter Z (j.succAbove i) j * T.word w j (j.succAbove k) = 0) (w : Word) :
    (T.delete j h).word w = (T.word w).submatrix j.succAbove j.succAbove := by
  induction w with
  | nil =>
    simp only [word_nil]
    exact (submatrix_one _ Fin.succAbove_right_injective).symm
  | cons Z w ih =>
    simp only [word_cons]
    rw [ih, min_delete_letter]
    ext i k
    simp only [Matrix.mul_apply, submatrix_apply]
    rw [Fin.sum_univ_succAbove _ j, hx Z w i k, zero_add]

/-- If row `j` of `A` is zero, row `j` of every word vanishes off the diagonal. -/
theorem min_word_row_zero {n : ℕ} (T : GTab K n) (j : Fin n) (hA : ∀ k, T.A j k = 0)
    (w : Word) (k : Fin n) (hk : k ≠ j) : T.word w j k = 0 := by
  induction w with
  | nil => rw [word_nil]; exact one_apply_ne (Ne.symm hk)
  | cons Z w ih =>
    cases Z with
    | A =>
      rw [word_cons, letter_A, Matrix.mul_apply]
      exact Finset.sum_eq_zero fun l _ => by rw [hA, zero_mul]
    | C => rw [word_cons, letter_C, GTab.C, diagonal_mul, ih, mul_zero]

/-- If column `j` of `A` is zero, column `j` of every word vanishes off the diagonal. -/
theorem min_word_col_zero {n : ℕ} (T : GTab K n) (j : Fin n) (hA : ∀ i, T.A i j = 0)
    (w : Word) : ∀ i : Fin n, i ≠ j → T.word w i j = 0 := by
  induction w with
  | nil => intro i hi; rw [word_nil]; exact one_apply_ne hi
  | cons Z w ih =>
    intro i hi
    cases Z with
    | A =>
      rw [word_cons, letter_A, Matrix.mul_apply]
      refine Finset.sum_eq_zero fun l _ => ?_
      by_cases hl : l = j
      · rw [hl, hA, zero_mul]
      · rw [ih l hl, mul_zero]
    | C => rw [word_cons, letter_C, GTab.C, diagonal_mul, ih i hi, mul_zero]

/-- Splitting `b ⬝ (W η)` at stage `j`. -/
theorem min_delete_dot_split {n : ℕ} (W : Matrix (Fin (n + 1)) (Fin (n + 1)) K)
    (b η : Fin (n + 1) → K) (j : Fin (n + 1)) :
    b ⬝ᵥ (W *ᵥ η) = b j * (W *ᵥ η) j +
      (∑ i : Fin n, b (j.succAbove i) * W (j.succAbove i) j) * η j +
      (b ∘ j.succAbove) ⬝ᵥ (W.submatrix j.succAbove j.succAbove *ᵥ (η ∘ j.succAbove)) := by
  have e : ∀ x, (W *ᵥ η) x = W x j * η j + ∑ k : Fin n, W x (j.succAbove k) * η (j.succAbove k) :=
    fun x => by simp only [mulVec, dotProduct]; exact Fin.sum_univ_succAbove _ j
  have e2 : (b ∘ j.succAbove) ⬝ᵥ (W.submatrix j.succAbove j.succAbove *ᵥ (η ∘ j.succAbove)) =
      ∑ i : Fin n, b (j.succAbove i) *
        ∑ k : Fin n, W (j.succAbove i) (j.succAbove k) * η (j.succAbove k) := rfl
  rw [e2, dotProduct, Fin.sum_univ_succAbove _ j]
  simp only [e, mul_add, Finset.sum_add_distrib, Finset.sum_mul, mul_assoc]
  ring

/-- Situation (i): `η j = 0` gives the deletion hypothesis. -/
theorem min_delete_h_of_eta {n : ℕ} (T : GTab K (n + 1)) (j : Fin (n + 1)) (hη : T.η j = 0) :
    ∀ i : Fin n, T.A (j.succAbove i) j * T.η j = 0 := fun _ => by rw [hη, mul_zero]

/-- Situation (ii): a zero column `j` of `A` gives the deletion hypothesis. -/
theorem min_delete_h_of_col {n : ℕ} (T : GTab K (n + 1)) (j : Fin (n + 1))
    (hA : ∀ i, T.A i j = 0) : ∀ i : Fin n, T.A (j.succAbove i) j * T.η j = 0 := fun i => by
  rw [hA, zero_mul]

/-- **Stage deletion, situation (i)** (TeX 348–351, 382–384): if row `j` of `A` is zero and
`η j = 0`, deleting stage `j` preserves every product `b w η`. -/
theorem delete_dot_of_row {n : ℕ} (T : GTab K (n + 1)) (j : Fin (n + 1))
    (hA : ∀ k, T.A j k = 0) (hη : T.η j = 0) (w : Word) :
    (T.delete j (min_delete_h_of_eta T j hη)).b ⬝ᵥ
        ((T.delete j (min_delete_h_of_eta T j hη)).word w *ᵥ
          (T.delete j (min_delete_h_of_eta T j hη)).η) =
      T.b ⬝ᵥ (T.word w *ᵥ T.η) := by
  have hW : (T.delete j (min_delete_h_of_eta T j hη)).word w =
      (T.word w).submatrix j.succAbove j.succAbove :=
    min_delete_word T j _ (fun Z w i k => by
      rw [min_word_row_zero T j hA w _ (Fin.succAbove_ne j k), mul_zero]) w
  have hWη : (T.word w *ᵥ T.η) j = 0 := by
    simp only [mulVec, dotProduct]
    rw [Fin.sum_univ_succAbove _ j, hη, mul_zero, zero_add]
    exact Finset.sum_eq_zero fun k _ => by
      rw [min_word_row_zero T j hA w _ (Fin.succAbove_ne j k), zero_mul]
  rw [hW, min_delete_dot_split (T.word w) T.b T.η j, hWη, hη]
  simp only [mul_zero, zero_add]
  rfl

/-- **Stage deletion, situation (ii)** (TeX 351–352, 386–389): if column `j` of `A` is zero and
`b j = 0`, deleting stage `j` preserves every product `b w η`. -/
theorem delete_dot_of_col {n : ℕ} (T : GTab K (n + 1)) (j : Fin (n + 1))
    (hA : ∀ i, T.A i j = 0) (hb : T.b j = 0) (w : Word) :
    (T.delete j (min_delete_h_of_col T j hA)).b ⬝ᵥ
        ((T.delete j (min_delete_h_of_col T j hA)).word w *ᵥ
          (T.delete j (min_delete_h_of_col T j hA)).η) =
      T.b ⬝ᵥ (T.word w *ᵥ T.η) := by
  have hW : (T.delete j (min_delete_h_of_col T j hA)).word w =
      (T.word w).submatrix j.succAbove j.succAbove :=
    min_delete_word T j _ (fun Z w i k => by
      cases Z with
      | A => rw [letter_A, hA, zero_mul]
      | C => rw [letter_C, GTab.C, diagonal_apply_ne _ (Fin.succAbove_ne j i), zero_mul]) w
  have hcol : ∑ i : Fin n, T.b (j.succAbove i) * T.word w (j.succAbove i) j = 0 :=
    Finset.sum_eq_zero fun i _ => by
      rw [min_word_col_zero T j hA w _ (Fin.succAbove_ne j i), mul_zero]
  rw [hW, min_delete_dot_split (T.word w) T.b T.η j, hb, hcol]
  simp only [zero_mul, zero_add]
  rfl

/-! ## Change of coordinates -/

theorem min_inv_lower {n : ℕ} {S : Matrix (Fin n) (Fin n) K} (hS : IsUnit S.det)
    (hlow : S.IsLowerTriangular) : (S⁻¹).IsLowerTriangular := by
  have := S.invertibleOfIsUnitDet hS
  exact blockTriangular_inv_of_blockTriangular hlow

theorem min_conj_strictLower {n : ℕ} {A S : Matrix (Fin n) (Fin n) K} (hA : RK.StrictLower A)
    (hS : IsUnit S.det) (hlow : S.IsLowerTriangular) : RK.StrictLower (S * A * S⁻¹) := by
  have hinv := min_inv_lower hS hlow
  intro i j hij
  rw [Matrix.mul_apply]
  refine Finset.sum_eq_zero fun l _ => ?_
  by_cases hil : i ≤ l
  · rw [Matrix.mul_apply, Finset.sum_eq_zero, zero_mul]
    intro k _
    by_cases hik : i < k
    · rw [hlow (OrderDual.toDual_lt_toDual.mpr hik), zero_mul]
    · rw [hA k l (le_trans (not_lt.mp hik) hil), mul_zero]
  · rw [hinv (OrderDual.toDual_lt_toDual.mpr (lt_of_lt_of_le (not_le.mp hil) hij)), mul_zero]

theorem min_conj_eta {n : ℕ} (T : GTab K n) {S : Matrix (Fin n) (Fin n) K} (hS : IsUnit S.det)
    (hC : S * T.C = T.C * S) :
    (S * T.A * S⁻¹) *ᵥ (S *ᵥ T.η) = diagonal T.c *ᵥ (S *ᵥ T.η) := by
  have h1 : S * T.A * S⁻¹ * S = S * T.A := by
    rw [Matrix.mul_assoc (S * T.A), nonsing_inv_mul S hS, Matrix.mul_one]
  rw [mulVec_mulVec T.η (S * T.A * S⁻¹) S, h1, ← mulVec_mulVec T.η S T.A, T.eta,
    mulVec_mulVec T.η S, mulVec_mulVec T.η (diagonal T.c) S]
  exact congrArg (· *ᵥ T.η) hC

/-- **Change of coordinates** (TeX 373–380): for an invertible lower triangular `S` commuting with
`C`, `(S A S⁻¹, C, S η, b S⁻¹)` is again a generalized tableau. (`S⁻¹` is Mathlib's
`Matrix.inv`; the TeX's second form `(T⁻¹ A T, C, T⁻¹ η, b T)` is `conj` applied to `S = T⁻¹`.) -/
def conj {n : ℕ} (T : GTab K n) (S : Matrix (Fin n) (Fin n) K) (hS : IsUnit S.det)
    (hlow : S.IsLowerTriangular) (hC : S * T.C = T.C * S) : GTab K n where
  A := S * T.A * S⁻¹
  c := T.c
  η := S *ᵥ T.η
  b := T.b ᵥ* S⁻¹
  strictLower := min_conj_strictLower T.strictLower hS hlow
  eta := min_conj_eta T hS hC

/-- Words in the conjugated tableau are conjugated: `w ↦ S w S⁻¹`. -/
theorem conj_word {n : ℕ} (T : GTab K n) (S : Matrix (Fin n) (Fin n) K) (hS : IsUnit S.det)
    (hlow : S.IsLowerTriangular) (hC : S * T.C = T.C * S) (w : Word) :
    (T.conj S hS hlow hC).word w = S * T.word w * S⁻¹ := by
  induction w with
  | nil =>
    simp only [word_nil, Matrix.mul_one]
    exact (mul_nonsing_inv S hS).symm
  | cons Z w ih =>
    simp only [word_cons]
    rw [ih]
    cases Z with
    | A =>
      show S * T.A * S⁻¹ * (S * T.word w * S⁻¹) = S * (T.A * T.word w) * S⁻¹
      simp only [Matrix.mul_assoc]
      rw [← Matrix.mul_assoc S⁻¹ S, nonsing_inv_mul S hS, Matrix.one_mul]
    | C =>
      show T.C * (S * T.word w * S⁻¹) = S * (T.C * T.word w) * S⁻¹
      simp only [Matrix.mul_assoc]
      rw [← Matrix.mul_assoc T.C S, ← hC, Matrix.mul_assoc]

/-- **The change of coordinates preserves every product `b w η`** (TeX 376–378). -/
theorem conj_dot_word {n : ℕ} (T : GTab K n) (S : Matrix (Fin n) (Fin n) K) (hS : IsUnit S.det)
    (hlow : S.IsLowerTriangular) (hC : S * T.C = T.C * S) (w : Word) :
    (T.conj S hS hlow hC).b ⬝ᵥ ((T.conj S hS hlow hC).word w *ᵥ (T.conj S hS hlow hC).η) =
      T.b ⬝ᵥ (T.word w *ᵥ T.η) := by
  have h1 : S⁻¹ * (S * T.word w * S⁻¹ * S) = T.word w := by
    rw [Matrix.mul_assoc (S * T.word w), nonsing_inv_mul S hS, Matrix.mul_one,
      ← Matrix.mul_assoc, nonsing_inv_mul S hS, Matrix.one_mul]
  rw [conj_word]
  show (T.b ᵥ* S⁻¹) ⬝ᵥ ((S * T.word w * S⁻¹) *ᵥ (S *ᵥ T.η)) = T.b ⬝ᵥ (T.word w *ᵥ T.η)
  rw [mulVec_mulVec T.η (S * T.word w * S⁻¹) S, ← dotProduct_mulVec T.b S⁻¹,
    mulVec_mulVec, h1]

/-! ## Transfer of the order conditions -/

/-- Two generalized tableaux (possibly with different numbers of stages) with the same products
`b w η` for every word have the same order conditions. -/
theorem hasOrder_of_dot_eq {n m : ℕ} {T : GTab K n} {T' : GTab K m}
    (h : ∀ w : Word, T'.b ⬝ᵥ (T'.word w *ᵥ T'.η) = T.b ⬝ᵥ (T.word w *ᵥ T.η)) {p : ℕ}
    (hT : T.HasOrder p) : T'.HasOrder p := fun w hw => (h w).trans (hT w hw)

end GTab

end RKShort

end
