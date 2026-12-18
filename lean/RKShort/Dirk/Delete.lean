import RKShort.Dirk.Basic

/-!
# Stage deletion and change of coordinates for DIRK tableaux (port of `RKShort/Delete.lean`)

Blueprint: `lean/notes/dirk/blueprint.md`, step C. Differences from `RKShort/Delete.lean`:
no condition `A η = C η` to keep; the row (column) of the deleted stage needs to vanish only
**off the diagonal** (TeX 112: the diagonal entries `a_ii` survive).
-/

open Matrix

noncomputable section

namespace RKShort

open RK (Word Letter)

variable {K : Type*} [Field K]

namespace DTab

theorem dk_lowerTri_iff {n : ℕ} (M : Matrix (Fin n) (Fin n) K) :
    RK.LowerTri M ↔ M.IsLowerTriangular := by
  constructor
  · intro h i j hij
    exact h i j (OrderDual.toDual_lt_toDual.mp hij)
  · intro h i j hij
    exact h (OrderDual.toDual_lt_toDual.mpr hij)

/-! ## Stage deletion -/

theorem dk_delete_lowerTri {n : ℕ} (T : DTab K (n + 1)) (j : Fin (n + 1)) :
    RK.LowerTri (T.A.submatrix j.succAbove j.succAbove) := fun _ _ hik =>
  T.lowerTri _ _ ((Fin.strictMono_succAbove j) hik)

/-- Deletion of stage `j`: keep the rows and columns `j.succAbove i`. -/
def delete {n : ℕ} (T : DTab K (n + 1)) (j : Fin (n + 1)) : DTab K n where
  A := T.A.submatrix j.succAbove j.succAbove
  c := T.c ∘ j.succAbove
  η := T.η ∘ j.succAbove
  b := T.b ∘ j.succAbove
  lowerTri := dk_delete_lowerTri T j

theorem dk_delete_letter {n : ℕ} (T : DTab K (n + 1)) (j : Fin (n + 1)) (Z : Letter) :
    (T.delete j).letter Z = (T.letter Z).submatrix j.succAbove j.succAbove := by
  cases Z with
  | A => rfl
  | C => exact (submatrix_diagonal T.c j.succAbove Fin.succAbove_right_injective).symm

theorem dk_delete_word {n : ℕ} (T : DTab K (n + 1)) (j : Fin (n + 1))
    (hx : ∀ (Z : Letter) (w : Word) (i k : Fin n),
      T.letter Z (j.succAbove i) j * T.word w j (j.succAbove k) = 0) (w : Word) :
    (T.delete j).word w = (T.word w).submatrix j.succAbove j.succAbove := by
  induction w with
  | nil =>
    simp only [word_nil]
    exact (submatrix_one _ Fin.succAbove_right_injective).symm
  | cons Z w ih =>
    simp only [word_cons]
    rw [ih, dk_delete_letter]
    ext i k
    simp only [Matrix.mul_apply, submatrix_apply]
    rw [Fin.sum_univ_succAbove _ j, hx Z w i k, zero_add]

/-- If row `j` of `A` vanishes off the diagonal, so does row `j` of every word. -/
theorem dk_word_row_zero {n : ℕ} (T : DTab K n) (j : Fin n) (hA : ∀ k, k ≠ j → T.A j k = 0)
    (w : Word) (k : Fin n) (hk : k ≠ j) : T.word w j k = 0 := by
  induction w with
  | nil => rw [word_nil]; exact one_apply_ne (Ne.symm hk)
  | cons Z w ih =>
    cases Z with
    | A =>
      rw [word_cons, letter_A, Matrix.mul_apply]
      refine Finset.sum_eq_zero fun l _ => ?_
      by_cases hl : l = j
      · rw [hl, ih, mul_zero]
      · rw [hA l hl, zero_mul]
    | C => rw [word_cons, letter_C, DTab.C, diagonal_mul, ih, mul_zero]

/-- If column `j` of `A` vanishes off the diagonal, so does column `j` of every word. -/
theorem dk_word_col_zero {n : ℕ} (T : DTab K n) (j : Fin n) (hA : ∀ i, i ≠ j → T.A i j = 0)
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
      · rw [hl, hA i hi, zero_mul]
      · rw [ih l hl, mul_zero]
    | C => rw [word_cons, letter_C, DTab.C, diagonal_mul, ih i hi, mul_zero]

theorem dk_delete_dot_split {n : ℕ} (W : Matrix (Fin (n + 1)) (Fin (n + 1)) K)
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

/-- **Deletion, rows**: if row `j` of `A` vanishes off the diagonal and `η j = 0`, deleting stage
`j` preserves every product `b w η`. -/
theorem delete_dot_of_row {n : ℕ} (T : DTab K (n + 1)) (j : Fin (n + 1))
    (hA : ∀ k, k ≠ j → T.A j k = 0) (hη : T.η j = 0) (w : Word) :
    (T.delete j).b ⬝ᵥ ((T.delete j).word w *ᵥ (T.delete j).η) = T.b ⬝ᵥ (T.word w *ᵥ T.η) := by
  have hW : (T.delete j).word w = (T.word w).submatrix j.succAbove j.succAbove :=
    dk_delete_word T j (fun Z w i k => by
      rw [dk_word_row_zero T j hA w _ (Fin.succAbove_ne j k), mul_zero]) w
  have hWη : (T.word w *ᵥ T.η) j = 0 := by
    simp only [mulVec, dotProduct]
    rw [Fin.sum_univ_succAbove _ j, hη, mul_zero, zero_add]
    exact Finset.sum_eq_zero fun k _ => by
      rw [dk_word_row_zero T j hA w _ (Fin.succAbove_ne j k), zero_mul]
  rw [hW, dk_delete_dot_split (T.word w) T.b T.η j, hWη, hη]
  simp only [mul_zero, zero_add]
  rfl

/-- **Deletion, columns**: if column `j` of `A` vanishes off the diagonal and `b j = 0`, deleting
stage `j` preserves every product `b w η`. -/
theorem delete_dot_of_col {n : ℕ} (T : DTab K (n + 1)) (j : Fin (n + 1))
    (hA : ∀ i, i ≠ j → T.A i j = 0) (hb : T.b j = 0) (w : Word) :
    (T.delete j).b ⬝ᵥ ((T.delete j).word w *ᵥ (T.delete j).η) = T.b ⬝ᵥ (T.word w *ᵥ T.η) := by
  have hW : (T.delete j).word w = (T.word w).submatrix j.succAbove j.succAbove :=
    dk_delete_word T j (fun Z w i k => by
      cases Z with
      | A => rw [letter_A, hA _ (Fin.succAbove_ne j i), zero_mul]
      | C => rw [letter_C, DTab.C, diagonal_apply_ne _ (Fin.succAbove_ne j i), zero_mul]) w
  have hcol : ∑ i : Fin n, T.b (j.succAbove i) * T.word w (j.succAbove i) j = 0 :=
    Finset.sum_eq_zero fun i _ => by
      rw [dk_word_col_zero T j hA w _ (Fin.succAbove_ne j i), mul_zero]
  rw [hW, dk_delete_dot_split (T.word w) T.b T.η j, hb, hcol]
  simp only [zero_mul, zero_add]
  rfl

/-! ## Change of coordinates -/

theorem dk_inv_lower {n : ℕ} {S : Matrix (Fin n) (Fin n) K} (hS : IsUnit S.det)
    (hlow : S.IsLowerTriangular) : (S⁻¹).IsLowerTriangular := by
  have := S.invertibleOfIsUnitDet hS
  exact blockTriangular_inv_of_blockTriangular hlow

theorem dk_conj_lowerTri {n : ℕ} {A S : Matrix (Fin n) (Fin n) K} (hA : RK.LowerTri A)
    (hS : IsUnit S.det) (hlow : S.IsLowerTriangular) : RK.LowerTri (S * A * S⁻¹) := by
  rw [dk_lowerTri_iff] at hA ⊢
  exact (hlow.mul hA).mul (dk_inv_lower hS hlow)

/-- **Change of coordinates** (TeX 123): `(S A S⁻¹, C, S η, b S⁻¹)` for an invertible lower
triangular `S` commuting with `C`. -/
def conj {n : ℕ} (T : DTab K n) (S : Matrix (Fin n) (Fin n) K) (hS : IsUnit S.det)
    (hlow : S.IsLowerTriangular) (_hC : S * T.C = T.C * S) : DTab K n where
  A := S * T.A * S⁻¹
  c := T.c
  η := S *ᵥ T.η
  b := T.b ᵥ* S⁻¹
  lowerTri := dk_conj_lowerTri T.lowerTri hS hlow

theorem conj_word {n : ℕ} (T : DTab K n) (S : Matrix (Fin n) (Fin n) K) (hS : IsUnit S.det)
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

theorem conj_dot_word {n : ℕ} (T : DTab K n) (S : Matrix (Fin n) (Fin n) K) (hS : IsUnit S.det)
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

theorem hasOrder_of_dot_eq {n m : ℕ} {T : DTab K n} {T' : DTab K m}
    (h : ∀ w : Word, T'.b ⬝ᵥ (T'.word w *ᵥ T'.η) = T.b ⬝ᵥ (T.word w *ᵥ T.η)) {p : ℕ}
    (hT : T.HasOrder p) : T'.HasOrder p := fun w hw => (h w).trans (hT w hw)

end DTab

end RKShort

end
