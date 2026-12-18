import RKShort.Dirk.Defs

/-!
# Reflection of DIRK tableaux: expressions (port of `RKShort/Reflect.lean`)

Blueprint: `lean/notes/dirk/blueprint.md`, step B. The tableau-independent parts of
`Reflect.lean` (`reflAppend`, `reflWord`, `reflExpr`, `refl_tr`, `reflExpr_mem_exprLE`,
`rowPoly_reflExpr`, `refl_ang_comp`, ...) are reused; the `GTab`-specific lemmas are repeated for
`DTab` with the prefix `dk_`. No `D(1)` is needed.
-/

open Matrix Polynomial

noncomputable section

namespace RKShort

open RK (Word Letter RTree)

variable {K : Type*} [Field K]

namespace DTab

variable {n : ℕ}

/-- The row of an expression: `∑ x u • (b u)`. -/
def row (S : DTab K n) : (Word →₀ K) →ₗ[K] (Fin n → K) :=
  Finsupp.linearCombination K (fun u => S.b ᵥ* S.word u)

@[simp] theorem row_single (S : DTab K n) (u : Word) (a : K) :
    S.row (Finsupp.single u a) = a • (S.b ᵥ* S.word u) := by
  simp only [row, Finsupp.linearCombination_single]

/-- The matrix of an expression: `∑ y w • word w`. -/
def dkWmat (S : DTab K n) : (Word →₀ K) →ₗ[K] Matrix (Fin n) (Fin n) K :=
  Finsupp.linearCombination K S.word

theorem dk_wmat_single (S : DTab K n) (w : Word) (a : K) :
    dkWmat S (Finsupp.single w a) = a • S.word w :=
  Finsupp.linearCombination_single _ _ _

theorem dk_col_eq (S : DTab K n) (y : Word →₀ K) : S.col y = dkWmat S y *ᵥ S.η := by
  induction y using Finsupp.induction_linear with
  | zero => simp
  | add y y' h h' => rw [map_add, map_add, add_mulVec, h, h']
  | single w a => rw [S.col_single, dk_wmat_single, smul_mulVec]

theorem dk_row_eq (S : DTab K n) (x : Word →₀ K) : S.row x = S.b ᵥ* dkWmat S x := by
  induction x using Finsupp.induction_linear with
  | zero => simp
  | add y y' h h' => rw [map_add, map_add, vecMul_add, h, h']
  | single w a => rw [S.row_single, dk_wmat_single, vecMul_smul]

/-- The reflected letters acting on the right: `A ↦ A`, `C ↦ 1 - C`. -/
def dkLetterR (S : DTab K n) : Letter → Matrix (Fin n) (Fin n) K
  | Letter.A => S.A
  | Letter.C => 1 - S.C

theorem dk_wmat_reflAppend (S : DTab K n) (Z : Letter) (y : Word →₀ K) :
    dkWmat S (reflAppend Z y) = dkWmat S y * dkLetterR S Z := by
  induction y using Finsupp.induction_linear with
  | zero => simp
  | add y y' h h' => rw [map_add, map_add, h, h', map_add, add_mul]
  | single w a =>
    cases Z with
    | A =>
      rw [refl_reflAppend_A_single, dk_wmat_single, dk_wmat_single, S.word_append]
      simp [dkLetterR]
    | C =>
      rw [refl_reflAppend_C_single, map_sub, dk_wmat_single, dk_wmat_single, S.word_append]
      simp [dkLetterR, mul_sub]

theorem dk_wmat_reflWord (S S' : DTab K n)
    (h : ∀ Z, refl_tr (S.letter Z) = dkLetterR S' Z) (u : Word) :
    dkWmat S' (reflWord u) = refl_tr (S.word u) := by
  induction u with
  | nil =>
    show dkWmat S' (Finsupp.single [] 1) = _
    rw [dk_wmat_single, one_smul, S.word_nil, refl_tr_one, S'.word_nil]
  | cons Z u ih =>
    show dkWmat S' (reflAppend Z (reflWord u)) = _
    rw [dk_wmat_reflAppend, ih, S.word_cons, refl_tr_mul, h]

theorem dk_wmat_reflExpr (S S' : DTab K n)
    (h : ∀ Z, refl_tr (S.letter Z) = dkLetterR S' Z) (x : Word →₀ K) :
    dkWmat S' (reflExpr x) = refl_tr (dkWmat S x) := by
  induction x using Finsupp.induction_linear with
  | zero => simp [refl_tr_zero]
  | add y y' hy hy' => rw [map_add, map_add, map_add, hy, hy', refl_tr_add]
  | single u a =>
    rw [refl_reflExpr_single, map_smul, dk_wmat_reflWord S S' h, dk_wmat_single, refl_tr_smul]

theorem dk_letter_bwd (T : DTab K n) (Z : Letter) :
    refl_tr (T.refl.letter Z) = dkLetterR T Z := by
  cases Z with
  | A =>
    ext i j
    simp [refl_tr_apply, dkLetterR, DTab.refl]
  | C =>
    ext i j
    by_cases h : i = j
    · subst h
      simp [refl_tr_apply, dkLetterR, DTab.C, DTab.refl]
    · have h' : j.rev ≠ i.rev := fun e => h (Fin.rev_injective e).symm
      simp [refl_tr_apply, dkLetterR, DTab.C, DTab.refl, h, h']

/-- The reflected column of `y` is `Π vᵀ` for the row `v` of the row expression `reflExpr y`. -/
theorem dk_row_reflExpr (T : DTab K n) (y : Word →₀ K) :
    T.row (reflExpr y) = reflVec n (T.refl.col y) := by
  have hb : T.b = reflVec n T.refl.η := funext fun i => by simp [refl_vec_apply, DTab.refl]
  rw [dk_row_eq, dk_wmat_reflExpr T.refl T (dk_letter_bwd T), dk_col_eq]
  refine (congrArg (· ᵥ* _) hb).trans ?_
  exact refl_vecMul_tr _ _

end DTab

end RKShort

end
