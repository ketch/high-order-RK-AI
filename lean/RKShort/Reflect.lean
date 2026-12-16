import RKShort.Pair
import RKShort.Minimal

/-!
# Reading the method backwards (`lem:reflection`, TeX 580–625)

Blueprint: `lean/notes/short/refl_blueprint.md`.

`Π` reverses the stages (`Fin.rev`; the TeX's `Π e_i = e_(n+1-i)`). The reflection (eq.
`eq:reflection`, TeX 586–590) of a generalized tableau `T` satisfying `D(1)`
(`bA = b(I - C)`, written `T.b ᵥ* T.muHat 1 = 0` as in `End.lean`) is

  `(Ã, C̃, η̃, b̃) = (Π Aᵀ Π, Π (I - C) Π, Π bᵀ, ηᵀ Π)`,

i.e. `Ã i j = A (rev j) (rev i)`, `c̃ i = 1 - c (rev i)`, `η̃ i = b (rev i)`, `b̃ i = η (rev i)`
(`GTab.refl`, checked against the matrix formulas in `refl_matrices`). `D(1)` is what makes
`Ã η̃ = C̃ η̃` hold, so it is a hypothesis of the definition.

Rows and columns are both `Fin n → K`; the map `v ↦ Π vᵀ` is `reflVec n : v ↦ v ∘ rev`.

Expressions: `reflExpr` sends the word `Z₁ ⋯ Zₗ` to the expansion of `Zₗ' ⋯ Z₁'` with `A' = A`,
`C' = I - C`; the row `b Z₁ ⋯ Zₗ` of `T` maps under `v ↦ Π vᵀ` to the reflected column of
`reflExpr (Z₁ ⋯ Zₗ)` (`col_reflExpr`).
-/

open Matrix Polynomial

noncomputable section

namespace RKShort

open RK (Word Letter)

variable {K : Type*} [Field K]

/-! ## Definitions -/

/-- The order-reversing permutation matrix `Π`, `Π e_i = e_(rev i)`. -/
def revMat (n : ℕ) : Matrix (Fin n) (Fin n) K := Matrix.of fun i j => if i = j.rev then 1 else 0

/-- The map `v ↦ Π vᵀ` (rows to columns, and columns to rows): `v ↦ v ∘ rev`. -/
def reflVec (n : ℕ) : (Fin n → K) ≃ₗ[K] (Fin n → K) :=
  LinearEquiv.funCongrLeft K K Fin.revPerm

namespace GTab

variable {n : ℕ}

/-- **The reflection** (eq. `eq:reflection`, TeX 586–590) of a generalized tableau satisfying
`D(1)`: `(Π Aᵀ Π, Π (I - C) Π, Π bᵀ, ηᵀ Π)`. -/
def refl (T : GTab K n) (hD : T.b ᵥ* T.muHat 1 = 0) : GTab K n where
  A := T.Aᵀ.submatrix Fin.rev Fin.rev
  c := fun i => 1 - T.c i.rev
  η := fun i => T.b i.rev
  b := fun i => T.η i.rev
  strictLower := by
    intro i j hij
    simp only [submatrix_apply, transpose_apply]
    exact T.strictLower _ _ (Fin.rev_le_rev.mpr hij)
  eta := by
    have h1 : T.muHat 1 = T.A - (1 - T.C) := by simp [GTab.muHat]
    have hD' : T.b ᵥ* T.A = T.b ᵥ* (1 - T.C) := by
      rw [h1, vecMul_sub, sub_eq_zero] at hD
      exact hD
    funext i
    have h := congrFun hD' i.rev
    rw [vecMul_sub, vecMul_one, Pi.sub_apply, T.vecMul_C] at h
    rw [mulVec_diagonal]
    simp only [mulVec, dotProduct, submatrix_apply, transpose_apply]
    rw [show (∑ x, T.A x.rev i.rev * T.b x.rev) = ∑ x, T.b x * T.A x i.rev from
      Fintype.sum_equiv Fin.revPerm _ _ (fun x => by simp [mul_comm])]
    simp only [vecMul, dotProduct] at h
    rw [h]
    ring

end GTab

/-- Right multiplication of an expression by a reflected letter: `A' = A` appends `A`;
`C' = I - C` gives the expression minus the expression with `C` appended. -/
def reflAppend : Letter → (Word →₀ K) →ₗ[K] (Word →₀ K)
  | Letter.A => Finsupp.lmapDomain K K (fun w => w ++ [Letter.A])
  | Letter.C => LinearMap.id - Finsupp.lmapDomain K K (fun w => w ++ [Letter.C])

/-- The reflected expression of one word: `Z₁ ⋯ Zₗ ↦ Zₗ' ⋯ Z₁'` (expanded), `A' = A`,
`C' = I - C`. -/
def reflWord : Word → (Word →₀ K)
  | [] => Finsupp.single [] 1
  | Z :: u => reflAppend Z (reflWord u)

/-- The reflected expression, extended by linearity. -/
def reflExpr : (Word →₀ K) →ₗ[K] (Word →₀ K) :=
  Finsupp.linearCombination K reflWord

/-! ## Helpers (prefix `refl_`) -/

section Helpers

variable {n : ℕ}

theorem refl_vec_apply (v : Fin n → K) (i : Fin n) : reflVec n v i = v i.rev := rfl

theorem refl_reflVec_reflVec (v : Fin n → K) : reflVec n (reflVec n v) = v := by
  funext i
  simp [refl_vec_apply]

theorem refl_dot_reflVec (u v : Fin n → K) : reflVec n u ⬝ᵥ reflVec n v = u ⬝ᵥ v := by
  simp only [dotProduct, refl_vec_apply]
  exact Fintype.sum_equiv Fin.revPerm _ _ (fun x => by simp)

/-- `Mᵀ` conjugated by `Π`: `refl_tr M i j = M (rev j) (rev i)`. -/
def refl_tr (M : Matrix (Fin n) (Fin n) K) : Matrix (Fin n) (Fin n) K :=
  Mᵀ.submatrix Fin.rev Fin.rev

omit [Field K] in
theorem refl_tr_apply (M : Matrix (Fin n) (Fin n) K) (i j : Fin n) :
    refl_tr M i j = M j.rev i.rev := rfl

theorem refl_tr_mul (M N : Matrix (Fin n) (Fin n) K) :
    refl_tr (M * N) = refl_tr N * refl_tr M := by
  ext i j
  simp only [refl_tr_apply, Matrix.mul_apply]
  exact Fintype.sum_equiv Fin.revPerm _ _ (fun x => by simp [mul_comm])

theorem refl_tr_one : refl_tr (1 : Matrix (Fin n) (Fin n) K) = 1 := by
  ext i j
  simp only [refl_tr_apply, Matrix.one_apply, Fin.rev_inj, eq_comm]

theorem refl_tr_zero : refl_tr (0 : Matrix (Fin n) (Fin n) K) = 0 := by
  ext i j
  simp [refl_tr_apply]

theorem refl_tr_add (M N : Matrix (Fin n) (Fin n) K) :
    refl_tr (M + N) = refl_tr M + refl_tr N := by
  ext i j
  simp [refl_tr_apply]

theorem refl_tr_smul (a : K) (M : Matrix (Fin n) (Fin n) K) :
    refl_tr (a • M) = a • refl_tr M := by
  ext i j
  simp [refl_tr_apply]

theorem refl_tr_mulVec (M : Matrix (Fin n) (Fin n) K) (v : Fin n → K) :
    refl_tr M *ᵥ reflVec n v = reflVec n (v ᵥ* M) := by
  funext i
  simp only [mulVec, vecMul, dotProduct, refl_tr_apply, refl_vec_apply]
  exact Fintype.sum_equiv Fin.revPerm _ _ (fun x => by simp [mul_comm])

theorem refl_vecMul_tr (v : Fin n → K) (M : Matrix (Fin n) (Fin n) K) :
    reflVec n v ᵥ* refl_tr M = reflVec n (M *ᵥ v) := by
  funext i
  simp only [mulVec, vecMul, dotProduct, refl_tr_apply, refl_vec_apply]
  exact Fintype.sum_equiv Fin.revPerm _ _ (fun x => by simp [mul_comm])

/-- The matrix of an expression: `∑ y w • word w`. -/
def refl_wmat (S : GTab K n) : (Word →₀ K) →ₗ[K] Matrix (Fin n) (Fin n) K :=
  Finsupp.linearCombination K S.word

theorem refl_wmat_single (S : GTab K n) (w : Word) (a : K) :
    refl_wmat S (Finsupp.single w a) = a • S.word w :=
  Finsupp.linearCombination_single _ _ _

theorem refl_col_eq (S : GTab K n) (y : Word →₀ K) : S.col y = refl_wmat S y *ᵥ S.η := by
  induction y using Finsupp.induction_linear with
  | zero => simp
  | add y y' h h' => rw [map_add, map_add, add_mulVec, h, h']
  | single w a => rw [S.col_single, refl_wmat_single, smul_mulVec]

theorem refl_row_eq (S : GTab K n) (x : Word →₀ K) : S.row x = S.b ᵥ* refl_wmat S x := by
  induction x using Finsupp.induction_linear with
  | zero => simp
  | add y y' h h' => rw [map_add, map_add, vecMul_add, h, h']
  | single w a => rw [S.row_single, refl_wmat_single, vecMul_smul]

/-- The reflected letters acting on the right: `A ↦ A`, `C ↦ 1 - C`. -/
def refl_letterR (S : GTab K n) : Letter → Matrix (Fin n) (Fin n) K
  | Letter.A => S.A
  | Letter.C => 1 - S.C

theorem refl_reflAppend_A_single (w : Word) (a : K) :
    reflAppend Letter.A (Finsupp.single w a) = Finsupp.single (w ++ [Letter.A]) a := by
  simp [reflAppend, Finsupp.mapDomain_single]

theorem refl_reflAppend_C_single (w : Word) (a : K) :
    reflAppend Letter.C (Finsupp.single w a) =
      Finsupp.single w a - Finsupp.single (w ++ [Letter.C]) a := by
  simp [reflAppend, Finsupp.mapDomain_single]

theorem refl_reflExpr_single (u : Word) (a : K) :
    reflExpr (Finsupp.single u a) = a • reflWord u :=
  Finsupp.linearCombination_single _ _ _

theorem refl_wmat_reflAppend (S : GTab K n) (Z : Letter) (y : Word →₀ K) :
    refl_wmat S (reflAppend Z y) = refl_wmat S y * refl_letterR S Z := by
  induction y using Finsupp.induction_linear with
  | zero => simp
  | add y y' h h' => rw [map_add, map_add, h, h', map_add, add_mul]
  | single w a =>
    cases Z with
    | A =>
      rw [refl_reflAppend_A_single, refl_wmat_single, refl_wmat_single, S.word_append]
      simp [refl_letterR]
    | C =>
      rw [refl_reflAppend_C_single, map_sub, refl_wmat_single, refl_wmat_single, S.word_append]
      simp [refl_letterR, mul_sub]

theorem refl_wmat_reflWord (S S' : GTab K n)
    (h : ∀ Z, refl_tr (S.letter Z) = refl_letterR S' Z) (u : Word) :
    refl_wmat S' (reflWord u) = refl_tr (S.word u) := by
  induction u with
  | nil =>
    show refl_wmat S' (Finsupp.single [] 1) = _
    rw [refl_wmat_single, one_smul, S.word_nil, refl_tr_one, S'.word_nil]
  | cons Z u ih =>
    show refl_wmat S' (reflAppend Z (reflWord u)) = _
    rw [refl_wmat_reflAppend, ih, S.word_cons, refl_tr_mul, h]

theorem refl_wmat_reflExpr (S S' : GTab K n)
    (h : ∀ Z, refl_tr (S.letter Z) = refl_letterR S' Z) (x : Word →₀ K) :
    refl_wmat S' (reflExpr x) = refl_tr (refl_wmat S x) := by
  induction x using Finsupp.induction_linear with
  | zero => simp [refl_tr_zero]
  | add y y' hy hy' => rw [map_add, map_add, map_add, hy, hy', refl_tr_add]
  | single u a =>
    rw [refl_reflExpr_single, map_smul, refl_wmat_reflWord S S' h, refl_wmat_single, refl_tr_smul]

theorem refl_letter_fwd (T : GTab K n) (hD : T.b ᵥ* T.muHat 1 = 0) (Z : Letter) :
    refl_tr (T.letter Z) = refl_letterR (T.refl hD) Z := by
  cases Z with
  | A => rfl
  | C =>
    ext i j
    by_cases h : i = j
    · subst h
      simp [refl_tr_apply, refl_letterR, GTab.C, GTab.refl]
    · have h' : j.rev ≠ i.rev := fun e => h (Fin.rev_injective e).symm
      simp [refl_tr_apply, refl_letterR, GTab.C, GTab.refl, h, h']

theorem refl_letter_bwd (T : GTab K n) (hD : T.b ᵥ* T.muHat 1 = 0) (Z : Letter) :
    refl_tr ((T.refl hD).letter Z) = refl_letterR T Z := by
  cases Z with
  | A =>
    ext i j
    simp [refl_tr_apply, refl_letterR, GTab.refl]
  | C =>
    ext i j
    by_cases h : i = j
    · subst h
      simp [refl_tr_apply, refl_letterR, GTab.C, GTab.refl]
    · have h' : j.rev ≠ i.rev := fun e => h (Fin.rev_injective e).symm
      simp [refl_tr_apply, refl_letterR, GTab.C, GTab.refl, h, h']

theorem refl_tr_C (T : GTab K n) (hD : T.b ᵥ* T.muHat 1 = 0) :
    refl_tr T.C = 1 - (T.refl hD).C :=
  refl_letter_fwd T hD Letter.C

theorem refl_reflAppend_mem (Z : Letter) {k : ℕ} {y : Word →₀ K} (hy : y ∈ exprLE K k) :
    reflAppend Z y ∈ exprLE K (k + 1) := by
  refine pair_exprLE_induction (fun y => reflAppend Z y ∈ exprLE K (k + 1)) ?_ ?_ ?_ ?_ hy
  · rw [map_zero]; exact zero_mem _
  · intro y y' h h'; rw [map_add]; exact add_mem h h'
  · intro a y h; rw [map_smul]; exact Submodule.smul_mem _ a h
  · intro w hw
    cases Z with
    | A =>
      rw [refl_reflAppend_A_single]
      exact single_mem_exprLE (by simp; omega) 1
    | C =>
      rw [refl_reflAppend_C_single]
      exact sub_mem (single_mem_exprLE (by omega) 1) (single_mem_exprLE (by simp; omega) 1)

theorem refl_reflWord_mem (u : Word) : (reflWord u : Word →₀ K) ∈ exprLE K u.length := by
  induction u with
  | nil => exact single_mem_exprLE le_rfl 1
  | cons Z u ih => exact refl_reflAppend_mem Z ih

/-- Left multiplication of an expression by a reflected letter: `A' = A`, `C' = I - C`. -/
def refl_pre : Letter → (Word →₀ K) →ₗ[K] (Word →₀ K)
  | Letter.A => Finsupp.lmapDomain K K (fun w => Letter.A :: w)
  | Letter.C => LinearMap.id - Finsupp.lmapDomain K K (fun w => Letter.C :: w)

theorem refl_pre_A_single (w : Word) (a : K) :
    refl_pre Letter.A (Finsupp.single w a) = Finsupp.single (Letter.A :: w) a := by
  simp [refl_pre, Finsupp.mapDomain_single]

theorem refl_pre_C_single (w : Word) (a : K) :
    refl_pre Letter.C (Finsupp.single w a) = Finsupp.single w a - Finsupp.single (Letter.C :: w) a := by
  simp [refl_pre, Finsupp.mapDomain_single]

theorem refl_append_pre_comm (Z Z' : Letter) (y : Word →₀ K) :
    reflAppend Z' (refl_pre Z y) = refl_pre Z (reflAppend Z' y) := by
  induction y using Finsupp.induction_linear with
  | zero => simp
  | add y y' h h' => rw [map_add, map_add, h, h', map_add, map_add]
  | single w a =>
    cases Z <;> cases Z' <;>
      simp only [refl_pre_A_single, refl_pre_C_single, refl_reflAppend_A_single,
        refl_reflAppend_C_single, map_sub, List.cons_append]
    abel

theorem refl_reflWord_append (u : Word) (Z : Letter) :
    (reflWord (u ++ [Z]) : Word →₀ K) = refl_pre Z (reflWord u) := by
  induction u with
  | nil =>
    show reflAppend Z (Finsupp.single [] 1) = refl_pre Z (Finsupp.single [] 1)
    cases Z
    · rw [refl_reflAppend_A_single, refl_pre_A_single]; rfl
    · rw [refl_reflAppend_C_single, refl_pre_C_single]; rfl
  | cons Z' u ih =>
    show reflAppend Z' (reflWord (u ++ [Z])) = refl_pre Z (reflAppend Z' (reflWord u))
    rw [ih, refl_append_pre_comm]

theorem refl_reflExpr_reflAppend (Z : Letter) (y : Word →₀ K) :
    reflExpr (reflAppend Z y) = Finsupp.lmapDomain K K (fun w => Z :: w) (reflExpr y) := by
  induction y using Finsupp.induction_linear with
  | zero => simp
  | add y y' h h' => rw [map_add, map_add, h, h', map_add, map_add]
  | single w a =>
    cases Z with
    | A =>
      rw [refl_reflAppend_A_single, refl_reflExpr_single, refl_reflExpr_single,
        refl_reflWord_append, map_smul]
      rfl
    | C =>
      rw [refl_reflAppend_C_single, map_sub, refl_reflExpr_single, refl_reflExpr_single,
        refl_reflWord_append, map_smul]
      simp only [refl_pre, LinearMap.sub_apply, LinearMap.id_apply, smul_sub]
      abel

theorem refl_reflExpr_reflWord (u : Word) :
    reflExpr (reflWord u : Word →₀ K) = Finsupp.single u 1 := by
  induction u with
  | nil =>
    show reflExpr (Finsupp.single [] (1 : K)) = _
    rw [refl_reflExpr_single, one_smul]; rfl
  | cons Z u ih =>
    show reflExpr (reflAppend Z (reflWord u)) = _
    rw [refl_reflExpr_reflAppend, ih, Finsupp.lmapDomain_apply, Finsupp.mapDomain_single]

/-! ### Polynomials -/

theorem refl_comp_comp (P : K[X]) : (P.comp (1 - X)).comp (1 - X) = P := by
  rw [comp_assoc]
  simp [sub_comp]

theorem refl_X_mul_comp (P : K[X]) : (X * P).comp (1 - X) = (1 - X) * P.comp (1 - X) := by
  rw [mul_comp, X_comp]

theorem refl_derivative_polyJ [CharZero K] (P : K[X]) : derivative (RK.polyJ P) = P := by
  induction P using Polynomial.induction_on' with
  | add P Q hP hQ => rw [LinearMap.map_add, derivative_add, hP, hQ]
  | monomial k c =>
    have hk : (k : K) + 1 ≠ 0 := Nat.cast_add_one_ne_zero k
    rw [RK.polyJ_monomial, derivative_monomial, Nat.add_sub_cancel]
    congr 1
    push_cast
    field_simp

theorem refl_eval_one_polyJ (P : K[X]) : (RK.polyJ P).eval 1 = ang P := by
  induction P using Polynomial.induction_on' with
  | add P Q hP hQ => rw [LinearMap.map_add, eval_add, hP, hQ, map_add]
  | monomial k c => rw [RK.polyJ_monomial, eval_monomial, one_pow, mul_one, alg_ang_monomial]

theorem refl_polyJ_comp [CharZero K] (f : K[X]) :
    RK.polyJ (f.comp (1 - X)) = (Jstar f).comp (1 - X) := by
  have hder : derivative (RK.polyJ (f.comp (1 - X)) - (Jstar f).comp (1 - X)) = 0 := by
    simp only [derivative_sub, derivative_C, derivative_one, derivative_X, refl_derivative_polyJ,
      derivative_comp, Jstar, sub_comp, zero_comp]
    ring
  have h0 : (RK.polyJ (f.comp (1 - X)) - (Jstar f).comp (1 - X)).eval 0 = 0 := by
    rw [eval_sub, GTab.pair_polyJ_eval_zero, eval_comp, Jstar]
    simp [refl_eval_one_polyJ]
  have hz := eq_C_of_derivative_eq_zero hder
  rw [coeff_zero_eq_eval_zero, h0, map_zero] at hz
  exact sub_eq_zero.mp hz

theorem refl_Jstar_comp [CharZero K] (P : K[X]) :
    Jstar (P.comp (1 - X)) = (RK.polyJ P).comp (1 - X) := by
  have h := refl_polyJ_comp (P.comp (1 - X))
  rw [refl_comp_comp] at h
  rw [h, refl_comp_comp]

theorem refl_ang_comp [CharZero K] (f : K[X]) : ang (f.comp (1 - X)) = ang f := by
  rw [← refl_eval_one_polyJ, refl_polyJ_comp, eval_comp, Jstar]
  simp [GTab.pair_polyJ_eval_zero]

theorem refl_wpoly_sub (w : Word) (f g : K[X]) :
    RK.wpoly w (f - g) = RK.wpoly w f - RK.wpoly w g := by
  induction w with
  | nil => rfl
  | cons Z w ih =>
    cases Z with
    | A =>
      show RK.polyJ (RK.wpoly w (f - g)) = RK.polyJ (RK.wpoly w f) - RK.polyJ (RK.wpoly w g)
      rw [ih, map_sub]
    | C =>
      show X * RK.wpoly w (f - g) = X * RK.wpoly w f - X * RK.wpoly w g
      rw [ih, mul_sub]

/-- The column polynomial with start polynomial `f`: `∑ y w • w(J, t) f`. -/
def refl_colAt (f : K[X]) : (Word →₀ K) →ₗ[K] K[X] :=
  Finsupp.linearCombination K (fun w => RK.wpoly w f)

theorem refl_colAt_single (f : K[X]) (w : Word) (a : K) :
    refl_colAt f (Finsupp.single w a) = a • RK.wpoly w f :=
  Finsupp.linearCombination_single _ _ _

theorem refl_colAt_reflAppend_A (f : K[X]) (y : Word →₀ K) :
    refl_colAt f (reflAppend Letter.A y) = refl_colAt (RK.polyJ f) y := by
  induction y using Finsupp.induction_linear with
  | zero => simp
  | add y y' h h' => rw [map_add, map_add, h, h', map_add]
  | single w a =>
    rw [refl_reflAppend_A_single, refl_colAt_single, refl_colAt_single, RK.wpoly_append]
    rfl

theorem refl_colAt_reflAppend_C (f : K[X]) (y : Word →₀ K) :
    refl_colAt f (reflAppend Letter.C y) = refl_colAt ((1 - X) * f) y := by
  induction y using Finsupp.induction_linear with
  | zero => simp
  | add y y' h h' => rw [map_add, map_add, h, h', map_add]
  | single w a =>
    rw [refl_reflAppend_C_single, map_sub, refl_colAt_single, refl_colAt_single,
      refl_colAt_single, RK.wpoly_append, sub_mul, one_mul, refl_wpoly_sub, smul_sub]
    rfl

theorem refl_colAt_reflWord [CharZero K] (u : Word) (f : K[X]) :
    refl_colAt (f.comp (1 - X)) (reflWord u) = (rpolyAux u f).comp (1 - X) := by
  induction u generalizing f with
  | nil =>
    show refl_colAt _ (Finsupp.single [] 1) = _
    rw [refl_colAt_single, one_smul]
    rfl
  | cons Z u ih =>
    show refl_colAt (f.comp (1 - X)) (reflAppend Z (reflWord u)) =
      (rpolyAux u (letterStar Z f)).comp (1 - X)
    cases Z with
    | A =>
      rw [refl_colAt_reflAppend_A, refl_polyJ_comp]
      exact ih (Jstar f)
    | C =>
      rw [refl_colAt_reflAppend_C, ← refl_X_mul_comp]
      exact ih (X * f)

theorem refl_rowPoly_reflAppend_A (y : Word →₀ K) :
    rowPoly (reflAppend Letter.A y) = Jstar (rowPoly y) := by
  induction y using Finsupp.induction_linear with
  | zero => simp [Jstar, ang]
  | add y y' h h' => rw [map_add, map_add, h, h', map_add, pair_Jstar_add]
  | single w a =>
    rw [refl_reflAppend_A_single, rowPoly_single, rowPoly_single, pair_Jstar_smul]
    have e : (rpoly (w ++ [Letter.A]) : K[X]) = Jstar (rpoly w) := by
      rw [rpoly, rpolyAux_append]; rfl
    rw [e]

theorem refl_rowPoly_reflAppend_C (y : Word →₀ K) :
    rowPoly (reflAppend Letter.C y) = (1 - X) * rowPoly y := by
  induction y using Finsupp.induction_linear with
  | zero => simp
  | add y y' h h' => rw [map_add, map_add, h, h', map_add, mul_add]
  | single w a =>
    rw [refl_reflAppend_C_single, map_sub, rowPoly_single, rowPoly_single]
    have e : (rpoly (w ++ [Letter.C]) : K[X]) = X * rpoly w := by
      rw [rpoly, rpolyAux_append]; rfl
    rw [e, sub_mul, one_mul, mul_smul_comm]

theorem refl_rowPoly_reflWord [CharZero K] (u : Word) :
    rowPoly (reflWord u : Word →₀ K) = (RK.wpoly u (1 : K[X])).comp (1 - X) := by
  induction u with
  | nil =>
    show rowPoly (Finsupp.single [] (1 : K)) = _
    rw [rowPoly_single, one_smul]
    simp [rpoly, RK.wpoly]
  | cons Z u ih =>
    show rowPoly (reflAppend Z (reflWord u)) = _
    cases Z with
    | A =>
      rw [refl_rowPoly_reflAppend_A, ih, refl_Jstar_comp]
      rfl
    | C =>
      rw [refl_rowPoly_reflAppend_C, ih, ← refl_X_mul_comp]
      rfl

end Helpers

/-! ## Statements -/

namespace GTab

variable {n : ℕ} (T : GTab K n) (hD : T.b ᵥ* T.muHat 1 = 0)

theorem reflVec_apply (v : Fin n → K) (i : Fin n) : reflVec n v i = v i.rev := rfl

/-- `reflVec` is `v ↦ Π v`. -/
theorem reflVec_eq_mulVec (v : Fin n → K) : reflVec n v = revMat n *ᵥ v := by
  funext i
  simp only [reflVec_apply, revMat, mulVec, dotProduct, of_apply, ite_mul, one_mul, zero_mul]
  rw [Finset.sum_eq_single i.rev]
  · simp
  · intro j _ hj
    rw [ite_eq_right]
    intro h
    apply hj
    rw [h, Fin.rev_rev]
  · intro h
    exact absurd (Finset.mem_univ _) h

/-- The fields of `T.refl hD` are the matrices of eq. `eq:reflection` (TeX 586–590). -/
theorem refl_matrices :
    (T.refl hD).A = revMat n * T.Aᵀ * revMat n ∧
    (T.refl hD).C = revMat n * (1 - T.C) * revMat n ∧
    (T.refl hD).η = revMat n *ᵥ T.b ∧
    (T.refl hD).b = T.η ᵥ* revMat n := by
  have hl : ∀ M : Matrix (Fin n) (Fin n) K, revMat n * M = M.submatrix Fin.rev id := by
    intro M
    ext i j
    simp only [Matrix.mul_apply, revMat, of_apply, ite_mul, one_mul, zero_mul, submatrix_apply, id]
    rw [Finset.sum_eq_single i.rev]
    · simp
    · intro l _ hl
      rw [ite_eq_right]
      intro h
      apply hl
      rw [h, Fin.rev_rev]
    · intro h
      exact absurd (Finset.mem_univ _) h
  have hr : ∀ M : Matrix (Fin n) (Fin n) K, M * revMat n = M.submatrix id Fin.rev := by
    intro M
    ext i j
    simp [Matrix.mul_apply, revMat]
  refine ⟨?_, ?_, reflVec_eq_mulVec T.b, ?_⟩
  · rw [hl, hr]
    rfl
  · rw [hl, hr]
    ext i j
    by_cases h : i = j
    · subst h
      simp [GTab.C, GTab.refl]
    · have h' : i.rev ≠ j.rev := fun e => h (Fin.rev_injective e)
      simp [GTab.C, GTab.refl, h, h']
  · funext i
    simp [vecMul, dotProduct, revMat, GTab.refl]

/-- **`lem:reflection`, `D(1)`** (TeX 596–597, 606–607): the reflection satisfies `D(1)`. -/
theorem refl_D1 : (T.refl hD).b ᵥ* (T.refl hD).muHat 1 = 0 := by
  have h1 : (T.refl hD).muHat 1 = (T.refl hD).A - (1 - (T.refl hD).C) := by simp [GTab.muHat]
  have hb : (T.refl hD).b = reflVec n T.η := rfl
  have hA : (T.refl hD).A = refl_tr T.A := rfl
  rw [h1, vecMul_sub, hb, hA, ← refl_tr_C T hD, refl_vecMul_tr, refl_vecMul_tr, ← map_sub,
    T.A_mulVec_eta, sub_self, map_zero]

/-- **`lem:reflection`, expressions** (TeX 600–601, 609–615): the image `Π vᵀ` of the row of a row
expression `x` is the reflected column of `reflExpr x`. -/
theorem col_reflExpr (x : Word →₀ K) : (T.refl hD).col (reflExpr x) = reflVec n (T.row x) := by
  rw [refl_col_eq, refl_wmat_reflExpr T (T.refl hD) (refl_letter_fwd T hD), refl_row_eq]
  exact refl_tr_mulVec _ _

/-- The converse direction (TeX 616–618): the reflected column of `y` is `Π vᵀ` for the row
`v` of the row expression `reflExpr y`. -/
theorem row_reflExpr (y : Word →₀ K) : T.row (reflExpr y) = reflVec n ((T.refl hD).col y) := by
  have hb : T.b = reflVec n (T.refl hD).η := funext fun i => by simp [refl_vec_apply, GTab.refl]
  rw [refl_row_eq, refl_wmat_reflExpr (T.refl hD) T (refl_letter_bwd T hD), refl_col_eq]
  refine (congrArg (· ᵥ* _) hb).trans ?_
  exact refl_vecMul_tr _ _

end GTab

/-- `reflExpr` does not increase lengths (TeX 616–618, "of at most the same length"). -/
theorem reflExpr_mem_exprLE {k : ℕ} {x : Word →₀ K} (hx : x ∈ exprLE K k) :
    reflExpr x ∈ exprLE K k := by
  refine pair_exprLE_induction (fun x => reflExpr x ∈ exprLE K k) ?_ ?_ ?_ ?_ hx
  · rw [map_zero]; exact zero_mem _
  · intro y y' h h'; rw [map_add]; exact add_mem h h'
  · intro a y h; rw [map_smul]; exact Submodule.smul_mem _ a h
  · intro u hu
    rw [refl_reflExpr_single, one_smul]
    exact exprLE_mono hu (refl_reflWord_mem u)

/-- `reflExpr` is an involution. -/
theorem reflExpr_reflExpr (x : Word →₀ K) : reflExpr (reflExpr x) = x := by
  induction x using Finsupp.induction_linear with
  | zero => simp
  | add y y' h h' => rw [map_add, map_add, h, h']
  | single u a =>
    rw [refl_reflExpr_single, map_smul, refl_reflExpr_reflWord, Finsupp.smul_single, smul_eq_mul,
      mul_one]

/-- **`lem:reflection`, polynomials** (TeX 600–601, 609–615): a row expression with polynomial
`P(t)` gives a reflected column expression with polynomial `P(1 - t)`. -/
theorem colPoly_reflExpr [CharZero K] (x : Word →₀ K) :
    colPoly (reflExpr x) = (rowPoly x).comp (1 - X) := by
  induction x using Finsupp.induction_linear with
  | zero => simp
  | add y y' h h' => rw [map_add, map_add, h, h', map_add, add_comp]
  | single u a =>
    rw [refl_reflExpr_single, map_smul, rowPoly_single, smul_comp]
    congr 1
    have h := refl_colAt_reflWord u (1 : K[X])
    rw [one_comp] at h
    exact h

/-- The converse direction: a column expression with polynomial `Q(t)` gives the row expression
`reflExpr y` with row polynomial `Q(1 - t)`. -/
theorem rowPoly_reflExpr [CharZero K] (y : Word →₀ K) :
    rowPoly (reflExpr y) = (colPoly y).comp (1 - X) := by
  induction y using Finsupp.induction_linear with
  | zero => simp
  | add y y' h h' => rw [map_add, map_add, h, h', map_add, add_comp]
  | single u a =>
    rw [refl_reflExpr_single, map_smul, colPoly_single, smul_comp, refl_rowPoly_reflWord]

namespace GTab

variable {n : ℕ} (T : GTab K n) (hD : T.b ᵥ* T.muHat 1 = 0)

/-- **`lem:reflection`, full spaces** (TeX 598–600, 616–619): `v ↦ Π vᵀ` maps `Ê_k` onto the
reflected `E_k`. -/
theorem map_Ehat_refl (k : ℕ) :
    (T.Ehat k).map (reflVec (K := K) n).toLinearMap = (T.refl hD).E k := by
  ext v
  constructor
  · rintro ⟨u, hu, rfl⟩
    obtain ⟨x, hx, rfl⟩ := T.mem_Ehat_iff.1 hu
    exact (T.refl hD).mem_E_iff.2 ⟨reflExpr x, reflExpr_mem_exprLE hx, T.col_reflExpr hD x⟩
  · intro hv
    obtain ⟨y, hy, rfl⟩ := (T.refl hD).mem_E_iff.1 hv
    refine ⟨T.row (reflExpr y), T.row_mem_Ehat (reflExpr_mem_exprLE hy), ?_⟩
    rw [LinearEquiv.coe_coe, T.row_reflExpr hD y, refl_reflVec_reflVec]

/-- **`lem:reflection`, residual spaces** (TeX 598–600, 616–619): `v ↦ Π vᵀ` maps `F̂_k` onto the
reflected `F_k`. -/
theorem map_Fhat_refl [CharZero K] (k : ℕ) :
    (T.Fhat k).map (reflVec (K := K) n).toLinearMap = (T.refl hD).F k := by
  ext v
  constructor
  · rintro ⟨u, hu, rfl⟩
    obtain ⟨x, hx, hx0, rfl⟩ := T.mem_Fhat_iff.1 hu
    refine (T.refl hD).mem_F_iff.2 ⟨reflExpr x, reflExpr_mem_exprLE hx, ?_, T.col_reflExpr hD x⟩
    rw [colPoly_reflExpr, hx0, zero_comp]
  · intro hv
    obtain ⟨y, hy, hy0, rfl⟩ := (T.refl hD).mem_F_iff.1 hv
    refine ⟨T.row (reflExpr y), T.mem_Fhat_iff.2 ⟨reflExpr y, reflExpr_mem_exprLE hy, ?_, rfl⟩, ?_⟩
    · rw [rowPoly_reflExpr, hy0, zero_comp]
    · rw [LinearEquiv.coe_coe, T.row_reflExpr hD y, refl_reflVec_reflVec]

/-- **`lem:reflection`, order** (TeX 594–596, 620–624): if `T` has order `p` and satisfies `D(1)`,
its reflection has order `p`. -/
theorem refl_hasOrder [CharZero K] {p : ℕ} (hT : T.HasOrder p) : (T.refl hD).HasOrder p := by
  intro w hw
  have hc : (T.refl hD).word w *ᵥ (T.refl hD).η = (T.refl hD).col (Finsupp.single w 1) := by
    rw [GTab.col_single, one_smul]
  have hcol : (T.refl hD).col (Finsupp.single w 1) =
      reflVec n (T.row (reflExpr (Finsupp.single w 1))) := by
    rw [T.row_reflExpr hD, refl_reflVec_reflVec]
  have hx : reflExpr (Finsupp.single w (1 : K)) ∈ exprLE K w.length :=
    reflExpr_mem_exprLE (single_mem_exprLE le_rfl 1)
  have hy : Finsupp.single ([] : Word) (1 : K) ∈ exprLE K 0 := single_mem_exprLE (le_refl 0) 1
  have hpair := hT.eq_pair hx hy (by omega)
  have hη : T.col (Finsupp.single [] 1) = T.η := by
    rw [GTab.col_single, one_smul, GTab.word_nil, one_mulVec]
  have hw1 : RK.wpoly ([] : Word) (1 : K[X]) = 1 := rfl
  rw [hη, rowPoly_reflExpr, colPoly_single, colPoly_single, one_smul, one_smul, hw1,
    mul_one, refl_ang_comp, ang_wpoly_one] at hpair
  rw [hc, hcol, show (T.refl hD).b = reflVec n T.η from rfl, refl_dot_reflVec, dotProduct_comm,
    hpair]

/-- **`lem:reflection`, minimality** (TeX 624–625): if `T` is minimal of order `p` and satisfies
`D(1)`, so is its reflection (which has the same number `n` of stages). -/
theorem refl_isMinimal [CharZero K] {p : ℕ} (hT : T.IsMinimal p) : (T.refl hD).IsMinimal p := by
  exact ⟨T.refl_hasOrder hD hT.1, hT.2⟩

end GTab

end RKShort

end
