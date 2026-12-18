import RKShort.Reflect
import RKShort.Bridge

/-!
# DIRK tableaux: definitions (`writeup/proof/dirk_bounds.tex`, Section 2, TeX 85–127)

Blueprint: `lean/notes/dirk/blueprint.md`. Helper prefix `dk_`.

* `RK.LowerTri M`: `M` is lower triangular (`M i j = 0` for `i < j`); any diagonal. This is the
  DIRK analog of `RK.StrictLower`.
* `DTab K n` (TeX 89–91): a tableau `(A, C, η, b)` with `A` lower triangular, `C = diag(c)`, any
  column `η` and row `b`. In contrast to `GTab`, `A η = C η` is **not** assumed (TeX 93).
* `DTab.HasOrder p`: `b w(A, C) η = 1/γ(τ_w)` for `|w| ≤ p - 1` (the same conditions as
  `GTab.HasOrder`).
* `DTab.E`, `DTab.F` (TeX 99): `E_k = span {w η : |w| ≤ k}`; `F_k` is the space of columns with an
  expression of length `≤ k` whose polynomial is zero. Expressions and their polynomials are
  RKShort's (`RKShort.exprLE`, `RKShort.colPoly`), which do not depend on the tableau.
* `DTab.refl` (TeX 93–97): `(S Aᵀ S, S (I - C) S, S bᵀ, ηᵀ S)`; no hypothesis is needed.
* `DTab.Fhat k`: the rows `F̂_k`, defined as the image of `F_k` of the reflection under
  `v ↦ v ∘ rev` (TeX 99: "the transposes of the spaces `F_k` of the reflected tableau, with the
  stages in reversed order").
* `DTab.HasFirstRow`, `DTab.iota` (TeX 117–121): `ι = 1` iff some row `u ≠ 0` has `uA = 0`,
  `uC = 0`.
* `DTab.Normalized` (TeX 123–125): if `ι = 1`, the first rows of `A` and `C` are zero.
* `dirkTab M hM b`: the tableau of a DIRK method with matrix `M` (`c = M 𝟙`, `η = 𝟙`).

Stages are `Fin n`, 0-based (the TeX's stage 1 is index `0`).
-/

open Matrix

noncomputable section

namespace RK

variable {K : Type*} [Field K] {s : ℕ}

/-- `M` is lower triangular: `M i j = 0` for `i < j` (diagonally implicit method; the diagonal is
arbitrary). Compare `RK.StrictLower`. -/
def LowerTri (M : Matrix (Fin s) (Fin s) K) : Prop := ∀ i j : Fin s, i < j → M i j = 0

theorem StrictLower.lowerTri {M : Matrix (Fin s) (Fin s) K} (h : StrictLower M) : LowerTri M :=
  fun i j hij => h i j hij.le

end RK

namespace RKShort

open RK (Word Letter RTree)

/-- A DIRK tableau with `n` stages (TeX 89–91, without the order conditions): `A` lower
triangular, `C = diag(c)`, a column `η` and a row `b`. No relation between `A η` and `C η`. -/
structure DTab (K : Type*) [Field K] (n : ℕ) where
  /-- The stage matrix `A`. -/
  A : Matrix (Fin n) (Fin n) K
  /-- The diagonal of `C`. -/
  c : Fin n → K
  /-- The start column `η`. -/
  η : Fin n → K
  /-- The row `b`. -/
  b : Fin n → K
  /-- `A` is lower triangular. -/
  lowerTri : RK.LowerTri A

variable {K : Type*} [Field K]

namespace DTab

variable {n : ℕ} (T : DTab K n)

/-- `C = diag(c₁, …, cₙ)`. -/
def C : Matrix (Fin n) (Fin n) K := diagonal T.c

/-- The matrix of a letter. -/
def letter : Letter → Matrix (Fin n) (Fin n) K
  | Letter.A => T.A
  | Letter.C => T.C

/-- The matrix of a word: `word [] = 1`, `word (Z :: w) = letter Z * word w`. -/
def word : Word → Matrix (Fin n) (Fin n) K
  | [] => 1
  | Z :: w => T.letter Z * word w

/-- Order conditions of order `p` (TeX 90): `b w η = 1/γ(τ_w) = ⟨w(J,t) 1⟩` for `|w| ≤ p - 1`. -/
def HasOrder (p : ℕ) : Prop :=
  ∀ w : Word, w.length + 1 ≤ p → T.b ⬝ᵥ (T.word w *ᵥ T.η) = 1 / ((tau w).gamma : K)

/-- The column of an expression: `∑ y w • (w η)`. -/
def col : (Word →₀ K) →ₗ[K] (Fin n → K) :=
  Finsupp.linearCombination K (fun w => T.word w *ᵥ T.η)

/-- `E_k = span {w η : |w| ≤ k}` (TeX 99). -/
def E (k : ℕ) : Submodule K (Fin n → K) :=
  Submodule.span K {x | ∃ w : Word, w.length ≤ k ∧ T.word w *ᵥ T.η = x}

/-- `F_k` (TeX 99): the columns that have an expression of length at most `k` with polynomial
zero. -/
def F (k : ℕ) : Submodule K (Fin n → K) :=
  Submodule.map T.col (exprLE K k ⊓ LinearMap.ker (colPoly (K := K)))

/-- The reflected tableau (TeX 93–97): `(S Aᵀ S, S (I - C) S, S bᵀ, ηᵀ S)`. -/
def refl : DTab K n where
  A := T.Aᵀ.submatrix Fin.rev Fin.rev
  c := fun i => 1 - T.c i.rev
  η := fun i => T.b i.rev
  b := fun i => T.η i.rev
  lowerTri := by
    intro i j hij
    simp only [submatrix_apply, transpose_apply]
    exact T.lowerTri _ _ (Fin.rev_lt_rev.mpr hij)

/-- `Ê_k = span {b w : |w| ≤ k}` (TeX 99). -/
def Ehat (k : ℕ) : Submodule K (Fin n → K) :=
  Submodule.span K {v | ∃ w : Word, w.length ≤ k ∧ T.b ᵥ* T.word w = v}

/-- `F̂_k` (TeX 99): the transpose of `F_k` of the reflected tableau, stages reversed. -/
def Fhat (k : ℕ) : Submodule K (Fin n → K) :=
  Submodule.map (reflVec (K := K) n).toLinearMap (T.refl.F k)

/-- `T` has order `p` with the fewest stages among all DIRK tableaux of order `p` over `K`
(TeX 115). -/
def IsMinimal (p : ℕ) : Prop :=
  T.HasOrder p ∧ ∀ (m : ℕ) (T' : DTab K m), T'.HasOrder p → n ≤ m

/-- `ι = 1` (TeX 117–120): there is a row `u ≠ 0` with `uA = 0` and `uC = 0`. -/
def HasFirstRow : Prop := ∃ u : Fin n → K, u ≠ 0 ∧ u ᵥ* T.A = 0 ∧ u ᵥ* T.C = 0

open Classical in
/-- `ι ∈ {0, 1}` (TeX 117–120). The reflected number `ι̂` is `T.refl.iota`. -/
def iota : ℕ := if T.HasFirstRow then 1 else 0

/-- The normalization of TeX 123–125: if `ι = 1`, the first rows of `A` and `C` are zero. -/
def Normalized : Prop :=
  T.HasFirstRow → ∃ h : 0 < n, (∀ j, T.A ⟨0, h⟩ j = 0) ∧ T.c ⟨0, h⟩ = 0

/-- A row `u` is supported on the relevant stages `ι + 1, …, n` (TeX 127; 0-based: indices
`≥ ι`). -/
def Relevant (u : Fin n → K) : Prop := ∀ i : Fin n, (i : ℕ) < T.iota → u i = 0

end DTab

/-- The tableau of a DIRK method with lower triangular matrix `M` and weights `b`: `c = M 𝟙`,
`η = 𝟙` (TeX 93). -/
def dirkTab {s : ℕ} (M : Matrix (Fin s) (Fin s) K) (hM : RK.LowerTri M) (b : Fin s → K) :
    DTab K s where
  A := M
  c := M *ᵥ (fun _ => 1)
  η := fun _ => 1
  b := b
  lowerTri := hM

/-! ## Basic API -/

namespace DTab

variable {n : ℕ} (T : DTab K n)

@[simp] theorem word_nil : T.word [] = 1 := rfl

@[simp] theorem word_cons (Z : Letter) (w : Word) : T.word (Z :: w) = T.letter Z * T.word w := rfl

@[simp] theorem letter_A : T.letter Letter.A = T.A := rfl

@[simp] theorem letter_C : T.letter Letter.C = T.C := rfl

theorem word_append (u w : Word) : T.word (u ++ w) = T.word u * T.word w := by
  induction u with
  | nil => simp
  | cons Z u ih => simp [ih, Matrix.mul_assoc]

theorem word_replicate_C (r : ℕ) : T.word (List.replicate r Letter.C) = T.C ^ r := by
  induction r with
  | zero => simp
  | succ r ih => rw [List.replicate_succ, word_cons, ih, letter_C, pow_succ']

theorem C_mulVec (x : Fin n → K) (i : Fin n) : (T.C *ᵥ x) i = T.c i * x i := by
  simp [C, mulVec_diagonal]

theorem vecMul_C (v : Fin n → K) (i : Fin n) : (v ᵥ* T.C) i = v i * T.c i := by
  simp [C, vecMul_diagonal]

@[simp] theorem col_single (w : Word) (a : K) :
    T.col (Finsupp.single w a) = a • (T.word w *ᵥ T.η) := by
  simp only [col, Finsupp.linearCombination_single]

theorem iota_le_one : T.iota ≤ 1 := by
  unfold iota; split_ifs <;> omega

end DTab

end RKShort

end
