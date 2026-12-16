import RKBound.Matrix
import RKShort.Poly

/-!
# Generalized tableaux, words, residuals and the cut spaces (interface)

Definitions of `writeup/proof/short_proofs.tex`, Sections 1.1 and 2 (TeX lines 154–346). This file
is the interface for all later parts of the formalization; it contains definitions and a few
one-line API lemmas only.

Conventions:

* Stages are `Fin n` (0-based: the TeX's stage 1 is index `0`). Columns and rows are both
  `Fin n → K`; the TeX's product `v x` of a row and a column is `v ⬝ᵥ x`, a matrix `M` acts on a
  column by `M *ᵥ x` and on a row by `v ᵥ* M`.
* A word `Z₁ ⋯ Zₗ` (a list `[Z₁, …, Zₗ]` of `RK.Letter`s) acts as the matrix product
  `Z₁ * ⋯ * Zₗ` (`GTab.word`), so the column `w η` is `T.word w *ᵥ T.η` and the row `b w` is
  `T.b ᵥ* T.word w`.
* `GTab` is the TeX's generalized tableau (Definition, TeX 320–324) *without* the order
  conditions, which are the separate predicate `GTab.HasOrder`.
* `K` is any field; `[CharZero K]` is assumed only by the theorems that need it.
-/

open Matrix

noncomputable section

namespace RKShort

open RK (Word Letter RTree)

/-! ## The caterpillar of a word (TeX 162–166) -/

/-- The rooted caterpillar `τ_w` of a word `w` (TeX 162–166): the empty word gives the one-vertex
tree; prepending `A` adds a new root above the old one; prepending `C` attaches a leaf to the old
root. Its density is `RK.RTree.gamma (tau w)`. -/
def tau : Word → RTree
  | [] => RK.leaf
  | Letter.A :: w => RTree.node [tau w]
  | Letter.C :: w => RK.addLeaf (tau w)

/-! ## Generalized tableaux (TeX 320–324) -/

/-- A generalized tableau with `n` stages (TeX, Definition at 320–324, without the order
conditions): `A` strictly lower triangular, `C = diag(c)`, a start column `η` with `A η = C η`, and
a row `b`. -/
structure GTab (K : Type*) [Field K] (n : ℕ) where
  /-- The stage matrix `A`. -/
  A : Matrix (Fin n) (Fin n) K
  /-- The diagonal of `C`. -/
  c : Fin n → K
  /-- The start column `η` (the TeX's `𝟙` for a classical method). -/
  η : Fin n → K
  /-- The row `b`. -/
  b : Fin n → K
  /-- `A` is strictly lower triangular: `A i j = 0` for `i ≤ j`. -/
  strictLower : RK.StrictLower A
  /-- `A η = C η`, with `C = diag(c)`. -/
  eta : A *ᵥ η = diagonal c *ᵥ η

variable {K : Type*} [Field K]

namespace GTab

variable {n : ℕ} (T : GTab K n)

/-- `C = diag(c₁, …, cₙ)`. -/
def C : Matrix (Fin n) (Fin n) K := diagonal T.c

/-- The matrix of a letter: `A ↦ A`, `C ↦ C`. -/
def letter : Letter → Matrix (Fin n) (Fin n) K
  | Letter.A => T.A
  | Letter.C => T.C

/-- The matrix of a word: `word [] = 1`, `word (Z :: w) = letter Z * word w`, so the word
`Z₁ ⋯ Zₗ` acts as the product `Z₁ ⋯ Zₗ`. -/
def word : Word → Matrix (Fin n) (Fin n) K
  | [] => 1
  | Z :: w => T.letter Z * word w

/-- Order conditions of a generalized tableau of order `p` (TeX 323, and eq. `eq:cat`, 169–172,
for `η = 𝟙`): `b w η = 1/γ(τ_w)` for every word with `|w| ≤ p - 1`. The bound is written
`w.length + 1 ≤ p` so that for `p = 0` no condition is imposed (with natural subtraction,
`|w| ≤ p - 1` would impose the empty-word condition at `p = 0`); for `p ≥ 1` the two agree. -/
def HasOrder (p : ℕ) : Prop :=
  ∀ w : Word, w.length + 1 ≤ p → T.b ⬝ᵥ (T.word w *ᵥ T.η) = 1 / ((tau w).gamma : K)

/-- The column residual matrix `μ_j = A C^(j-1) - (1/j) C^j` (TeX 186–188), used for `j ≥ 1`
(for `j = 0` the formula gives `A`, since `1/0 = 0` in Lean). -/
def mu (j : ℕ) : Matrix (Fin n) (Fin n) K :=
  T.A * T.C ^ (j - 1) - (1 / (j : K)) • T.C ^ j

/-- The row residual matrix `μ̂_j = C^(j-1) A - (1/j)(I - C^j)` (TeX 216–217), used for `j ≥ 1`. -/
def muHat (j : ℕ) : Matrix (Fin n) (Fin n) K :=
  T.C ^ (j - 1) * T.A - (1 / (j : K)) • (1 - T.C ^ j)

/-! ### The cut spaces (TeX 251–256, 278–284, with `η` in place of `𝟙` as in 339–341) -/

/-- `E_ℓ = span {w η : |w| ≤ ℓ}` (TeX 254). -/
def E (ℓ : ℕ) : Submodule K (Fin n → K) :=
  Submodule.span K {x | ∃ w : Word, w.length ≤ ℓ ∧ T.word w *ᵥ T.η = x}

/-- `F_ℓ = span {w μ_j η : j ≥ 2, |w| + j ≤ ℓ}` (TeX 255). -/
def F (ℓ : ℕ) : Submodule K (Fin n → K) :=
  Submodule.span K
    {x | ∃ (w : Word) (j : ℕ), 2 ≤ j ∧ w.length + j ≤ ℓ ∧ (T.word w * T.mu j) *ᵥ T.η = x}

/-- `Ê_k = span {b w : |w| ≤ k}` (TeX 281). -/
def Ehat (k : ℕ) : Submodule K (Fin n → K) :=
  Submodule.span K {v | ∃ w : Word, w.length ≤ k ∧ T.b ᵥ* T.word w = v}

/-- `F̂_k = span {b μ̂_j w : j ≥ 1, j + |w| ≤ k}` (TeX 282). -/
def Fhat (k : ℕ) : Submodule K (Fin n → K) :=
  Submodule.span K
    {v | ∃ (j : ℕ) (w : Word), 1 ≤ j ∧ j + w.length ≤ k ∧ T.b ᵥ* (T.muHat j * T.word w) = v}

/-- `T` is a generalized tableau of order `p` with the fewest possible stages among all
generalized tableaux of order `p` over `K` (TeX 335–337). -/
def IsMinimal (p : ℕ) : Prop :=
  T.HasOrder p ∧ ∀ (m : ℕ) (T' : GTab K m), T'.HasOrder p → n ≤ m

end GTab

/-! ## Classical methods (TeX 156–158, 326) -/

/-- The generalized tableau of a classical explicit method with stage matrix `M` (strictly lower
triangular) and weights `b`: `c = M 𝟙`, `η = 𝟙` (TeX 156–158 and 326). -/
def classicalTab {s : ℕ} (M : Matrix (Fin s) (Fin s) K) (hM : RK.StrictLower M)
    (b : Fin s → K) : GTab K s where
  A := M
  c := M *ᵥ (fun _ => 1)
  η := fun _ => 1
  b := b
  strictLower := hM
  eta := by ext i; simp [mulVec_diagonal]

/-! ## Basic API -/

namespace GTab

variable {n : ℕ} (T : GTab K n)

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

theorem A_mulVec_eta : T.A *ᵥ T.η = T.C *ᵥ T.η := T.eta

end GTab

theorem order_tau (w : Word) : (tau w).order = w.length + 1 := by
  induction w with
  | nil => simp [tau, RK.order_leaf]
  | cons Z w ih =>
    cases Z with
    | A => simp [tau, RTree.order, RTree.orderL, ih]; ring
    | C => simp [tau, RK.order_addLeaf, ih]

theorem gamma_tau_A (w : Word) :
    (tau (Letter.A :: w)).gamma = (w.length + 2) * (tau w).gamma := by
  simp only [tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, mul_one]
  rw [show (tau w).order = w.length + 1 from order_tau w]
  ring

theorem gamma_tau_C (w : Word) :
    (tau (Letter.C :: w)).gamma * (w.length + 1) = (w.length + 2) * (tau w).gamma := by
  have h := RK.gamma_addLeaf (tau w)
  rw [order_tau] at h
  simpa [tau] using h

theorem gamma_tau_pos (w : Word) : 0 < (tau w).gamma := by
  induction w with
  | nil => simp [tau, RK.gamma_leaf]
  | cons Z w ih =>
    cases Z with
    | A => rw [gamma_tau_A]; positivity
    | C =>
      have h := gamma_tau_C w
      rcases Nat.eq_zero_or_pos (tau (Letter.C :: w)).gamma with h0 | h0
      · rw [h0, zero_mul] at h
        exact absurd h.symm (Nat.mul_ne_zero (by omega) ih.ne')
      · exact h0

end RKShort

end
