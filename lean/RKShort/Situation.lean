import RKShort.Support

/-!
# Columns and rows together: the three situations (TeX 1151–1168)

Shared definitions for `lem:onestep`, `lem:two` and `thm:higher` (round 5). Frozen.

`Sit K n` collects what the proofs of `lem:onestep` and `lem:two` use about a strictly lower
triangular `A`, a diagonal `D = diagonal d`, a column `z` and a chain of spaces `F k` (TeX 1151–1168).
Each of the TeX's three situations gives such a structure:

* (i) the method itself, `D = C`, `z = η`, `F k = T.F k`, relevant stages `2, …, n` (`s0 = 1`);
* (ii) `b μ̂₁ ≠ 0` and some `x ≠ 0` with `A x = 0`, `C x = x`: after moving `x` to the last unit
  vector, transpose and reverse; `F k` is the image of `F̂ k`, relevant stages `2, …, n` (`s0 = 1`);
* (iii) `b μ̂₁ ≠ 0` and `ker A ∩ ker (I - C) = 0`: transpose and reverse; relevant stages all
  (`s0 = 0`).

Indices are 0-based (`Fin n`); the relevant stages are the indices `i` with `s0 ≤ i`. A row acting on
the relevant stages is a row whose entries before `s0` are zero; a product such as `u A` taken on the
relevant stages is `restrFrom s0 (u ᵥ* A)` (for `s0 = 1` this is `restrH`, TeX 630, 1166).

The fields `col_eig`, `row_eig`, `pow_notMem`, `annih` are the TeX's facts (a)–(d) (TeX 1169–1179);
`growth` is `lem:growth` in the situation (TeX 1203).
-/

open Matrix Module

namespace RKShort

variable {K : Type*} [Field K]

/-- The row `v` with its entries before index `s0` set to zero (the functional on the relevant
stages that `v` represents). For `s0 = 1` this is `restrH`. -/
def restrFrom {n : ℕ} (s0 : ℕ) (v : Fin n → K) : Fin n → K :=
  fun i => if (i : ℕ) < s0 then 0 else v i

/-- The rows on the relevant stages (entries before `s0` zero) that annihilate `S`, as a
subspace (the span of a set that is already a subspace). -/
def relAnn {n : ℕ} (s0 : ℕ) (S : Submodule K (Fin n → K)) : Submodule K (Fin n → K) :=
  Submodule.span K {u | (∀ i : Fin n, (i : ℕ) < s0 → u i = 0) ∧ Annihilates u S}

variable (K) in
/-- The data and facts of TeX 1151–1179 used by `lem:onestep` and `lem:two`. -/
structure Sit (n : ℕ) where
  /-- The strictly lower triangular matrix. -/
  A : Matrix (Fin n) (Fin n) K
  /-- The diagonal of `D`. -/
  d : Fin n → K
  /-- The column `z` (`η` in situation (i), `Π bᵀ` in (ii) and (iii)). -/
  z : Fin n → K
  /-- The spaces `F_k`. -/
  F : ℕ → Submodule K (Fin n → K)
  /-- The order. -/
  p : ℕ
  /-- The first relevant index: `1` in situations (i), (ii), `0` in (iii). -/
  s0 : ℕ
  s0_le : s0 ≤ 1
  strictLower : RK.StrictLower A
  F_mono : ∀ k, F k ≤ F (k + 1)
  /-- `A F_k ⊆ F_{k+1}` (TeX 1160). -/
  A_mem : ∀ k, ∀ y ∈ F k, A *ᵥ y ∈ F (k + 1)
  /-- `D F_k ⊆ F_{k+1}` (TeX 1160). -/
  D_mem : ∀ k, ∀ y ∈ F k, diagonal d *ᵥ y ∈ F (k + 1)
  /-- `(j+1) A D^j z - D^(j+1) z ∈ F_{j+1}` for `j ≥ 1` (eq:resid, TeX 1161–1164). -/
  resid : ∀ j : ℕ, 1 ≤ j →
    ((j : K) + 1) • ((A * diagonal d ^ j) *ᵥ z) - diagonal d ^ (j + 1) *ᵥ z ∈ F (j + 1)
  /-- `δ = A z - D z ∈ F_1` (eq:resid). -/
  delta : A *ᵥ z - diagonal d *ᵥ z ∈ F 1
  /-- The columns of `F_k` vanish at the irrelevant stages (TeX 1166). -/
  F_irrel : ∀ k, ∀ y ∈ F k, ∀ i : Fin n, (i : ℕ) < s0 → y i = 0
  /-- Fact (a) (TeX 1171): `y ∈ F_k`, `k ≤ p - 1`, `A y = 0`, `D y = λ y` imply `y = 0`. -/
  col_eig : ∀ k, k + 1 ≤ p → ∀ y ∈ F k, ∀ lam : K,
    A *ᵥ y = 0 → diagonal d *ᵥ y = lam • y → y = 0
  /-- Fact (b) (TeX 1176): a row on the relevant stages that annihilates `F_2` and satisfies
  `u A = 0`, `u D = λ u` on the relevant stages is zero. -/
  row_eig : ∀ (u : Fin n → K) (lam : K), (∀ i : Fin n, (i : ℕ) < s0 → u i = 0) →
    Annihilates u (F 2) → restrFrom s0 (u ᵥ* A) = 0 → restrFrom s0 (u ᵥ* diagonal d) = lam • u →
    u = 0
  /-- Fact (c) (TeX 1177): the zero column does not have the polynomial `t^l` in `E_k`,
  i.e. `D^l z ∉ F_k`, for `l ≤ k ≤ p - 1`. -/
  pow_notMem : ∀ l k : ℕ, l ≤ k → k + 1 ≤ p → diagonal d ^ l *ᵥ z ∉ F k
  /-- Fact (d) (TeX 1178): for `5 ≤ k ≤ p - 5`, the rows on the relevant stages orthogonal
  to `F_{k+1}` form a space of dimension at least three. -/
  annih : ∀ k, 5 ≤ k → k + 5 ≤ p → 3 ≤ finrank K (relAnn s0 (F (k + 1)))
  /-- `lem:growth` in the situation (TeX 1203): `F_k ≠ F_{k+1}` for `1 ≤ k ≤ p - 2`. -/
  growth : ∀ k, 1 ≤ k → k + 2 ≤ p → F k ≠ F (k + 1)

end RKShort
