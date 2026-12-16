import RKShort.Defs

/-!
# Supports and rows acting on `H` (TeX 629–630)

Shared definitions for `lem:prefix`, `lem:opening` and their corollaries (round 3). Frozen.

Stages are numbered as in the TeX, from 1: TeX stage `i` is the index `⟨i - 1, _⟩ : Fin n`.

* `SupportedOn v a b`: every entry of `v` outside TeX stages `a, …, b` is zero (TeX 629). Entries
  inside may also be zero.
* `restrH v`: `v` with its first entry set to zero. The TeX regards a row acting on
  `H = {x : x₁ = 0}` as a functional on `H`, represented by its entries at stages `2, …, n`
  (TeX 630); a product such as `u A` taken "on `H`" is `restrH (u ᵥ* A)`.
* `Annihilates v S`: the row `v` is orthogonal to every column in `S` (`v x = 0` for all `x ∈ S`).
-/

open Matrix

namespace RKShort

variable {K : Type*} [Field K] {n : ℕ}

/-- The row or column `v` is supported on TeX stages `a, …, b` (1-based): `v i = 0` for every index
`i` whose stage `i + 1` lies outside `[a, b]` (TeX 629). -/
def SupportedOn (v : Fin n → K) (a b : ℕ) : Prop :=
  ∀ i : Fin n, ¬ (a ≤ (i : ℕ) + 1 ∧ (i : ℕ) + 1 ≤ b) → v i = 0

/-- The functional on `H = {x : x₁ = 0}` represented by the row `v` (TeX 630): the row `v` with
its first entry (stage 1) set to zero. -/
def restrH (v : Fin n → K) : Fin n → K :=
  fun i => if (i : ℕ) = 0 then 0 else v i

/-- The row `v` annihilates every column of `S`. -/
def Annihilates (v : Fin n → K) (S : Submodule K (Fin n → K)) : Prop :=
  ∀ x ∈ S, v ⬝ᵥ x = 0

end RKShort
