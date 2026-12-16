import RKShort.Algebra.Orth

/-!
# Order 8: the closing algebra of `thm:eight` (short_proofs.tex, lines 770–794)

In the TeX, the cubic `(t - ξ)(t - ξ')(t - (1 + ξ')/2)` and, after reflection, the cubic
`(t - ξ)(t - ξ')(t - ξ/2)` are both orthogonal to `ℙ₂` for `t (1 - t)`. Both are then `π₃`;
cancelling gives `ξ = 1 + ξ'`, the sum of the roots gives `ξ' = 0`, and `π₃(0) ≠ 0`.

Blueprint: `lean/notes/short/alg_blueprint.md`, target 3.
-/

open Polynomial

noncomputable section

namespace RKShort

/-- The closing step of `thm:eight` (TeX 770–794) as a statement about polynomials over a field of
characteristic 0. -/
def Order8ClosingStatement (K : Type*) [Field K] [CharZero K] : Prop :=
  ∀ ξ ξ' : K,
    OrthTo wt01 2 ((X - C ξ) * (X - C ξ') * (X - C ((1 + ξ') / 2))) →
    OrthTo wt01 2 ((X - C ξ) * (X - C ξ') * (X - C (ξ / 2))) →
    False

/-- The closing step of `thm:eight` (TeX 770–794). -/
theorem order8_closing (K : Type*) [Field K] [CharZero K] : Order8ClosingStatement K := by
  intro ξ ξ' h1 h2
  rw [alg_cubic_roots_q] at h1 h2
  -- both cubics are `π₃`: compare their coefficients with those of `π₃` (`alg_orth2_eqs`)
  obtain ⟨a0, a1, a2⟩ := alg_orth2_eqs h1
  obtain ⟨b0, b1, b2⟩ := alg_orth2_eqs h2
  -- the sums of the roots are `3/2`
  have s1 : ξ + ξ' + (1 + ξ') / 2 = 3 / 2 := by
    linear_combination -420 * a0 + 2100 * a1 - 2100 * a2
  have s2 : ξ + ξ' + ξ / 2 = 3 / 2 := by
    linear_combination -420 * b0 + 2100 * b1 - 2100 * b2
  -- the product of the roots of the first cubic is `-π₃(0) = 1/14`
  have p1 : ξ * ξ' * ((1 + ξ') / 2) = 1 / 14 := by
    linear_combination -120 * a0 + 480 * a1 - 420 * a2
  -- cancelling the common factors gives `ξ = 1 + ξ'`; then the root sum gives `ξ' = 0`
  have hξ : ξ = 1 + ξ' := by linear_combination 2 * s2 - 2 * s1
  have hξ' : ξ' = 0 := by linear_combination (2 / 5) * s2 - (3 / 5) * hξ
  rw [hξ'] at p1
  norm_num at p1

end RKShort
