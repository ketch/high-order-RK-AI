import RKBound.P2.ThmA.System

/-!
# Thm A, part e: from `LmomA` to integer polynomials (blueprint E0.2)

Every hypothesis `LmomA N F = c` of `SystemA` is turned into a polynomial equation in
(n, x, y, c8, a_i) with integer coefficients by expanding F (`LmomA` is linear,
`LmomA_C_mul_X_pow`), multiplying by `(N + D + 1)!` (D = deg F) and rewriting each moment with
`catMom_clear`. Afterwards `linear_combination` reaches the cleared forms used in `Sparse.lean`
and `Geo.lean`.

Helper names in this file (for the proof agent): prefix `br_`.
-/

open Polynomial Finset

noncomputable section

namespace RK.ThmA.Br

open RK.ThmA

variable {K : Type*} [Field K]

/-- E0.2: clearing the denominator of a moment. For `k ≤ D`,
`(n+D+1)! · catMom n k = k! · ∏_{l = k+2}^{D+1} (n + l)`. -/
theorem catMom_clear [CharZero K] (n k D : ℕ) (hk : k ≤ D) :
    ((n + D + 1).factorial : K) * catMom n k =
      (k.factorial : K) * ∏ l ∈ Finset.Ico (k + 2) (D + 2), ((n : K) + l) := by
  sorry

/-- The same in the form `catMom n k = k! / (n! (n+1) ⋯ (n+k+1))`. -/
theorem catMom_mul_prod [CharZero K] (n k : ℕ) :
    (n.factorial : K) * (∏ l ∈ Finset.range (k + 1), ((n : K) + l + 1)) * catMom n k =
      k.factorial := by
  sorry

/-- Moments of `X^j * ψ` in terms of the coefficients of ψ. -/
theorem LmomA_X_pow_mul_psiA (N j : ℕ) (a0 a1 a2 a3 : K) :
    LmomA N (X ^ j * psiA a0 a1 a2 a3) =
      a0 * catMom N j + a1 * catMom N (j + 1) + a2 * catMom N (j + 2) + a3 * catMom N (j + 3) := by
  have e : (X ^ j * psiA a0 a1 a2 a3 : K[X]) =
      C a0 * X ^ j + C a1 * X ^ (j + 1) + C a2 * X ^ (j + 2) + C a3 * X ^ (j + 3) := by
    simp only [psiA]; ring
  rw [e]
  simp only [map_add, LmomA_C_mul_X_pow]

end RK.ThmA.Br
