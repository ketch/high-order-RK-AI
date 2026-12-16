import RKShort.Poly
import Mathlib.Analysis.SpecialFunctions.Integrals.Basic

/-!
# `⟨·⟩` over `ℝ` is the integral over `[0, 1]` (short_proofs.tex, notation `⟨f⟩ = ∫₀¹ f`)

`RKShort.ang` is defined term by term (`⟨t^k⟩ = 1/(k+1)`) so that it makes sense over any field.
Over `ℝ` it is the integral used in the TeX (e.g. eq:square, TeX 880–883).

Blueprint: `lean/notes/short/alg_blueprint.md`, target 5.
-/

open Polynomial

noncomputable section

namespace RKShort

/-- Over `ℝ`, `⟨f⟩ = ∫₀¹ f(t) dt`. -/
theorem ang_eq_integral (f : ℝ[X]) : ang f = ∫ x in (0 : ℝ)..1, f.eval x := by
  induction f using Polynomial.induction_on' with
  | add p q hp hq =>
    simp only [eval_add]
    rw [intervalIntegral.integral_add (p.continuous.intervalIntegrable 0 1)
      (q.continuous.intervalIntegrable 0 1), map_add, hp, hq]
  | monomial n c =>
    simp only [eval_monomial]
    rw [intervalIntegral.integral_const_mul, integral_pow]
    simp [ang, Polynomial.lsum_apply, Polynomial.sum_monomial_index]
    ring

end RKShort
