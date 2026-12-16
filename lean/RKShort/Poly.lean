import RKBound.P2.Calc

/-!
# Polynomial side of `writeup/proof/short_proofs.tex` (shared definitions)

Notation of the TeX (Section 3, "Counting dimensions"):

* `ang f` is `⟨f⟩ = ∫₀¹ f(t) dt`, computed term by term: `⟨t^k⟩ = 1/(k+1)`. Over a general field of
  characteristic 0 this is the definition; over `ℝ` it agrees with the integral.
* `RK.polyJ` (from `RKBound.P2.Calc`) is `J`, `(J Q)(t) = ∫₀ᵗ Q`.
* `Jstar P` is `J^*`, `(J^* P)(t) = ∫ₜ¹ P = ⟨P⟩ - (J P)(t)`.
* `OrthTo w k f` says that `f` is orthogonal to `ℙ_k` (polynomials of degree `≤ k`) for the weight
  `w`: `⟨w f r⟩ = 0` for every `r` with `deg r ≤ k`.
* `wt01 = t (1 - t)`, the weight used at orders 8, 9, 10.

This file contains definitions only; it is shared by all parts and frozen.
-/

open Polynomial

noncomputable section

namespace RKShort

variable {K : Type*} [Field K]

/-- `⟨f⟩ = ∫₀¹ f`, term by term: `⟨t^k⟩ = 1/(k+1)`. -/
def ang : K[X] →ₗ[K] K := Polynomial.lsum (fun k => ((k : K) + 1)⁻¹ • LinearMap.id)

/-- `J^* P = ∫ₜ¹ P = ⟨P⟩ - J P`. -/
def Jstar (P : K[X]) : K[X] := Polynomial.C (ang P) - RK.polyJ P

/-- The weight `t (1 - t)`. -/
def wt01 : K[X] := X * (1 - X)

/-- `f` is orthogonal to `ℙ_k` for the weight `w`. -/
def OrthTo (w : K[X]) (k : ℕ) (f : K[X]) : Prop :=
  ∀ r : K[X], r.natDegree ≤ k → ang (w * f * r) = 0

end RKShort
