import Mathlib
import RKBound.Defs

open Polynomial

namespace RK.ChkP2a

variable {K : Type*} [Field K]

def Irred (a : Tab K) (s : ℕ) : Prop :=
  ∀ x : Fin (s - 1) → K, (∀ w : Word, ∑ i : Fin (s - 1), x i * wvec a w (i + 1) = 0) → x = 0

/-- the index `i + 1` elaborates as `(i : ℕ) + 1` (no wrap-around in `Fin (s-1)`). -/
example (a : Tab K) (s : ℕ) : Irred a s ↔ ∀ x : Fin (s - 1) → K,
    (∀ w : Word, ∑ i : Fin (s - 1), x i * wvec a w ((i : ℕ) + 1) = 0) → x = 0 := Iff.rfl

theorem root_transfer [CharZero K] (π G : ℚ[X]) (hπ : π ≠ 0)
    (hs : Splits (π.map (algebraMap ℚ ℝ))) (x : K) (hx : aeval x π = 0)
    (hG : ∀ ξ : ℝ, aeval ξ π = 0 → aeval ξ G ≠ 0) : aeval x G ≠ 0 := by
  intro hxG
  have halg : IsAlgebraic ℚ x := ⟨π, hπ, hx⟩
  have hint : IsIntegral ℚ x := halg.isIntegral
  have h1 : minpoly ℚ x ∣ π := minpoly.dvd ℚ x hx
  have h2 : minpoly ℚ x ∣ G := minpoly.dvd ℚ x hxG
  have hsμ : Splits ((minpoly ℚ x).map (algebraMap ℚ ℝ)) :=
    hs.of_dvd (Polynomial.map_ne_zero hπ) (Polynomial.map_dvd _ h1)
  have hdeg : degree ((minpoly ℚ x).map (algebraMap ℚ ℝ)) ≠ 0 := by
    rw [degree_map]; exact (minpoly.degree_pos hint).ne'
  obtain ⟨ξ, hξ⟩ := hsμ.exists_eval_eq_zero hdeg
  have hξμ : aeval ξ (minpoly ℚ x) = 0 := by
    rw [aeval_def, eval₂_eq_eval_map]; exact hξ
  apply hG ξ
  · obtain ⟨r, hr⟩ := h1; rw [hr, map_mul, hξμ, zero_mul]
  · obtain ⟨r, hr⟩ := h2; rw [hr, map_mul, hξμ, zero_mul]

end RK.ChkP2a
