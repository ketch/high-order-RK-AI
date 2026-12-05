import RKBound.P2.ThmA.Step2b
import RKBound.P2.RightCut

/-!
# Thm A (part d), Step 2 (a), (c), (d)

Blueprint §3, file `Middle.lean`: A2a, A2c1, A2c2, A2c, A2d. Step 2(e) and the conclusion
c_6 = c_7 are in `Step2e.lean`.

0-based: v_6 = `v 5`, a_76 = `a 6 5`, c_6 = `nodes a 5`, c_7 = `nodes a 6`, u_7 = `u 6`.
Helper lemmas added by proof agents must carry the prefix `d2_`.
-/

open Polynomial Finset BigOperators

noncomputable section

namespace RK.ThmA.D2

variable {K : Type*} [Field K] [CharZero K]

/-- **A2a** (Step 2(a)): lem:rightcut (k' = 2, r = 5) and eq:star give v with v_6 ≠ 0. -/
theorem step2a {n : ℕ} {a : Tab K} {b : Vec K} (h : Cat n 8 11 a b) (hc : nodes a 10 ≠ 1) :
    ∃ (v : Vec K) (hh : K[X]), IsRight a 2 v hh ∧ hh ≠ 0 ∧ (∀ i ≤ 4, v i = 0) ∧ v 5 ≠ 0 := by
  obtain ⟨v, hh, hR, hne, hv⟩ := rightcut_A (D0.irred_11 h)
  refine ⟨v, hh, hR, hne, hv, fun h5 => hne (D1.star h hc hR fun i h1 h2 => ?_)⟩
  rcases Nat.lt_or_ge i 5 with hi | hi
  · exact hv i (by omega)
  · rw [show i = 5 by omega]; exact h5

/-- **A2c1**: c, Ac, Cc are independent on stages 2..6 (eq:star for `α t + (β/2 + γ) t²`, then
`(2Ac − Cc)_2 = −c_2²` and c_2 ≠ 0 by lem:irr(d)). -/
theorem indep_c {n : ℕ} {a : Tab K} {b : Vec K} (h : Cat n 8 11 a b) (hc : nodes a 10 ≠ 1)
    {α β γ : K}
    (hz : ∀ i, 1 ≤ i → i ≤ 5 →
      α * nodes a i + β * mulA a (nodes a) i + γ * mulC a (nodes a) i = 0) :
    α = 0 ∧ β = 0 ∧ γ = 0 := by
  sorry

/-- A2c2, first part: dim V_1 = 3 for A_{1:7} (A2c1). -/
theorem Vk7_one {n : ℕ} {a : Tab K} {b : Vec K} (h : Cat n 8 11 a b) (hc : nodes a 10 ≠ 1) :
    3 ≤ Module.finrank K (Vk a 7 1) := by
  sorry

/-- **A2c2**: words of length ≤ 4 separate stages 2..7 (V_4 = K^6 for A_{1:7}, by the strict
increase of lem:irr(a) from dim V_1 = 3). -/
theorem span7 {n : ℕ} {a : Tab K} {b : Vec K} (h : Cat n 8 11 a b) (hc : nodes a 10 ≠ 1)
    {z : Vec K} (hz : ∀ w : Word, w.length ≤ 4 → dot 7 z (wvec a w) = 0) :
    ∀ i, 1 ≤ i → i ≤ 6 → z i = 0 := by
  sorry

/-- **A2c** (Step 2(c)): q ≠ 0. -/
theorem q_ne_zero {n : ℕ} {a : Tab K} {b : Vec K} (h : Cat n 8 11 a b) (hc : nodes a 10 ≠ 1)
    {u : Vec K} {q : K[X]} (hG : IsG (momR n q) 6 11 a u) (hu6 : u 6 = 1)
    (hu : ∀ i, 7 ≤ i → i ≤ 10 → u i = 0) : q ≠ 0 := by
  rintro rfl
  have hz : ∀ w : Word, w.length ≤ 4 → dot 7 u (wvec a w) = 0 := by
    intro w hw
    rw [← dot_trunc (by norm_num : 7 ≤ 11) (fun i h1 h2 => hu i h1 (by omega)), hG w (by omega),
      momR_zero_poly]
    simp
  have := span7 h hc hz 6 (by norm_num) le_rfl
  rw [hu6] at this
  exact one_ne_zero this

/-- **A2d** (Step 2(d), eq:overlap): `u^T(CA − AC − A²)v = 0` gives `(c_7 − c_6) a_76 v_6 = 0`,
and `u^T A² v = 0` gives `∫ q J²h ω_n = 0`. -/
theorem overlap {n : ℕ} {a : Tab K} {u : Vec K} {q : K[X]} {v : Vec K} {hh : K[X]}
    (hG : IsG (momR n q) 6 11 a u) (hu : ∀ i, 7 ≤ i → i ≤ 10 → u i = 0)
    (hR : IsRight a 2 v hh) (hv : ∀ i ≤ 4, v i = 0) :
    (nodes a 6 - nodes a 5) * a 6 5 * v 5 = 0 ∧ Lmom n (q * polyJ (polyJ hh)) = 0 := by
  sorry

end RK.ThmA.D2
