import RKBound.P2.ThmA.Step2
import RKBound.P2.Blocks.Tail4

/-!
# Thm A (part d), Step 2(e): a_76 ≠ 0, hence c_6 = c_7

Blueprint §3, file `Middle.lean` (A2e1, A2e2, A2e5, A2e, A2f) and `Cert2e.lean` (A2e3, A2e4).
The positivity argument of proof.tex (real embedding of ℚ(x)) is replaced by `catMom_ne_zero`
for the monomials and by Bézout certificates with P_{n+1} for the cubic (blueprint §5 item 10).

`Pnu ν x` is part a's P_ν(x) = (ν+5)(ν+6)(ν+7)x³ − 12(ν+5)(ν+6)x² + 36(ν+5)x − 24.
Helper lemmas added by proof agents must carry the prefix `d2e_`.
-/

open Polynomial Finset BigOperators

noncomputable section

namespace RK.ThmA.D2e

variable {K : Type*} [Field K] [CharZero K]

/-- The cubic of the geometric case, ρ = t (t − x)(t − x/2). -/
def rhoCub (x : K) : K[X] := X * (X - C x) * (X - C (x / 2))

/-- **A2e1**: if a_76 = 0, peeling u gives a left vector of order 5 on stages 1..5 with weight
q' ω_{n+1}, q' = `peelPoly n q` (J^*). -/
theorem peel_u {n : ℕ} {a : Tab K} {u : Vec K} {q : K[X]} (hq0 : q ≠ 0) (hq : q.natDegree ≤ 2)
    (hG : IsG (momR n q) 6 11 a u) (hu : ∀ i, 7 ≤ i → i ≤ 10 → u i = 0) (ha : a 6 5 = 0) :
    IsG (momR (n + 1) (peelPoly n q)) 5 11 a (peelB a 11 u) ∧
      (∀ i, 5 ≤ i → i ≤ 10 → peelB a 11 u i = 0) ∧ peelPoly n q ≠ 0 ∧
      (peelPoly n q).natDegree ≤ 2 := by
  sorry

/-- **A2e2**: if a_76 = 0, h is γt³, γt² or γ t(t − x)(t − x/2) with P_{n+1}(x) = 0
(T-wts(d) with ν = n+1 and lem:hforms on the block A_{1:5}). -/
theorem three_h {n : ℕ} {a : Tab K} {b : Vec K} (h : Cat n 8 11 a b) {u : Vec K} {q : K[X]}
    (hq0 : q ≠ 0) (hq : q.natDegree ≤ 2) (hG : IsG (momR n q) 6 11 a u)
    (hu : ∀ i, 7 ≤ i → i ≤ 10 → u i = 0) (ha : a 6 5 = 0) {v : Vec K} {hh : K[X]}
    (hR : IsRight a 2 v hh) (hv : ∀ i ≤ 4, v i = 0) (hne : hh ≠ 0) :
    ∃ γ : K, γ ≠ 0 ∧ (hh = C γ * X ^ 3 ∨ hh = C γ * X ^ 2 ∨
      ∃ x : K, Pnu (n + 1) x = 0 ∧ hh = C γ * rhoCub x) := by
  sorry

/-- **A2e3, monomials**: L_N(J t^d) ≠ 0. -/
theorem Jmono_ne (N d : ℕ) : Lmom N (polyJ (X ^ d : K[X])) ≠ 0 := by
  rw [polyJ_X_pow, Lmom_C_mul, Lmom_X_pow]
  exact mul_ne_zero (inv_ne_zero (Nat.cast_add_one_ne_zero d)) (catMom_ne_zero _ _)

/-- **A2e3, cubic, H'_2** (Bézout certificate with P_{n+1},
Res = 576(n+3)²(n+4)(n+6)(n+7)²). -/
theorem Jcub_ne2 (n : ℕ) {x : K} (hx : Pnu (n + 1) x = 0) : Lmom (n + 2) (polyJ (rhoCub x)) ≠ 0 := by
  sorry

/-- **A2e3, cubic, H'_3** (Res = 576(n+4)²(n+5)²(n+7)(n+8)). -/
theorem Jcub_ne3 (n : ℕ) {x : K} (hx : Pnu (n + 1) x = 0) : Lmom (n + 3) (polyJ (rhoCub x)) ≠ 0 := by
  sorry

/-- **A2e4**: the Gram determinant Γ = I_0 I_2 − I_1² of Jρ against ω_n is nonzero
(Res = 26873856(n+2)²(n+3)⁴(n+6)⁴(n+7)²). -/
theorem Gamma_ne (n : ℕ) {x : K} (hx : Pnu (n + 1) x = 0) :
    Lmom n (polyJ (rhoCub x)) * Lmom n (X ^ 2 * polyJ (rhoCub x)) -
      Lmom n (X * polyJ (rhoCub x)) ^ 2 ≠ 0 := by
  sorry

omit [CharZero K] in
/-- **A2e5**: if a_76 = 0, Av vanishes on stages 1..7 (Lean 0..6). -/
theorem mulA_supp7 {a : Tab K} {v : Vec K} (hv : ∀ i ≤ 4, v i = 0) (ha : a 6 5 = 0) :
    ∀ i < 7, mulA a v i = 0 := by
  intro i hi
  unfold mulA
  apply Finset.sum_eq_zero
  intro j hj
  rw [Finset.mem_range] at hj
  rcases Nat.lt_or_ge j 5 with h5 | h5
  · rw [hv j (by omega), mul_zero]
  · obtain ⟨rfl, rfl⟩ : i = 6 ∧ j = 5 := by omega
    rw [ha, zero_mul]

/-- **A2e** (Step 2(e)): a_76 ≠ 0 (T4(b) on Av against the three forms of A2e2). -/
theorem a65_ne_zero {n : ℕ} {a : Tab K} {b : Vec K} (h : Cat n 8 11 a b) (hc : nodes a 10 ≠ 1)
    {u : Vec K} {q : K[X]} (hq0 : q ≠ 0) (hq : q.natDegree ≤ 2) (hG : IsG (momR n q) 6 11 a u)
    (hu : ∀ i, 7 ≤ i → i ≤ 10 → u i = 0) {v : Vec K} {hh : K[X]} (hR : IsRight a 2 v hh)
    (hv : ∀ i ≤ 4, v i = 0) (hne : hh ≠ 0) : a 6 5 ≠ 0 := by
  sorry

/-- **A2f** (conclusion of Step 2): c_6 = c_7. -/
theorem c5_eq_c6 {n : ℕ} {a : Tab K} {b : Vec K} (h : Cat n 8 11 a b) (hc : nodes a 10 ≠ 1)
    {u : Vec K} {q : K[X]} (hq0 : q ≠ 0) (hq : q.natDegree ≤ 2) (hG : IsG (momR n q) 6 11 a u)
    (hu : ∀ i, 7 ≤ i → i ≤ 10 → u i = 0) {v : Vec K} {hh : K[X]} (hR : IsRight a 2 v hh)
    (hv : ∀ i ≤ 4, v i = 0) (hne : hh ≠ 0) (hv5 : v 5 ≠ 0) : nodes a 5 = nodes a 6 := by
  obtain ⟨ho, -⟩ := D2.overlap hG hu hR hv
  have ha := a65_ne_zero h hc hq0 hq hG hu hR hv hne
  rcases mul_eq_zero.1 ho with h1 | h1
  · rcases mul_eq_zero.1 h1 with h2 | h2
    · exact (sub_eq_zero.1 h2).symm
    · exact absurd h2 ha
  · exact absurd h1 hv5

end RK.ThmA.D2e
