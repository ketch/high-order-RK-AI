import RKShort.Poly

/-!
# Orthogonal polynomials for the weight `t (1 - t)` (short_proofs.tex, lines 776, 785–787, 891–896)

* `pi3 = T³ - (3/28) T`, `pi4 = T⁴ - (1/6) T² + 1/336` with `T = t - 1/2` (TeX 891–894);
* `pi3 ⟂ ℙ₂`, `pi4 ⟂ ℙ₃` for `wt01 = t (1 - t)`;
* uniqueness: a monic cubic orthogonal to `ℙ₂` is `pi3`; a monic quartic orthogonal to `ℙ₂` is
  `pi4 + λ pi3`;
* `pi3 = (t - 1/2)(t² - t + 1/7)` (TeX 776), `pi3(1 - t) = -pi3(t)` (TeX 786);
* `pi3` and `pi4` have no common root (TeX 894).

Everything holds over any field of characteristic 0 (the definitions over any field).

Method: a polynomial of degree `≤ 4` is written as `alg_q e0 e1 e2 e3 e4 = ∑ C eᵢ Xⁱ`, and
orthogonality to `ℙ₂` becomes three linear equations in the `eᵢ` (`alg_orth2_eqs`), with
`⟨t(1-t) tᵏ⟩ = 1/((k+2)(k+3))`.

Blueprint: `lean/notes/short/alg_blueprint.md`, target 2.
-/

open Polynomial

noncomputable section

namespace RKShort

variable {K : Type*} [Field K]

/-- The monic orthogonal cubic for the weight `t (1 - t)`: `T³ - (3/28) T`, `T = t - 1/2`. -/
def pi3 : K[X] := (X - C (1 / 2)) ^ 3 - C (3 / 28) * (X - C (1 / 2))

/-- The monic orthogonal quartic for the weight `t (1 - t)`: `T⁴ - (1/6) T² + 1/336`. -/
def pi4 : K[X] := (X - C (1 / 2)) ^ 4 - C (1 / 6) * (X - C (1 / 2)) ^ 2 + C (1 / 336)

/-! ## `ang` on monomials, and orthogonality through monomials -/

theorem alg_ang_monomial (k : ℕ) (c : K) : ang (monomial k c) = ((k : K) + 1)⁻¹ * c := by
  simp [ang, Polynomial.lsum_apply, Polynomial.sum_monomial_index]

theorem alg_ang_C_mul_X_pow (c : K) (k : ℕ) : ang (C c * X ^ k) = c * ((k : K) + 1)⁻¹ := by
  rw [C_mul_X_pow_eq_monomial, alg_ang_monomial, mul_comm]

/-- `⟨t^k⟩ = 1/(k+1)`. -/
theorem alg_ang_X_pow (k : ℕ) : ang (X ^ k : K[X]) = ((k : K) + 1)⁻¹ := by
  simpa using alg_ang_C_mul_X_pow (1 : K) k

theorem alg_ang_C_mul (c : K) (f : K[X]) : ang (C c * f) = c * ang f := by
  rw [← smul_eq_C_mul, map_smul, smul_eq_mul]

/-- `OrthTo w k f` needs to be checked only on the monomials `X^j`, `j ≤ k`. -/
theorem alg_orthTo_iff (w : K[X]) (k : ℕ) (f : K[X]) :
    OrthTo w k f ↔ ∀ j ≤ k, ang (w * f * X ^ j) = 0 := by
  constructor
  · intro h j hj
    exact h _ (by rw [natDegree_X_pow]; exact hj)
  · intro h r hr
    rw [as_sum_range' r (k + 1) (by omega), Finset.mul_sum, map_sum]
    refine Finset.sum_eq_zero fun i hi => ?_
    have hi' : i ≤ k := by have := Finset.mem_range.mp hi; omega
    rw [← C_mul_X_pow_eq_monomial,
      show w * f * (C (r.coeff i) * X ^ i) = C (r.coeff i) * (w * f * X ^ i) by ring,
      alg_ang_C_mul, h i hi', mul_zero]

/-! ## Polynomials of degree `≤ 4` in coefficient form -/

/-- `e4 X⁴ + e3 X³ + e2 X² + e1 X + e0`. -/
def alg_q (e0 e1 e2 e3 e4 : K) : K[X] :=
  C e4 * X ^ 4 + C e3 * X ^ 3 + C e2 * X ^ 2 + C e1 * X + C e0

theorem alg_q_congr {a0 a1 a2 a3 a4 b0 b1 b2 b3 b4 : K} (h0 : a0 = b0) (h1 : a1 = b1)
    (h2 : a2 = b2) (h3 : a3 = b3) (h4 : a4 = b4) : alg_q a0 a1 a2 a3 a4 = alg_q b0 b1 b2 b3 b4 := by
  rw [h0, h1, h2, h3, h4]

theorem alg_eq_q (f : K[X]) (h : f.natDegree ≤ 4) :
    f = alg_q (f.coeff 0) (f.coeff 1) (f.coeff 2) (f.coeff 3) (f.coeff 4) := by
  conv_lhs => rw [as_sum_range' f 5 (by omega)]
  simp only [Finset.sum_range_succ, Finset.sum_range_zero, zero_add, ← C_mul_X_pow_eq_monomial,
    pow_zero, pow_one, mul_one, alg_q]
  ring

theorem alg_eval_q (e0 e1 e2 e3 e4 x : K) :
    (alg_q e0 e1 e2 e3 e4).eval x = e4 * x ^ 4 + e3 * x ^ 3 + e2 * x ^ 2 + e1 * x + e0 := by
  simp [alg_q]

theorem alg_q_add (a0 a1 a2 a3 a4 b0 b1 b2 b3 b4 : K) :
    alg_q a0 a1 a2 a3 a4 + alg_q b0 b1 b2 b3 b4 =
      alg_q (a0 + b0) (a1 + b1) (a2 + b2) (a3 + b3) (a4 + b4) := by
  unfold alg_q; simp only [map_add]; ring

theorem alg_C_mul_q (c a0 a1 a2 a3 a4 : K) :
    C c * alg_q a0 a1 a2 a3 a4 = alg_q (c * a0) (c * a1) (c * a2) (c * a3) (c * a4) := by
  unfold alg_q; simp only [map_mul]; ring

theorem alg_q_natDegree4 (e0 e1 e2 e3 : K) : (alg_q e0 e1 e2 e3 1).natDegree = 4 := by
  unfold alg_q; compute_degree!

theorem alg_q_monic4 (e0 e1 e2 e3 : K) : (alg_q e0 e1 e2 e3 1).Monic := by
  unfold alg_q; monicity!

/-- `⟨t (1-t) q tʲ⟩` for `q = alg_q e0 … e4`, using `⟨t(1-t) tᵏ⟩ = 1/(k+2) - 1/(k+3)`. -/
theorem alg_ang_q (e0 e1 e2 e3 e4 : K) (j : ℕ) :
    ang (wt01 * alg_q e0 e1 e2 e3 e4 * X ^ j) =
      e0 * (((j : K) + 2)⁻¹ - ((j : K) + 3)⁻¹) + e1 * (((j : K) + 3)⁻¹ - ((j : K) + 4)⁻¹) +
      e2 * (((j : K) + 4)⁻¹ - ((j : K) + 5)⁻¹) + e3 * (((j : K) + 5)⁻¹ - ((j : K) + 6)⁻¹) +
      e4 * (((j : K) + 6)⁻¹ - ((j : K) + 7)⁻¹) := by
  have hp : wt01 * alg_q e0 e1 e2 e3 e4 * X ^ j =
      C e0 * X ^ (j + 1) - C e0 * X ^ (j + 2) + (C e1 * X ^ (j + 2) - C e1 * X ^ (j + 3)) +
      (C e2 * X ^ (j + 3) - C e2 * X ^ (j + 4)) + (C e3 * X ^ (j + 4) - C e3 * X ^ (j + 5)) +
      (C e4 * X ^ (j + 5) - C e4 * X ^ (j + 6)) := by
    unfold wt01 alg_q; ring
  rw [hp]
  simp only [map_add, map_sub, alg_ang_C_mul_X_pow]
  push_cast
  ring

/-- Orthogonality to `ℙ₂` for `t (1 - t)` as three linear equations in the coefficients. -/
theorem alg_orth2_eqs [CharZero K] {e0 e1 e2 e3 e4 : K} (h : OrthTo wt01 2 (alg_q e0 e1 e2 e3 e4)) :
    e0 / 6 + e1 / 12 + e2 / 20 + e3 / 30 + e4 / 42 = 0 ∧
    e0 / 12 + e1 / 20 + e2 / 30 + e3 / 42 + e4 / 56 = 0 ∧
    e0 / 20 + e1 / 30 + e2 / 42 + e3 / 56 + e4 / 72 = 0 := by
  have h' := (alg_orthTo_iff _ _ _).1 h
  have h0 := h' 0 (by norm_num)
  have h1 := h' 1 (by norm_num)
  have h2 := h' 2 (by norm_num)
  rw [alg_ang_q] at h0 h1 h2
  norm_num at h0 h1 h2
  exact ⟨by linear_combination h0, by linear_combination h1, by linear_combination h2⟩

/-! ## Expansions of products of linear factors -/

theorem alg_cubic_roots_q (a b c : K) :
    (X - C a) * (X - C b) * (X - C c) =
      alg_q (-(a * b * c)) (a * b + b * c + c * a) (-(a + b + c)) 1 0 := by
  unfold alg_q; simp only [map_neg, map_add, map_mul, map_one, map_zero]; ring

theorem alg_quartic_roots_q (a b c d : K) :
    (X - C a) * (X - C b) * (X - C c) * (X - C d) =
      alg_q (a * b * c * d) (-(a * b * c + a * b * d + a * c * d + b * c * d))
        (a * b + a * c + a * d + b * c + b * d + c * d) (-(a + b + c + d)) 1 := by
  unfold alg_q; simp only [map_neg, map_add, map_mul, map_one]; ring

theorem alg_cube_q (a b : K) :
    (X - C a) ^ 3 - C b * (X - C a) = alg_q (-a ^ 3 + a * b) (3 * a ^ 2 - b) (-3 * a) 1 0 := by
  unfold alg_q
  simp only [map_add, map_sub, map_mul, map_neg, map_pow, map_one, map_zero, map_ofNat]; ring

theorem alg_quart_q (a b c : K) :
    (X - C a) ^ 4 - C b * (X - C a) ^ 2 + C c =
      alg_q (a ^ 4 - b * a ^ 2 + c) (-4 * a ^ 3 + 2 * a * b) (6 * a ^ 2 - b) (-4 * a) 1 := by
  unfold alg_q
  simp only [map_add, map_sub, map_mul, map_neg, map_pow, map_one, map_ofNat]; ring

theorem alg_pi3_q [CharZero K] : (pi3 : K[X]) = alg_q (-1 / 14) (9 / 14) (-3 / 2) 1 0 := by
  rw [pi3, alg_cube_q]
  exact alg_q_congr (by norm_num) (by norm_num) (by norm_num) rfl rfl

theorem alg_pi4_q [CharZero K] : (pi4 : K[X]) = alg_q (1 / 42) (-1 / 3) (4 / 3) (-2) 1 := by
  rw [pi4, alg_quart_q]
  exact alg_q_congr (by norm_num) (by norm_num) (by norm_num) (by norm_num) rfl

/-- A polynomial of degree `≤ 2` orthogonal to `ℙ₂` for `t (1 - t)` is zero. -/
theorem alg_orth_low_eq_zero [CharZero K] {f : K[X]} (hf : f.natDegree ≤ 2)
    (ho : OrthTo wt01 2 f) : f = 0 := by
  have h3 : f.coeff 3 = 0 := coeff_eq_zero_of_natDegree_lt (by omega)
  have h4 : f.coeff 4 = 0 := coeff_eq_zero_of_natDegree_lt (by omega)
  have hq := alg_eq_q f (by omega)
  rw [h3, h4] at hq
  rw [hq] at ho
  obtain ⟨E0, E1, E2⟩ := alg_orth2_eqs ho
  have c0 : f.coeff 0 = 0 := by linear_combination 120 * E0 - 480 * E1 + 420 * E2
  have c1 : f.coeff 1 = 0 := by linear_combination -480 * E0 + 2220 * E1 - 2100 * E2
  have c2 : f.coeff 2 = 0 := by linear_combination 420 * E0 - 2100 * E1 + 2100 * E2
  rw [hq, c0, c1, c2]
  simp [alg_q]

/-! ## `pi3` and `pi4` -/

theorem pi3_monic : (pi3 : K[X]).Monic := by
  unfold pi3; monicity!

theorem pi3_natDegree : (pi3 : K[X]).natDegree = 3 := by
  unfold pi3; compute_degree!

theorem pi4_monic : (pi4 : K[X]).Monic := by
  unfold pi4; monicity!

theorem pi4_natDegree : (pi4 : K[X]).natDegree = 4 := by
  unfold pi4; compute_degree!

/-- TeX 776: `pi3 = (t - 1/2)(t² - t + 1/7)`. -/
theorem pi3_eq_factor [CharZero K] :
    (pi3 : K[X]) = (X - C (1 / 2)) * (X ^ 2 - X + C (1 / 7)) := by
  have e : ∀ a b : K, (X - C a) * (X ^ 2 - X + C b) = alg_q (-(a * b)) (b + a) (-1 - a) 1 0 := by
    intro a b; unfold alg_q; simp only [map_neg, map_add, map_sub, map_mul, map_one, map_zero]; ring
  rw [alg_pi3_q, e]
  exact alg_q_congr (by norm_num) (by norm_num) (by norm_num) rfl rfl

/-- `pi3 ⟂ ℙ₂` for `t (1 - t)` (TeX 776, 891–893). -/
theorem pi3_orth [CharZero K] : OrthTo wt01 2 (pi3 : K[X]) := by
  rw [alg_pi3_q, alg_orthTo_iff]
  intro j hj
  rw [alg_ang_q]
  interval_cases j <;> norm_num

/-- `pi4 ⟂ ℙ₃` for `t (1 - t)` (TeX 891–893). -/
theorem pi4_orth [CharZero K] : OrthTo wt01 3 (pi4 : K[X]) := by
  rw [alg_pi4_q, alg_orthTo_iff]
  intro j hj
  rw [alg_ang_q]
  interval_cases j <;> norm_num

/-- A monic cubic orthogonal to `ℙ₂` for `t (1 - t)` is `pi3` (TeX 776, "the monic cubic"). -/
theorem pi3_unique [CharZero K] {f : K[X]} (hm : f.Monic) (hd : f.natDegree = 3)
    (ho : OrthTo wt01 2 f) : f = pi3 := by
  have h3 : f.coeff 3 = 1 := by rw [← hd]; exact hm.coeff_natDegree
  have h4 : f.coeff 4 = 0 := coeff_eq_zero_of_natDegree_lt (by omega)
  have hq := alg_eq_q f (by omega)
  rw [h3, h4] at hq
  rw [hq] at ho
  obtain ⟨E0, E1, E2⟩ := alg_orth2_eqs ho
  rw [hq, alg_pi3_q]
  exact alg_q_congr (by linear_combination 120 * E0 - 480 * E1 + 420 * E2)
    (by linear_combination -480 * E0 + 2220 * E1 - 2100 * E2)
    (by linear_combination 420 * E0 - 2100 * E1 + 2100 * E2) rfl rfl

/-- A monic quartic orthogonal to `ℙ₂` for `t (1 - t)` is `pi4 + λ pi3` (TeX 896). -/
theorem quartic_eq_pi4_add [CharZero K] {f : K[X]} (hm : f.Monic) (hd : f.natDegree = 4)
    (ho : OrthTo wt01 2 f) : ∃ c : K, f = pi4 + C c * pi3 := by
  have h4 : f.coeff 4 = 1 := by rw [← hd]; exact hm.coeff_natDegree
  have hq := alg_eq_q f (le_of_eq hd)
  rw [h4] at hq
  rw [hq] at ho
  obtain ⟨E0, E1, E2⟩ := alg_orth2_eqs ho
  refine ⟨f.coeff 3 + 2, ?_⟩
  conv_lhs => rw [hq]
  rw [alg_pi4_q, alg_pi3_q, alg_C_mul_q, alg_q_add]
  exact alg_q_congr (by linear_combination 120 * E0 - 480 * E1 + 420 * E2)
    (by linear_combination -480 * E0 + 2220 * E1 - 2100 * E2)
    (by linear_combination 420 * E0 - 2100 * E1 + 2100 * E2) (by ring) (by ring)

/-- TeX 786: `pi3(1 - t) = -pi3(t)`. -/
theorem pi3_comp_one_sub [CharZero K] : (pi3 : K[X]).comp (1 - X) = -pi3 := by
  have hh : C (1 / 2 : K) + C (1 / 2) = 1 := by rw [← C_add, add_halves, C_1]
  have h : (1 : K[X]) - X - C (1 / 2) = -(X - C (1 / 2)) := by linear_combination -hh
  unfold pi3
  simp only [sub_comp, pow_comp, mul_comp, X_comp, C_comp]
  rw [h]
  ring

/-- TeX 894: `pi3` and `pi4` have no common root. -/
theorem pi3_pi4_no_common_root [CharZero K] (x : K) : ¬ ((pi3 : K[X]).eval x = 0 ∧ (pi4 : K[X]).eval x = 0) := by
  rintro ⟨h3, h4⟩
  rw [alg_pi3_q, alg_eval_q] at h3
  rw [alg_pi4_q, alg_eval_q] at h4
  have : (1 : K) = 0 := by
    linear_combination (5880 * x ^ 3 - 8820 * x ^ 2 + 3724 * x - 392) * h3 +
      (-5880 * x ^ 2 + 5880 * x - 1134) * h4
  exact one_ne_zero this

end RKShort
