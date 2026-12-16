import RKShort.TenDefs

/-!
# Order 10: `N, E > 0` and Step 6 of `thm:ten` (short_proofs.tex, lines 964–967 and 1052–1066)

* `tenN_eq`, `tenE_eq`: closed forms of `N = ⟨σ² ϑ²⟩` and `E = ⟨σ² J(ϑ²)⟩` as polynomials in
  `ξ, ξ'` (any field of characteristic 0).
* `tenN_exc`, `tenE_exc`: for `ξ = 1 + ξ'`, `N = (21q² − 6q + 1)/630`, `E = (10q² − 5q + 1)/1800`,
  `q = ξ'²` (TeX 1059).
* `tenN_pos`, `tenE_pos`: `N > 0` and `E > 0` for all real `ξ, ξ'` (TeX 964–967).
* `ten_exceptional : TenExceptionalStatement`: Step 6 (TeX 1052–1066).

Blueprint: `lean/notes/short/tenX_blueprint.md`.
-/

open Polynomial

noncomputable section

namespace RKShort

variable {K : Type*} [Field K]

/-! ## Helpers: `⟨·⟩` and `J` on `C u * X^k` -/

theorem tenX_polyJ_C_mul_X_pow (c : K) (k : ℕ) :
    RK.polyJ (C c * X ^ k) = C (c * ((k : K) + 1)⁻¹) * X ^ (k + 1) := by
  rw [C_mul_X_pow_eq_monomial, RK.polyJ_monomial, ← C_mul_X_pow_eq_monomial, mul_comm c]

/-- `⟨σ² u t^k⟩` with `σ² = b² - 2b(1+b) t + (1+4b+b²) t² - 2(1+b) t³ + t⁴`. -/
theorem tenX_ang_sig (b u : K) (k : ℕ) :
    ang (tenSigma b ^ 2 * (C u * X ^ k)) =
      u * (b ^ 2 * ((k : K) + 1)⁻¹ - 2 * b * (1 + b) * ((k : K) + 2)⁻¹ +
        (1 + 4 * b + b ^ 2) * ((k : K) + 3)⁻¹ - 2 * (1 + b) * ((k : K) + 4)⁻¹ +
        ((k : K) + 5)⁻¹) := by
  have hp : tenSigma b ^ 2 * (C u * X ^ k) =
      C (u * b ^ 2) * X ^ k + C (-(2 * u * b * (1 + b))) * X ^ (k + 1) +
      C (u * (1 + 4 * b + b ^ 2)) * X ^ (k + 2) + C (-(2 * u * (1 + b))) * X ^ (k + 3) +
      C u * X ^ (k + 4) := by
    unfold tenSigma
    simp only [map_add, map_mul, map_neg, map_pow, map_ofNat, map_one, pow_add]
    ring
  rw [hp]
  simp only [map_add, alg_ang_C_mul_X_pow]
  push_cast
  ring

/-- `⟨t(1-t) u t^k t^j⟩ = u (1/(k+j+2) - 1/(k+j+3))`. -/
theorem tenX_ang_wt (u : K) (k j : ℕ) :
    ang (wt01 * (C u * X ^ k) * X ^ j) =
      u * (((k : K) + j + 2)⁻¹ - ((k : K) + j + 3)⁻¹) := by
  have hp : wt01 * (C u * X ^ k) * X ^ j =
      C u * X ^ (k + j + 1) - C u * X ^ (k + j + 2) := by
    unfold wt01; simp only [pow_add]; ring
  rw [hp, map_sub, alg_ang_C_mul_X_pow, alg_ang_C_mul_X_pow]
  push_cast
  ring

theorem tenX_theta_sq (ξ : K) :
    tenTheta ξ ^ 2 = C 1 * X ^ 4 + C (-(2 * ξ)) * X ^ 3 + C (ξ ^ 2) * X ^ 2 := by
  unfold tenTheta
  simp only [map_one, map_neg, map_mul, map_pow, map_ofNat]
  ring

/-- Closed form of `N = ⟨σ² ϑ²⟩` (TeX 966). -/
theorem tenN_eq [CharZero K] (ξ ξ' : K) :
    tenN ξ ξ' = (42 * ξ ^ 2 * ξ' ^ 2 - 42 * ξ ^ 2 * ξ' + 12 * ξ ^ 2 - 42 * ξ * ξ' ^ 2 + 48 * ξ * ξ'
      - 15 * ξ + 12 * ξ' ^ 2 - 15 * ξ' + 5) / 1260 := by
  rw [tenN, tenX_theta_sq, mul_add, mul_add, map_add, map_add, tenX_ang_sig, tenX_ang_sig,
    tenX_ang_sig]
  push_cast
  field_simp
  ring

/-- Closed form of `E = ⟨σ² J(ϑ²)⟩` (TeX 966). -/
theorem tenE_eq [CharZero K] (ξ ξ' : K) :
    tenE ξ ξ' = (70 * ξ ^ 2 * ξ' ^ 2 - 80 * ξ ^ 2 * ξ' + 25 * ξ ^ 2 - 60 * ξ * ξ' ^ 2 + 75 * ξ * ξ'
      - 25 * ξ + 15 * ξ' ^ 2 - 20 * ξ' + 7) / 12600 := by
  rw [tenE, tenX_theta_sq, map_add, map_add, tenX_polyJ_C_mul_X_pow, tenX_polyJ_C_mul_X_pow,
    tenX_polyJ_C_mul_X_pow, mul_add, mul_add, map_add, map_add, tenX_ang_sig, tenX_ang_sig,
    tenX_ang_sig]
  push_cast
  field_simp
  ring

/-- TeX 1059: for `ξ = 1 + ξ'`, `N = (21q² − 6q + 1)/630` with `q = ξ'²`. -/
theorem tenN_exc [CharZero K] (ξ' : K) :
    tenN (1 + ξ') ξ' = (21 * (ξ' ^ 2) ^ 2 - 6 * ξ' ^ 2 + 1) / 630 := by
  rw [tenN_eq]; ring

/-- TeX 1059: for `ξ = 1 + ξ'`, `E = (10q² − 5q + 1)/1800` with `q = ξ'²`. -/
theorem tenE_exc [CharZero K] (ξ' : K) :
    tenE (1 + ξ') ξ' = (10 * (ξ' ^ 2) ^ 2 - 5 * ξ' ^ 2 + 1) / 1800 := by
  rw [tenE_eq]; ring

/-- TeX 964–967: `N > 0` for all real `ξ, ξ'`. -/
theorem tenN_pos (ξ ξ' : ℝ) : 0 < tenN ξ ξ' := by
  rw [tenN_eq]
  apply div_pos _ (by norm_num)
  -- `1260 N = 42 (b - a/2 + 2/7)² + (3/2)(a - 1)² + 1/14`, `a = ξ + ξ'`, `b = ξ ξ'`
  nlinarith [sq_nonneg (ξ * ξ' - (ξ + ξ') / 2 + 2 / 7), sq_nonneg (ξ + ξ' - 1)]

/-- TeX 964–967: `E > 0` for all real `ξ, ξ'`. -/
theorem tenE_pos (ξ ξ' : ℝ) : 0 < tenE ξ ξ' := by
  rw [tenE_eq]
  apply div_pos _ (by norm_num)
  -- `12600 E = A ξ² + B ξ + C`; `4 A (12600 E) = (2 A ξ + B)² + 5 Q`, `A > 0`, `Q > 0`
  set A := 70 * ξ' ^ 2 - 80 * ξ' + 25 with hA
  set B := -60 * ξ' ^ 2 + 75 * ξ' - 25 with hB
  set Q := 120 * ξ' ^ 4 - 280 * ξ' ^ 3 + 247 * ξ' ^ 2 - 98 * ξ' + 15 with hQ
  have hA0 : 0 < A := by nlinarith [sq_nonneg (ξ' - 4 / 7)]
  have hQ0 : 0 < Q := by
    nlinarith [sq_nonneg (ξ' ^ 2 - 7 / 6 * ξ' + 8 / 25), sq_nonneg (ξ' - 63 / 103)]
  have key : 4 * A * (70 * ξ ^ 2 * ξ' ^ 2 - 80 * ξ ^ 2 * ξ' + 25 * ξ ^ 2 - 60 * ξ * ξ' ^ 2
      + 75 * ξ * ξ' - 25 * ξ + 15 * ξ' ^ 2 - 20 * ξ' + 7) = (2 * A * ξ + B) ^ 2 + 5 * Q := by
    rw [hA, hB, hQ]; ring
  have h4 : 0 < 4 * A * (70 * ξ ^ 2 * ξ' ^ 2 - 80 * ξ ^ 2 * ξ' + 25 * ξ ^ 2 - 60 * ξ * ξ' ^ 2
      + 75 * ξ * ξ' - 25 * ξ + 15 * ξ' ^ 2 - 20 * ξ' + 7) := by
    rw [key]; positivity
  exact pos_of_mul_pos_right h4 (by positivity)

/-! ## Step 6 -/

theorem tenX_quintic_expand (a b c d e : K) :
    (X - C a) * (X - C b) * (X - C c) * (X - C d) * (X - C e) =
      C (-(a * b * c * d * e)) * X ^ 0 +
      C (a * b * c * d + a * b * c * e + a * b * d * e + a * c * d * e + b * c * d * e) * X ^ 1 +
      C (-(a * b * c + a * b * d + a * b * e + a * c * d + a * c * e + a * d * e + b * c * d +
        b * c * e + b * d * e + c * d * e)) * X ^ 2 +
      C (a * b + a * c + a * d + a * e + b * c + b * d + b * e + c * d + c * e + d * e) * X ^ 3 +
      C (-(a + b + c + d + e)) * X ^ 4 + C 1 * X ^ 5 := by
  simp only [map_neg, map_add, map_mul, map_one]
  ring

/-- The last step on `q = m²` (TeX 1066): `q` is the root of the cubic in `(0.15, 0.16)`, and
`D r = 9q - 1` contradicts eq:disc. -/
theorem tenX_final (q r S : ℝ) (hDr : (168 * q ^ 2 - 49 * q + 3) * r = 9 * q - 1)
    (hcub : 126 * q ^ 3 - 138 * q ^ 2 + 51 * q - 5 = 0)
    (hd : 25 * (S ^ 2 - 4 * r) * (21 * q ^ 2 - 6 * q + 1) ^ 2 = 49 * (10 * q ^ 2 - 5 * q + 1) ^ 2) :
    False := by
  -- the cubic is increasing; its root lies in `(3/20, 4/25)`
  have hlo : 3 / 20 < q := by
    by_contra! h
    have hF : 0 < 126 * (q ^ 2 + q * (3 / 20) + (3 / 20) ^ 2) - 138 * (q + 3 / 20) + 51 := by
      nlinarith [sq_nonneg (q - 397 / 840)]
    nlinarith [mul_nonneg (sub_nonneg.2 h) hF.le]
  have hhi : q < 4 / 25 := by
    by_contra! h
    have hF : 0 < 126 * (q ^ 2 + q * (4 / 25) + (4 / 25) ^ 2) - 138 * (q + 4 / 25) + 51 := by
      nlinarith [sq_nonneg (q - 491 / 1050)]
    nlinarith [mul_nonneg (sub_nonneg.2 h) hF.le]
  -- bounds on `[3/20, 4/25]`
  set N := 21 * q ^ 2 - 6 * q + 1 with hN
  set E := 10 * q ^ 2 - 5 * q + 1 with hE
  set D := 168 * q ^ 2 - 49 * q + 3 with hD
  have h9 : 7 / 20 ≤ 9 * q - 1 := by linarith
  have hNlo : 229 / 400 ≤ N := by nlinarith [mul_pos (sub_pos.2 hlo) (sub_pos.2 hlo)]
  have hEhi : E ≤ 19 / 40 := by nlinarith [mul_pos (sub_pos.2 hlo) (sub_pos.2 hhi)]
  have hE0 : 0 ≤ E := by nlinarith [sq_nonneg (q - 1 / 4)]
  have hDlo : -(57 / 100) ≤ D := by nlinarith [mul_pos (sub_pos.2 hlo) (sub_pos.2 hlo)]
  have hDhi : D < 0 := by nlinarith [mul_pos (sub_pos.2 hlo) (sub_pos.2 hhi)]
  -- eq:disc with `s² ≥ 0`, times `-D > 0`
  have h1 : -100 * r * N ^ 2 ≤ 49 * E ^ 2 := by nlinarith [mul_nonneg (sq_nonneg S) (sq_nonneg N)]
  have h2 : 100 * (D * r) * N ^ 2 ≤ 49 * (-D) * E ^ 2 := by
    nlinarith [mul_le_mul_of_nonneg_left h1 (neg_nonneg.2 hDhi.le)]
  rw [hDr] at h2
  have hN2 : (229 / 400 : ℝ) ^ 2 ≤ N ^ 2 := by nlinarith
  have hE2 : E ^ 2 ≤ (19 / 40 : ℝ) ^ 2 := by nlinarith
  have h3 := mul_le_mul h9 hN2 (by norm_num) (by linarith)
  have h4 := mul_le_mul (show -D ≤ 57 / 100 by linarith) hE2 (sq_nonneg E) (by norm_num)
  nlinarith

/-- TeX 1062–1066 in the TeX's variables `m = ξ'`, `s = S`, `r`, with eq:disc as `hd`. -/
theorem tenX_core (m S r : ℝ)
    (T1 : 35 * m ^ 3 * r + (14 * m ^ 2 - 1) * S + 7 * m ^ 3 + 2 * m = 0)
    (T2 : (42 * m ^ 2 - 3) * r + (21 * m ^ 3 + 6 * m) * S + 18 * m ^ 2 - 1 = 0)
    (T3 : (21 * m ^ 3 + 6 * m) * r + (18 * m ^ 2 - 1) * S + 9 * m ^ 3 + 4 * m = 0)
    (hd : 25 * (S ^ 2 - 4 * r) * (21 * (m ^ 2) ^ 2 - 6 * m ^ 2 + 1) ^ 2 =
      49 * (10 * (m ^ 2) ^ 2 - 5 * m ^ 2 + 1) ^ 2) :
    False := by
  by_cases hm : m = 0
  · subst hm
    have hS : S = 0 := by linear_combination -T1
    have hr : r = -1 / 3 := by linear_combination (-1 / 3) * T2
    rw [hS, hr] at hd
    norm_num at hd
  · have h2 : 2 * m * ((168 * (m ^ 2) ^ 2 - 49 * m ^ 2 + 3) * r - (9 * m ^ 2 - 1)) = 0 := by
      linear_combination (18 * m ^ 2 - 1) * T1 - (14 * m ^ 2 - 1) * T3
    have hDr : (168 * (m ^ 2) ^ 2 - 49 * m ^ 2 + 3) * r = 9 * m ^ 2 - 1 := by
      have := (mul_eq_zero.1 h2).resolve_left (mul_ne_zero two_ne_zero hm)
      linear_combination this
    have h3 : m ^ 3 * (126 * (m ^ 2) ^ 3 - 138 * (m ^ 2) ^ 2 + 51 * m ^ 2 - 5) = 0 := by
      linear_combination (-3 * (147 * m ^ 6 - 168 * m ^ 4 + 44 * m ^ 2 - 1) / 28) * T1 +
        (-m * (168 * m ^ 4 - 49 * m ^ 2 + 3) / 14) * T2 +
        (3 * (245 * m ^ 6 - 126 * m ^ 4 + 28 * m ^ 2 - 1) / 28) * T3
    have hcub := (mul_eq_zero.1 h3).resolve_left (pow_ne_zero 3 hm)
    generalize m ^ 2 = q at hDr hcub hd
    exact tenX_final q r S hDr hcub hd

/-- **Step 6 of `thm:ten`** (TeX 1052–1066): eq:quintics and eq:ba are contradictory when
`ξ = 1 + ξ'`. -/
theorem ten_exceptional : TenExceptionalStatement := by
  intro α β m ho hba
  rw [tenM, tenX_quintic_expand, alg_orthTo_iff] at ho
  have h0 := ho 0 (by norm_num)
  have h1 := ho 1 (by norm_num)
  have h2 := ho 2 (by norm_num)
  simp only [mul_add, add_mul, map_add, tenX_ang_wt] at h0 h1 h2
  push_cast at h0 h1 h2
  rw [tenN_exc, tenE_exc] at hba
  -- the TeX's variables: `S = (2α - 1) + (2β - 1)`, `r = (2α - 1)(2β - 1)` (TeX 1052)
  apply tenX_core m (2 * α + 2 * β - 2) ((2 * α - 1) * (2 * β - 1))
  · linear_combination (-1680) * h0
  · linear_combination (-5040) * h0 + 10080 * h1
  · linear_combination (-5040) * h0 + 20160 * h1 - 20160 * h2
  · linear_combination 6300 * (10 * (β - α) * (21 * (m ^ 2) ^ 2 - 6 * m ^ 2 + 1) +
      7 * (10 * (m ^ 2) ^ 2 - 5 * m ^ 2 + 1)) * hba

end RKShort
