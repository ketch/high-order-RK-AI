import RKBound.P2.ThmA.Bridge
import RKBound.P2.ThmA.GeoElim

/-!
# Thm A Step 5: the geometric family (blueprint part e, E2, nodes G1–G11)

h = t(t − x)(2t − x), ψ normalized by ⟨t^j ψ⟩ = n!·x^(j−1) (j = 1..4). All polynomials are the
integer arrays of `GeoInput.lean` (n, x, y); their meaning is listed there and checked in
`scripts/p2stub_e_check.py` (0 failures). The lemmas below are the bridges from the `LmomA`
hypotheses of `SystemA` to those arrays (proofs: `Br.catMom_clear`, expansion, `linear_combination`,
then `simp [eval2, eval1, …]` on the array side), plus small certificates:

* G1 `psi_eq`: 144·a_i = n!·psiN_i (4×4 Hankel solve, λ_ij of degree ≤ 3, `p2e_bridge.log`).
* G5 `Q1_zero`, G6 `Gy_zero`: from the three (R1) equations (kernel vector, `p2e_bridge.py` item 2).
* G7 `Py_zero`: the overlap with a_i = (n!/144)·psiN_i.
* G2 `R2_rel`/`R3_rel`: (n+j)!·G_j = (1−y)U_j − U_{j+1}, cleared.
* G2′ (U_j ≠ 0) is **not needed**: with y·U0 = U0 − U1, U0³ψ(y) = Σ a_i (U0 − U1)^i U0^(3−i)
  holds without dividing by U0, so `R2_Vpsi` needs no U0 ≠ 0, and the eliminations of
  `GeoElim.lean` exclude every common zero of Th and Vpsi (including U0 = U1 = 0).
* G3 `R2_Th`, `R2_Vpsi` (and R3): U0U2 − U1² = 2(n+2)(n+7)·Th (resp. 2(n+3)(n+8)·Th) and
  U0³·ψ(1 − U1/U0) = (n!/144)·8(n+2)(n+4)(n+5)(n+6)(n+7)³·Vpsi
  (resp. 8(n+3)(n+4)(n+5)(n+7)(n+8)³) after y·U0 = U0 − U1.
* The eliminations are in `GeoElim.lean`. Row (R4) no longer exists (interface fix 19).

Helper names in this file: prefix `geo_`.
-/

open Polynomial

noncomputable section

namespace RK.ThmA.Geo

open RK.ThmA RK.Cert RK.ThmA.GeoIn RK.ThmA.GeoEl

variable {K : Type*} [Field K] [CharZero K]

/-! ### Helper lemmas (prefix `peG_`) -/

omit [CharZero K] in
theorem peG_cancel {a b : K} (ha : a ≠ 0) (h : a * b = 0) : b = 0 :=
  (mul_eq_zero.mp h).resolve_left ha

theorem peG_ne_of_cast (c : K) (m : ℕ) (hm : m ≠ 0) (h : (m : K) = c) : c ≠ 0 :=
  h ▸ Nat.cast_ne_zero.mpr hm

omit [CharZero K] in
/-- Cramer: if `M v = E` with `M = [B_(i+j)]` and `v = (y c8, -(y + c8), 1)`, then `det M` is a
combination of the `E_i`; here all `E_i = 0`. -/
theorem peG_cramer (B0 B1 B2 B3 B4 y c8 : K)
    (h0 : B2 - (y + c8) * B1 + y * c8 * B0 = 0) (h1 : B3 - (y + c8) * B2 + y * c8 * B1 = 0)
    (h2 : B4 - (y + c8) * B3 + y * c8 * B2 = 0) :
    B0 * (B2 * B4 - B3 ^ 2) - B1 * (B1 * B4 - B2 * B3) + B2 * (B1 * B3 - B2 ^ 2) = 0 := by
  linear_combination (B1 * B3 - B2 ^ 2) * h0 - (B0 * B3 - B1 * B2) * h1 + (B0 * B2 - B1 ^ 2) * h2

omit [CharZero K] in
/-- Γ = I_0 I_2 − I_1² with I_i = B_(i+1) − y B_i is `I_0 E_1 − I_1 E_0`. -/
theorem peG_gamma (B0 B1 B2 B3 y c8 : K)
    (h0 : B2 - (y + c8) * B1 + y * c8 * B0 = 0) (h1 : B3 - (y + c8) * B2 + y * c8 * B1 = 0) :
    (B1 - y * B0) * (B3 - y * B2) - (B2 - y * B1) ^ 2 = 0 := by
  linear_combination (B1 - y * B0) * h1 - (B2 - y * B1) * h0

omit [CharZero K] in
/-- Moments of `t^i (t − c8)(t − y) h` (geometric h). -/
theorem peG_LR1 (N i : ℕ) (x y c8 : K) :
    LmomA N (X ^ i * (X - C c8) * ((X - C y) * hFam x .geo)) =
      2 * catMom N (i + 5) + (-2 * c8 - 3 * x - 2 * y) * catMom N (i + 4) +
        (3 * c8 * x + 2 * c8 * y + x ^ 2 + 3 * x * y) * catMom N (i + 3) +
        (-(c8 * x ^ 2 + 3 * c8 * x * y + x ^ 2 * y)) * catMom N (i + 2) +
        (c8 * x ^ 2 * y) * catMom N (i + 1) := by
  have e : (X ^ i * (X - C c8) * ((X - C y) * hFam x .geo) : K[X]) =
      C 2 * X ^ (i + 5) + C (-2 * c8 - 3 * x - 2 * y) * X ^ (i + 4) +
        C (3 * c8 * x + 2 * c8 * y + x ^ 2 + 3 * x * y) * X ^ (i + 3) +
        C (-(c8 * x ^ 2 + 3 * c8 * x * y + x ^ 2 * y)) * X ^ (i + 2) +
        C (c8 * x ^ 2 * y) * X ^ (i + 1) := by
    simp only [hFam, map_add, map_sub, map_mul, map_neg, map_pow, map_ofNat]
    ring
  rw [e]
  simp only [map_add (LmomA N), LmomA_C_mul_X_pow]

omit [CharZero K] in
/-- Moments of `(t − y) h` (geometric h). -/
theorem peG_Lg (N : ℕ) (x y : K) :
    LmomA N ((X - C y) * hFam x .geo) =
      2 * catMom N 4 + (-3 * x - 2 * y) * catMom N 3 + (x ^ 2 + 3 * x * y) * catMom N 2 +
        (-(x ^ 2 * y)) * catMom N 1 := by
  have e : ((X - C y) * hFam x .geo : K[X]) =
      C 2 * X ^ 4 + C (-3 * x - 2 * y) * X ^ 3 + C (x ^ 2 + 3 * x * y) * X ^ 2 +
        C (-(x ^ 2 * y)) * X ^ 1 := by
    simp only [hFam, map_add, map_sub, map_mul, map_neg, map_pow, map_ofNat]
    ring
  rw [e]
  simp only [map_add (LmomA N), LmomA_C_mul_X_pow]

omit [CharZero K] in
/-- Moments of `q_y · J²h` (geometric h). -/
theorem peG_Lov (N : ℕ) (x y a1 a2 a3 : K) :
    LmomA N (qdivA a1 a2 a3 y * hJ2Fam x .geo) =
      (a3 / 10) * catMom N 7 + (a2 / 10 - a3 * x / 4 + a3 * y / 10) * catMom N 6 +
        (a1 / 10 - a2 * x / 4 + a2 * y / 10 + a3 * x ^ 2 / 6 - a3 * x * y / 4 + a3 * y ^ 2 / 10) *
          catMom N 5 +
        (-(a1 * x / 4) + a2 * x ^ 2 / 6 - a2 * x * y / 4 + a3 * x ^ 2 * y / 6 - a3 * x * y ^ 2 / 4) *
          catMom N 4 +
        (a1 * x ^ 2 / 6 + a2 * x ^ 2 * y / 6 + a3 * x ^ 2 * y ^ 2 / 6) * catMom N 3 := by
  have e : (qdivA a1 a2 a3 y * hJ2Fam x .geo : K[X]) =
      C (a3 / 10) * X ^ 7 + C (a2 / 10 - a3 * x / 4 + a3 * y / 10) * X ^ 6 +
        C (a1 / 10 - a2 * x / 4 + a2 * y / 10 + a3 * x ^ 2 / 6 - a3 * x * y / 4 + a3 * y ^ 2 / 10) *
          X ^ 5 +
        C (-(a1 * x / 4) + a2 * x ^ 2 / 6 - a2 * x * y / 4 + a3 * x ^ 2 * y / 6 - a3 * x * y ^ 2 / 4) *
          X ^ 4 +
        C (a1 * x ^ 2 / 6 + a2 * x ^ 2 * y / 6 + a3 * x ^ 2 * y ^ 2 / 6) * X ^ 3 := by
    simp only [qdivA, hJ2Fam, div_eq_mul_inv, one_mul, map_add, map_sub, map_mul, map_neg,
      map_pow]
    ring
  rw [e]
  simp only [map_add (LmomA N), LmomA_C_mul_X_pow]

/-- The conclusion of G1: ψ = (n!/144)·psiN, coefficientwise. -/
def PsiGeo (n : ℕ) (x a0 a1 a2 a3 : K) : Prop :=
  144 * a0 = (n.factorial : K) * eval2 (n : K) x psiN0 ∧
  144 * a1 = (n.factorial : K) * eval2 (n : K) x psiN1 ∧
  144 * a2 = (n.factorial : K) * eval2 (n : K) x psiN2 ∧
  144 * a3 = (n.factorial : K) * eval2 (n : K) x psiN3

/-- G1: the normalization of the geometric family determines ψ. -/
theorem psi_eq (n : ℕ) (x a0 a1 a2 a3 : K) (hM : MomNorm n (psiA a0 a1 a2 a3) x .geo) :
    PsiGeo n x a0 a1 a2 a3 := by
  simp only [MomNorm] at hM
  have hj1 := hM 1 (by norm_num) (by norm_num)
  have hj2 := hM 2 (by norm_num) (by norm_num)
  have hj3 := hM 3 (by norm_num) (by norm_num)
  have hj4 := hM 4 (by norm_num) (by norm_num)
  rw [Br.LmomA_X_pow_mul_psiA] at hj1 hj2 hj3 hj4
  simp only [Nat.reduceAdd, Nat.reduceSub, pow_zero, pow_one] at hj1 hj2 hj3 hj4
  have hc1 := Br.catMom_clear (K := K) (n) 1 7 (by norm_num)
  have hc2 := Br.catMom_clear (K := K) (n) 2 7 (by norm_num)
  have hc3 := Br.catMom_clear (K := K) (n) 3 7 (by norm_num)
  have hc4 := Br.catMom_clear (K := K) (n) 4 7 (by norm_num)
  have hc5 := Br.catMom_clear (K := K) (n) 5 7 (by norm_num)
  have hc6 := Br.catMom_clear (K := K) (n) 6 7 (by norm_num)
  have hc7 := Br.catMom_clear (K := K) (n) 7 7 (by norm_num)
  simp only [Finset.prod_Ico_eq_prod_range, Finset.prod_range_succ, Finset.prod_range_zero,
    Nat.factorial, Nat.succ_eq_add_one] at hc1 hc2 hc3 hc4 hc5 hc6 hc7
  norm_num at hc1 hc2 hc3 hc4 hc5 hc6 hc7
  refine ⟨?_, ?_, ?_, ?_⟩
  · have key : ((1 + (n:K))*(2 + (n:K))*(3 + (n:K))*(6 + (n:K))*(7 + (n:K))*(8 + (n:K))) * (144 * a0 - (n.factorial : K) * eval2 (n : K) x psiN0) = 0 := by
      simp only [psiN0, eval2_cons, eval2_nil, eval1_cons, eval1_nil]
      push_cast
      linear_combination (1440) * (((n.factorial:K)*(1 + (n:K))*(2 + (n:K))*(3 + (n:K))*(4 + (n:K))*(5 + (n:K))*(6 + (n:K))*(7 + (n:K))*(8 + (n:K))) * hj1) + -(1440) * a0 * hc1 + -(1440) * a1 * hc2 + -(1440) * a2 * hc3 + -(1440) * a3 * hc4 + (-1440*(6 + (n:K))) * (((n.factorial:K)*(1 + (n:K))*(2 + (n:K))*(3 + (n:K))*(4 + (n:K))*(5 + (n:K))*(6 + (n:K))*(7 + (n:K))*(8 + (n:K))) * hj2) + -(-1440*(6 + (n:K))) * a0 * hc2 + -(-1440*(6 + (n:K))) * a1 * hc3 + -(-1440*(6 + (n:K))) * a2 * hc4 + -(-1440*(6 + (n:K))) * a3 * hc5 + (360*(6 + (n:K))*(7 + (n:K))) * (((n.factorial:K)*(1 + (n:K))*(2 + (n:K))*(3 + (n:K))*(4 + (n:K))*(5 + (n:K))*(6 + (n:K))*(7 + (n:K))*(8 + (n:K))) * hj3) + -(360*(6 + (n:K))*(7 + (n:K))) * a0 * hc3 + -(360*(6 + (n:K))*(7 + (n:K))) * a1 * hc4 + -(360*(6 + (n:K))*(7 + (n:K))) * a2 * hc5 + -(360*(6 + (n:K))*(7 + (n:K))) * a3 * hc6 + (-24*(6 + (n:K))*(7 + (n:K))*(8 + (n:K))) * (((n.factorial:K)*(1 + (n:K))*(2 + (n:K))*(3 + (n:K))*(4 + (n:K))*(5 + (n:K))*(6 + (n:K))*(7 + (n:K))*(8 + (n:K))) * hj4) + -(-24*(6 + (n:K))*(7 + (n:K))*(8 + (n:K))) * a0 * hc4 + -(-24*(6 + (n:K))*(7 + (n:K))*(8 + (n:K))) * a1 * hc5 + -(-24*(6 + (n:K))*(7 + (n:K))*(8 + (n:K))) * a2 * hc6 + -(-24*(6 + (n:K))*(7 + (n:K))*(8 + (n:K))) * a3 * hc7
    exact sub_eq_zero.mp (peG_cancel (peG_ne_of_cast _ ((1 + n)*(2 + n)*(3 + n)*(6 + n)*(7 + n)*(8 + n)) (by positivity) (by push_cast; ring)) key)
  · have key : ((1 + (n:K))*(2 + (n:K))*(3 + (n:K))*(7 + (n:K))*(8 + (n:K))) * (144 * a1 - (n.factorial : K) * eval2 (n : K) x psiN1) = 0 := by
      simp only [psiN1, eval2_cons, eval2_nil, eval1_cons, eval1_nil]
      push_cast
      linear_combination (-1440) * (((n.factorial:K)*(1 + (n:K))*(2 + (n:K))*(3 + (n:K))*(4 + (n:K))*(5 + (n:K))*(6 + (n:K))*(7 + (n:K))*(8 + (n:K))) * hj1) + -(-1440) * a0 * hc1 + -(-1440) * a1 * hc2 + -(-1440) * a2 * hc3 + -(-1440) * a3 * hc4 + (360*(27 + 5*(n:K))) * (((n.factorial:K)*(1 + (n:K))*(2 + (n:K))*(3 + (n:K))*(4 + (n:K))*(5 + (n:K))*(6 + (n:K))*(7 + (n:K))*(8 + (n:K))) * hj2) + -(360*(27 + 5*(n:K))) * a0 * hc2 + -(360*(27 + 5*(n:K))) * a1 * hc3 + -(360*(27 + 5*(n:K))) * a2 * hc4 + -(360*(27 + 5*(n:K))) * a3 * hc5 + (-72*(7 + (n:K))*(36 + 7*(n:K))) * (((n.factorial:K)*(1 + (n:K))*(2 + (n:K))*(3 + (n:K))*(4 + (n:K))*(5 + (n:K))*(6 + (n:K))*(7 + (n:K))*(8 + (n:K))) * hj3) + -(-72*(7 + (n:K))*(36 + 7*(n:K))) * a0 * hc3 + -(-72*(7 + (n:K))*(36 + 7*(n:K))) * a1 * hc4 + -(-72*(7 + (n:K))*(36 + 7*(n:K))) * a2 * hc5 + -(-72*(7 + (n:K))*(36 + 7*(n:K))) * a3 * hc6 + (36*(5 + (n:K))*(7 + (n:K))*(8 + (n:K))) * (((n.factorial:K)*(1 + (n:K))*(2 + (n:K))*(3 + (n:K))*(4 + (n:K))*(5 + (n:K))*(6 + (n:K))*(7 + (n:K))*(8 + (n:K))) * hj4) + -(36*(5 + (n:K))*(7 + (n:K))*(8 + (n:K))) * a0 * hc4 + -(36*(5 + (n:K))*(7 + (n:K))*(8 + (n:K))) * a1 * hc5 + -(36*(5 + (n:K))*(7 + (n:K))*(8 + (n:K))) * a2 * hc6 + -(36*(5 + (n:K))*(7 + (n:K))*(8 + (n:K))) * a3 * hc7
    exact sub_eq_zero.mp (peG_cancel (peG_ne_of_cast _ ((1 + n)*(2 + n)*(3 + n)*(7 + n)*(8 + n)) (by positivity) (by push_cast; ring)) key)
  · have key : ((1 + (n:K))*(2 + (n:K))*(3 + (n:K))*(8 + (n:K))) * (144 * a2 - (n.factorial : K) * eval2 (n : K) x psiN2) = 0 := by
      simp only [psiN2, eval2_cons, eval2_nil, eval1_cons, eval1_nil]
      push_cast
      linear_combination (360) * (((n.factorial:K)*(1 + (n:K))*(2 + (n:K))*(3 + (n:K))*(4 + (n:K))*(5 + (n:K))*(6 + (n:K))*(7 + (n:K))*(8 + (n:K))) * hj1) + -(360) * a0 * hc1 + -(360) * a1 * hc2 + -(360) * a2 * hc3 + -(360) * a3 * hc4 + (-72*(36 + 7*(n:K))) * (((n.factorial:K)*(1 + (n:K))*(2 + (n:K))*(3 + (n:K))*(4 + (n:K))*(5 + (n:K))*(6 + (n:K))*(7 + (n:K))*(8 + (n:K))) * hj2) + -(-72*(36 + 7*(n:K))) * a0 * hc2 + -(-72*(36 + 7*(n:K))) * a1 * hc3 + -(-72*(36 + 7*(n:K))) * a2 * hc4 + -(-72*(36 + 7*(n:K))) * a3 * hc5 + (12*(5 + (n:K))*(84 + 13*(n:K))) * (((n.factorial:K)*(1 + (n:K))*(2 + (n:K))*(3 + (n:K))*(4 + (n:K))*(5 + (n:K))*(6 + (n:K))*(7 + (n:K))*(8 + (n:K))) * hj3) + -(12*(5 + (n:K))*(84 + 13*(n:K))) * a0 * hc3 + -(12*(5 + (n:K))*(84 + 13*(n:K))) * a1 * hc4 + -(12*(5 + (n:K))*(84 + 13*(n:K))) * a2 * hc5 + -(12*(5 + (n:K))*(84 + 13*(n:K))) * a3 * hc6 + (-12*(5 + (n:K))*(6 + (n:K))*(8 + (n:K))) * (((n.factorial:K)*(1 + (n:K))*(2 + (n:K))*(3 + (n:K))*(4 + (n:K))*(5 + (n:K))*(6 + (n:K))*(7 + (n:K))*(8 + (n:K))) * hj4) + -(-12*(5 + (n:K))*(6 + (n:K))*(8 + (n:K))) * a0 * hc4 + -(-12*(5 + (n:K))*(6 + (n:K))*(8 + (n:K))) * a1 * hc5 + -(-12*(5 + (n:K))*(6 + (n:K))*(8 + (n:K))) * a2 * hc6 + -(-12*(5 + (n:K))*(6 + (n:K))*(8 + (n:K))) * a3 * hc7
    exact sub_eq_zero.mp (peG_cancel (peG_ne_of_cast _ ((1 + n)*(2 + n)*(3 + n)*(8 + n)) (by positivity) (by push_cast; ring)) key)
  · have key : ((1 + (n:K))*(2 + (n:K))*(3 + (n:K))) * (144 * a3 - (n.factorial : K) * eval2 (n : K) x psiN3) = 0 := by
      simp only [psiN3, eval2_cons, eval2_nil, eval1_cons, eval1_nil]
      push_cast
      linear_combination (-24) * (((n.factorial:K)*(1 + (n:K))*(2 + (n:K))*(3 + (n:K))*(4 + (n:K))*(5 + (n:K))*(6 + (n:K))*(7 + (n:K))*(8 + (n:K))) * hj1) + -(-24) * a0 * hc1 + -(-24) * a1 * hc2 + -(-24) * a2 * hc3 + -(-24) * a3 * hc4 + (36*(5 + (n:K))) * (((n.factorial:K)*(1 + (n:K))*(2 + (n:K))*(3 + (n:K))*(4 + (n:K))*(5 + (n:K))*(6 + (n:K))*(7 + (n:K))*(8 + (n:K))) * hj2) + -(36*(5 + (n:K))) * a0 * hc2 + -(36*(5 + (n:K))) * a1 * hc3 + -(36*(5 + (n:K))) * a2 * hc4 + -(36*(5 + (n:K))) * a3 * hc5 + (-12*(5 + (n:K))*(6 + (n:K))) * (((n.factorial:K)*(1 + (n:K))*(2 + (n:K))*(3 + (n:K))*(4 + (n:K))*(5 + (n:K))*(6 + (n:K))*(7 + (n:K))*(8 + (n:K))) * hj3) + -(-12*(5 + (n:K))*(6 + (n:K))) * a0 * hc3 + -(-12*(5 + (n:K))*(6 + (n:K))) * a1 * hc4 + -(-12*(5 + (n:K))*(6 + (n:K))) * a2 * hc5 + -(-12*(5 + (n:K))*(6 + (n:K))) * a3 * hc6 + ((5 + (n:K))*(6 + (n:K))*(7 + (n:K))) * (((n.factorial:K)*(1 + (n:K))*(2 + (n:K))*(3 + (n:K))*(4 + (n:K))*(5 + (n:K))*(6 + (n:K))*(7 + (n:K))*(8 + (n:K))) * hj4) + -((5 + (n:K))*(6 + (n:K))*(7 + (n:K))) * a0 * hc4 + -((5 + (n:K))*(6 + (n:K))*(7 + (n:K))) * a1 * hc5 + -((5 + (n:K))*(6 + (n:K))*(7 + (n:K))) * a2 * hc6 + -((5 + (n:K))*(6 + (n:K))*(7 + (n:K))) * a3 * hc7
    exact sub_eq_zero.mp (peG_cancel (peG_ne_of_cast _ ((1 + n)*(2 + n)*(3 + n)) (by positivity) (by push_cast; ring)) key)

/-- G7: the overlap condition (proof.tex Φ(x, y) = 0), cleared: Py(n, x, y) = 0. -/
theorem Py_zero (n : ℕ) (x y a0 a1 a2 a3 : K) (hpsi : PsiGeo n x a0 a1 a2 a3)
    (hov : LmomA n (qdivA a1 a2 a3 y * hJ2Fam x .geo) = 0) : eval3 (n : K) x y Pya = 0 := by
  obtain ⟨_, hpsi1, hpsi2, hpsi3⟩ := hpsi
  rw [peG_Lov] at hov
  have hc3 := Br.catMom_clear (K := K) (n) 3 7 (by norm_num)
  have hc4 := Br.catMom_clear (K := K) (n) 4 7 (by norm_num)
  have hc5 := Br.catMom_clear (K := K) (n) 5 7 (by norm_num)
  have hc6 := Br.catMom_clear (K := K) (n) 6 7 (by norm_num)
  have hc7 := Br.catMom_clear (K := K) (n) 7 7 (by norm_num)
  simp only [Finset.prod_Ico_eq_prod_range, Finset.prod_range_succ, Finset.prod_range_zero,
    Nat.factorial, Nat.succ_eq_add_one] at hc3 hc4 hc5 hc6 hc7
  norm_num at hc3 hc4 hc5 hc6 hc7
  have key : ((n.factorial:K)*(4 + (n:K))*(5 + (n:K))*(6 + (n:K))*(7 + (n:K))*(8 + (n:K))) * eval3 (n : K) x y Pya = 0 := by
    simp only [Pya, psiN1, psiN2, psiN3, eval3_cons, eval3_nil, eval2_cons, eval2_nil, eval1_cons, eval1_nil] at hpsi1 hpsi2 hpsi3 ⊢
    push_cast at hpsi1 hpsi2 hpsi3 ⊢
    linear_combination 144 * (((n.factorial:K)*(1 + (n:K))*(2 + (n:K))*(3 + (n:K))*(4 + (n:K))*(5 + (n:K))*(6 + (n:K))*(7 + (n:K))*(8 + (n:K))) * hov) + -(144 * (a3/10)) * hc7 + -(144 * (a2/10 - a3*x/4 + a3*y/10)) * hc6 + -(144 * (a1/10 - a2*x/4 + a3*x^2/6 + a2*y/10 + a3*y^2/10 - a3*x*y/4)) * hc5 + -(144 * (-a1*x/4 + a2*x^2/6 - a2*x*y/4 - a3*x*y^2/4 + a3*y*x^2/6)) * hc4 + -(144 * (a1*x^2/6 + a2*y*x^2/6 + a3*x^2*y^2/6)) * hc3 + -(672 - 2016*x + 12*(n:K)^2 + 180*(n:K) + 1680*x^2 + (n:K)^4*x^2 - 876*(n:K)*x - 126*x*(n:K)^2 - 6*x*(n:K)^3 + 26*(n:K)^3*x^2 + 251*(n:K)^2*x^2 + 1066*(n:K)*x^2) * hpsi1 + -(576 - 1680*x + 72*(n:K) + 672*y + 1344*x^2 - 2016*x*y - 450*(n:K)*x - 30*x*(n:K)^2 + 4*(n:K)^3*x^2 + 12*y*(n:K)^2 + 84*(n:K)^2*x^2 + 180*(n:K)*y + 584*(n:K)*x^2 + 1680*y*x^2 + y*(n:K)^4*x^2 - 876*(n:K)*x*y - 126*x*y*(n:K)^2 - 6*x*y*(n:K)^3 + 26*y*(n:K)^3*x^2 + 251*y*(n:K)^2*x^2 + 1066*(n:K)*y*x^2) * hpsi2 + -(504 - 1440*x + 576*y + 672*y^2 + 1120*x^2 - 2016*x*y^2 - 1680*x*y - 180*(n:K)*x + 12*(n:K)^2*y^2 + 20*(n:K)^2*x^2 + 72*(n:K)*y + 180*(n:K)*y^2 + 300*(n:K)*x^2 + 1344*y*x^2 + 1680*x^2*y^2 + (n:K)^4*x^2*y^2 - 876*(n:K)*x*y^2 - 450*(n:K)*x*y - 126*x*(n:K)^2*y^2 - 30*x*y*(n:K)^2 - 6*x*(n:K)^3*y^2 + 4*y*(n:K)^3*x^2 + 26*(n:K)^3*x^2*y^2 + 84*y*(n:K)^2*x^2 + 251*(n:K)^2*x^2*y^2 + 584*(n:K)*y*x^2 + 1066*(n:K)*x^2*y^2) * hpsi3
  exact peG_cancel (peG_ne_of_cast _ (n.factorial*(4 + n)*(5 + n)*(6 + n)*(7 + n)*(8 + n)) (by positivity) (by push_cast; ring)) key

/-- G5: the (R1) equations give Θ = 0, cleared: Q1(n, x) = 0. -/
theorem Q1_zero (n : ℕ) (x y c8 : K)
    (hR : ∀ i < 3, LmomA n (X ^ i * (X - C c8) * ((X - C y) * hFam x .geo)) = 0) :
    eval2 (n : K) x Q1a = 0 := by
  have hR0 := hR 0 (by norm_num)
  have hR1 := hR 1 (by norm_num)
  have hR2 := hR 2 (by norm_num)
  rw [peG_LR1] at hR0 hR1 hR2
  simp only [Nat.reduceAdd, zero_add] at hR0 hR1 hR2
  have hc1 := Br.catMom_clear (K := K) (n) 1 7 (by norm_num)
  have hc2 := Br.catMom_clear (K := K) (n) 2 7 (by norm_num)
  have hc3 := Br.catMom_clear (K := K) (n) 3 7 (by norm_num)
  have hc4 := Br.catMom_clear (K := K) (n) 4 7 (by norm_num)
  have hc5 := Br.catMom_clear (K := K) (n) 5 7 (by norm_num)
  have hc6 := Br.catMom_clear (K := K) (n) 6 7 (by norm_num)
  have hc7 := Br.catMom_clear (K := K) (n) 7 7 (by norm_num)
  simp only [Finset.prod_Ico_eq_prod_range, Finset.prod_range_succ, Finset.prod_range_zero,
    Nat.factorial, Nat.succ_eq_add_one] at hc1 hc2 hc3 hc4 hc5 hc6 hc7
  norm_num at hc1 hc2 hc3 hc4 hc5 hc6 hc7
  have hE0 : (2 * (120 * ((n:K) + 7) * ((n:K) + 8)) - 3 * x * (24 * ((n:K) + 6) * ((n:K) + 7) * ((n:K) + 8)) + x ^ 2 * (6 * ((n:K) + 5) * ((n:K) + 6) * ((n:K) + 7) * ((n:K) + 8))) - (y + c8) * (2 * (24 * ((n:K) + 6) * ((n:K) + 7) * ((n:K) + 8)) - 3 * x * (6 * ((n:K) + 5) * ((n:K) + 6) * ((n:K) + 7) * ((n:K) + 8)) + x ^ 2 * (2 * ((n:K) + 4) * ((n:K) + 5) * ((n:K) + 6) * ((n:K) + 7) * ((n:K) + 8))) + y * c8 * (2 * (6 * ((n:K) + 5) * ((n:K) + 6) * ((n:K) + 7) * ((n:K) + 8)) - 3 * x * (2 * ((n:K) + 4) * ((n:K) + 5) * ((n:K) + 6) * ((n:K) + 7) * ((n:K) + 8)) + x ^ 2 * (1 * ((n:K) + 3) * ((n:K) + 4) * ((n:K) + 5) * ((n:K) + 6) * ((n:K) + 7) * ((n:K) + 8))) = 0 := by
    linear_combination ((n.factorial:K)*(1 + (n:K))*(2 + (n:K))*(3 + (n:K))*(4 + (n:K))*(5 + (n:K))*(6 + (n:K))*(7 + (n:K))*(8 + (n:K))) * hR0 - (2) * hc5 - (-3*x - 2*c8 - 2*y) * hc4 - (x^2 + 2*c8*y + 3*c8*x + 3*x*y) * hc3 - (-c8*x^2 - y*x^2 - 3*c8*x*y) * hc2 - (c8*y*x^2) * hc1
  have hE1 : (2 * (720 * ((n:K) + 8)) - 3 * x * (120 * ((n:K) + 7) * ((n:K) + 8)) + x ^ 2 * (24 * ((n:K) + 6) * ((n:K) + 7) * ((n:K) + 8))) - (y + c8) * (2 * (120 * ((n:K) + 7) * ((n:K) + 8)) - 3 * x * (24 * ((n:K) + 6) * ((n:K) + 7) * ((n:K) + 8)) + x ^ 2 * (6 * ((n:K) + 5) * ((n:K) + 6) * ((n:K) + 7) * ((n:K) + 8))) + y * c8 * (2 * (24 * ((n:K) + 6) * ((n:K) + 7) * ((n:K) + 8)) - 3 * x * (6 * ((n:K) + 5) * ((n:K) + 6) * ((n:K) + 7) * ((n:K) + 8)) + x ^ 2 * (2 * ((n:K) + 4) * ((n:K) + 5) * ((n:K) + 6) * ((n:K) + 7) * ((n:K) + 8))) = 0 := by
    linear_combination ((n.factorial:K)*(1 + (n:K))*(2 + (n:K))*(3 + (n:K))*(4 + (n:K))*(5 + (n:K))*(6 + (n:K))*(7 + (n:K))*(8 + (n:K))) * hR1 - (2) * hc6 - (-3*x - 2*c8 - 2*y) * hc5 - (x^2 + 2*c8*y + 3*c8*x + 3*x*y) * hc4 - (-c8*x^2 - y*x^2 - 3*c8*x*y) * hc3 - (c8*y*x^2) * hc2
  have hE2 : (2 * (5040) - 3 * x * (720 * ((n:K) + 8)) + x ^ 2 * (120 * ((n:K) + 7) * ((n:K) + 8))) - (y + c8) * (2 * (720 * ((n:K) + 8)) - 3 * x * (120 * ((n:K) + 7) * ((n:K) + 8)) + x ^ 2 * (24 * ((n:K) + 6) * ((n:K) + 7) * ((n:K) + 8))) + y * c8 * (2 * (120 * ((n:K) + 7) * ((n:K) + 8)) - 3 * x * (24 * ((n:K) + 6) * ((n:K) + 7) * ((n:K) + 8)) + x ^ 2 * (6 * ((n:K) + 5) * ((n:K) + 6) * ((n:K) + 7) * ((n:K) + 8))) = 0 := by
    linear_combination ((n.factorial:K)*(1 + (n:K))*(2 + (n:K))*(3 + (n:K))*(4 + (n:K))*(5 + (n:K))*(6 + (n:K))*(7 + (n:K))*(8 + (n:K))) * hR2 - (2) * hc7 - (-3*x - 2*c8 - 2*y) * hc6 - (x^2 + 2*c8*y + 3*c8*x + 3*x*y) * hc5 - (-c8*x^2 - y*x^2 - 3*c8*x*y) * hc4 - (c8*y*x^2) * hc3
  have hd := peG_cramer _ _ _ _ _ y c8 hE0 hE1 hE2
  have key : (24*(1 + (n:K))^2*(8 + (n:K))^2*(2 + (n:K))*(7 + (n:K))) * eval2 (n : K) x Q1a = 0 := by
    simp only [Q1a, eval2_cons, eval2_nil, eval1_cons, eval1_nil]
    push_cast
    linear_combination hd
  exact peG_cancel (peG_ne_of_cast _ (24*(1 + n)^2*(8 + n)^2*(2 + n)*(7 + n)) (by positivity) (by push_cast; ring)) key

/-- G6: the (R1) equations give Γ = 0, cleared: Gy(n, x, y) = 0. -/
theorem Gy_zero (n : ℕ) (x y c8 : K)
    (hR : ∀ i < 3, LmomA n (X ^ i * (X - C c8) * ((X - C y) * hFam x .geo)) = 0) :
    eval3 (n : K) x y Gya = 0 := by
  have hR0 := hR 0 (by norm_num)
  have hR1 := hR 1 (by norm_num)
  rw [peG_LR1] at hR0 hR1
  simp only [Nat.reduceAdd, zero_add] at hR0 hR1
  have hc1 := Br.catMom_clear (K := K) (n) 1 7 (by norm_num)
  have hc2 := Br.catMom_clear (K := K) (n) 2 7 (by norm_num)
  have hc3 := Br.catMom_clear (K := K) (n) 3 7 (by norm_num)
  have hc4 := Br.catMom_clear (K := K) (n) 4 7 (by norm_num)
  have hc5 := Br.catMom_clear (K := K) (n) 5 7 (by norm_num)
  have hc6 := Br.catMom_clear (K := K) (n) 6 7 (by norm_num)
  simp only [Finset.prod_Ico_eq_prod_range, Finset.prod_range_succ, Finset.prod_range_zero,
    Nat.factorial, Nat.succ_eq_add_one] at hc1 hc2 hc3 hc4 hc5 hc6
  norm_num at hc1 hc2 hc3 hc4 hc5 hc6
  have hE0 : (2 * (120 * ((n:K) + 7) * ((n:K) + 8)) - 3 * x * (24 * ((n:K) + 6) * ((n:K) + 7) * ((n:K) + 8)) + x ^ 2 * (6 * ((n:K) + 5) * ((n:K) + 6) * ((n:K) + 7) * ((n:K) + 8))) - (y + c8) * (2 * (24 * ((n:K) + 6) * ((n:K) + 7) * ((n:K) + 8)) - 3 * x * (6 * ((n:K) + 5) * ((n:K) + 6) * ((n:K) + 7) * ((n:K) + 8)) + x ^ 2 * (2 * ((n:K) + 4) * ((n:K) + 5) * ((n:K) + 6) * ((n:K) + 7) * ((n:K) + 8))) + y * c8 * (2 * (6 * ((n:K) + 5) * ((n:K) + 6) * ((n:K) + 7) * ((n:K) + 8)) - 3 * x * (2 * ((n:K) + 4) * ((n:K) + 5) * ((n:K) + 6) * ((n:K) + 7) * ((n:K) + 8)) + x ^ 2 * (1 * ((n:K) + 3) * ((n:K) + 4) * ((n:K) + 5) * ((n:K) + 6) * ((n:K) + 7) * ((n:K) + 8))) = 0 := by
    linear_combination ((n.factorial:K)*(1 + (n:K))*(2 + (n:K))*(3 + (n:K))*(4 + (n:K))*(5 + (n:K))*(6 + (n:K))*(7 + (n:K))*(8 + (n:K))) * hR0 - (2) * hc5 - (-3*x - 2*c8 - 2*y) * hc4 - (x^2 + 2*c8*y + 3*c8*x + 3*x*y) * hc3 - (-c8*x^2 - y*x^2 - 3*c8*x*y) * hc2 - (c8*y*x^2) * hc1
  have hE1 : (2 * (720 * ((n:K) + 8)) - 3 * x * (120 * ((n:K) + 7) * ((n:K) + 8)) + x ^ 2 * (24 * ((n:K) + 6) * ((n:K) + 7) * ((n:K) + 8))) - (y + c8) * (2 * (120 * ((n:K) + 7) * ((n:K) + 8)) - 3 * x * (24 * ((n:K) + 6) * ((n:K) + 7) * ((n:K) + 8)) + x ^ 2 * (6 * ((n:K) + 5) * ((n:K) + 6) * ((n:K) + 7) * ((n:K) + 8))) + y * c8 * (2 * (24 * ((n:K) + 6) * ((n:K) + 7) * ((n:K) + 8)) - 3 * x * (6 * ((n:K) + 5) * ((n:K) + 6) * ((n:K) + 7) * ((n:K) + 8)) + x ^ 2 * (2 * ((n:K) + 4) * ((n:K) + 5) * ((n:K) + 6) * ((n:K) + 7) * ((n:K) + 8))) = 0 := by
    linear_combination ((n.factorial:K)*(1 + (n:K))*(2 + (n:K))*(3 + (n:K))*(4 + (n:K))*(5 + (n:K))*(6 + (n:K))*(7 + (n:K))*(8 + (n:K))) * hR1 - (2) * hc6 - (-3*x - 2*c8 - 2*y) * hc5 - (x^2 + 2*c8*y + 3*c8*x + 3*x*y) * hc4 - (-c8*x^2 - y*x^2 - 3*c8*x*y) * hc3 - (c8*y*x^2) * hc2
  have hd := peG_gamma _ _ _ _ y c8 hE0 hE1
  have key : (2*(8 + (n:K))^2*(1 + (n:K))*(7 + (n:K))) * eval3 (n : K) x y Gya = 0 := by
    simp only [Gya, eval3_cons, eval3_nil, eval2_cons, eval2_nil, eval1_cons, eval1_nil]
    push_cast
    linear_combination hd
  exact peG_cancel (peG_ne_of_cast _ (2*(8 + n)^2*(1 + n)*(7 + n)) (by positivity) (by push_cast; ring)) key

/-- G2 (R2): G1 = G2 = 0 give (1−y)U_1 = U_2 and (1−y)U_2 = U_3 (cleared). -/
theorem R2_rel (n : ℕ) (x y : K) (h1 : LmomA (n + 1) ((X - C y) * hFam x .geo) = 0)
    (h2 : LmomA (n + 2) ((X - C y) * hFam x .geo) = 0) :
    (1 - y) * eval2 (n : K) x R2U0 = eval2 (n : K) x R2U1 ∧
      (1 - y) * eval2 (n : K) x R2U1 = eval2 (n : K) x R2U2 := by
  rw [peG_Lg] at h1 h2
  constructor
  · have hc1 := Br.catMom_clear (K := K) (n + 1) 1 4 (by norm_num)
    have hc2 := Br.catMom_clear (K := K) (n + 1) 2 4 (by norm_num)
    have hc3 := Br.catMom_clear (K := K) (n + 1) 3 4 (by norm_num)
    have hc4 := Br.catMom_clear (K := K) (n + 1) 4 4 (by norm_num)
    simp only [Finset.prod_Ico_eq_prod_range, Finset.prod_range_succ, Finset.prod_range_zero,
      Nat.factorial, Nat.succ_eq_add_one] at hc1 hc2 hc3 hc4
    norm_num at hc1 hc2 hc3 hc4
    simp only [R2U0, R2U1, eval2_cons, eval2_nil, eval1_cons, eval1_nil]
    push_cast
    linear_combination (7 + (n:K)) * (((n.factorial:K)*(1 + (n:K))*(2 + (n:K))*(3 + (n:K))*(4 + (n:K))*(5 + (n:K))*(6 + (n:K))) * h1) + -(14 + 2*(n:K)) * hc4 + -(-21*x - 14*y - 3*(n:K)*x - 2*(n:K)*y) * hc3 + -(7*x^2 + (n:K)*x^2 + 21*x*y + 3*(n:K)*x*y) * hc2 + -(-7*y*x^2 - (n:K)*y*x^2) * hc1
  · have hc1 := Br.catMom_clear (K := K) (n + 2) 1 4 (by norm_num)
    have hc2 := Br.catMom_clear (K := K) (n + 2) 2 4 (by norm_num)
    have hc3 := Br.catMom_clear (K := K) (n + 2) 3 4 (by norm_num)
    have hc4 := Br.catMom_clear (K := K) (n + 2) 4 4 (by norm_num)
    simp only [Finset.prod_Ico_eq_prod_range, Finset.prod_range_succ, Finset.prod_range_zero,
      Nat.factorial, Nat.succ_eq_add_one] at hc1 hc2 hc3 hc4
    norm_num at hc1 hc2 hc3 hc4
    simp only [R2U1, R2U2, eval2_cons, eval2_nil, eval1_cons, eval1_nil]
    push_cast
    linear_combination (2 + (n:K)) * (((n.factorial:K)*(1 + (n:K))*(2 + (n:K))*(3 + (n:K))*(4 + (n:K))*(5 + (n:K))*(6 + (n:K))*(7 + (n:K))) * h2) + -(4 + 2*(n:K)) * hc4 + -(-6*x - 4*y - 3*(n:K)*x - 2*(n:K)*y) * hc3 + -(2*x^2 + (n:K)*x^2 + 6*x*y + 3*(n:K)*x*y) * hc2 + -(-2*y*x^2 - (n:K)*y*x^2) * hc1

/-- G2 (R3): G2 = G3 = 0 give (1−y)U_2 = U_3 and (1−y)U_3 = U_4 (cleared). -/
theorem R3_rel (n : ℕ) (x y : K) (h2 : LmomA (n + 2) ((X - C y) * hFam x .geo) = 0)
    (h3 : LmomA (n + 3) ((X - C y) * hFam x .geo) = 0) :
    (1 - y) * eval2 (n : K) x R3U0 = eval2 (n : K) x R3U1 ∧
      (1 - y) * eval2 (n : K) x R3U1 = eval2 (n : K) x R3U2 := by
  rw [peG_Lg] at h2 h3
  constructor
  · have hc1 := Br.catMom_clear (K := K) (n + 2) 1 4 (by norm_num)
    have hc2 := Br.catMom_clear (K := K) (n + 2) 2 4 (by norm_num)
    have hc3 := Br.catMom_clear (K := K) (n + 2) 3 4 (by norm_num)
    have hc4 := Br.catMom_clear (K := K) (n + 2) 4 4 (by norm_num)
    simp only [Finset.prod_Ico_eq_prod_range, Finset.prod_range_succ, Finset.prod_range_zero,
      Nat.factorial, Nat.succ_eq_add_one] at hc1 hc2 hc3 hc4
    norm_num at hc1 hc2 hc3 hc4
    simp only [R3U0, R3U1, eval2_cons, eval2_nil, eval1_cons, eval1_nil]
    push_cast
    linear_combination (8 + (n:K)) * (((n.factorial:K)*(1 + (n:K))*(2 + (n:K))*(3 + (n:K))*(4 + (n:K))*(5 + (n:K))*(6 + (n:K))*(7 + (n:K))) * h2) + -(16 + 2*(n:K)) * hc4 + -(-24*x - 16*y - 3*(n:K)*x - 2*(n:K)*y) * hc3 + -(8*x^2 + (n:K)*x^2 + 24*x*y + 3*(n:K)*x*y) * hc2 + -(-8*y*x^2 - (n:K)*y*x^2) * hc1
  · have hc1 := Br.catMom_clear (K := K) (n + 3) 1 4 (by norm_num)
    have hc2 := Br.catMom_clear (K := K) (n + 3) 2 4 (by norm_num)
    have hc3 := Br.catMom_clear (K := K) (n + 3) 3 4 (by norm_num)
    have hc4 := Br.catMom_clear (K := K) (n + 3) 4 4 (by norm_num)
    simp only [Finset.prod_Ico_eq_prod_range, Finset.prod_range_succ, Finset.prod_range_zero,
      Nat.factorial, Nat.succ_eq_add_one] at hc1 hc2 hc3 hc4
    norm_num at hc1 hc2 hc3 hc4
    simp only [R3U1, R3U2, eval2_cons, eval2_nil, eval1_cons, eval1_nil]
    push_cast
    linear_combination (3 + (n:K)) * (((n.factorial:K)*(1 + (n:K))*(2 + (n:K))*(3 + (n:K))*(4 + (n:K))*(5 + (n:K))*(6 + (n:K))*(7 + (n:K))*(8 + (n:K))) * h3) + -(6 + 2*(n:K)) * hc4 + -(-9*x - 6*y - 3*(n:K)*x - 2*(n:K)*y) * hc3 + -(3*x^2 + (n:K)*x^2 + 9*x*y + 3*(n:K)*x*y) * hc2 + -(-3*y*x^2 - (n:K)*y*x^2) * hc1

/-- G3 (R2): Θ_1 = U_1U_3 − U_2² = 0, cleared. -/
theorem R2_Th (n : ℕ) (x y : K) (h1 : (1 - y) * eval2 (n : K) x R2U0 = eval2 (n : K) x R2U1)
    (h2 : (1 - y) * eval2 (n : K) x R2U1 = eval2 (n : K) x R2U2) :
    eval2 (n : K) x R2Th = 0 := by
  have key : (2*(2 + (n:K))*(7 + (n:K))) * eval2 (n : K) x R2Th = 0 := by
    linear_combination (norm := skip) (eval2 (n : K) x R2U1) * h1 - (eval2 (n : K) x R2U0) * h2
    simp only [R2Th, R2U0, R2U1, R2U2, eval2_cons, eval2_nil, eval1_cons, eval1_nil]
    push_cast
    ring1
  exact peG_cancel (peG_ne_of_cast _ (2*(2 + n)*(7 + n)) (by positivity) (by push_cast; ring)) key

/-- G3 (R3): Θ_2 = U_2U_4 − U_3² = 0, cleared. -/
theorem R3_Th (n : ℕ) (x y : K) (h1 : (1 - y) * eval2 (n : K) x R3U0 = eval2 (n : K) x R3U1)
    (h2 : (1 - y) * eval2 (n : K) x R3U1 = eval2 (n : K) x R3U2) :
    eval2 (n : K) x R3Th = 0 := by
  have key : (2*(3 + (n:K))*(8 + (n:K))) * eval2 (n : K) x R3Th = 0 := by
    linear_combination (norm := skip) (eval2 (n : K) x R3U1) * h1 - (eval2 (n : K) x R3U0) * h2
    simp only [R3Th, R3U0, R3U1, R3U2, eval2_cons, eval2_nil, eval1_cons, eval1_nil]
    push_cast
    ring1
  exact peG_cancel (peG_ne_of_cast _ (2*(3 + n)*(8 + n)) (by positivity) (by push_cast; ring)) key

/-- G3 (R2): U_1³ψ(Y) = 0 with Y = y = 1 − U_2/U_1, cleared. -/
theorem R2_Vpsi (n : ℕ) (x y a0 a1 a2 a3 : K) (hpsi : PsiGeo n x a0 a1 a2 a3)
    (hy : a0 + a1 * y + a2 * y ^ 2 + a3 * y ^ 3 = 0)
    (h1 : (1 - y) * eval2 (n : K) x R2U0 = eval2 (n : K) x R2U1) :
    eval2 (n : K) x R2Vpsi = 0 := by
  obtain ⟨p0, p1, p2, p3⟩ := hpsi
  have key : (8*(n.factorial:K)*(7 + (n:K))^3*(2 + (n:K))*(4 + (n:K))*(5 + (n:K))*(6 + (n:K))) * eval2 (n : K) x R2Vpsi = 0 := by
    linear_combination (norm := skip) 144 * (eval2 (n : K) x R2U0) ^ 3 * hy + (144 * (a1 * (eval2 (n : K) x R2U0) ^ 2 + a2 * (eval2 (n : K) x R2U0) * ((eval2 (n : K) x R2U0 - eval2 (n : K) x R2U1) + (y * eval2 (n : K) x R2U0)) + a3 * ((eval2 (n : K) x R2U0 - eval2 (n : K) x R2U1) ^ 2 + (eval2 (n : K) x R2U0 - eval2 (n : K) x R2U1) * (y * eval2 (n : K) x R2U0) + (y * eval2 (n : K) x R2U0) ^ 2))) * h1 - ((eval2 (n : K) x R2U0 - eval2 (n : K) x R2U1) ^ 0 * (eval2 (n : K) x R2U0) ^ 3) * p0 - ((eval2 (n : K) x R2U0 - eval2 (n : K) x R2U1) ^ 1 * (eval2 (n : K) x R2U0) ^ 2) * p1 - ((eval2 (n : K) x R2U0 - eval2 (n : K) x R2U1) ^ 2 * (eval2 (n : K) x R2U0) ^ 1) * p2 - ((eval2 (n : K) x R2U0 - eval2 (n : K) x R2U1) ^ 3 * (eval2 (n : K) x R2U0) ^ 0) * p3
    simp only [R2Vpsi, R2U0, R2U1, psiN0, psiN1, psiN2, psiN3, eval2_cons, eval2_nil, eval1_cons, eval1_nil]
    push_cast
    ring1
  exact peG_cancel (peG_ne_of_cast _ (8*n.factorial*(7 + n)^3*(2 + n)*(4 + n)*(5 + n)*(6 + n)) (by positivity) (by push_cast; ring)) key

/-- G3 (R3): U_2³ψ(Y) = 0 with Y = y = 1 − U_3/U_2, cleared. -/
theorem R3_Vpsi (n : ℕ) (x y a0 a1 a2 a3 : K) (hpsi : PsiGeo n x a0 a1 a2 a3)
    (hy : a0 + a1 * y + a2 * y ^ 2 + a3 * y ^ 3 = 0)
    (h1 : (1 - y) * eval2 (n : K) x R3U0 = eval2 (n : K) x R3U1) :
    eval2 (n : K) x R3Vpsi = 0 := by
  obtain ⟨p0, p1, p2, p3⟩ := hpsi
  have key : (8*(n.factorial:K)*(8 + (n:K))^3*(3 + (n:K))*(4 + (n:K))*(5 + (n:K))*(7 + (n:K))) * eval2 (n : K) x R3Vpsi = 0 := by
    linear_combination (norm := skip) 144 * (eval2 (n : K) x R3U0) ^ 3 * hy + (144 * (a1 * (eval2 (n : K) x R3U0) ^ 2 + a2 * (eval2 (n : K) x R3U0) * ((eval2 (n : K) x R3U0 - eval2 (n : K) x R3U1) + (y * eval2 (n : K) x R3U0)) + a3 * ((eval2 (n : K) x R3U0 - eval2 (n : K) x R3U1) ^ 2 + (eval2 (n : K) x R3U0 - eval2 (n : K) x R3U1) * (y * eval2 (n : K) x R3U0) + (y * eval2 (n : K) x R3U0) ^ 2))) * h1 - ((eval2 (n : K) x R3U0 - eval2 (n : K) x R3U1) ^ 0 * (eval2 (n : K) x R3U0) ^ 3) * p0 - ((eval2 (n : K) x R3U0 - eval2 (n : K) x R3U1) ^ 1 * (eval2 (n : K) x R3U0) ^ 2) * p1 - ((eval2 (n : K) x R3U0 - eval2 (n : K) x R3U1) ^ 2 * (eval2 (n : K) x R3U0) ^ 1) * p2 - ((eval2 (n : K) x R3U0 - eval2 (n : K) x R3U1) ^ 3 * (eval2 (n : K) x R3U0) ^ 0) * p3
    simp only [R3Vpsi, R3U0, R3U1, psiN0, psiN1, psiN2, psiN3, eval2_cons, eval2_nil, eval1_cons, eval1_nil]
    push_cast
    ring1
  exact peG_cancel (peG_ne_of_cast _ (8*n.factorial*(8 + n)^3*(3 + n)*(4 + n)*(5 + n)*(7 + n)) (by positivity) (by push_cast; ring)) key

/-- G11: `SystemA` has no solution in the geometric family. -/
theorem false_geo (n : ℕ) (row : RowA) (x y c8 a0 a1 a2 a3 : K)
    (h : SystemA n .geo row x y c8 a0 a1 a2 a3) : False := by
  obtain ⟨_, hM, hy, hov, hrow⟩ := h
  have hpsi := psi_eq n x a0 a1 a2 a3 hM
  cases row with
  | R1 =>
    obtain ⟨_, _, hR⟩ := hrow
    exact R1_elim n x y (Q1_zero n x y c8 hR) (Gy_zero n x y c8 hR)
      (Py_zero n x y a0 a1 a2 a3 hpsi hov)
  | R2 =>
    obtain ⟨_, h1, h2⟩ := hrow
    obtain ⟨r1, r2⟩ := R2_rel n x y h1 h2
    exact R2_elim n x (R2_Th n x y r1 r2) (R2_Vpsi n x y a0 a1 a2 a3 hpsi hy r1)
  | R3 =>
    obtain ⟨h2, h3⟩ := hrow
    obtain ⟨r1, r2⟩ := R3_rel n x y h2 h3
    exact R3_elim n x (R3_Th n x y r1 r2) (R3_Vpsi n x y a0 a1 a2 a3 hpsi hy r1)

end RK.ThmA.Geo
