"""peG: write the proofs of scripts/peG_proofs.json and the peG_ helper lemmas into Geo.lean."""
import json, re, os
HERE = os.path.dirname(os.path.abspath(__file__))
path = os.path.join(HERE, "..", "RKBound/P2/ThmA/Geo.lean")
P = json.load(open(os.path.join(HERE, "peG_proofs.json")))
s = open(path).read()
helpers = r'''/-! ### Helper lemmas (prefix `peG_`) -/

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

'''
anchor = "/-- The conclusion of G1"
assert anchor in s and "peG_cancel" not in s
s = s.replace(anchor, helpers + anchor, 1)
order = ["psi_eq", "Py_zero", "Q1_zero", "Gy_zero", "R2_rel", "R3_rel", "R2_Th", "R3_Th", "R2_Vpsi", "R3_Vpsi"]
for name in order:
    i = s.index(f"theorem {name} ")
    j = s.index("  sorry\n", i)
    body = P[name] if name in ("Py_zero", "Gy_zero") else P[name].replace("eval3_cons, eval3_nil, ", "")
    s = s[:j] + body + "\n" + s[j + len("  sorry\n"):]
assert "sorry" not in s.split("Helper names")[1]
open(path, "w").write(s)
print("ok")
