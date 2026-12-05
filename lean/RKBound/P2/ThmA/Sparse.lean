import RKBound.P2.ThmA.Bridge
import RKBound.P2.Cert.Exceptional
import RKBound.Gen.Hankel

/-!
# Thm A Step 4: the sparse families (blueprint part e, E1, nodes S1–S13)

Family `m4` ↔ d = 1 (h = t(t − x)), family `m1` ↔ d = 2 (h = t²(t − x)). In both, `MomNorm` says
ψ ⊥ P_2 for the weight t^d (1 − t)^n, so ψ is a multiple of the orthogonal cubic
`cub d` = lcm · π_d (Appendix A):

* `cub1 n t = 24 − 36(n+5)t + 12(n+5)(n+6)t² − (n+5)(n+6)(n+7)t³`,
* `cub2 n t = 60 − 60(n+6)t + 15(n+6)(n+7)t² − (n+6)(n+7)(n+8)t³`.

Chain: ψ = a3·cub/lc (S2), a3 ≠ 0 (S3), y is a root of cub and y ≠ 0 (S4), the overlap is
F(y)·Q0 with Q0 ≠ 0 (S5, S6), so y = 2x (d = 1) resp. 3y = 5x (d = 2) (S7). Then (R1): x is also a
root (S9), and the two-root resultant 192 f(n) resp. 960 e(n) (S10, Appendix A) is ≠ 0; (R2)/(R3):
a Bézout identity with right side 6(a+1)² resp. 144(a+1)² (S8). Row (R4) no longer exists
(interface fix 19), so S12 and "y ≠ 1" are dropped.

All statements were checked by `scripts/p2stub_e_check.py` (log `p2stub_e_check.log`, 0 failures).
Certificates: `scripts/p2e_sparse_certs.json` (S8: `R23_d*`, S9: `R1_d*`, S10: `res_d*`) and
`scripts/p2e_sparse.log` (S2). All are small: `linear_combination` (prototype 0.3 s).

Helper names in this file: prefix `sp_`.
-/

open Polynomial

noncomputable section

namespace RK.ThmA.Sp

open RK.ThmA

variable {K : Type*} [Field K]

/-- P_1(n, t) = 24·π_1(t), the orthogonal cubic for t(1−t)^n with value 24 at 0. -/
def cub1 (n t : K) : K :=
  24 - 36 * (n + 5) * t + 12 * (n + 5) * (n + 6) * t ^ 2 - (n + 5) * (n + 6) * (n + 7) * t ^ 3

/-- P_2(n, t) = 60·π_2(t), the orthogonal cubic for t²(1−t)^n with value 60 at 0. -/
def cub2 (n t : K) : K :=
  60 - 60 * (n + 6) * t + 15 * (n + 6) * (n + 7) * t ^ 2 - (n + 6) * (n + 7) * (n + 8) * t ^ 3

theorem cub1_zero (n : K) : cub1 n 0 = 24 := by simp [cub1]

theorem cub2_zero (n : K) : cub2 n 0 = 60 := by simp [cub2]

variable [CharZero K]

/-! ## S1–S4: ψ is a multiple of the orthogonal cubic -/

/-- S1+S2 (d = 1): `lc_1 · ψ(t) = a3 · P_1(n, t)` for all t, lc_1 = −(n+5)(n+6)(n+7).
Proof: three cleared moment equations (E0.2) and `linear_combination` with the λ_ij of
`p2e_sparse.log` (denominator 12(n+1)(n+2)). -/
theorem psi_line_m4 (n : ℕ) (x a0 a1 a2 a3 : K) (hM : MomNorm n (psiA a0 a1 a2 a3) x .m4) (t : K) :
    -(((n : K) + 5) * ((n : K) + 6) * ((n : K) + 7)) * (a0 + a1 * t + a2 * t ^ 2 + a3 * t ^ 3) =
      a3 * cub1 (n : K) t := by
  sorry

/-- S1+S2 (d = 2): `lc_2 · ψ(t) = a3 · P_2(n, t)`, lc_2 = −(n+6)(n+7)(n+8). -/
theorem psi_line_m1 (n : ℕ) (x a0 a1 a2 a3 : K) (hM : MomNorm n (psiA a0 a1 a2 a3) x .m1) (t : K) :
    -(((n : K) + 6) * ((n : K) + 7) * ((n : K) + 8)) * (a0 + a1 * t + a2 * t ^ 2 + a3 * t ^ 3) =
      a3 * cub2 (n : K) t := by
  sorry

/-- S3 (d = 1): a3 ≠ 0 (otherwise ψ = 0 by S2, contradicting `LmomA n (X^4 ψ) = 1`). -/
theorem a3_ne_m4 (n : ℕ) (x a0 a1 a2 a3 : K) (hM : MomNorm n (psiA a0 a1 a2 a3) x .m4) :
    a3 ≠ 0 := by
  sorry

/-- S3 (d = 2): a3 ≠ 0 (otherwise ψ = 0, contradicting `LmomA n (X ψ) = 1`). -/
theorem a3_ne_m1 (n : ℕ) (x a0 a1 a2 a3 : K) (hM : MomNorm n (psiA a0 a1 a2 a3) x .m1) :
    a3 ≠ 0 := by
  sorry

/-- S4 (d = 1): y is a root of P_1 and y ≠ 0 (P_1(n, 0) = 24). -/
theorem y_root_m4 (n : ℕ) (x y a0 a1 a2 a3 : K) (hM : MomNorm n (psiA a0 a1 a2 a3) x .m4)
    (hy : a0 + a1 * y + a2 * y ^ 2 + a3 * y ^ 3 = 0) : cub1 (n : K) y = 0 ∧ y ≠ 0 := by
  sorry

/-- S4 (d = 2): y is a root of P_2 and y ≠ 0 (P_2(n, 0) = 60). -/
theorem y_root_m1 (n : ℕ) (x y a0 a1 a2 a3 : K) (hM : MomNorm n (psiA a0 a1 a2 a3) x .m1)
    (hy : a0 + a1 * y + a2 * y ^ 2 + a3 * y ^ 3 = 0) : cub2 (n : K) y = 0 ∧ y ≠ 0 := by
  sorry

/-! ## S5–S7: eq:ratio -/

/-- S6 (any d): if ψ ⊥ P_2 for t^d (1−t)^n and ψ(y) = 0, then for every cubic F,
`L_n(t^d q_y F) = F(y) · L_n(t^d q_y)`. Polynomial identity (blueprint erratum F3):
q_y (F − F(y)) = (ψ − ψ(y)) D_F with D_F = (F − F(y))/(t − y) ∈ P_2. -/
theorem divdiff (n d : ℕ) (a0 a1 a2 a3 y F0 F1 F2 F3 : K)
    (horth : ∀ j < 3, LmomA n (X ^ (d + j) * psiA a0 a1 a2 a3) = 0)
    (hy : a0 + a1 * y + a2 * y ^ 2 + a3 * y ^ 3 = 0) :
    LmomA n (X ^ d * qdivA a1 a2 a3 y * (C F0 + C F1 * X + C F2 * X ^ 2 + C F3 * X ^ 3)) =
      (F0 + F1 * y + F2 * y ^ 2 + F3 * y ^ 3) * LmomA n (X ^ d * qdivA a1 a2 a3 y) := by
  sorry

/-- S5 (any d): Q0 = L_n(t^d q_y) ≠ 0. If Q0 = 0, S6 with F = 1, t, t² gives
L_n(t^(d+i) q_y) = 0 for i < 3, so q_y = 0 (`hank_vecMul_injective` with a = d, b = n, q = 3), so
a3 = 0. -/
theorem qmass_ne (n d : ℕ) (a0 a1 a2 a3 y : K)
    (horth : ∀ j < 3, LmomA n (X ^ (d + j) * psiA a0 a1 a2 a3) = 0)
    (hy : a0 + a1 * y + a2 * y ^ 2 + a3 * y ^ 3 = 0) (ha3 : a3 ≠ 0) :
    LmomA n (X ^ d * qdivA a1 a2 a3 y) ≠ 0 := by
  sorry

/-- S7 (d = 1): eq:ratio, y = 2x. The overlap is F(y)·Q0 with J²h = t·F,
F(y) = −y²(2x − y)/12; Q0 ≠ 0 (S5) and y ≠ 0 (S4). -/
theorem ratio_m4 (n : ℕ) (x y a0 a1 a2 a3 : K) (hM : MomNorm n (psiA a0 a1 a2 a3) x .m4)
    (hy : a0 + a1 * y + a2 * y ^ 2 + a3 * y ^ 3 = 0)
    (hov : LmomA n (qdivA a1 a2 a3 y * hJ2Fam x .m4) = 0) : y = 2 * x := by
  sorry

/-- S7 (d = 2): eq:ratio, 3y = 5x (F(y) = −y²(5x − 3y)/60, J²h = t²·F). -/
theorem ratio_m1 (n : ℕ) (x y a0 a1 a2 a3 : K) (hM : MomNorm n (psiA a0 a1 a2 a3) x .m1)
    (hy : a0 + a1 * y + a2 * y ^ 2 + a3 * y ^ 3 = 0)
    (hov : LmomA n (qdivA a1 a2 a3 y * hJ2Fam x .m1) = 0) : 3 * y = 5 * x := by
  sorry

/-! ## S9, S10, S11: row (R1) -/

/-- S9 (d = 1, shared with rem:79): if (t − c)(t − s)·h_r ⊥ P_2 for (1−t)^n, h_r = t(t − r), i.e.
the monic cubic (t − c)(t − s)(t − r) is orthogonal to P_2 for t(1−t)^n, then P_1(n, r) = 0.
Certificate `R1_d1` of `p2e_sparse_certs.json`: D_1·P_1(n,r) = Σ_j λ''_j E''_j,
D_1 = 12(n+1)(n+2). -/
theorem orth_root_m4 (n : ℕ) (c r s : K)
    (h : ∀ i < 3, LmomA n (X ^ i * (X - C c) * ((X - C s) * hFam r .m4)) = 0) :
    cub1 (n : K) r = 0 := by
  sorry

/-- S9 (d = 2), h_r = t²(t − r); D_2 = 48(n+1)(n+2) (`R1_d2`). -/
theorem orth_root_m1 (n : ℕ) (c r s : K)
    (h : ∀ i < 3, LmomA n (X ^ i * (X - C c) * ((X - C s) * hFam r .m1)) = 0) :
    cub2 (n : K) r = 0 := by
  sorry

/-- S10 (d = 1, Appendix A "two roots of a Gaussian cubic"): U·P_1(n,x) + V·8P_1(n,2x) = 192 f(n)
(`res_d1`), and f(n) ≠ 0 (`RK.Cert.fK_ne`). -/
theorem cub1_two_roots (n : ℕ) (x : K) (h1 : cub1 (n : K) x = 0) (h2 : cub1 (n : K) (2 * x) = 0) :
    False := by
  sorry

/-- S10 (d = 2): U·P_2(n,x) + V·27P_2(n,5x/3) = 960 e(n) (`res_d2`), e(n) ≠ 0 (`RK.Cert.eK_ne`). -/
theorem cub2_two_roots (n : ℕ) (x : K) (h1 : cub2 (n : K) x = 0)
    (h2 : cub2 (n : K) (5 * x / 3) = 0) : False := by
  sorry

/-! ## S8: rows (R2), (R3) -/

/-- S8 (d = 1): with y = 2x, two consecutive moments ⟨g⟩_a, ⟨g⟩_{a+1} of g = (t − y)t(t − x)
cannot both vanish. Certificate `R23_d1`: U·E'_0 + V·E'_1 = 6(a+1)², E'_i = ⟨g⟩_{a+i} times a harmless
polynomial in a (Res_x = 144(a+1)(a+4)). Used with a = n+1 (R2) and a = n+2 (R3). -/
theorem R23_m4 (a : ℕ) (x y : K) (hyx : y = 2 * x)
    (h0 : LmomA a ((X - C y) * hFam x .m4) = 0) (h1 : LmomA (a + 1) ((X - C y) * hFam x .m4) = 0) :
    False := by
  sorry

/-- S8 (d = 2): with 3y = 5x; certificate `R23_d2`, right side 144(a+1)²
(Res_x = 414720(a+1)(a+5)). -/
theorem R23_m1 (a : ℕ) (x y : K) (hyx : 3 * y = 5 * x)
    (h0 : LmomA a ((X - C y) * hFam x .m1) = 0) (h1 : LmomA (a + 1) ((X - C y) * hFam x .m1) = 0) :
    False := by
  sorry

/-! ## S13: assembly -/

/-- S13 (d = 1): `SystemA` has no solution in the family `m4`. -/
theorem false_m4 (n : ℕ) (row : RowA) (x y c8 a0 a1 a2 a3 : K)
    (h : SystemA n .m4 row x y c8 a0 a1 a2 a3) : False := by
  obtain ⟨_, hM, hy, hov, hrow⟩ := h
  have hyx : y = 2 * x := ratio_m4 n x y a0 a1 a2 a3 hM hy hov
  cases row with
  | R1 =>
    obtain ⟨_, _, hR⟩ := hrow
    have h1 : cub1 (n : K) x = 0 := orth_root_m4 n c8 x y hR
    have h2 : cub1 (n : K) y = 0 := (y_root_m4 n x y a0 a1 a2 a3 hM hy).1
    rw [hyx] at h2
    exact cub1_two_roots n x h1 h2
  | R2 =>
    obtain ⟨_, h1, h2⟩ := hrow
    exact R23_m4 (n + 1) x y hyx h1 h2
  | R3 =>
    obtain ⟨h2, h3⟩ := hrow
    exact R23_m4 (n + 2) x y hyx h2 h3

/-- S13 (d = 2): `SystemA` has no solution in the family `m1`. -/
theorem false_m1 (n : ℕ) (row : RowA) (x y c8 a0 a1 a2 a3 : K)
    (h : SystemA n .m1 row x y c8 a0 a1 a2 a3) : False := by
  obtain ⟨_, hM, hy, hov, hrow⟩ := h
  have hyx : 3 * y = 5 * x := ratio_m1 n x y a0 a1 a2 a3 hM hy hov
  cases row with
  | R1 =>
    obtain ⟨_, _, hR⟩ := hrow
    have h1 : cub2 (n : K) x = 0 := orth_root_m1 n c8 x y hR
    have h2 : cub2 (n : K) y = 0 := (y_root_m1 n x y a0 a1 a2 a3 hM hy).1
    have hy' : y = 5 * x / 3 := by
      rw [eq_div_iff (by norm_num : (3 : K) ≠ 0)]; linear_combination hyx
    rw [hy'] at h2
    exact cub2_two_roots n x h1 h2
  | R2 =>
    obtain ⟨_, h1, h2⟩ := hrow
    exact R23_m1 (n + 1) x y hyx h1 h2
  | R3 =>
    obtain ⟨h2, h3⟩ := hrow
    exact R23_m1 (n + 2) x y hyx h2 h3

end RK.ThmA.Sp
