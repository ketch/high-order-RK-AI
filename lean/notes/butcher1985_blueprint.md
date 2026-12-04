# Blueprint: Butcher (1985), Cat_n(8,10) is empty (step I.1)

**Status (2026-12-04).** Checked independently in two parts (an API error stopped the first
checker; its scripts are `scripts/check1985_*`, the second checker's `scripts/check1985b_*`); see
`butcher1985_blueprint_check.md`. Verdict: sound. Two corrections from the check are applied below
(case 16: Butcher's (6.11) route is valid once (6.10) is corrected; row 21 is printed correctly).
Not independently rechecked: cases 1, 2, 4-7, 11, 14 beyond the first checker's logs; these will be
checked by the Lean proofs. The case-0 Bézout cofactors are checked by Lean (`B85/Proto.lean`).

Source: J. C. Butcher, "The non-existence of ten stage eighth order explicit Runge-Kutta methods",
BIT 25 (1985) 521-540 (`literature/Butcher-1985-nonexistence.pdf`, read as page images at 220-400 dpi).

Target (FORMALIZATION_PLAN.md, I.1): `∀ (n : ℕ) (a : Tab K) (b : Vec K), ¬ Cat n 8 10 a b` for every
field K of characteristic 0.

Status labels: **[checked]** = verified by a script in `lean/scripts/` (log next to it);
**[read]** = taken from the paper, not machine-checked; **[gap]** = not verified / unclear.

Scripts (all sympy, each runs in under a minute on the laptop):
- `butcher1985_engine.py`: word/moment engine (operators = noncommutative polynomials in A, C).
- `butcher1985_table.py` (log `butcher1985_table.log`): Table 2.1 moment layer W_m = Y_m, and (2.1)-(2.5).
- `butcher1985_index.py` (log `butcher1985_index.log`): Table 2.1 index layer W_m = X_m, zero patterns.

Further scripts: `butcher1985_case0.py`, `butcher1985_bezout.py`, `butcher1985_cases.py`,
`butcher1985_case10_cert.py`, `butcher1985_row_exact.py`, each with a `.log` of the same name.

## 1. Dictionary: Butcher's (1.3) and the project's normalization

Butcher, p. 522: from an explicit method with 10+n stages, order 8+n, he forms a 10-stage
tableau (c, A, b) with c, A the leading 10x10 block and b^T = first 10 components of b̄^T Ā^n,
and keeps only

(1.3)  b^T Z_{m-1} ⋯ Z_2 c = z_2 ⋯ z_{m-1} / (n+m)!,  m ≤ 8,  Z_i ∈ {A, C},
       z_i = 1 if Z_i = A, z_i = i if Z_i = C,  C = diag(0, c_2, …, c_10).

Project (`Defs.lean`): `Cat n p s a b := IsG (catMom n) p s a b`, i.e. for every word w with
|w| + 2 ≤ p, `dot s b (wvec a w) = lam w * catMom n (|w|+1)`, `catMom n k = k!/(n+k+1)!`.

Dictionary.
- Word: w = (Z_{m-1}, …, Z_2) as a `List Letter` (leftmost letter acts last, as in `act`); |w| = m-2.
  m ≤ 8 ⇔ |w| ≤ 6 ⇔ |w| + 2 ≤ 8 = p. The case m = 2 (empty word, b^T c = 1/(n+2)!) is included; the
  order-1 condition b^T 1 is not part of (1.3), matching the word-only `Cat` (not `Cat1`).
- Right sides: letter Z_i sits at position i, acting on a polynomial of degree i-1, so
  lam(w) = ∏_{Z_i = A} 1/i, and lam(w) · (m-1)!/(n+m)! = ∏_{i=2}^{m-1} z_i / (n+m)!.
  **[checked]** for all 127 words of length ≤ 6, symbolic n (`butcher1985_engine.py` self-test).
- Stages: Butcher's stage i (1..10) is the project's index i-1 (0..9); s = 10.
  c_1 = 0 is `nodes_zero`; every word vector vanishes at stage 1 (`wvec_zero`).
- c = A1: the project defines c as row sums. Butcher's argument uses only c_1 = 0 (all identities
  below were checked with c_2..c_10 independent of A), so the row-sum relation is never needed.
- n: Butcher's n is a natural number; it enters only through (n+m)! and polynomials in n.
- Lean form of the right side: `lam w * catMom n (w.length+1)`. To compare with Butcher's formulas
  it is convenient to multiply every identity by (n+8)! (in the scripts: F := 1/(n+8)!, and
  1/(n+j)! = F·(n+j+1)⋯(n+8) for j ≤ 8).

Conclusion: a point of `Cat n 8 10` over K is exactly a 10-stage tableau satisfying all of (1.3) with
parameter n. Butcher's theorem in the form used by the project (p. 522: "the assumption that all
order conditions of the form (1.3) are satisfied leads to a contradiction") is `¬ Cat n 8 10 a b`.

## 2. Objects defined from the tableau (p. 522-525)

All statements below use Butcher's 1-based stages; translate with i ↦ i-1. "Operator" means a
non-commutative polynomial in A, C with scalar coefficients; a left vector is b^T·L, a right vector
is R·c (L, R operators), and (C - x) means C - x·I.

**B-cases** (exhaustive, checked by hand: A, F split b10a109(1-c10) ≠ 0 by whether
b9(c10-c9) = (n+1)b10a109; otherwise b10a109 = 0 with c10 ≠ 1 is B, and c10 = 1 splits into C, E
(b9(1-c9)a98 ≠ 0, by whether b8(1-c8)(c9-c8) = (n+2)b9(1-c9)a98) and D (b9(1-c9)a98 = 0)):

| case | B^T as b^T·L | P | Q |
|---|---|---|---|
| A | b9(c10-c9)·A² - b10a109·(c10-C)A | b9(c10-c9)-(n+1)b10a109 (≠0) | b10a109(1-c10) (≠0) |
| B | A(c8-C) | n+2 | -(1-c8) |
| C | b8(1-c8)(c9-c8)·(1-C)A - b9(1-c9)a98·(1-C)(c9-C) | (n+1)[b8(1-c8)(c9-c8)-(n+2)b9(1-c9)a98] (≠0) | (n+1)b9(1-c9)²a98 (≠0) |
| D | (1-C)A | n+1 | 0 |
| E | (n+2)(1-C)A - (1-C)(c9-C) | 0 | (n+1)(1-c9) (≠0) |
| F | (n+1)A² - (c10-C)A | 0 | 1-c10 (≠0) |

Exactly one of P, Q may vanish; PQ = 0 happens only in B with c8 = 1, D, E, F.
B̄ (needs PQ = 0 and some c_i = 1, i ∈ {8,9,10}): b^T (1-C)(1-θ1-C)(1-θ2-C)/((n+1)(n+2)(n+3)), θ1θ2 ≠ 0,
(1-x)(1-θ1-x)(1-θ2-x) = 0 for x = c8, c9, c10; P̄ = -(θ1+θ2)/(n+3), Q̄ = θ1θ2/((n+2)(n+3)) ≠ 0.
B̃ (case F): b^T((n+1)A - (c10-C))(c8-C); P̃ = (n+1)(1-c10), Q̃ = -(1-c8)(1-c10).

**D-cases** (exhaustive): a: a32c2 ≠ 0, c3(c3-c2) ≠ 2a32c2, D = [c3(c3-c2)A - a32c2(C-c2)]c,
R = c3(c3-c2)-2a32c2, S = a32c2²; b: a32c2 = 0, D = Ac, R = 1, S = 0; c: c3(c3-c2) = 2a32c2 ≠ 0,
D = [2A - (C-c2)]c, R = 0, S = c2. D̄ (needs RS = 0): (1/6)(C-φ1)(C-φ2)c, φ1φ2 ≠ 0,
x(x-φ1)(x-φ2) = 0 for x = c2, c3; R̄ = -(φ1+φ2)/3, S̄ = φ1φ2/6 ≠ 0.
Existence of θ, φ over any field: take θ = 1 - c_i for the c_i ≠ 1 among c8, c9, c10 (at most two)
and θ = 1 otherwise; similarly φ ∈ {c2, c3} \ {0}, else 1. No ordering is used.

Moments: u_j = P/(8-j+n)! + Q/(7-j+n)!, ū_j = 1/(8-j+n)! + P̄/(7-j+n)! + Q̄/(6-j+n)!,
ũ_j = P̃/(7-j+n)! + Q̃/(6-j+n)!. If PQ = 0 put N = n (Q = 0) or N = n-1 (P = 0); then
u_j = (P+Q)/(8-j+N)!. If RS = 0 put K = n (S = 0) or K = n-1 (R = 0). N, K ≥ -1.

**Zero patterns [checked, `butcher1985_index.py`].** B_8 = B_9 = B_10 = 0 in every B-case (case E:
B_8 = -(hypothesis E polynomial); case F: B_8 = -a98·(hypothesis F polynomial); case B, D for each branch
of the product hypothesis); B̃_8..B̃_10 = 0 (B̃_9 = (c9-c8)·hyp_F); B̄_8..B̄_10 = 0 by the choice of θ;
D_1 = D_2 = D_3 = 0 in every D-case (uses c_1 = 0); D̄_1..D̄_3 = 0 by the choice of φ (and c_1 = 0).
Also B̄_7 = 0 if c7 = 1 and D̄_4 = 0 if c4 = 0.

**(2.1)-(2.5) [checked, `butcher1985_table.py`].** For every middle word Z of the stated length:
(2.1) B^T Z D = P(R g11 + S g12) + Q(R g21 + S g22), |Z| ≤ 3, all 18 case pairs; (2.2) B̄, |Z| ≤ 2; (2.3) D̄,
|Z| ≤ 2; (2.4) B̄, D̄, |Z| ≤ 1. **(2.5) as printed (rows g0*, g1*, i.e. b^T A³…, b^T A²…) is false**; the true
statement is B̃^T Z D = P̃(R·b^TAZAc + S·b^TAZc) + Q̃(R·b^TZAc + S·b^TZc) (verified). Only the Y-values
(which use ũ correctly) enter the proof, so this misprint is harmless.

## 3. Table 2.1 (pp. 526-527), row by row

Two layers, as in the plan. **Moment layer**: W_m = b^T(L·M·R)c expands into at most 20 words, each
of length ≤ 6, evaluated by (1.3); the result equals Y_m as a polynomial identity in the case
symbols and n (times (n+8)!). **Index layer**: strict lower triangularity plus the zero patterns
(and the listed hypotheses) collapse the nested sums to X_m. Both layers are **[checked]** for all
28 rows and all case combinations (moment layer: 18 combinations for B·D rows, 3 for b·D, B̃·D, B̄·D,
6 for B·c and B·D̄, 1 for B̄·D̄; index layer: generic tableau with c_2..c_10 free, c_1 = 0).

| m | W_m (corrected) | X_m (hypotheses) | Y_m | max |w| |
|---|---|---|---|---|
| 1 | B^T A³ D | B7a76a65a54D4 | u0R+u1S | 6 |
| 2 | B^T A(C-c6)(C-c4)D | Σ_i B_i a_i5 (c5-c4)(c5-c6)D5 | (12u0R+6u1S)-(c4+c6)(3u1R+2u2S)+c4c6(u2R+u3S) | 6 |
| 3 | B^T A²(C-c4)D | B7a76a65(c5-c4)D5 | (3u0R+2u1S)-c4(u1R+u2S) | 6 |
| 4 | B^T A(C-c6)A D | Σ_i B_i a_i5 (c5-c6)a54D4 | (4u0R+3u1S)-c6(u1R+u2S) | 6 |
| 5 | B^T(C-c7)A(C-c4)D | B6(c6-c7)a65(c5-c4)D5 | (15u0R+8u1S)-c4(4u1R+3u2S)-c7(3u1R+2u2S)+c4c7(u2R+u3S) | 6 |
| 6 | B^T(C-c7)A²D | B6(c6-c7)a65a54D4 | (5u0R+4u1S)-c7(u1R+u2S) | 6 |
| 7 | B^T(C-c7)(C-c5)A D | B6(c6-c7)(c6-c5)Σ_j a6jDj | (20u0R+12u1S)-(c5+c7)(4u1R+3u2S)+c5c7(u2R+u3S) | 6 |
| 8 | B^T A(C-c5)A D | B7a76(c6-c5)Σ_j a6jDj | (4u0R+3u1S)-c5(u1R+u2S) | 6 |
| 9 | b^T A³(C-c6)(C-c4)D | 0 (c4=c5, c6=c7) | 12R/(8+n)!+6S/(7+n)!-(c4+c6)(3R/(7+n)!+2S/(6+n)!)+c4c6(R/(6+n)!+S/(5+n)!) | 6 |
| 10 | B^T(C-c6)(C-c4)D | 0 (c4=c5, c6=c7) | (12u1R+6u2S)-(c4+c6)(3u2R+2u3S)+c4c6(u3R+u4S) | 5 |
| 11 | B^T(C-c6)(C-c4)A²c | 0 (c4=c5, c6=c7; uses c_1=0) | 20u0-4(c4+c6)u1+c4c6u2 | 6 |
| 12 | B^T(C-c6)A³c | 0 (c6=c7, a54=0) | 5u0-c6u1 | 6 |
| 13 | **b**^T A³(C-c6)A D | 0 (c6=c7, a54=0) | 4R/(8+n)!+3S/(7+n)!-c6(R/(7+n)!+S/(6+n)!) | 6 |
| 14 | B^T A(C-c6)(C-c5)D | 0 (c6=c7, D4=0) | (12u0R+6u1S)-(c5+c6)(3u1R+2u2S)+c5c6(u2R+u3S) | 6 |
| 15 | B^T A(C-c5)D | 0 ((c5=c6=c7, D4=0) or (c4=c5=c6, B7=0)) | (3u1R+2u2S)-c5(u2R+u3S) | 5 |
| 16 | **B**^T(C-c5)A D | 0 (same as 15) | (4u1R+3u2S)-c5(u2R+u3S) | 5 |
| 17 | B^T A(C-c4)A²c | 0 (c4=c5, a76=0) | 4u0-c4u1 | 6 |
| 18 | b^T A⁴(C-c4)D | 0 (c4=c5, a76=0) | 3R/(8+n)!+2S/(7+n)!-c4(R/(7+n)!+S/(6+n)!) | 6 |
| 19 | B^T(C-c6)(C-c4)A D | 0 (c4=c5, B7=0) | (20u0R+12u1S)-(c4+c6)(4u1R+3u2S)+c4c6(u2R+u3S) | 6 |
| 20 | **B̃**^T A³ D | B̃7a76a65a54D4 | ũ0R+ũ1S | 6 |
| 21 | B̃^T A(C-c5)A D | B̃7a76(c6-c5)Σ_j a6jDj | (4ũ0R+3ũ1S)-c5(ũ1R+ũ2S) | 6 |
| 22 | B̄^T A² D | B̄6a65a54D4 (c7=1) | ū0R+ū1S | 6 |
| 23 | B̄^T A(C-c4)D | B̄6a65(c5-c4)D5 (c7=1) | (3ū0R+2ū1S)-c4(ū1R+ū2S) | 6 |
| 24 | B^T A² D̄ | B7a76a65D̄5 (c4=0) | u0+u1R̄+u2S̄ | 6 |
| 25 | B^T(C-c7)A D̄ | B6(c6-c7)a65D̄5 (c4=0) | (5u0+4u1R̄+3u2S̄)-c7(u1+u2R̄+u3S̄) | 6 |
| 26 | B̄^T(C-c5)A D | B̄6(c6-c5)Σ_j a6jDj (c7=1) | (4ū0R+3ū1S)-c5(ū1R+ū2S) | 6 |
| 27 | B^T A(C-c6)D̄ | Σ_i B_i a_i5(c5-c6)D̄5 (c4=0) | (4u0+3u1R̄+2u2S̄)-c6(u1+u2R̄+u3S̄) | 6 |
| 28 | B̄^T A D̄ | B̄6a65D̄5 (c7=1, c4=0) | ū0+ū1R̄+ū2S̄ | 6 |

Reading of the printed table (verified alternatives in `butcher1985_table.log`):
- Row 13 is printed with B; with B it needs a word of length 8 and its Y uses factorials, so it must be b.
- Row 16 is printed with b; its Y uses u_k and its X claim fails for b (b_8..b_10 ≠ 0), so it must be B.
- Row 18 is printed Σ b_i a_ij a_kl a_lm (…), missing a_jk; with three A's W ≠ Y, with four W = Y.
- Row 20 is printed with B̄ and X20 with B7 (row 21 is printed correctly with B̃ and B̃7, per the
  independent check at 1000 dpi); Y20, Y21 use ũ, and case 9 uses
  X8X20 = X1X21 with B̃. With B̄ these rows need words of length 7. So rows 20, 21 are B̃.
- Row 4's "+" in Y4 is a print artifact; the "fi" in X14 is "if". Y9's "65" is "6S".
A typical reduction (row 1): the sum over i>j>k>l with B_i = 0 for i ≥ 8 and D_l = 0 for l ≤ 3 has the single
term (7,6,5,4). Row 2: terms have i > j with i ≤ 7 and j ≥ 4; j = 4 and j = 6 vanish by the factors (c_j-c4)(c_j-c6), and
j = 7 needs i ≥ 8, where B_i = 0; only j = 5 (i = 6, 7) remains. No hypothesis is used.

**End-to-end exact check [checked, `butcher1985_row_exact.py`].** For a random rational 10-stage tableau
(c = A1, seed 1985, case A × case a): rows 1 and 2 satisfy (i) the nested sums with B, D from their definitions
equal X_m exactly; (ii) they equal Σ_w coeff_w · b^T w c computed from the tableau (8 and 20 words, length ≤ 6);
(iii) Σ_w coeff_w · rhs_(1.3)(w; n) equals Y_m evaluated with the tableau's P, Q, R, S for n = 0..5.

## 4. Case structure (pp. 528-540)

Notation: M is the 2×2 matrix of (3.1)-(3.3); "Yk = 0 because Xk = 0" always uses the X-column with the
case's hypotheses. Every identity cited as [checked] is in `butcher1985_case0.log`, `butcher1985_cases.log`.
"Nonzero denominators" lists every quantity divided by or cancelled; "n+k" for k ≥ 1 and N+k, K+k for k ≥ 2
are nonzero naturals cast to K (char 0).

**Case 0** (all of (1.3); goal: det M ≠ 0 is impossible).
1. X1X2 = X3X4, X1X5 = X3X6, X1X7 = X6X8 (index identities [checked]) give Y1Y2-Y3Y4 = [1 c4]M[1 c6]^T,
   Y1Y5-Y3Y6 = [1 c4]M[1 c7]^T, Y1Y7-Y6Y8 = [1 c5]M[1 c7]^T [checked]; det M = RS²(u0R+u1S)·d with
   d = u0u1u3-2u0u2²+u1²u2 = 2PQ²/((6+n)!(7+n)!(8+n)!) [checked]. So det M = 0 ⇔ PQRS(u0R+u1S) = 0.
2. If det M ≠ 0: v := [1 c4]M ≠ 0, v·[1,c6] = v·[1,c7] = 0 ⇒ v₂(c6-c7) = 0 and v₂ = 0 ⇒ v = 0; so c6 = c7;
   symmetrically c4 = c5. Field-generic.
3. X2 = X9 = X10 = X11 = 0. [checked] Y2 = P·Y9 + Q·G1, Y10 = P·G1 + Q·G2 with G1, G2 free of P, Q; so Y9 = 0,
   and Q ≠ 0 gives G1 = G2 = 0 (Butcher's (3.8)-(3.10)). With x := -2S/R (R ≠ 0), Y9, G1, G2 = (R/2)·rows
   0,1,2 of (3.12) applied to (1, -e1, e2, -e3), e_i the elementary symmetric functions of (c4, c6, x).
4. The minor of (3.12) on columns 2-4 is -24(n+6)(n+7)²(n+8)³/((n+8)!)³ ≠ 0 [checked], so
   e1 = 12/(n+8), e2 = 36/((n+7)(n+8)), e3 = 24/((n+6)(n+7)(n+8)); hence (t-c4)(t-c6)(t-x) = p(t)/((n+6)(n+7)(n+8)),
   p(t) = (n+8)(n+7)(n+6)t³ - 12(n+7)(n+6)t² + 36(n+6)t - 24, in particular p(x) = 0 [checked].
   **Butcher's "three distinct zeros in (0,1)" (Jacobi polynomial) is not needed**; no ordering is used.
5. Y11 = F·(αP + βQ) with α = 20f8-4(c4+c6)f7+c4c6f6, β the same shifted (f_j = (n+8)!/(n+j)!). After
   c4+c6 = e1-x, c4c6 = e2-x(e1-x): α(2+n) ≡ β(1-x) mod p(x) [checked]. Butcher divides by β silently;
   **β(x) ≠ 0 needs proof**: Bézout U·p + V·β = 16(n+2)(n+3) with U, V in Z[n][x] (degree ≤ 1 and ≤ 2 in x)
   [checked, `butcher1985_bezout.log`]. Hence (1-x)P + (2+n)Q = 0.
6. Y3 = 0 and Y6 = 0 (X3 = X6 = 0 since c5 = c4, c7 = c6) become, after Q = -(1-x)P/(2+n), S = -xR/2,
   Y3 = k(M4 - c4L), Y6 = k(M7 - c6L), k = -PR/(2(2+n)) ≠ 0, L = 10f7-6xf6+x²f5, M4 = 36f8-16xf7+2x²f6,
   M7 = 60f8-30xf7+4x²f6 [checked]. Multiply: x(c4L)(c6L) = xM4M7 and x c4 c6 = e3 give e3L² - xM4M7 = 0, which
   is -4/((n+6)(n+7)) times Butcher's quintic q(x) [checked]. (No division by x or L.)
7. Bézout U·p + V·q = 96(n+2)²(n+3)g(n), g(n) = 17n³-5n²-680n-1600, U, V ∈ Z[n][x] (deg 4 and 2 in x)
   [checked, coefficients in `butcher1985_bezout.log`]. g has no natural root: g(0..7) =
   -1600,-2268,-2844,-3226,-3312,-3000,-2188,-774 and g(m+8) = 17m³+403m²+2504m+1344 has positive
   coefficients [checked]. This replaces Butcher's Descartes/sign argument; it uses that n is a natural
   number (cast to K), not an ordering on K. Contradiction.
Nonzero denominators: Q (step 3), R (x), β(x) (step 5), P, R, 2+n (k), (n+k)!.

**Case 1** (u0R+u1S = 0, PQRS ≠ 0). Y1 = 0 ⇒ B7a76a65a54D4 = 0; sub-branches a54D4 = 0 → 2, B7a76 = 0 → 4,
else a65 = 0. (u0,u1) ≠ 0 since det[[f8,f7],[f7,f6]] = -(n+8)/(n+8)!² ≠ 0 [checked; all such 2×2
determinants for index pairs ≤ 4 are listed]. RS ≠ 0 ⇒ u0, u1 ≠ 0, so R = u1k, S = -u0k with k = R/u1 ≠ 0.
With a65 = 0: Y3 = k(u0u1 - c4D), Y6 = k(u0u1 - c7D), D := u1²-u0u2, Y5 = k·E5 [checked; the printed E5
differs from Y5/k by sign only]; E5·D² with c4D = c7D = u0u1 equals -u0²u1·d ≠ 0 [checked].
Denominators: u1, k.
**Case 2** (a54D4 = 0). Y4 = k(u0u1-c6D), Y6 = k(u0u1-c7D) ⇒ D ≠ 0 (else u0u1 = 0) and c6 = c7. D4 = 0 → 3;
else a54 = 0: Y12, Y13, Y4 give (4.1)-(4.3) [checked]; with u2 = 2(n+7)u1-(n+7)(n+8)u0 [checked]
u1·(4.2), u1·(4.3) reduce to -A2 = 0, u0·B2 = 0 and A2 - B2 = (6+2n)u0u1 ≠ 0 [checked]. Denominators: u1.
**Case 3** (D4 = 0, c6 = c7, c6D = u0u1). Y7 - Y14 = -k((c5+c6)D - 2u0u1) [checked] ⇒ c5D = u0u1 ⇒ c5 = c6
(D ≠ 0). Then X15 = X16 = 0 and Y16 - Y15 = u1R+u2S = kD ≠ 0 [checked]. Contradiction.
**Case 4** (B7a76 = 0). Y3, Y8 ⇒ c4D = c5D = u0u1 ⇒ c4 = c5. B7 = 0 → 5; else a76 = 0: Y17, Y18, Y3 give
A4 = 0, B4 = 0, A4 - B4 = (8+2n)u0u1 ≠ 0 [checked].
**Case 5** (B7 = 0, c4 = c5, c4D = u0u1). Y19 - Y2 = -k((c4+c6)D - 2u0u1) [checked] ⇒ c6D = u0u1; then
c4 = c5 = c6 and X15 = X16 = 0 ⇒ kD = 0, contradiction (as in case 3).

**Case 6** (PQ = 0, RS ≠ 0). M = (P+Q)²/((8+N)!(7+N)!)·[RS; V]·[1, -1], V = R²+2RS(N+7)+S²(N+7)(N+8),
and u_j = (P+Q)/(8-j+N)! [checked, both N]. So (3.1)-(3.3) read (RS + c4V)(1-c6) = (RS+c4V)(1-c7) =
(RS+c5V)(1-c7) = 0 (P+Q ≠ 0). Branches: c7 = 1, c6 = 1 → 7; c7 = 1, c6 ≠ 1, (5.1) RS + c4V = 0 → 9; c7 ≠ 1:
RS + c4V = RS + c5V = 0, V ≠ 0 (else RS = 0) ⇒ c4 = c5, then c6 = c7 → 8, c6 ≠ c7 → 10.
**Case 7** (c6 = c7 = 1). (Y5+Y6)|c7=1 and Y7|c6=c7=1 are nonzero multiples of
c4(N+8)(R+(N+7)S) - (4R+3(N+8)S) and of the same with c5 [checked]. (Butcher's "Y7 = Y5 + Y6 = 0" means
Y7 = 0 and Y5 + Y6 = 0.) R+(N+7)S ≠ 0, since otherwise 4R+3(N+8)S = -(N+4)S ≠ 0 [checked]. So c4 = c5 → 8.
**Case 8** (c4 = c5, c6 = c7). Y11, Y7, Y10 equal (P+Q)·(row·v) combinations [checked]: Y11 ∝ r1·v,
Y7 ∝ R r1·v + S r2·v, Y10 ∝ R r2·v + S r3·v, v = (1, -(c4+c6), c4c6) ≠ 0; S ≠ 0 gives r1·v = r2·v = r3·v = 0 and
det = 2(N+3)²(N+4) ≠ 0 [checked]. Butcher's "> 0" is not needed. Uses S ≠ 0 (not stated by Butcher).
**Case 9** (c7 = 1, c6 ≠ 1, (5.1)). B-cases with PQ = 0 other than F with c8 ≠ 1 have some c_i = 1 (i = 8,9,10)
and go to case 11. In F with c8 ≠ 1: X8X20 = X1X21 [checked] and
Y8Y20 - Y1Y21 = -(c10-1)²(c8-1)(n+7)(n+8)²·(c5V + RS)/(n+8)!² (N = n-1) [checked]. With (5.1): (c4 - c5)V = 0,
V ≠ 0 ⇒ c4 = c5 → 10. Denominators: 1-c10 (case F), 1-c8, V.
**Case 10** (c4 = c5, c6 ≠ c7, PQ = 0). B*^T = B6(c7-c6)B^TA - B7a76·B^T(c7-C), P* = B6(c7-c6)-(N+3)B7a76,
Q* = B7a76(1-c7). B*_6..B*_10 = 0 and the three sums vanish when c5 = c4 [checked, index]; moment values
I1 = (P+Q)e2, I3 = (P+Q)(Re2+Se3), I2 = (P+Q)(Re3+Se4) with e_j as in (5.2)-(5.4) [checked for B in
{B(c8=1), D, E, F} × D in {a,b,c}; words of length ≤ 6]. So e2 = e3 = e4 = 0 (S ≠ 0, P+Q ≠ 0), and
(N+7)(N+6)(5.2)+(N+8)(N+7)(5.4)-2(N+8)(N+6)(5.3) = -2(N+4)P*, then (N+6)(5.2)-(N+8)(5.3) = (N+3)(N+8)Q*
[checked]. P* = Q* = 0: if c7 ≠ 1 then B7a76 = 0, B6 = 0, so X1 = X6 = 0; Y1 ∝ R+(N+8)S and Y6 at
R = -(N+8)S ∝ (c7-1)S [checked] ⇒ c7 = 1. So c7 = 1.
Then some c_i = 1 (i ∈ {8,9,10}): otherwise case F, N = n-1. Y5-Y3-Y2 (c5 = c4) = (c7-c6)(c4(u2R+u3S) -
(3u1R+2u2S)) [checked]; with Y3 = 0 these give (5.5), (5.6), which are nonzero multiples of H2, H1
(H_j := b^T A^{4-j}(C-c4)D = [f(8-j), f(7-j), f(6-j)]·[3R, 2S-c4R, -c4S]) [checked]. H0 ≠ 0 and H3 ≠ 0:
the determinants of rows {0,1,2} and {1,2,3} are -2(n+7)(n+8)², -2(n+6)(n+7)²(n+8)³ (scaled) [checked],
and [3R, 2S-c4R, -c4S] ≠ 0 since R ≠ 0. The product F1F2 - F3F4 (four b-sums with weights c10-c_i, …) is 0 at
the index layer [checked] and its moment value satisfies
F1F2 - F3F4 + (n+1)ε6ε9ε10H0H3 = λ1H1 + λ2H2 with explicit λ1, λ2 whose only denominator is n+6
[checked, `butcher1985_case10_cert.log`; also Gröbner membership in `butcher1985_cases.log`]. So
ε6ε9ε10 = 0 with ε6 = 1-c6 ≠ 0: c9 = 1 or c10 = 1 → 11.
**Case 11** (c7 = 1, c6 ≠ 1, (5.1), some c_i = 1). X3X22 = X1X23 [checked]; Y3Y22 - Y1Y23 equals (5.7)
exactly; (5.7) - (u0ū1-ū0u1)(5.1) = 2Q̄·S·T·c4(n+7)(n+8)F²(R+(n+8)S) (N = n) or 2STc4(n+8)F²(R+(n+7)S)
(N = n-1) [checked] (Butcher writes the cancelled factor as c4R; it is c4S; both nonzero; c4 ≠ 0 by (5.1)).
So R = -(N+8)S; then (5.1) gives (c4-1)(N+8)S² = 0, c4 = 1; Y1 = 0 so X1 = 0. B7a76 = 0 ⇒ Y8 ∝ (c5-1)
⇒ c5 = 1 = c4 ⇒ Y2+Y3-Y5 ∝ (c6-1)(N+4) ≠ 0, contradiction; a54D4 = 0 ⇒ Y4 ∝ (c6-1), contradiction; so a65 = 0 and
Y22 = Y23 = 0 give P̄+2(n+7)Q̄ = (n+4)P̄+2(n+3)(n+7)Q̄ = 0 (⇒ 2(n+7)Q̄ = 0) or (n+7)(n+8)Q̄ = 1,
(n+3)(n+7)(n+8)Q̄ = n+5 (⇒ 2 = 0) [checked]. Contradiction.

**Case 12** (RS = 0, PQ ≠ 0). M = (R+S)²/((8+K)!(7+K)!)·[0;1]·[w1, w2], w1+w2 = PQ [checked]. Branches:
c4 = c5 = 0 → 13; c4 = 0, c5 ≠ 0, (6.1) w1 + c7w2 = 0 → 15; c4 ≠ 0: w2 ≠ 0 (else w1 = 0, PQ = 0) ⇒ c6 = c7 with
(6.1); c5 = c4 → 14; else: D* = (c5-c4)D5·AD - a54D4·(C-c4)D, R* = (c5-c4)D5 - (K+3-n)a54D4, S* = a54c4D4.
D*_1..D*_5 = 0 and the three sums vanish for c6 = c7 [checked, index]; J1 = (R+S)t1, J3 = (R+S)(Pt1+Qt2),
J2 = (R+S)(Pt2+Qt3) [checked for B in {A, C} × D in {b, c}; length ≤ 6]; so t1 = t2 = t3 = 0 (Q ≠ 0), and
the combinations give 2(n-K-4)R* = 0, -(K+8)(n-K-3)S* = 0 at R* = 0 [checked], n-K ∈ {0,1}: R* = S* = 0.
c4 ≠ 0 ⇒ a54D4 = 0 ⇒ (c5-c4)D5 = 0 ⇒ D5 = 0 ⇒ X1 = X3 = 0 ⇒ Y1 = Y3 = 0, which forces c4 = 0 (S = 0:
u0 = 0 so u1 ≠ 0, c4u1 = 0; R = 0: u1 = 0 so u2 ≠ 0, c4u2 = 0). Contradiction with c4 ≠ 0.
**Case 13** (c4 = c5 = 0). Y5 and Y2+Y3 at c4 = 0 are (15u0R+8u1S) - c7(3u1R+2u2S) and the same with c6
[checked]; 3u1R+2u2S ≠ 0 (otherwise also 15u0R+8u1S = 0, forcing two u_j = 0). So c6 = c7 → 14.
**Case 14** (c4 = c5, c6 = c7). (Y9, G1, G2) = (R+S)·scale·(matrix)·v [checked] with det -72 (S = 0) and -24
(R = 0) [checked]; v ≠ 0. Uses Q ≠ 0 for G1, G2 as in case 0.
**Case 15** (c4 = 0, c5 ≠ 0, (6.1)). X6X24 = X1X25 [checked]; Y6Y24 - Y1Y25 is a nonzero multiple of the
printed (6.5)/(6.6) [checked]; printed eq − (R̄+2(n+7)S̄)(6.1) = 2QS̄(c7-1)(n+7)(P+(n+8)Q) (K = n), and
printed eq − (1-(n+7)(n+8)S̄)(6.1) = -2Q(c7-1)(P+(n+7)Q) (K = n-1) [checked]. **Butcher omits that c7 ≠ 1 is
needed**; it follows from (6.1) (c7 = 1 would give PQ = 0). So P = -(K+8)Q; then (6.1) ∝ c7 ⇒ c7 = 0, Y1 = 0 ⇒
X1 = 0; B7a76 = 0 ⇒ Y8 ∝ c5 ≠ 0, contradiction; a54D4 = 0 ⇒ Y4 ∝ c6 ⇒ c6 = 0 = c7 ⇒ Y7-Y6-Y5 ∝
c5(P+(K+7)Q) ⇒ Q = 0, contradiction; a65 = 0 ⇒ Y24 = Y25 = 0: R̄+2(n+7)S̄ = 2R̄+3(n+7)S̄ = 0 (⇒ S̄ = 0) or
(n+7)(n+8)S̄ = 1, 3(n+7)(n+8)S̄ = 5 [checked]. Contradiction.
**Case 16** (PQ = 0, RS = 0). M = C·[0 0; 1 -1] with C = F²(P+Q)²(R+S)²·(product of n+k) ≠ 0 [checked, four
sub-cases]. So c4(1-c6) = c4(1-c7) = c5(1-c7) = 0. c4 = c5 = 0: Y3 ≠ 0 [checked] but X3 = 0; c6 = c7 = 1:
Y6 ∝ (N+3) ≠ 0 but X6 = 0; remaining: c4 = 0, c5 ≠ 0, c6 ≠ 1, c7 = 1. If c8 ≠ 1 and c10 ≠ 1 we are in F;
B*^T = (n+1)b^TA - b^T(c10-C) has B*_9 = -hyp_F = 0, B*_10 = 0 [checked]; (6.7) is 0 at the index layer
[checked] and its moment value is c5(1-c10)²(1-c8)(R+S)²/((K+6)!(K+7)!) ≠ 0 [checked, D-cases b, c, length ≤ 6].
So c8 = 1 or c10 = 1 and B̄ exists. X1X26 = X8X22, X1X27 = X4X24, X1X28 = X22X24 [checked]; the
corresponding Y identities give (6.8), (6.9) (after cancelling c5, c6-1 and nonzero constants) exactly as
printed [checked, four sub-cases]. **Printed (6.10) has 3(n+6)(n+7)(n+8)Q̄S̄ in the two off-diagonal
entries; the computed coefficient is 2(n+6)(n+7)(n+8)** (other entries agree) [checked]. Butcher's stated
multipliers applied to the printed (6.10) reproduce the printed (6.11) exactly; applied to the corrected
(6.10) they give 2(n+7)Q̄S̄, -2(n+7)(n+8)Q̄S̄ (twice), 2(n+7)Q̄, all nonzero, so his route also works
[independent check, butcher1985_blueprint_check.md]. Alternatively: solving (6.8) for P̄ (or Q̄) and (6.9) for R̄ (or
S̄) and substituting in the computed (6.10) gives -2(n+7)Q̄S̄, -2Q̄, -2S̄, -2/(n+6) in the four sub-cases
[checked]; all nonzero. Contradiction. (The Gröbner computation over Q(n) agrees.)

### Uses of ordering, reality, positivity, integrality
- p. 529 "three distinct zeros in (0,1)": not needed (step 4 of case 0).
- p. 530 Descartes' rule and g(7) < 0 < g(8): replaced by the finite check n ≤ 7 and positive coefficients
  of g(m+8); needs n ∈ ℕ (true integrality, not ordering on K).
- p. 533 det = 2(N+3)²(N+4) > 0: only ≠ 0 is needed; N ≥ -1 integer.
- Every "n+k ≠ 0", "(n+k)! ≠ 0" uses char K = 0 and n ∈ ℕ.
No other order, reality or positivity argument occurs.

## 5. "Uses only (1.3)?" — per-item verdict

Method: every moment identity is computed by expanding into words and evaluating only words of length
≤ 6, i.e. only conditions (1.3) (m ≤ 8); the evaluator raises on longer words. The index layer uses only
strict lower triangularity, c_1 = 0, and case hypotheses. No order-1 condition b^T1, no row-sum condition
c = A1 (beyond c_1 = 0) and no non-caterpillar tree condition is used anywhere.

| item | verdict |
|---|---|
| rows 1-28 (corrected W) | only (1.3); max word length 6 (5 for rows 10, 15, 16) |
| (2.1)-(2.4); (2.5) corrected | only (1.3) |
| case 0 | only rows 1-11 + polynomial algebra |
| cases 1-5 | only rows 1-8, 12-19 |
| cases 6-8 | only rows 1-11 |
| case 9 | only rows 1, 8, 20, 21 (+ (5.1) from rows 1-7) |
| case 10 | only rows 1-6 and B*-identities (length ≤ 6), H0-H3 and ε-factors (length ≤ 6) |
| case 11 | only rows 1-5, 8, 22, 23 |
| case 12 | only rows 1, 3 and D*-identities (length ≤ 6) |
| case 13 | only rows 2, 3, 5 |
| case 14 | only rows 2, 9, 10 |
| case 15 | only rows 1, 4-8, 24, 25 |
| case 16 | only rows 1, 3, 4, 6, 8, 22, 24, 26-28 and (6.7) factors (length ≤ 6) |

So Butcher's statement that the contradiction follows from (1.3) alone is confirmed for every item,
**with the corrected readings of rows 13, 16, 18, 20, 21** (as printed, rows 13, 20, 21 would need words of
length 7-8 and row 16 would be false). Cases 9, 12, 13, 16 in particular: only (1.3).

## 6. Polynomial-in-n facts and certificates
- Case 0: U·p + V·q = 96(n+2)²(n+3)g(n); U·p + V·β = 16(n+2)(n+3); explicit U, V in
  `lean/scripts/butcher1985_bezout.log` (script verifies the identity by expansion).
- g(n) ≠ 0 for n ∈ ℕ: values at 0..7 and g(m+8) = 17m³+403m²+2504m+1344.
- Case 10: λ1, λ2 (`butcher1985_case10_cert.log`), only denominator n+6.
- Fixed determinants (symbolic n): case 0 minor -24(n+6)(n+7)²(n+8)³; case 8 2(N+3)²(N+4); case 14 -72, -24;
  case 10 H-determinants; 2×2 determinants for "two u_j vanish ⇒ P = Q = 0".

## 7. Proposed Lean lemmas (namespace `RK.Butcher85`, over `[Field K] [CharZero K]`)

Infrastructure
1. `Op` (formal combination of words: `List (K × Word)` or `Word →₀ K`) with `Op.eval a b s`,
   `Op.mul`, `shiftC x`; `eval_mul`, linearity. Dep: Defs.
2. `dot_leftC`: `dot s (fun i => b i * nodes a i) v = dot s b (mulC a v)`; `dot_peelB` (adjoint of A over all s
   stages; `dot_mulA` exists with s-1). Dep: Peel.
3. `cat_eval`: under `Cat n 8 10 a b`, `Op.eval` of an op whose words have length ≤ 6 equals
   Σ coeff·lam w·catMom n (|w|+1). Dep: 1, 2.
4. `catMom_factorial` normal form: multiply by (n+8)! to get polynomials in n (`ifac` lemmas).
Definitions / zero patterns
5. `BCase` (A-F) as a sum type with hypotheses; `Bvec`, `P`, `Q`; lemma `BCase.exhaustive`; `B_zero_8_9_10`.
6. `DCase` (a-c), `Dvec`, `R`, `S`, `exhaustive`, `D_zero_1_2_3`; `PQ_ne` (one of P, Q nonzero), `RS_ne`.
7. `Bbar`, `Btil`, `Dbar` with existence of θ, φ and zero patterns.
Table 2.1
8. `rowW m`, `rowX m`, `rowY m`; `row_moment m : Cat n 8 10 a b → rowW m = rowY m` (28 lemmas; each by
   `cat_eval` + `ring`/`field_simp`); `row_index m : hyps → rowW m = rowX m` (by `Finset.sum_range_succ`
   expansion and the zero patterns).
Cases
9. `case0` with sub-lemmas `M_bilinear`, `detM`, `vieta_312`, `QP_ratio` (Bézout β), `quintic`, `g_ne_zero`.
10. `case1` … `case5`, `case6_split`, `case7`, `case8`, `case9`, `case10_Pstar`, `case10_c7`,
    `case10_eps` (λ-certificate), `case11`, `case12_split`, `case12_Dstar`, `case13`, `case14`, `case15`,
    `case16_Bstar`, `case16_final`.
11. `not_cat_8_10 : ∀ n a b, ¬ Cat n 8 10 a b` assembling 9-10 by the case tree of §4.

Effort estimate (rough, not measured): infrastructure 1-4 ≈ 400-800 lines; definitions 5-7 ≈ 300 lines;
Table 2.1 ≈ 56 lemmas, mostly automatic once 3 exists (the moment side is `ring` on expressions with up
to 20 words; the index side expands sums of depth ≤ 5 over 10 stages — check `simp` performance early,
or prove a generic "chain" lemma); cases ≈ 1500-2500 lines with `linear_combination` certificates generated
by the scripts. Total perhaps 3000-4500 lines. The biggest risks are elaboration time of large `ring`
goals (case 0 quintic, case 10 ε step) and the index-layer sums.

## 8. Gaps and doubts
- All checks are sympy computations; they are not proofs, but each is a polynomial identity that Lean can
  recheck. The Gröbner checks are cross-checks only; the explicit certificates are the intended inputs.
- My readings of rows 13, 16, 18, 20 and (6.10) differ from the print; each is justified by computation
  (the printed form is false or out of range), not by an erratum from the author. I did not find a published
  erratum (not searched online).
- Case 16: the only misprint is the off-diagonal coefficient in (6.10). (Corrected by the independent
  check: Butcher's multipliers do reproduce the printed (6.11) from the printed (6.10), and work with the
  corrected (6.10).) §4 gives both his route and an explicit substitution.
- The case-0 step "rank of (3.12)" is replaced by the column 2-4 minor; equivalent and simpler.
- I did not re-check the definitions transcribed from p. 522-524 against a second copy of the paper.
