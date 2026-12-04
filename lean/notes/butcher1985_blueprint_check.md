# Independent check of `butcher1985_blueprint.md` (Butcher 1985, Cat_n(8,10) empty)

Checker: second independent checker (2026-12-04), continuing a first checker that was stopped by an API
error. Neither checker used the blueprint's own scripts (`butcher1985_*.py`); the first checker wrote
its own engine `lean/scripts/check1985_engine.py` (operators = noncommutative polynomials in A, C;
moments taken from the Lean definitions `lam`, `catMom` in `Defs.lean`, times (n+8)!; any word of length
> 6, i.e. outside `Cat n 8 10`, raises an error), and I reused that engine.
Paper read as page images (`literature/1985nonexistence.pdf`, pp. 523, 526-527, 532-540).

Notation: Y_m, X_m, W_m, B, D, P, Q, R, S, B̄, B̃, D̄, N, K as in the blueprint; "(n+8)!-scaled" means
multiplied by (n+8)! so that all moments are polynomials in n.

## 0. What the first checker's logs establish

(`lean/scripts/check1985_{table,index,case0,cases}.log`; `check1985_cases2.py` was written but never run
to completion; I did not use its output.)

- Dictionary: Lean `lam w * catMom n (|w|+1)` equals Butcher's (1.3) right side for all 127 words of
  length ≤ 6 (symbolic n).
- Table 2.1, moment layer: W_m = Y_m for all 28 rows with the corrected readings (rows 13, 18 with b, row 16
  with B, rows 20, 21 with B̃), all case combinations, maximal word length 6. Printed variants: row 13
  with B needs the word AAAAACAA (length 8); row 20 with B̄ needs CCCAAAA (length 7); row 16 with b and
  row 18 with A³ give W ≠ Y.
- Table 2.1, index layer: all 28 rows OK with B_8 = B_9 = B_10 = 0, D_1 = D_2 = D_3 = 0, and the stated
  hypotheses; zero patterns of all B-, D-cases, B̃, B̄, D̄ (generic tableau, c_1 = 0, c otherwise free).
- Case 0: (3.1)-(3.5), (3.12) and its minor, p(t), the β-step, the quintic, and
  Res_x(p, q) = -13824 (n+2)^4 (n+3)^2 (n+6)^3 (n+7)^4 (n+8)^2 g(n), g(n) = 17n³-5n²-680n-1600, with g < 0
  on 0..7 and g(m+8) = 17m³+403m²+2504m+1344.
- Cases 1-9, 11-16: the identities quoted in the blueprint for these cases (`check1985_cases.log`),
  including the case-3 subcases, the 2×2 determinants for "two u_j vanish ⇒ P = Q = 0", the case-8
  matrix and determinant, case-9 product, case-11 (5.7) and its reduction, case-12 M-form, case-15
  (6.5)/(6.6) and its reduction, case-16 M-form and the Y3, Y6 values.

## 1. Check 0: my own Y-values (`check1985b_common.py`, `check1985b_rows.py`, log `check1985b_rows.log`)

To avoid depending on anybody's transcription of the Y-column, I compute Y_m directly from the W-column
operators, with the abstract forms
B^T ≃ b^T(PA² + QA), B̄^T ≃ b^T(A³ + P̄A² + Q̄A), B̃^T ≃ b^T(P̃A + Q̃), D ≃ (RA + S)c, D̄ ≃ (A² + R̄A + S̄)c.
Verified: (i) concrete case operators (B-cases A-F, b, B̄, B̃ against D-cases a-c, c, D̄) give the same
moment as the abstract form for every middle word of Table 2.1 (741 triples in range); (ii) the resulting
Y_m agree with the printed Y-column as transcribed by the first checker (all 28 rows, rows 20, 21 with ũ);
(iii) every row, with its own left/right kinds, uses words of length ≤ 6 only.
All later checks use these Y-values or direct operator evaluation.

## 2. Case 10 (`check1985b_case10.py`, log `check1985b_case10.log`) — verified

Hypotheses: PQ = 0, RS ≠ 0, c4 = c5, c6 ≠ c7.
- **Index layer.** With B_8..B_10 = 0 (B_1..B_7 free), generic strictly lower triangular A, c_1 = 0,
  B*_j = B6(c7-c6)Σ_i B_i a_ij - B7a76·B_j(c7-c_j) has B*_6 = … = B*_10 = 0, and the three sums
  Σ B*_i(c_i-c4)a_ij a_jk c_k, Σ B*_i(c_i-c4)D_i, Σ B*_i(c_i-c4)a_ij D_j vanish at c5 = c4 (D_1..D_3 = 0). ✔
- **Moment layer.** For each B-case with PQ = 0 (B with c8 = 1, D, E, F) and each D-case (a, b, c), with
  B6, B7a76 as free scalars: each sum equals **(P+Q) times** Butcher's printed right-hand side (p. 533),
  words of length ≤ 6. Butcher's printed right sides omit the factor P+Q; the blueprint's
  "I1 = (P+Q)e2 …" includes it. Harmless (P+Q ≠ 0). ✔
- (5.2)-(5.4) are the (N+8)!-, (N+7)!-, (N+6)!-scaled printed right sides; the third and second sums are
  R·(5.2) + S·(5.3)/(N+7) and R·(5.3)/(N+7) + S·(5.4)/((N+6)(N+7)) (scaled). So (5.2) = 0, then S ≠ 0 gives
  (5.3) = 0, (5.4) = 0. ✔ Combinations: (N+7)(N+6)(5.2)+(N+8)(N+7)(5.4)-2(N+8)(N+6)(5.3) = -2(N+4)P*;
  at P* = 0, (N+6)(5.2)-(N+8)(5.3) = (N+3)(N+8)Q*. N ≥ -1, so N+3, N+4, N+8 ≠ 0. ✔
- c7 = 1: if c7 ≠ 1, Q* = 0 gives B7a76 = 0, then P* = 0 gives B6(c7-c6) = 0, B6 = 0 (c6 ≠ c7); X1 = X6 = 0.
  Y1 = (P+Q)-multiple of R+(N+8)S; at R = -(N+8)S, Y6 = P·S(c7-1)(n+8) (N = n) or Q·S(c7-1)(n+7)(n+8)
  (N = n-1). So c7 = 1, contradiction. ✔ (Uses S ≠ 0, P+Q ≠ 0.)
- If none of c8, c9, c10 is 1 the B-case must be F (B needs c8 = 1 when PQ = 0; D, E have c10 = 1; A, C have
  PQ ≠ 0), so P = 0, N = n-1, Q = 1-c10 ≠ 0. Y3 = Q·H1 and Y5-Y3-Y2 = Q(c6-1)·H2 at c5 = c4, c7 = 1; (5.5) =
  -H2/((n+7)(n+8)), (5.6) = -H1/(n+8) ((n+8)!-scaled). So H1 = H2 = 0 (Q ≠ 0, c6 ≠ 1 = c7). ✔
- H_j: concrete D-cases agree with the abstract form and with the printed values H0..H3 (p. 534). H_j =
  [f(8-j), f(7-j), f(6-j)]·[3R, 2S-c4R, -c4S]; determinants of rows {0,1,2}, {1,2,3}: -2(n+7)(n+8)²,
  -2(n+6)(n+7)²(n+8)³ (scaled). So H0 = 0 or H3 = 0 would force [3R, 2S-c4R, -c4S] = 0, R = 0. ✔
- **ε-product.** With Butcher's weights (1-c_i-ε10 = c10-c_i, 1-c_i-ε9 = c9-c_i, 1-c_j-ε6 = c6-c_j):
  F1 = b^T(c10-C)A³(C-c4)D, F2 = b^T(c10-C)(c9-C)A(c6-C)(C-c4)D, F3 = b^T(c10-C)(c9-C)A²(C-c4)D,
  F4 = b^T(c10-C)A²(c6-C)(C-c4)D (words of length ≤ 6). Index layer (generic b, A, c, D_1..D_3 = 0, c5 = c4):
  each F_k is the single term printed on p. 535 and F1F2 - F3F4 = 0 (no use of c7 = 1). ✔
  Moment layer: T := F1F2 - F3F4. **T + (n+1)ε6ε9ε10 H0H3 lies in the ideal (H1, H2) of
  Q(n)[R, S, c4, c6, c9, c10]** (Gröbner reduction), and T - (n+1)ε6ε9ε10H0H3 does not (sign check). I
  found my own explicit λ1, λ2, polynomial in R, S, c4, c6, c9, c10 with only denominator n+6, and checked
  T + (n+1)ε6ε9ε10H0H3 = λ1H1 + λ2H2 exactly. This confirms the blueprint's claim (with Butcher's sign
  conventions for F2, F4; with (C-c6) in place of (c6-C) in F2 and F4 the sign flips).
  Note: a certificate must be polynomial in c4. Over Q(n, c4, …) every quadratic form in R, S lies in
  (H1, H2), because H1 = H2 = 0 with (R, S) ≠ 0 forces Δ(c4) := c4²(n+6)(n+7) - 6c4(n+6) + 6 = 0
  (up to the factor -(n+7)(n+8)²); the first solution sympy returned had denominator c4(n+6)-2, which I
  removed by using the one-parameter freedom (λ1, λ2) + t(H2, -H1). The blueprint's statement "only
  denominator is n+6" is the right condition; Lean should check exactly that form.
- Conclusion (n+1)ε6ε9ε10H0H3 = 0, ε6 ≠ 0 (c6 ≠ c7 = 1), H0H3 ≠ 0 ⇒ c9 = 1 or c10 = 1, contradicting the
  assumption that none of c8, c9, c10 is 1; hence some c_i = 1 and case 11 applies (c7 = 1, c6 ≠ 1, and (5.1)
  holds because case 10 is reached with c7 = 1 only from case 9). ✔
- Butcher's printed intermediate "(n+1)H0·((n+1)(n+2)(n+4)H0 - ε6ε9ε10H3) - …" is not dimensionally
  consistent with my normalization; I did not try to reproduce it. Only its end value matters, and that is
  what the certificate verifies.

## 3. Case 12 (`check1985b_case12.py`, log `check1985b_case12.log`) — verified

Hypotheses: RS = 0, PQ ≠ 0.
- M-form: (3.1), (3.2), (3.3) = (nonzero)·c4(w1+c6w2), c4(w1+c7w2), c5(w1+c7w2) with w1+w2 = PQ, and (6.1) is
  exactly w1 + c7w2 = 0 (both K). The split (c4 = c5 = 0 → 13; c4 = 0 ≠ c5 with (6.1) → 15; c4 ≠ 0 ⇒ c6 = c7
  since w2 = 0 would give PQ = 0; then c5 = c4 → 14, else the D* argument) is exhaustive. ✔
- Index layer: D*_i = (c5-c4)D5 Σ_j a_ij D_j - a54D4(c_i-c4)D_i has D*_1..D*_5 = 0 (D_1..D_3 = 0), and
  Σ b_i a_ij a_jk a_kl(c7-c_l)D*_l, Σ B_i(c7-c_i)D*_i, Σ B_i a_ij(c7-c_j)D*_j vanish at c7 = c6
  (B_8..B_10 = 0). ✔
- Moment layer (B-cases A, B, C × D-cases b, c, D5 and a54D4 free scalars, R* = (c5-c4)D5-(K+3-n)a54D4,
  S* = a54c4D4): each sum is **(R+S) times** the printed right side (pp. 536-537; the printed right sides
  omit the factor R+S, the blueprint includes it); max word length 6. The printed "S*(K+6)!" in the third
  sum is a misprint for S*/(K+6)!. ✔
- (6.2)-(6.4) are the scaled right sides; J1 gives (6.2) = 0, then Q ≠ 0 gives (6.3) = (6.4) = 0. ✔
  (K+7)(K+6)(6.2)+(K+8)(K+7)(6.4)-2(K+8)(K+6)(6.3) = 2(n-K-4)R* (= -8R* or -6R*), and at R* = 0,
  (K+6)(6.2)-(K+8)(6.3) = -(K+8)(n-K-3)S* (= 3(n+8)S* or 2(n+7)S*). So R* = S* = 0. ✔
- c4 ≠ 0 ⇒ a54D4 = 0 ⇒ (c5-c4)D5 = 0 ⇒ D5 = 0 ⇒ X1 = X3 = 0 ⇒ Y1 = Y3 = 0. Y1 = 0 gives P = -(K+8)Q, and then
  Y3 = QRc4(n+8) (S = 0) or QSc4(n+7)(n+8) (R = 0), so c4 = 0: contradiction. ✔

## 4. Case 16 and the (6.10)/(6.11) step (`check1985b_case16.py`, log `check1985b_case16.log`)

Hypotheses: PQ = 0, RS = 0; four subcases (P≠0 or Q≠0) × (R≠0 or S≠0).
- M-form: (3.1), (3.2), (3.3) = (nonzero constant)·c4(c6-1), c4(c7-1), c5(c7-1) in all four subcases. So
  c4 = c5 = 0, or c6 = c7 = 1, or (c4 = 0, c5 ≠ 0, c7 = 1, c6 ≠ 1); this split is exhaustive. Y3 at c4 = c5 = 0
  and Y6 at c6 = c7 = 1 are nonzero (3PR, 2PS(n+8), …; -(n+3)PR, …) while X3 = X6 = 0. ✔
- If c8 ≠ 1 and c10 ≠ 1 the B-case is F (the only PQ = 0 case without c8 = 1 or c10 = 1). B*_9 = -(hyp F) = 0,
  B*_10 = 0 (index). (6.7) at the index layer (generic B* with B*_9 = B*_10 = 0, D_1..D_3 = 0): each of the four
  sums is the single printed term and the combination is 0. ✔ Moment value (D-cases b, c; word length ≤ 6):
  c5(1-c10)²(1-c8)(R+S)²/((K+6)!(K+7)!), as printed and as in the blueprint; nonzero since c5 ≠ 0. ✔
  *Paper misprints (do not affect the blueprint)*: in Butcher's displayed factors on p. 539 the third and
  fourth factors have the wrong overall sign (product unchanged), and the last term of the first factor
  should be (1-c8)(1-c5)/(K+5)!, not (1-c8)/(K+5)!; with the factors as printed the product is not the
  printed final value, with the correction it is.
- Index layer: W1W26 = W8W22, W1W27 = W4W24, W1W28 = W22W24 hold with B_8..10 = 0, B̄_7..10 = 0 (c7 = 1),
  D_1..3 = 0, D̄_1..4 = 0 (c4 = 0). ✔
- (6.8), (6.9): Y1Y26-Y8Y22 and Y1Y27-Y4Y24 at c4 = 0, c7 = 1 are ±(printed (6.8), (6.9)) times factors
  from {P or Q, R or S, c5, c6-1, n+k}, all nonzero in this branch. All eight entries agree with the print. ✔
- **(6.10).** Y1Y28-Y22Y24 = -(P or Q)(R or S)(n+8)·[core]. The core equals the printed (6.10) in the two
  diagonal subcases (P≠0,R≠0 and Q≠0,S≠0); in the two off-diagonal subcases it equals the printed entry
  **with 3(n+6)(n+7)(n+8)Q̄S̄ replaced by 2(n+6)(n+7)(n+8)Q̄S̄** (up to sign). This confirms the blueprint. ✔
- **(6.11).** Applying Butcher's stated multipliers to the *printed* (6.10) reproduces the printed (6.11)
  exactly in all four subcases (2(n+7)Q̄S̄, (n+4)(n+7)(n+8)Q̄S̄, (n+4)(n+7)(n+8)Q̄S̄, 2(n+7)Q̄). So the
  blueprint's remark "the printed (6.11) does not match either version" is **not correct**: (6.11) is
  consistent with the printed (6.10); only (6.10) has the wrong coefficient. With the computed (6.10),
  Butcher's multipliers give 2(n+7)Q̄S̄, -2(n+7)(n+8)Q̄S̄, -2(n+7)(n+8)Q̄S̄, 2(n+7)Q̄, all still nonzero, so
  Butcher's own route also survives the correction. ✔
- The blueprint's substitution (solve (6.8) for P̄ or Q̄, (6.9) for R̄ or S̄, substitute into the computed
  (6.10)) gives -2(n+7)Q̄S̄, -2Q̄, -2S̄, -2/(n+6) in the four subcases, all nonzero (Q̄ ≠ 0, S̄ ≠ 0 by the
  choice of θ, φ). ✔ Contradiction in all four subcases.

## 5. Cases 8, 9, 13, 15: implications and divisions (`check1985b_cases_misc.py`, log `check1985b_cases_misc.log`)

- **Case 8** (PQ = 0, RS ≠ 0, c4 = c5, c6 = c7; X7 = X10 = X11 = 0 by the index layer). With r_i the rows of
  Butcher's matrix (N = n or n-1) and v = (1, -(c4+c6), c4c6): Y11 = P·r1·v (or (n+8)Q·r1·v),
  Y7 = p R r1·v + q S r2·v, Y10 = p' R r2·v + q' S r3·v with q = (n+8)P or (n+7)(n+8)Q, q' = (n+7)(n+8)P or
  (n+6)(n+7)(n+8)Q. Divisions: P+Q ≠ 0, S ≠ 0 (RS ≠ 0), naturals n+k; det = 2(N+3)²(N+4) ≠ 0 (N ≥ -1 is an
  integer, no ordering needed); v ≠ 0 since its first entry is 1. ✔ (Blueprint: "uses S ≠ 0" — correct.)
- **Case 9** (B-case F, c8 ≠ 1; other PQ = 0 B-cases have some c_i = 1 and go to case 11). Index layer
  X8X20 = X1X21 with B̃_8..10 = 0 ✔. Y8Y20 - Y1Y21 = -(c10-1)²(c8-1)(n+7)(n+8)²·(c5V + RS) (scaled, N = n-1).
  Divisions: 1-c10 ≠ 0 (hypothesis of case F), 1-c8 ≠ 0 (branch), n+7, n+8. With (5.1), (c5-c4)V = 0, and V ≠ 0
  because V = 0 together with (5.1) gives RS = 0. So c4 = c5 → case 10 (c6 ≠ 1 = c7, so c6 ≠ c7). c7 = 1 is not
  used in this step. ✔
- **Case 13** (PQ ≠ 0, RS = 0, c4 = c5 = 0; X2 = X3 = X5 = 0). Y5 = K0 + c7K1, Y2+Y3 = K0 + c6K1; if K1 = 0 then
  K0 = 0, and (K0, K1) as linear forms in (P, Q) have determinant 45R²(n+8) (S = 0) or 16S²(n+7)(n+8)² (R = 0),
  so P = Q = 0, impossible. Hence K1 ≠ 0 and c6 = c7 → case 14. ✔ Division: K1 (proved nonzero).
- **Case 15** (PQ ≠ 0, RS = 0, c4 = 0, c5 ≠ 0, (6.1)). Index layer X6X24 = X1X25 with D̄_1..4 = 0 (c4 = 0) ✔.
  Y6Y24 - Y1Y25 = R(n+8)·(6.5) (K = n) or -S(n+8)·(6.6) (K = n-1). (6.5) - (R̄+2(n+7)S̄)(6.1) =
  2QS̄(c7-1)(n+7)(P+(n+8)Q); (6.6) - (1-(n+7)(n+8)S̄)(6.1) = -2Q(c7-1)(P+(n+7)Q). Divisions: R or S (nonzero
  one), Q, S̄ (≠ 0 by the choice of φ), n+7, and **c7-1: nonzero because (6.1) at c7 = 1 reads PQ = 0** —
  Butcher does not say this; the blueprint does. Then (6.1) at P = -(K+8)Q is -(K+8)Q²c7, so c7 = 0
  (divide by Q², K+8). Y1 = 0 identically there, so X1 = 0, and the three sub-branches: B7a76 = 0 ⇒ Y8 =
  QRc5(n+8) or QSc5(n+7)(n+8) ≠ 0 (c5 ≠ 0); a54D4 = 0 ⇒ Y4 ∝ c6 ⇒ c6 = 0 = c7 ⇒ Y7-Y6-Y5 = 4QRc5(n+8) or
  3QSc5(n+7)(n+8) ≠ 0; a65 = 0 ⇒ Y24 = Y25 = 0, whose only common solution is R̄ = S̄ = 0 (K = n) or none
  (K = n-1). ✔ Every division is by a quantity proved nonzero over a field of characteristic 0.

## 6. Case tree: exhaustiveness and absence of cycles

B-cases (p. 522-523): {b10a109(1-c10) ≠ 0} = A ∪ F (split by b9(c10-c9) = (n+1)b10a109); {b10a109 = 0, c10 ≠ 1} = B;
{c10 = 1} = C ∪ E (b9(1-c9)a98 ≠ 0, split by the E equation) ∪ D (b9(1-c9)a98 = 0). Exhaustive. P, Q as defined:
PQ = 0 exactly in B with c8 = 1, D, E, F, and never P = Q = 0 (A, C by hypothesis; B: P = n+2; D: P = n+1; E: Q =
(n+1)(1-c9) with b9(1-c9)a98 ≠ 0; F: Q = 1-c10 with b10a109(1-c10) ≠ 0). D-cases a, b, c exhaustive; R = S = 0
never (case a: R, S ≠ 0 since a32c2 ≠ 0 gives c2 ≠ 0; c: S = c2 ≠ 0). ✔ (checked by reading p. 522-523)

Top level: det M ∝ P Q² R S² (u0R+u1S) (first checker, case 0 log). So
- PQRS ≠ 0, u0R+u1S ≠ 0 → case 0 (contradiction);
- PQRS ≠ 0, u0R+u1S = 0 → case 1 → {a65 = 0: contradiction; a54D4 = 0 → 2 → {D4 = 0 → 3 (contra); a54 = 0: contra};
  B7a76 = 0 → 4 → {B7 = 0 → 5 (contra); a76 = 0: contra}};
- PQ = 0, RS ≠ 0 → 6 → {c6 = c7 = 1 → 7 → 8; c7 = 1 ≠ c6 → 9; c7 ≠ 1 ⇒ c4 = c5 → {c6 = c7 → 8; c6 ≠ c7 → 10}};
  8: contra; 9 → {some of c8, c9, c10 = 1 → 11; F with c8 ≠ 1 → 10}; 10 → {c7 ≠ 1: contra; c7 = 1 and none of
  c8, c9, c10 = 1: contra (ε step); else → 11}; 11: contra;
- PQ ≠ 0, RS = 0 → 12 → {c4 = c5 = 0 → 13 → 14; c4 = 0 ≠ c5 → 15; c4 ≠ 0 ⇒ c6 = c7 → {c5 = c4 → 14; else contra}};
  14, 15: contra;
- PQ = 0, RS = 0 → 16 → three branches, all contra.
Every arrow goes to a higher-numbered case, so there are no cycles; every leaf is a contradiction. Each
target case's hypotheses are met on entry: in particular case 11 needs c7 = 1, c6 ≠ 1, (5.1), some c_i = 1
(from 9 directly; from 10, c6 ≠ c7 = 1, and (5.1) holds on both entries to case 10 — from case 6 with c7 ≠ 1
(5.1) is one of the derived equations, from case 9 it is a hypothesis); case 14 needs c4 = c5, c6 = c7,
PQ ≠ 0, RS = 0 (from 12 and from 13). Case 1's three-way split of B7a76a65a54D4 = 0 uses only that a
field has no zero divisors. ✔

## 7. Row 21 (B̃ vs B̄) and the reading notes

At 1000 dpi (p. 526): row 20's W is printed with **B̄** and its X with B7 (no decoration); row 21's W is
printed with **B̃** (tilde) and its X with B̃7. So the blueprint's table entry (rows 20 and 21 both B̃) is
correct, but its reading note "Rows 20 (and the decoration in 21) are printed with B̄" is, in my reading of
this scan, wrong for row 21: only row 20 (W column, B̄; X column, B7) is misprinted. Independently of the
glyph: row 21 with B̄ would need words of length 7 (B̄ contributes three letters), and Y20, Y21 use ũ; case 9
uses X20, X21 with B̃. My Y20, Y21 (B̃, abstract form P̃A + Q̃) equal the printed ũ-formulas ✔.

## 8. Uses outside (1.3), of c = A1, of ordering or positivity (for the parts I checked)

- Every moment evaluation went through the first checker's engine, which raises on any word of length > 6;
  none was raised in my scripts. So cases 8-10, 12, 13, 15, 16 (all auxiliary sums B*, D*, H_j, the ε
  factors, the (6.7) factors) use only conditions (1.3) (Cat n 8 10 words). Order-1 condition b^T1: not used.
- Index-layer computations used a generic strictly lower triangular A, free c_2..c_10, c_1 = 0, and the
  zero patterns; c = A1 (row sums) was never imposed.
- Positivity/ordering: none needed in these cases. Butcher's "2(N+3)²(N+4) > 0" (case 8) only needs ≠ 0;
  case 12 needs n-K-4, n-K-3 ≠ 0, i.e. K ∈ {n, n-1} (integrality, not order); all other nonzero factors are
  n+k, N+k, K+k with k large enough that they are positive integers, cast to a field of characteristic 0.

## 9. Verdict

The blueprint is **sound** for everything I checked (cases 8, 9, 10, 12, 13, 15, 16, the case tree, row 21,
and uses of (1.3) only). Needed fixes are to wording, not to the mathematics:
1. §4 case 16: "The printed (6.11) does not match either version" is wrong. With Butcher's stated
   multipliers, the printed (6.10) gives exactly the printed (6.11); the only misprint is the coefficient 3
   (should be 2) in the off-diagonal entries of (6.10). With the corrected (6.10), Butcher's multipliers give
   2(n+7)Q̄S̄, -2(n+7)(n+8)Q̄S̄, -2(n+7)(n+8)Q̄S̄, 2(n+7)Q̄, all nonzero, so his route also works. The blueprint's
   substitution route is also correct.
2. §3 reading notes: row 21's W is printed with B̃ (tilde), not B̄, in this scan; only row 20 (W: B̄, X: B7)
   is misprinted.
3. Optional precision in §4 case 10: the λ-certificate must have coefficients polynomial in c4 (only
   denominator n+6 — as the blueprint says); a certificate over Q(n, c4, …) would be vacuous, because every
   quadratic form in R, S is in (H1, H2) over that field. Also, Butcher's printed right sides for the
   B*- and D*-sums (cases 10, 12) omit the factors P+Q and R+S (the blueprint includes them).
4. Paper misprints not mentioned in the blueprint (harmless): in the displayed factors of (6.7) on p. 539
   the last term of the first factor should be (1-c8)(1-c5)/(K+5)!, and the third and fourth factors have
   the wrong sign (the product is unchanged); the third D*-sum prints "S*(K+6)!" for S*/(K+6)!.

## 10. What I did not check

- Cases 0-7, 11, 14 were not recomputed by me; I rely on the first checker's logs (§0). My own Y-table
  (§1) agrees with theirs, and case 8, 13, 15 identities reproduce theirs.
- The explicit Bézout certificates U, V in the blueprint's `butcher1985_bezout.log` were not checked by
  either checker; the first checker checked the resultants (which imply that such certificates exist with
  the stated right-hand sides up to constant factors), not the specific U, V.
- The blueprint's own scripts (`butcher1985_*.py`) and `butcher1985_case10_cert.log` were not run or
  compared; my λ1, λ2 are my own and need not coincide with theirs (λ is unique only up to multiples of
  (H2, -H1)).
- The paper's pp. 524-525 ((2.1)-(2.5), definitions of ū, ũ) and pp. 528-531 (cases 0-5) were not reread by
  me; nor the Lean dictionary (§1 of the blueprint) beyond what the first checker's engine encodes.
- All computations are sympy; they are not proofs, but each is a polynomial identity Lean can recheck.
