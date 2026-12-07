# Independent check of "Cat(9,12) is empty over every field of characteristic 0"

Date: 2026-12-07. Objects: `realization/order9/PROOF.md`, `realization/order9/SHARED.md`. Notation as there: datum (A, C, eta, b); words w in A, C with exact model w^;
S_k, E_k, F_k (columns), T_k (rows b w); F'_k = rows of T_k of weight 0; `<f> = int_0^1 f`; tP_k = t * (polynomials of degree <= k); "(3/2)" = `writeup/three_halves/caterpillar_stage_bound.tex`.
Labels: [P] re-derived here by hand; [X] computed exactly in characteristic 0; [F] exact in a finite field; [M] exact method reduced modulo a 61-bit prime; [N] high-precision numerical.

## Verdict

**PROOF.md: correct. I found no gap and no wrong step.** The fixes in Section 8 are expository; none changes the argument. The two that a paper needs are fix 1 (write out Lemma 1 for data) and fix 2 (the two cases of Step 6 are preserved by the reflection).

**SHARED.md: Lemmas A-D and the (8,10) proof are correct.** One remark claims slightly too much (fix 5): at (10,14), Section 2.3 of NOTES is not entirely unnecessary, since its count dim F_4 <= 3 is still needed.

**Consequence s >= p+4 for all p >= 9: correct**, for tableaux with c = A1 and unweighted conditions (Section 7).

**A result that came out of the check [F]: the theorem is false in characteristic 139.** `tableau_F139sq.txt` is an explicit 12-stage tableau with c = A1 over the field with 139^2 elements that satisfies all 256 conditions. It satisfies every statement of
Steps 1-5 and the first part of Step 6, so these are tested at 12 stages itself, not only on methods with more stages. Only the last line of Step 6 fails there (4448 = 2^5 * 139). So that arithmetic cannot be avoided by a characteristic-free argument.

This is a check by hand and by exact computation, not a formal verification.

## 1. Step table

| Step | Status | How checked |
|---|---|---|
| Datum, S_k, identity (1), weights | correct | [P] |
| Lemma 1: separation, growth, count, for data | correct; changes to (3/2) should be written out (fix 1) | [P] Section 2; [M],[N] 113 data |
| Lemma 1: spanning, irreducibility | correct | [P] Section 2 |
| Lemma 2 | correct (true for every r) | [P]; [F] every prefix over F_7 |
| Lemma 3 (a) | correct | [P] Section 3; [X] five sparse openings; [F] 15360 sparse openings over F_7, none separated |
| Lemma 3 (b) | correct, all zero patterns covered | [P]; [F]; 19 data [M],[N] |
| Lemma 4 | correct | [P]; [F]; 19 data |
| Lemma 5 | correct | [P] Section 4; equality at the F_{139^2} tableau |
| Reflection | correct, all hypotheses hold | [P] Section 4; 56 reflected data in `logs/methods.log` |
| Step 5: g, om, v_7, x_6, commutator, ordered ending | correct | [P] Section 5; [X] `elimination.py`; [F] `char139.py` |
| Step 6: (2), both cases, elimination | correct, including all degenerate values | [P] Section 6; [X] `elimination.py` |
| Part II, III | correct; two clarifications (fixes 6, 7) | author's three scripts rerun: output identical to the logs |
| SHARED, Lemmas A-D, (8,10) | correct | [P],[X] Section 7 |

## 2. Lemma 1 for data [P]

No entry of eta after the first is assumed nonzero. Here p = 9, q = 4, m = 0, Y = I - C, b_s the last nonzero entry of b.

- **Separation, k <= 4.** (0,P) in S_k gives P(0) eta_1 = 0, so P = tQ with Q in P_{k-1}. Testing with b C^a, 0 <= a < k (lengths k+a <= 7), gives <t^{a+1} Q> = 0, so Q = 0. Hence dim E_k = k+1+dim F_k.
- **F_1 = 0** uses A eta = C eta: S_1 is spanned by (eta,1) and (C eta,t). The text does not list this among the facts used.
- **Growth.** d = AC eta - C^2 eta/2 is in F_2. If d = 0, then z = C eta is supported where c != 0 and z = 2C^+Az, so z = 0, against b C eta = 1/2. If F_j = F_{j+1}, 2 <= j <= 3, then F_j is invariant under A, C, and C^+ (a polynomial in C), so z is in F_j and (0,t) is in S_j:
  not separated. A zero of eta can only make entries of z vanish; nothing divides by eta_i.
- **Rows.** h_1 = bA - bY, h_2 = 2bYA - bY^2, V_0 = <h_1>, V_{j+1} = V_j + V_jA + V_jY + <h_2>. The weights are (1-t)-(1-t) = 0 and 2 int_t^1 (1-s) ds - (1-t)^2 = 0. So V_j is contained in T_{j+1}, has weight 0, and V_jE_k = 0 for j+k+2 <= 9.
  At a plateau V_i = V_{i+1}, the rows bY - 2bYAY^+ and then bY lie in V_i, against V_i eta = 0 (i <= 7) and bY eta = 1/2. So dim V_j >= j + [h_1 != 0]. Neither generator involves eta except through V_i eta = 0.
- **h_1 != 0:** V_3 kills E_4, so s >= 4 + 5 + dim F_4.
- **h_1 = 0:** entry s gives b_s(1-c_s) = 0, so c_s = 1 and Ae_s = Ye_s = 0; V_3 is built from h_2 alone and kills e_s. If (e_s,P) is in S_4, then s > 1 (as b C eta != 0), P = tQ, and <t^aP> = b C^a e_s = b_s for 0 <= a <= 4 (length 8). Differences give
  <t(1-t)t^aQ> = 0, a <= 3, so Q = 0 and b_s = 0: contradiction. The test is against e_s, not eta, so nothing changes. So s >= 3 + (5 + dim F_4) + 1.
- Both cases: s >= 9 + dim F_4 >= 12, and s = 12 forces dim F_4 = 3, hence dim F_j = j-1 by strict growth.

**Minimal implies irreducible [P].** E = span{w eta} is invariant under A, C. C has its eigenvalues in K and is diagonalizable on E, so E ∩ Fl_r has a C-invariant complement in E ∩ Fl_{r-1}, of dimension <= 1. This gives eigenvectors, one for each index that occurs as a first nonzero index. A maps a vector with first index r
into E ∩ Fl_r, so it is strictly lower triangular in this basis. Index 1 occurs because eta_1 != 0, and the coordinate of eta on that vector is nonzero. A eta = C eta and all 256 values b w eta are unchanged, so every condition in the definition of a datum holds (also "eta_1 != 0", which is the one that could fail).
So dim E >= 12. Positive words vanish at stage 1 and span with eta all of K^12, so they span {v_1 = 0}. Restriction to a prefix commutes with A and C.

The argument needs the count for data, not only for tableaux: the new eta is in general not (1,...,1) and can have zeros. This is the reason for fix 1.

## 3. Lemmas 2-4 [P]

**Lemma 2.** Re-derived; holds for all r. Budget: u C^2 eta = 2uAC eta needs r >= 2. Column 1 may be ignored because C eta and F_k vanish there.

**Lemma 3 (a).** y_i needs F_3 onto stages 2,3 (Lemma 2, r = 3). C y_j - y_{j+1} and C y_{j+1} - (j+2)Ay_{j+1} have polynomial 0 and length <= 4, so they are in F_4. They vanish at stages 1..4 because y_j, y_{j+1} do. F_4 is *injective* on stages 2..4: this is where dim F_4 = 3 on the whole datum enters. So both are 0 at all 12 stages, and
y_{j+1} = 0. Only separation of S_3 is used. No hidden use of the output row.

So the sparse types (a1), (a2), (b) of NOTES, Lemma 3, have s proportional to (1,0,0) or (0,0,1) and are excluded for separated data. `sparse_sep.py` [X] confirms it on every opening of `../cat10/sparse_examples.py`: S_3 is not separated, and y_3 = 0 (a1, a2) or y_2 = 0 (b) exactly as in the proof.

| Opening | s | S_2 separated | S_3 separated | dim F_5 |
|---|---|---|---|---|
| a1 (c_5 = 0) | (3,0,0) | yes | **no** | 5 |
| a2, G4 | (3,0,0) | no | **no** | 4 |
| a2, G2 (c_6 = 0) | (3,0,0) | yes | **no** | 5 |
| b, G5 | (0,0,6) | no | **no** | 5 |
| b, G3 (c_5 = 0) | (0,0,6) | yes | **no** | 5 |

The second row also shows that Lemma 4 is false without separation. A longer datum could be separated although its six-stage prefix is not, but not if dim F_4 = 3 on the longer datum: (a) is then applied to the longer datum. This settles the question left open in `CHECK_CAT10.md`, Section 4.

**Lemma 3 (b).** The two recursions are right (shift k -> k+1, using m_{k+1} = (k+1) l1 s_k). Zero patterns: l1 = 0, al = 0, s_1 = 0 and c = 0 are each reduced to (a); no node or node difference is divided by, except c_5-c_4 where it is assumed nonzero.

**Lemma 4.** Division by c and c^2 is allowed (c != 0). The cases ka != 0, ka = 0 and z = 0 are complete. z = c_i for i <= 5 causes no problem.

**Exhaustive test [F]** (`openings_sep.c`, own code, F_7): 22932 openings with dim F_2, F_3, F_4 = 1, 2, 3; 15360 sparse, none separated; the 7572 separated ones are exactly type (G) and all have dim F_5 = 5; 960 non-separated ones have dim F_5 < 5.
The author's counts 29700 and 7860 are the same sets counted with multiplicity (fix 7): my count with multiplicity gives 29700 and 7860.

## 4. Lemma 5 and the reflection [P]

**Why e_1^T is separate.** F_5 vanishes at stage 1, so e_1^T kills F_5 for a trivial reason. If v = al e_1^T is in T_3 with weight om, then <om t^k> = v C^k eta = 0 for 1 <= k <= 5 (length 3+5 = 8); k = 1..4 already gives om = 0 (weight t on P_3), then al eta_1 = <om> = 0. The case al = 0 shows that the zero row has only the weight 0,
so the weight is a well-defined linear map T_3 -> P_3.

**Count.** F_5 maps onto K^5 (Lemma 4), so T_3 + K e_1^T, of dimension dim T_3 + 1, is at most 12 - 5. The weight map is onto P_3 (b C^i, i <= 3) and its kernel contains V_2 (h_1 in T_1, h_2 in T_2, so V_2 in T_3), of dimension >= 2 + [h_1 != 0]. So 6 >= dim T_3 >= 6 + [h_1 != 0]. Correct.

| Use of (1) | Lengths (<= 8) |
|---|---|
| T_3 kills F_5; om against t^k, k <= 5 | 3+5 |
| v R x, R = CA-AC-A^2 | 3+2+3 |
| vA, v(C-z) kill F_4; functionals on tP_3 | 3+1+4 |

**Reflection.** A' = reversed A^T is strictly lower triangular; C' = reversed I-C; eta' = reversed b^T; b' = reversed eta^T. A' eta' = C' eta' is h_1 = 0; eta'_1 = b_12 != 0; b' w' eta' is b w'' eta with w'' the reversed word in A and I-C, of the same length <= 8, and its value <w''^ 1> becomes <w'^ 1> under t -> 1-t, because
int_t^1 is the adjoint of J. So it is a datum with 12 stages, and Lemma 1 applies to it without further hypotheses: minimality is a property of the number 12, and so separation, dim F'_j = j-1 and irreducibility are automatic. Entries of eta' = b may vanish, which is why data are needed. Stage i corresponds to 13-i, so c_9 = c_8 = c' with 1-c' != 0.

## 5. Step 5 [P, X]

- dim E_3 = 4+2 = 6 > 5 gives x. g(0) = 0 from x_1 = 0; g != 0 because F_3 is injective on stages 2,3. u (on 2..5) and p (on 2..4) kill F_3, so g(c) = 0 and int_0^c g = 0. Jg then has double zeros at 0 and c != 0, so Jg is a multiple of t^2(t-c)^2. Reflected: om is a multiple of (si^2)'; si(1) = 0.
- v_7 = 0 would put v on stages 1..6 killing F_5, so v is in K e_1^T (Lemma 4), so v = 0 (Lemma 5). x_6 is the reflected statement (13-7 = 6).
- tJg - J(tg) = J^2g. x starts at stage 6, so A^2x starts at stage 8, and v ends at stage 7: vA^2x = 0. Only i = 7, j = 6 survives in v(CA-AC)x. So (c_7-c_6) a_76 = 0.
- Ordered field: <om J^2g> = -<si^2 th^2> by parts (si(1) = 0, (J th^2)(0) = 0). It is nonzero because <f^2> is a positive definite form with rational Gram matrix, so it stays positive definite over every ordered field. This ending uses neither v_7, x_6 nor anything at stages 6, 7.

## 6. Step 6 [P, X]

**Symmetry of the cases.** a_76 is mapped to itself (entry (7,6) of A' is a_{13-6,13-7}), and c_6 = c_7 = z to c'_6 = c'_7 = 1-z. The substitution is t -> 1-t, c -> 1-c', c' -> 1-c, z -> 1-z. It gives the stated Q_2 in both cases [X].

**Statement (2).** Correct. At T^2 = 3/28, pi_4 = 9/784 - 1/56 + 1/336 = -1/294.

**Case a_76 = 0.** <om Jf> = -<si^2 f>; Q_1, Q_2 both vanish at c. Q_1 = Q_2 gives (t-1)(t-c') = t(t-c), so c' = 0, c = 1, and <t^3(1-t)^3> = 1/140. [X]: here Q_1 alone (three equations in c, c') already generates the unit ideal, so the reflection is convenient but not necessary.

**Case c_6 = c_7.** om = -4(1-t)(t-c')(t-(1+c')/2). Q_1 = Q_2 gives c = 1+c'. I expanded the product by hand and obtained the three coefficient equations and both quadratics; 168*(-68) + 231*49 = -105, 168 - 693 = -525, 168*25 + 245 + 3 = 4448.

**Degenerate values.** Only polynomial identities are canceled, never values: c = c', c = 1, c' = 0, z = c, z = c', z = 0, 1 and ka = 0, rho = 0 need no separate treatment. For a = 0 the third equation is multiplied by 0, but only its consequence is used (and a = 0 gives R = 0, against R(X-1/4) = 1/336).

**Own elimination [X]** (`elimination.py`; variable t, no pi_3, pi_4, no substitution c = 1+c', no inverted quantities): the six orthogonality conditions generate the unit ideal in Q[c,c'] (case a_76 = 0) and in Q[z,c,c'] (case c_6 = c_7). With one side only, the second case is consistent (so the reflection is needed); adding <si^2 th^2> = 0 to one side also gives
the unit ideal.

## 7. Soundness, 13 stages, lower orders, SHARED.md, consequence

**Existing methods** (`methods.py`, own linear algebra; only the file readers come from `../lib.py`). 113 data: (5,6), (6,7), (7,9), 24 of (8,11), 15 of (9,13), (10,15), two (10,16), (11,17), (11,18), and the reflections (h_1 = 0 in all but one (5,6) point). No assertion fails. Lemma 1 (separation, growth, count, dim V_j), Lemma 2 and Lemma C hold in all. The hypotheses of Lemmas 3, 4
hold in 19 data: one side of each (9,13), (10,15) and (11,18) method, both sides of (11,17). Their conclusions and the formula for g hold there. On (11,17), vA^2x agrees with <si^2 th^2> up to the sign convention. Three files of `cat10_search/generated811/` (k144, k154, k165) are not solutions: their headers record residuals 5.6e2, 1.2e10, 8.6e17. They were skipped.

**The tableau over F_{139^2} [F]** (`char139.py`; `verify139.py` checks all 511 words of length <= 8 with integer arithmetic only, independent of the other scripts). The two quadratics have resultant 291900 = 2^2*3*5^2*7*139. Modulo 139: c'^2 = -5, c = 1+c', z = -11c'-69. The tableau was constructed from the structure that the proof describes
(opening and reflected opening of type (G), pairing of T_4 with E_4, then a linear system for A). It has dim F_1..F_5 = 0,1,2,3,5 on both sides, dim T_3 = 6, c_4 = c_5, c_6 = c_7, c_8 = c_9, c_12 = 1, v_7 x_6 a_76 != 0, vA^2x = 0, v(C-z) = rho u, and Q_1, Q_2 orthogonal to P_2. It is not a full order-9 method: b(Ac)^2 is not 1/20.
Remark, not part of the verdict: the other constants I found in the proof (Gram determinants, 1/140, 1/336, 1/294) involve only the primes 2, 3, 5, 7, so the proof seems to work in every characteristic >= 11 except 139. I did not write this out.

**Why 13 stages are not excluded.** With h_1 = 0, T_4 + K e_1^T kills F_4 (4+4 = 8) and e_1^T is not in T_4 (reflect the argument for e_s in Section 2), so 13 >= 5 + dim F'_4 + 1 + dim F_4: dim F_4 + dim F'_4 <= 7. At 12 stages the bound is 6, which forces (3,3). At 13 stages (3,4) and (4,3) are allowed, and all 15 methods have one of them. The first failing statement is thus
"dim F_j = j-1" on one side. On that side Lemma 3 does not apply: in all 15 methods F_4 has rank 4 on stages 2..5 there (`rank_F4.py`), so no row u exists, and om (or g) is only restricted by the one condition from p, not determined. Independently, v ends at stage 8 and x starts at stage 6, so vA^2x = v_8 a_87 a_76 x_6 need not vanish, and v(CA-AC)x has three terms. For a (3,3) datum with 13 stages (not excluded here, none seen) only this second reason remains. Also h_1 != 0 is no longer excluded: dim T_3 <= 7.

**Adapted to lower orders** (`lower.py` [M],[N]). x in E_k and v in T_k always exist; every pairing equals its polynomial value.

| (p,s) | k | x on, v on | overlap | letters that fit | Why there is no contradiction |
|---|---|---|---|---|---|
| (5,6) | 1 | 2..6, 1..5 | 4 | 2 | g = t, om = 1-t; vA^2x = 1/120 is a sum over a chain of 4 stages |
| (6,7) | 2 | 4..7, 1..4 | 1 | 1 | vAx = 0 and v(C-c_4)x = 0: two equations for three free numbers (the second zeros of g and om, and c_4) |
| (7,9) | 2 | 4..9, 1..6 | 3 | 2 | vA^2x = v_6 a_65 a_54 x_4 is not forced to be 0 |
| (8,11) | 3 | 6..11, 1..6 | 1 | 1 | dim F_4 = dim F'_4 = 4; no row u exists (except in the reflection of Cooper and Verner's method), so g, om each keep a free parameter; vAx = 0 holds |
| (9,13) | 3 | 6..13, 1..8 | 3 | 2 | above |

In all these lower-order data dim F_4 = 4, so Lemmas 3 and 4 do not apply; (5,6), (7,9) attain equality in Lemma C. In Cooper and Verner's (8,11) method x starts at stage 7 (overlap 0).

**SHARED.md.**
- *Lemma A, claim (i)* [P]: correct. At (10,14) the point and its reflection are irreducible, separated through 5, with dim F_j = j-1 for j <= 4, so both openings have type (G), G = G1 and X = X1. Parts (a) and (b) of Section 6 of NOTES are not needed; parts (c), (d) are. Separation of S_3 is enough for Lemma A.
- *Lemma B, claim (ii)* [P]: correct. If dim F_4 >= 4, strict growth F_4 < F_5 (which needs separation through 4 only) gives 5; if dim F_4 = 3, growth gives dims 0,1,2,3 and Lemma B applies. There are at least six stages since dim E_3 >= 6. No output row is used, so this replaces Lemmas "abscissae" and "surplus" of (3/2) for all weights (1-t)^m, and it gives dim F_5 >= 5 already for p >= 8.
- *Lemma C* [P]: correct. T_j kills F_k as j+k = 2q; om in P_j is tested with t^i, 1 <= i <= j+1 <= k. The proof works for every p with j+k = p-1, k > j (tested also at even p).
- *Lemma D* [P]: correct; c' = c_{s-3} = c_{s-4}.
- *"Irreducibility for free"*: the principle is correct. The conclusion about NOTES needs fix 5.
- *(8,10), claim (iii)* [P, X]: correct. Count: V_2 kills E_4 (2+4+2 = 8), so s >= 2 + [h_1 != 0] + 5 + dim F_4 >= 10, with equality only if h_1 = 0 and dim F_4 = 3. v is on 1..5, kills F_4 (3+4 = 7), so v = ka u there; the cubics (t-c)(t-c')(t-(1+c')/2) and (t-c)(t-c')(t-c/2) are both pi_3; c = 1+c', the zeros in T are
  a+1/2, a-1/2, a/2, their sum 5a/2 is 0, and T^3 - T/4 is not pi_3. Own ideal: the unit ideal, even with one side only.

**Consequence.** For p >= 10, (3/2) gives ceil(3p/2)-1 >= p+4, since this is ceil(p/2) >= 5. For p = 9, the count gives 12 and the theorem excludes 12 (a tableau whose last weights vanish is restricted first). So s >= p+4 for all p >= 9, over every field of characteristic 0, for tableaux with c = A1. With (8,10), s >= p+3 for p >= 8.
Limits: at p = 9 only the unweighted system is covered, so this does not replace the statements of `proof.tex` for the weights (1-t)^m. For p >= 10, (3/2) as written quotes the redundant-stage lemma of `proof.tex`; to be independent of `proof.tex`, use fix 8.

## 8. Corrections (exact replacement text)

1. **Lemma 1, proof, first sentence** (incomplete list of facts used). Replace "use only b w eta = <w^ 1> and v_1 = P(0)eta_1; their proofs hold for data after replacing 1 by eta and c^j by C^j eta." by
   "use only A eta = C eta (for F_1 = 0), v_1 = P(0)eta_1 with eta_1 != 0, b w eta = <w^ 1>, and b_s != 0 at the last stage. They never divide by an entry of eta, so they hold for data after replacing 1 by eta and c^j by C^j eta." In a paper, include the proof; Section 2 above can be used.
2. **Step 6, before "Case a_76 = 0"**, add: "Both cases are preserved by the reflection: stage i becomes 13-i, so a_76 is mapped to itself and c_6 = c_7 = z becomes c_6 = c_7 = 1-z, while (c, c') becomes (1-c', 1-c). So each case may be used for the datum and for its reflection."
3. **Lemma 5**, replace "The rows h_1 = bA - b(I-C), h_2 = 2b(I-C)A - b(I-C)^2 and the spaces V_j of (3/2) consist of rows of weight 0, V_2 is contained in T_3, and dim V_2 >= 2 + [h_1 != 0] by (3/2)." by
   "So the weight is a linear map from T_3 onto P_3. The rows h_1 = bA - b(I-C) in T_1 and h_2 = 2b(I-C)A - b(I-C)^2 in T_2 have weight 0. With V_0 = <h_1>, V_{j+1} = V_j + V_jA + V_jC + <h_2> (for h_1 = 0 too), V_2 is contained in T_3 and has weight 0, and dim V_2 >= 2 + [h_1 != 0] by (3/2)." (V_j + V_jA + V_jC = V_j + V_jA + V_j(I-C).)
4. **Ordered ending**, replace "This is an integral of a nonzero square." by "This is nonzero: f -> <f^2> is positive definite over every ordered field, because its Gram matrix on 1, t, ..., t^n is rational and positive definite."
5. **SHARED.md, "Irreducibility for free", last sentence.** Replace "so Sections 2.3-2.4 of NOTES become unnecessary." by "so Section 2.4 of NOTES and the eigenbasis in Section 2.3 become unnecessary. The count in 2.3 is still needed: equality at (10,14) gives dim F'_5 = 5 for the reflected datum, so dim T_5 = 11, and T_5 kills F_4, so dim F_4 <= 3."
   (The count at (10,14) alone gives only dim F_5 = 5, which allows dim F_4 = 4. The count for data needs the surplus for irreducible data, as in Lemma B.)
6. **Part II, "What fails at 13 stages", (i)**, add: "If h_1 = 0, the count gives dim F_4 + dim F'_4 <= 7, so at least one side still has dimension 3."
7. **Part III, `openings_test.c`**, replace "There are 29700" by "There are 29700, counting eta_i = 0 and eta_i = 1 separately when c_i = 0 (they give the same positive words); 22932 are distinct, in agreement with `checks/cat10/`", and after "7860 of them" add "(7572 distinct)". The docstring of `final_step.py` should say Step 6, not Step 5.
8. **Consequence, for independence from `proof.tex`**, add: "For p >= 10, take a datum with the fewest stages. It is irreducible (proof of Lemma 1) and separated through 4. If dim F_4 = 3, Lemma 4 gives dim F_5 >= 5; otherwise strict growth does. So dim F_q >= q for q = floor(p/2), and the count gives s >= ceil(3p/2)-1."
9. **Optional remark:** "The theorem is false in characteristic 139: there is a 12-stage tableau over the field with 139^2 elements (`checks/order9/tableau_F139sq.txt`)."

## 9. Is the text clear enough for a paper?

The mathematics is complete, but the text is too compressed for a paper. A reader would stumble at these places:
- **Lemma 1** cites proofs for tableaux and asks the reader to redo them for data. The reason for introducing data (b can have zeros, and b is the eta of the reflection) should be stated at the definition.
- **"Rows on stages 2..r"**: equalities such as uA = l1 p hold with column 1 ignored, while v(C-z) = rho u in Step 6 comes from a full row. A one-line convention, "equality of rows at stages 2..r", would help. Say also that u_1 = 0 in "u eta".
- **The letters** p (order, and row on stages 2..4), w (word, and row on stages 2,3), z (c_6, and C eta in the cited lemma), th (l2/l1, and t(t-c)), P_k (polynomials) next to p. Rename the rows.
- **Lemma 3 (a)**: say that injectivity of F_4 on stages 2..4 uses dim F_4 = 3 on all 12 stages.
- **"None of them has all its moments equal to zero"** (after Lemma 2): needs the sentence "such a row would kill all words of length 1..r-1".
- **Reflection**: one display with A', C', eta', b' and the stage numbering i -> 13-i; two later steps depend on the numbering.
- **Step 5**: the formula for g deserves its reason (Jg has double zeros at 0 and c).
- **Step 6**: the symmetry of the two cases (fix 2).

## 10. Files and commands (run in this directory)

| File | Content | Command |
|---|---|---|
| `own.py` | fields, elimination, word spaces | imported |
| `elimination.py` | Steps 5, 6 and (8,10), exact over Q | `python3 -B elimination.py` |
| `sparse_sep.py` | sparse openings are not separated, exact over Q | `python3 -B sparse_sep.py` |
| `openings_sep.c` | all openings over F_7 (97 s) | `cc -O3 -o <dir>/openings_sep openings_sep.c; <dir>/openings_sep 7` |
| `methods.py` | intermediate statements on 113 data | `python3 -B methods.py` |
| `lower.py` | Steps 5-6 adapted to lower orders and (9,13) | `python3 -B lower.py` |
| `rank_F4.py` | rank of F_4 on stages 2..5 where dim F_4 = 4 | `python3 -B rank_F4.py` |
| `char139.py`, `tableau_F139sq.txt` | the 12-stage tableau over F_{139^2} and the lemmas on it | `python3 -B char139.py` |
| `verify139.py` | stand-alone check of that tableau | `python3 verify139.py` |

Logs are in `logs/`. The workstation was not used. `openings_sep.c` ran for 97 s on one laptop core, over the team's guideline of about one minute; rerun it on the workstation if needed.
