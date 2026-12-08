# Check of `../../growth9b/NOTES.md`: d_9 >= 14 at every end

Date: 2026-12-08. Check by one AI agent; not peer reviewed, not formalized.

**Verdict: Theorem 1 is correct, over every field of characteristic 0. No error was found, and no gap is open. The lower bounds 35, 39, 41, 44, 46 at orders 18 to 22, 5q-9 (p = 2q >= 20) and 5q-6 (p = 2q+1 >= 19) follow.**
Four short omissions in the text were filled (marked *mine*). The proof gives slightly more than it claims: p >= 16 is enough for d_9 >= 14 (*mine*, Section 5); this changes no bound.
The proof is by hand, except for two small exact computations for opening II, which were repeated with separate programs.

| statement | verdict | where |
|---|---|---|
| (K0), (D), (Z), (F), (Inj), (E), (S) | correct | 2 |
| [16b], Lemma 3 | correct; uses uniqueness of polynomials only up to E_(k+2) | 2 |
| (L1) = [G9], Lemma 1; (L2) = [G9], Lemma 2 | correct | 2 |
| [G9], Lemma 3 (a), (b) | correct; **gap closed**: where the columns of U lie in (b) | 2 |
| [G9], Proposition 4 (every k) | correct, over every field; **gap closed**: stages between b3 and b6 | 3 |
| [G9], Proposition 5 | correct | 3 |
| CHECK16, Section 3 (stages 2 to 10, d_4 = 3) | correct | 4 |
| [G9b], Proposition 2 | correct | 4 |
| [G9b], Section 2 (O2, d_4 = 4), with [16b], 3.3 | correct | 4 |
| [G9b], Section 3 (O1) | correct | 4 |
| [G9b], 4.1 (opening II, gamma, q_9 = 0) | correct; exact part repeated | 4, 6 |
| [G9b], 4.2 (all other ends with d_4 = 3) | correct; exact part repeated | 4, 6 |
| the list of cases | complete | 4 |
| **[G9b], Theorem 1** | **correct** | |
| dim hat-F_5 >= 6 if bA != b(1-C) (`../../order12/NOTES.md`, Section 2) | correct | 7 |
| lem:two for k = 4 without an end column | correct | 7 |
| [G9b], Section 6, bounds | correct for p = 18 to 31 and in general; **gap closed**: p = 18 with bA != b(1-C) | 7 |

Labels: [P] by hand; [X] exact over Q; [M] modulo a prime; [N] numerical; [Q] quoted.
[SP] = `writeup/proof/short_proofs.tex`; [G9] = `../../growth9/NOTES.md`; [G9b] = `../../growth9b/NOTES.md`; [16b] = `../../one_more/order16_29b/NOTES.md`; CHECK16 = `../order16_end/CHECK.md`.

## 1. Notation

A is strictly lower triangular, C = diag(c_i), eta the starting column, b the weights. A *word* is a product of letters A, C. E_k: span of the columns w eta with words w of length <= k. J: integral from 0. The polynomial of w eta is w(J,t)1.
F_k: the columns of E_k with polynomial 0; d_k = dim F_k. Hats: the same for the rows bw. V_k: polynomials of degree <= k that vanish at 0. Z = A^2-CA+AC.
*Pivot* of a space of columns: a stage where a column of it has its first nonzero entry. F_k is *exhausted at m* if all its pivots are <= m; then a column of F_k that vanishes on 1..m is 0.
R_k(m): rows on the stages 2..m orthogonal to F_k, as functionals on the columns with first entry 0. r in R_k(m) acts on V_k by r(f) = r f(C)eta. K_k(m): the r in R_k(m) that act as 0. U_k(m): the f in V_k killed by R_k(m), that is, the polynomials of the columns of E_k that vanish on 1..m.
*Order* of a stage: the largest k such that it is not a pivot of F_k. r_i: a row of that order that ends at stage i. Q_j(S): span of the words of length <= j in J, t applied to S. I_n(x): n-fold integral from 0 to x; I_0(x): value at x.
Openings I, II, states alpha, beta, gamma, q, rho = r_9: CHECK16, Section 3. tau: the last pivot of F_7.
*End*: the method, or its reflection if bA = b(1-C).

dim K_k(m) = (m-1)-(rank of <F_k, C eta, ..., C^k eta> on the stages 2..m). The numerical program uses this.

## 2. The general facts [P]

- **(F):** r in K_k(m): rA is in K_(k-1)(m-1) = 0; r and rC are in K_(k-1)(m), which has dimension <= 1; so rC = la r and (K0) gives r = 0. It follows that K_k(m) = 0 implies K_(k+1)(m+1) = 0 and K_(k+1)(m) = 0, and K_k(m') = 0 for m' < m.
- **(Inj), (E), (Z):** recomputed, correct. (K0) is used only for rows orthogonal to F_2.
- **The first stage.** Columns with f(0) = 0 have first entry 0, and A, C map these columns to themselves. So rows can be compared at stages >= 2 only. No step uses an entry at stage 1.
- **Lemma 3 of [16b].** All identities recomputed, in particular AC^2x = C^2Ax-2CA^2x+2A^3x and the coefficient b-a'. The roots of a = t(a1+a2 t) lie in the field. Nonzero columns are needed only for tf, Jf, J^2f and for t^m', all of length <= k+2.
- **(L1):** needs uniqueness in E_(j+1). **(L2):** Zv is in F_(j+2), ZAv, ZCv are in F_(j+3), the relation is in F_(j+2), (H) in F_(j+1). All vanish on 1..m, so they are 0.
- **Lemma 3 (a) of [G9]** (proof with columns, [G9b], Section 5). B, A0, G: the 2x2 matrices of the relation (tB+A0)y+G Jy = 0. D = det(tB+A0).
 D = 0: the two rows are l1 p, l2 p with a constant row p, and U is spanned by two consecutive monomials. D = const t, t^2, t(t-X): checked one by one. For D = const t^2, A0 != 0, let e be the row with e n0 = 0. Then m0B = be e, m0G = ga e, be != 0 (otherwise D = 0), and x = eY satisfies Cx = la Ax, so its polynomial is a monomial.
 The exponent of a monomial is an integer, so la is rational and **no extension field is needed**. X is in the field because 0 is the other root.
 The normal form: B is invertible, G_11 = -a, G_22 = 0, and g, g' != 0 (g' = 0 gives z2 = 0; g = 0 gives z1 = t^a, and then z2 is not a polynomial).
- **Lemma 3 (b).** The six relations are independent if D != 0, so Q_2(U) = Q_2(v). **Detail added (mine):** Y is now in E_(j+2), not in E_j, so "ZY is in F_(j+2)" is not available. But y, ty, t^2y, Jy, tJy, J^2y all lie in Q_2(v), so each has a column in E_(j+2) that vanishes on 1..m.
 CY, AY, CAY, A^2Y differ from these columns by elements of F_(j+3) that vanish on 1..m, so they are equal to them. Hence ZY, ZAY and the relation times A are in F_(j+3) and vanish on 1..m, so they are 0. The rest is as in [G9b], Section 5. In the case D = const t^2 the column Cx is not 0, because it is in E_(j+2) and has the polynomial tx.

I used these proofs with columns. The other proofs of Lemmas 2 and 3 in [G9] (closures of functionals) were read but not checked line by line; they are not needed.

## 3. Propositions 4 and 5 of [G9] [P]

**Proposition 4.** Each matrix identity, each entry and each subtraction was recomputed. No integer is divided by and no polynomial is used, so the ladder holds over every field and for every k.

| row identity | space | needs |
|---|---|---|
| g1Z = 0, g2Z = 0 | R_(k-1)(b3) | K_(k-1)(b3) = 0 |
| f1Z = 0, f2Z = 0 | R_k(b4), R_k(b5) | K_k(b5) = 0 |
| A injective on R_k(b3), on R_(k+1)(b5) | | K_(k-1)(b3) = 0, K_k(b5) = 0 |
| A injective on <f1,f2> in R_(k+2)(b6); (E) there | | K_(k+1)(b6) = 0 |

*Added (mine):* if there are stages between the b_i, they are pivots of F_k. So R_k(b6-1) = R_k(b5), and (F) gives K_(k+1)(b6) = K_(k+2)(b6) = 0. Also g2Z = al g1(C-y2)+... ends at b3 or before, so it is in R_(k-1)(b3), although rows of order k-1 may end between b3 and b4. In the application 13, 14, 15, 16 are consecutive.

Tree of cases, every leaf with its contradiction:

| level 1 | level 2 | contradiction |
|---|---|---|
| (S1) al = 0, y1 = y2 | - | (E) in G |
| (S2) al = 1, l1 has a chi-part | - | entry of (2) at b2 |
| (S2), l1 = psi, w = y | - | (E) in G |
| (S2), w != y, l2 = 0 | - | g1 = m2 by injectivity |
| (S1), y1 != y2 | (O1), x = x' | (E) in <f1,f2> |
| | (O1), x != x' | entry of m_j at b2, where y_j = w |
| | (O2), l has a g2-part | entry of (Q) at b4 |
| | (O2), l = g1 | coefficient of g1 in (Q) is 1 |
| (S2), l1 = psi, l2 = chi, w != y | (O1), x = x' | (E) in <f1,f2> |
| | (O1), x != x' | s0 = 0, then the coefficient of g1 in (P) is 1 |
| | (O2), l has a g2-part | entry of (Q) at b4 |
| | (O2), l = g1 | x = w, but s = chi != 0 at b2 |

Node 0 and equal nodes need no separate treatment: nodes enter only through r_j(c_j-x) = s_j.

**Proposition 5.** R_8(12) = 0, so stage 13 has order 8. The dimensions used are dim R_6(12) = 4, dim R_7(13) = 3, dim R_7(14) = 4, dim R_8(15) = 3. (L3)(b) and (L2) are used with j = 6, m = 14, so with F_9, which is exhausted at 14 because d_9 = 13.
Stages 15 and 16 exist (n >= 34) and are not pivots of F_9. Proposition 4 with k = 7 is the contradiction. Correct.

## 4. All ends [P], [X]

d_9 <= 13 forces d_5, ..., d_9 = 5, 7, 9, 11, 13 (cor:surplus; lem:two for k = 5..8). d_4 is 3 or 4 (lem:growth).

    d_4 = 4 ................................................ K_5(10) = 0 by 2.2 -> Proposition 2
    d_4 = 3 (then d_2, d_3 = 1, 2; lem:opening; openings I and II, by the second difference at stage 7)
      q_8 != 0 (alpha: b = 0, or beta: c_8 = c_9) .......... K_5(9) = 0; stage 10 has order 6 (CHECK16, Lemma 3 and Corollary)
          K_5(10) = 0 ...................................... Proposition 2
          K_5(10) != 0 ..................................... plane V, excluded: opening I by hand, opening II [X]
      q_8 = 0 (gamma), q_9 != 0 ............................ K_5(9) = 0
          stage 10 of order 6 .............................. the same two subcases (V contains Jq)
          stage 10 of order 7 .............................. stage 11 has order 6, stage 12 has order 7 -> (P5)
      q_8 = 0, q_9 = 0, opening I .......................... Section 3 of [G9b], any tau >= 10
      q_8 = 0, q_9 = 0, opening II (root of the cubic)
          the first stage s with Aq != 0 is not tau ........ relation at s
          s = tau .......................................... stages 10, 11, 12 have orders 7, 7, 6 -> (P5)
    Proposition 2 -> stages 11, 12 have order 7, K_6(12) = 0 -> (P5)
    (P5): stages 13, 14 have order 8, then Proposition 4

Stage 10 never has order >= 8 for d_4 = 3, because R_7(9) = 0. So the tree is complete.

- **CHECK16, Section 3.** Moment equations of the stages 6, 7, 8 and 9 recomputed, with the values c_6, c_7 = 0, 1 and c_6 = c_7. alpha and beta follow from b(c_8-c_9)r_8(q) = 0.
- **Proposition 2.** Indices: K_5(9) = K_5(10) = 0 give K_6(10) = K_6(11) = K_7(11) = K_7(12) = 0. gZ is in R_6(11), psi Z in R_5(10). v0 is in U_5(12), because stage 12 is not a pivot of F_6. (L1) with F_7 exhausted at 10, (L2) with F_8 exhausted at 12. Correct.
- **Section 2 (d_4 = 4).** [16b], 3.3, redone. The equation j = 1, (2-th)w_1 = x nu_1(r_7), is needed as stated. r_8 is in R_6(8), because F_6 is spanned by AF_5, CF_5 and (6AC^5-C^6)eta. It has order exactly 6.
 2.2: r_7, r_8 are in R_5(9), so they kill V, and z(x) = z'(x) = 0 with x != 0. For D = const t(t-x) the lowest coefficients at 0 and x are in the kernels, the orders a_c >= 2 are not 0 in characteristic 0, so m_cGn_c != 0; the first stage with AY != 0 needs m_hGn_h = 0. Correct.
- **Section 3 (O1).** This is the shortest and least expected step, so I went through it twice. CX_m-X_(m+1) and (m+1)AX_m-X_(m+1) are in F_7 and vanish on 1..9, so they vanish on 1..tau-1, and only this is used.
 Induction over the stage j: first X_4, X_5, X_6 are 0 at j, then c^2X_2 = X_4 = 0 gives X_3 = cX_2 = 0. Cq and Aq are *equal* to combinations of X_3, X_4, X_5, because F_6 is exhausted at 8. ZCq at stages <= tau depends only on entries of Cq before tau. Correct for every number of stages of order >= 7 before tau.
 At s: h is 0 or 1, and 6h-3 = -3 or 3. Correct.
- **4.1.** tau >= 12 follows at once, since both nodes 0 and z occur among the stages 10..tau-1. The words AC^jq (j <= 2) vanish before tau, so a row of R_7(tau-1) is determined on V_7 by two numbers. K_6(10) = 0: r_10 is not 0 on <q,tq> and rho is. Correct.
- **4.2.** Gamma, stage 10 of order 7: the 2x2 argument with N = (Jq)(x) != 0 and (J^2q)(x) = 0 is correct. Planes: V contains an element of degree 5, so n = 6. Opening I: correct by hand, also for X = 1 (the exponents of z' at X are 0 and -1).
 Opening II: a' is determined, since (Jq)(1) = -1/120 for every k. The orders at 0 already exclude a = 4, 5.

## 5. Hypotheses, the order p, and existing methods

**The other end is not needed [P].** b enters only through lem:min, lem:sep, lem:growth and lem:two, which hold at the end considered.
"Fewest stages" is used only through lem:min (the columns w eta and the rows bw span everything). For another tableau the reduction in lem:min maps F_9 onto the F_9 of a tableau with this property. So d_9 >= 14 holds for every tableau of the same order. *(Mine.)*

**Where p enters, and p >= 16 is enough (mine, [P]).** Uniqueness of polynomials in E_l needs 2l <= p. It is used for: E_4 (first row, d_4 = 4), E_5 (Aq, Cq in 3 and 4.1), E_6 (AY in 2.2), E_7 ((L1) with j <= 6, (L2) with j = 5), E_8 ((L2) and Lemma 3 (b) with j = 6). E_9 is never used: in degree 9 only "a column of F_9 that vanishes on 1..14 is 0" occurs. lem:two for k <= 8 needs p >= 13.
p >= 18 is needed only for dim E_9 = 10+d_9 in the count at p = 18. At p = 16 and 17 the cuts with d_9 >= 14 give no more than the known bounds 30 and 32.

**Existing methods of orders 20 to 23 [N]** (`stage_orders.py`, `logs/stage_orders_*.log`). At all right ends, and also for the numerical methods of orders 24 to 30:
- d_5, ..., d_9 = 5, 7, 9, 11, 14; K_5(9) = K_5(10) = K_6(12) = K_6(13) = K_7(15) = 0. So Proposition 2 applies up to (P5), and **all hypotheses of Proposition 4 with k = 7 hold**.
- Stages 11, ..., 16 have the orders 7, 7, 8, 8, >= 9, **8**. This is what Proposition 4 allows: stage 15 has order >= 9, stage 16 does not.
- **The first step that fails** is "F_9 is exhausted at 14" in Proposition 5. It uses d_9 = 13; here stage 16 is a 14th pivot of F_9. The contradiction of Proposition 4 then does not arise.

So Proposition 4 is sharp for real methods, and the theorem does not exclude them.
Orders 12 to 19 [N]: d_9 is 14 to 17 at all ends tested. At order 12 d_9 = 14, with d_7 = 10: there the assumption d_7 = 9 fails first.
**d_9 < 14 does occur at low order [P]:** F_9 lies in the columns with first entry 0, so d_9 <= n-1 = 12 for a method of order 9 with 13 stages. There the chain d_9 >= 13 is not available (lem:two needs k <= p-5 = 4). This was not looked at numerically (Section 8).

## 6. Own computations

**Exact [X]** (`opening2_exact.py`, 1 s; resultants instead of Groebner bases).
- Opening I: Q_2(q) = t^2P_4 (dimension 5), and t(t-1)q-(6t-3)Jq+6J^2q = 0 is the only relation.
- Opening II: det = const k^2(18k^3-39k^2+25k-3), the cubic is irreducible. At its roots a0 = 0, and a2, z, b(0), b(z) are not 0 (nonzero resultants), and dim Q_3(q) = 7.
- Planes: the conditions "Jq or (t-h)q is in V and r_7 kills V" have only k = 0 in common, which is excluded. *Control:* without r_7 such planes exist in the same three of eight cases as in [G9b].

**Proposition 4 and the first step of Proposition 5 [M]** (`ladder.cpp`). Blocks of 1 or 2 arbitrary earlier stages and b1..b6. Only the facts in the table of Section 3 are imposed, so a stronger statement is tested, the same for k = 6 and k = 7. All rows are enumerated for each base (the earlier stages with psi and chi).

| run | pairs g1, g2 | with f1 | with f1 and f2 |
|---|---|---|---|
| P = 3, 1 earlier stage, all bases | 28512 | 12096 | **0** |
| P = 2, 2 earlier stages, all bases | 208 | 0 | 0 |
| P = 3, 2 earlier stages, 1.1 million random bases | 252432 | 39072 | **0** |
| P = 5, 1 earlier stage, 205 random bases | 11958 | 8712 | **0** |
| control: without gZ = 0 | 352584 | 248636 | 291984 |
| control: without fZ = 0 | 5242 | 334656 | 156 million |
| control: without injectivity on G+<f1> and <f1,f2> | 38997 | 268698 | 5.5 million |
| without (E), or without injectivity on R_k(b3) (P = 3, all bases) | | | 0 |

The last line is not a working control: in these small blocks the two facts are not needed. So the searches do not test the places where (E) is used; these rest on the proof by hand.
Order k+2 directly after g1 (Proposition 5, "stage 14 has order 8"): none for P = 3 (all bases with 1 earlier stage, 5.1 million random ones with 2); 45792, 60768 and 391203 in the three controls.

**Column arguments [M]** (`columns.cpp`): all blocks of 4 stages (P = 3) or 3 stages (P = 5; for planes P = 3).

| statement | violations | controls |
|---|---|---|
| [16b], Lemma 3, a1 != 0: A^2x = 0 | 0 of 10.3 million models (P = 3) | without ZCx = 0: 8640; without ZAx = 0: 118656 |
| Sections 3 and 4.1: Aq = 0 if b(0), b(z) != 0 | 0 of 6.2 million (P = 3) | without ZCq = 0: 66816; with b(z) = 0: 1.1 million |
| 2.2: AY = 0 | 0 of 211176 | without ZY = 0: 97920; with m_XGn_X = 0: 26640 |
| Lemma 3 (b): A^2Y = 0 | 0 of 131076 | without ZAY = 0: 1152 |

The parts of Proposition 5 that use polynomials (K_6(13) = 0, K_7(15) = 0) were tested only through these column statements and, on stored methods, numerically.

**Their programs, run again.** `exact.py`, `planes_e1b.py`, `planes_e1b_check.py`, `special_exact.py`, `resultants.py`, `closure_test.py`, `control_known.py`: same output as the logs (apart from timing lines).
`grow.cpp`, P = 17 and 23, alpha and beta: same, except that the stored logs cut long lines. `sample.py` (O2 with P = 17, O1 with P = 19, O1c): it stops by time, so the counts differ by a few percent; all asserts passed, and Aq != 0 occurs only in the control (186 of 238 samples).

## 7. The count [P]

- *Left end:* d_k >= 2k-4 for 9 <= k <= p-4 (lem:two for 9 <= k <= p-5). Needed for k = q only, and q <= p-4.
- *bA = b(1-C):* the reflection is a generalized tableau of the same order with the fewest stages, so dim hat-F_k >= 2k-4 for k >= 9, and 2k-5 for 5 <= k <= 8. There is an end column (a column e != 0 with Ae = 0, Ce = e).
- *bA != b(1-C), with an end column:* dim hat-F_5 >= 6. I redid the lemma in `../../order12/NOTES.md`. If dim hat-F_5 = 5, then dim hat-F_j = j for j <= 5, and lem:onestep (k = 2, 3, 4) gives step (iii) directly. The proofs of lem:opening and lem:six then apply with each stage index raised by one. So dim hat-F_k >= 2k-4 for k >= 5.
- *No end column* (then bA != b(1-C)): dim hat-F_4 >= 5 (lem:typezero). lem:two holds for k = 4: the moments start at j = 0, so the recurrence holds for j = 1..4, the quadratic equation for j = 1..4 (three values suffice), the cubic one for j = 1..4 (four are needed). Redone step by step. So dim hat-F_k >= 2k-3 for k >= 5.
- *p = 18:* dim E_9 = 10+d_9 >= 24 (2*9 <= 18) and dim hat-F_8 >= 11. [G9b] does not say that 11 holds in all three cases; it does (11, 12, 13). n >= 35.
- *p = 2q >= 20:* (3q-3)+(2q-6) = 5q-9. *p = 2q+1 >= 19:* (3q-3)+1+(2q-4) or (3q-3)+(2q-3), 5q-6 in both cases. The end column is outside E_q because 2q <= p-1 (lem:end).

The minimum is taken over all generalized tableaux over the field, so the bounds hold for all methods, already for linear problems. `count.py` repeats the count case by case.

| p | 18 | 19 | 20 | 21 | 22 | 23 | 24 | 25 | 26 | 27 | 28 | 29 | 30 | 31 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| bound in [SP] | 34 | 37 | 39 | 42 | 44 | 47 | 49 | 52 | 54 | 57 | 59 | 62 | 64 | 67 |
| **with Theorem 1** | **35** | **39** | **41** | **44** | **46** | **49** | **51** | **54** | **56** | **59** | **61** | **64** | **66** | **69** |
| fewest stages known (`README.md`) | 39 | 43 | 47 | 52 | 56 | 60 | 65 | 71 | 76 | 83 | 89 | 94 | 100 | 109 |

## 8. Not checked

- [SP]: the lemmas lem:min, lem:sep, lem:growth, lem:end, lem:reflection, lem:opening, lem:six, lem:onestep, lem:typezero, lem:two were read and used as stated. I recomputed lem:two only in the variant k = 4.
- [G9]: Sections 4 and 5 (replaced by [G9b], Section 4, for the proof) and the proofs with functionals in Section 2. The runs of `grow.cpp` for gamma, for d_4 = 4 and for the known openings, and of `sample.py` with O2, P = 29 and O1, P = 31, were not repeated.
- No complete opening up to stage 16 was searched with my own programs; the searches are on blocks.
- Stored methods of orders 9 to 11 were not examined: a permission check refused the command (it only listed files and ran `stage_orders.py`), and it was not sent again in another form.
- `../../growth9b/count9.py`, which another agent added during this check, was not checked. `NOTES.md` of [G9b] did not change during the check.
- `../growth9/` and `cgpt/order18-34` were not read.

## 9. Programs (laptop, one thread, each run under 1 minute)

    python3 opening2_exact.py                                      logs/opening2_exact.log
    python3 count.py                                               logs/count.log
    python3 stage_orders.py FILES                                  logs/stage_orders_*.log
    clang++ -O2 -std=c++17 ladder.cpp -o ladder                    (build outside the repository)
    ./ladder P EARLIER MODE DROP NBASE SEED                        logs/ladder_*.log   (arguments are printed in each line)
    clang++ -O2 -std=c++17 columns.cpp -o columns;  ./columns P N TEST DROP        logs/columns.log
