# Order 17 with 32 stages does not exist (linear problems)

Date: 2026-12-09. One AI agent. Not peer reviewed, not formalized.

**Checked twice, separately (added by the supervisor):** `../../checks/order17_32a/CHECK.md` (line by line, the equations) and `../../checks/order17_32b/CHECK.md` (own exact computation over Q for all 12 cases, the stages 16 and 17 by enumeration, 25 stored ends). Both found the proof correct; a few small omissions are closed there. **The exact computation to use is `exact17.py` in the second check.** The programs and logs of this folder are stored with the user's permission (2026-12-09); the supervisor reran `run_all.sh` on 2026-12-09 and got the same log except for timings (12 of 12 cases PROVED over Q). The result does not depend on them.

**Claim: no explicit Runge-Kutta method of order 17 has 32 stages, already for linear problems y' = M(t)y, over every field of characteristic 0. So order 17 needs at least 33 stages** (bound before: 32; best known method: 35, numerical, `../order17c/`; corrected 2026-12-11: the existence of exact 35-stage methods had been proved on 2026-12-08, FINDINGS 145).

**Status**
1. [P], given the quoted results in Section 8: a tableau with 32 stages gives a zero of one of two small polynomial systems Y1, Y2 (Sections 2 to 5).
2. [X] Y1 and Y2 have no zero in any field of characteristic 0 (Section 6). Exact linear algebra, 12 cases, about 1 minute.
3. [N] The statements about one end hold at four stored right ends with the same dimensions (Section 7).

Why this is shorter than order 18 with 35 stages: d_9 >= 14 holds at order 17 too, and it is more than the count needs. It forces a pivot of F_9 at stage 16 and none at stage 15, at both ends. So the row f1' of the other end is a column nu of E_7 that vanishes on 1..17. This leaves two patterns for the stages 16, 17, and no later stage has to be discussed.

Labels: [P] proved by hand here; [X] exact over Q; [M] modulo a prime; [N] numerical; [Q] quoted; [H] heuristic.
[SP] = `writeup/proof/short_proofs.tex`; [N35], [N35b] = `../order18_35/`, `../order18_35b/NOTES.md`; [16b] = `../order16_29b/NOTES.md`; [G9], [G9b], [G12] = `../../growth9/`, `../../growth9b/`, `../../growth12/NOTES.md`; [C9b], [C12a], [C35a] = `../../checks/growth9b/`, `../../checks/growth12a/`, `../../checks/order18_35a/CHECK.md`.

## 1. Notation

As in [N35], Section 1, with n = 32, p = 17. A strictly lower triangular, C = diag(c_i), b, eta: a generalized tableau with the fewest stages ([SP]). A method with at most 32 stages gives one with exactly 32, because 32 is a lower bound.
E_k: span of the columns w eta, w a word of length <= k in A, C; F_k: those with polynomial 0; hats: the same for rows bw; d_k = dim F_k. hat-F_j E_k = 0 and hat-E_j F_k = 0 for j+k <= 16.
P_k: polynomials of degree <= k. V_k: those that vanish at 0. J: integral from 0. Z = A^2-CA+AC; it maps E_k to F_(k+2).
*Pivot* of a space of columns: a stage where one of its columns has its first nonzero entry; Piv F_k. "F_k is exhausted at m": all pivots are <= m.
R_k(m): rows on the stages 2..m orthogonal to F_k; they act on V_k. K_k(m): those that act as 0. U_k(m): the f in V_k killed by R_k(m). T_k(s): columns of E_k that vanish on 1..s. For k <= 8 polynomials in E_k are unique (lem:sep), and T_k(s) is isomorphic to U_k(s) if F_k is exhausted at s.
Q_j(v): span of the words of length <= j in J, t applied to v. Q_1(S) = S+tS+JS.
A prime ' marks the reflected method ("the other end"). Stage i is the reflected stage 33-i. A column that vanishes on 1..s is a row of the reflected method on the stages <= 32-s; A' and C' act on it as A and 1-C. e = e_32: the last unit column.

## 2. What 32 stages force [P]

**2.1 The count.** *bA = b(1-C); d_5, ..., d_8 = 5, 7, 9, 11 at both ends; e is not in E_8, and Ann(hat-F_8) = E_8+<e>.*
dim E_8 = 9+d_8 >= 20. If bA != b(1-C) and there is an end column, then dim hat-F_5 >= 6 [Q], dim hat-F_8 >= 12 (lem:two), and n >= 20+1+12 = 33. If bA != b(1-C) and there is no end column, then dim hat-F_4 >= 5 (lem:typezero), dim hat-F_8 >= 13 (lem:two, also for k = 4 here [Q]), and n >= 33.
So bA = b(1-C), c_32 = 1, Ae = 0, and n >= 20+1+11 = 32 (lem:end, 2*8 <= 16). All inequalities are equalities. The reflected method is again a tableau with the fewest stages, so the same holds there.

**2.2** *d_9 = 14 at both ends.*
- d_9 >= 14: [G9b], Theorem 1, is stated for p >= 18. Its proof needs only p >= 16 ([C9b], Section 5): uniqueness of polynomials is used up to E_8, and in degree 9 only "a column of F_9 that vanishes on 1..14 is 0" occurs. I went through the uses again, with the same result. The most delicate one is Lemma 3 (b) of [G9] with j = 6, see Section 8.
- d_9 <= 14: let Pi be the space of the P in P_9 with P(C)eta in F_9. E_9 = F_9+<C^j eta, j <= 9>, so dim E_9 = d_9+10-dim Pi. If P is in Pi, then P(0) = 0 (stage 1) and int_0^1 t^a P = bC^aP(C)eta = 0 for a <= 7. So **Pi is contained in <tS>**, S of degree 8, orthogonal to P_7 for the weight t. E_9+<e> is contained in Ann(hat-F_7), of dimension 32-9 = 23. So d_9 <= 13+dim Pi <= 14.

So dim Pi = 1, and **tS(C)eta is in F_9, at both ends. Every row of R_9(m) kills tS.** S(0) != 0: otherwise S = t S_1 with deg S_1 = 7, and int t S S_1 = int t^2 S_1^2 = 0, but S_1 is a nonzero polynomial over Q. So **tS has order exactly 1 at 0.**
(Polynomials are not unique in E_9: the column 0 has the polynomial tS there. Also e is in E_9; this is not used.)

**2.3 One end** [Q]. By [G12], 4.1 to 4.5, (5.1) and the order of stage 16 (they need d_5, ..., d_9 = 5, 7, 9, 11, 14, not d_10; [C35a], 1.1; for p = 17 see Section 8):
- F_7 is exhausted at 11, F_8 at 12, and **Piv F_9 = {2..14,16}**: stage 15 has order >= 9, stage 16 has order 8. K_7(15) = 0.
- T_5(11) = <v>, v has the polynomial v0, dim Q_2(v0) = 6.
- R_7(11) = <psi>, psi kills Q_2(v0). R_9(15) = R_9(16) = <f1>, and R_7(15) has the basis f1, g1, g2, l1, l2 with f1A = g1, f1C = x f1+g2, g1A = l1, g2A = l2, g2C = y g2+eta_0 l1, x != y, l1 a multiple of psi. So, at the stages >= 2,

        f1(C-x)(C-y) = eta_0 f1A^2.                                                                              (2.1)

**2.4 Dimensions of tails.** For a space Y of rows, dim{x in Ann(Y): x = 0 on 1..s} = 32-s-dim Y+dim{y in Y: y = 0 after s}.
- E_8 = Ann(Ann E_8), dim Ann(E_8) = 12. The rows of Ann(E_8) that are 0 at stage 32 are Ann(E_8+<e>) = hat-F_8 (2.1). So for s <= 31 dim T_8(s) = 20-s+#(pivots of F'_8 that are > 32-s).
- dim Ann(E_7) = 15. The rows of Ann(E_7) that are 0 at stage 32 are Ann(E_7+<e>), of dimension 14. hat-F_9 is contained in it (9+7 = 16, and hat-F_9 kills e) and has dimension 14, so it is equal. So dim T_7(s) = 17-s+#(pivots of F'_9 that are > 32-s).

With Piv F'_8 in {2..12} and Piv F'_9 = {2..14,16}:

    s            15  16  17  18  19  20
    dim T_8(s)    5   4   3   2   1   0
    dim T_7(s)    2   1   1   0   0   0                                                                          (T)

**So T_7(16) = T_7(17) = <nu>:** one column nu != 0 of E_7, with the polynomial nu0, and nu vanishes on 1..17.

**2.5 nu is the row f1' of the other end.** As a row of the reflected method nu lives on the stages 1'..15' and is orthogonal to F'_9. It is not 0 on 2'..15', because e is not in E_7. So on these stages it is a nonzero multiple of f1'. Put M_k = int_0^1 nu0 (1-t)^k dt. For 1 <= k <= 9 the column C'^k eta' is 0 at stage 1', so f1'(t^k) = const b(1-C)^k nu = const M_k (length 9+7 = 16). (2.1) for the other end, applied to t^j, j = 1..7, is

    k(k-1)(M_k-e1 M_(k-1)+e2 M_(k-2)) = eta' M_k,   k = 3..9,   e1 = x'+y', e2 = x'y'.                            (REC)

## 3. The plane T_7(15) and the relation (R3) [P]

As in [N35], Section 3, with tS in place of K. s := x+y, G = (t-x)(t-y); o0 = Jv0, u0 = J^2v0; **u = A^2v, B = (C-x)(C-y)v.**

**Lemma 1.** *T_7(15) = <B,u>, with the polynomials G v0, u0.* The dimension is 2, and B, u are independent because dim Q_2(v0) = 6. For w in Q_2(v0), (2.1) gives f1(Gw) = eta_0 l1(w) = 0 and f1(J^2w) = l1(w) = 0. Also

    tJ^2w = J^2(tw+2Jw),   t^2J^2w = J^2(t^2w+4tJw+2J^2w),   J(Gv0) = G o0-(2t-s)u0+2Ju0.                         (3.1)

So f1 kills J^iT^j applied to G v0 and u0 for all words that occur in f1, g1 = f1A, g2 = f1(C-x), l2 = f1(C-x)A, and l1 kills G v0, u0 in Q_2(v0). QED

**Lemma 2.** *The six columns B, u, CB, Cu, AB, Au in T_8(15) (dimension 5) satisfy exactly one relation, and it contains CB. They span T_8(15).* In a relation without CB the coefficient of B is 0, because G v0 has a lower order at 0 than the other four polynomials (x != y, so G has at most a simple zero at 0). The rest is a relation between u0, tu0, J(Gv0), Ju0, and by (3.1) one between o0, to0, t^2o0, u0, tu0, Ju0, which span JQ_2(v0), of dimension 6. So it is trivial. QED

**Lemma 3.** *U_9(16) = Q_1(U_8(16)).* ([N35], Lemma 3; proof repeated.) K_7(16) = 0, because dim R_7(16) = 15-9 = 6 and dim U_7(16) = dim T_7(16) = 1 = 7-6. Let a functional ph on V_9 kill Q_1(U_8(16)). On V_8 the functionals ph, phJ, ph t kill U_8(16), so they are the actions of rows r0, r1, r2 of R_8(16).
r0A-r1 and r0C-r2 are in R_7(16) and act as 0, so r0A = r1, r0C = r2. ph(t^9) = 9ph(Jt^8) = 9r1(t^8) and ph(t^9) = r2(t^8). So 9(r0A)(t^8) = (r0C)(t^8), and r0 is orthogonal to F_9 = F_8+AF_8+CF_8+<(9AC^8-C^9)eta>. So r0 is in R_9(16) = <f1>, and ph acts as r0 on V_9. So the annihilator of Q_1(U_8(16)) is at most <f1>, whose kernel is U_9(16). The other inclusion is clear. QED

**Corollary 4.** *v0 has order 1 at 0, xy != 0, and u_16 != 0. So nu = B-mu u with mu = B_16/u_16, and nu0 has order 1.*
tS is in U_9(16) (2.2) and has order 1, so U_8(16) is not contained in t^2P. By Lemma 2 U_8(16) lies in the span of G v0 and polynomials of order >= 2. So G v0 has order 1.
If u_16 = 0, then B_16 != 0 (dim T_7(16) = 1). u, Cu, AB, Au vanish at 16 and are independent (Lemma 2), so they span T_8(16) (dimension 4), and U_8(16) is in t^2P. Contradiction. QED

The relation of Lemma 2, compared at t and t^2 (B has order 1, u0 order 3), has no B-term and the coefficient 2 at AB. With numbers ka, b, rh (b no longer denotes the weights):

    CB = 2AB+ka Cu-b u-rh Au.                                                                                    (R3)

**Zu = Z nu = 0:** these columns are in F_9 and vanish on 1..16, and F_9 is exhausted at 16.

## 4. The stages 16 and 17 [P]

Let z = c_16, f = ka-mu, om = 2mu-rh. At stage 16 the columns AB, Au are 0 and B = mu u, so (R3) gives z mu = ka z-b, that is **b = fz**. Inserting B = nu+mu u and b = fz in (R3):

    C nu = 2A nu+f(C-z)u+om Au.                                                                                  (U)

**Proposition 5.** *One of the following holds.*
- *(Y1) om = 0, f != 0:  C nu = 2A nu+f(C-z)u. (Here 16, 17 are coupled, a_(17,16) != 0, and c_17 = z.)*
- *(Y2) f = 0, om != 0:  C nu = 2A nu+om Au. (Here a_(17,16) = 0 and c_17 != z.)*

Proof. T_8(16) has dimension 4 and contains nu, A nu, (C-z)u, Au, which are independent (Lemma 2: a relation would not contain CB). dim T_8(17) = 3, so one of the four is not 0 at 17. nu_17 = 0 by (T), and (A nu)_17 = a_(17,16)nu_16 = 0. Let q = (Au)_17 = a_(17,16)u_16. So q != 0 or (c_17-z)u_17 != 0.
Zu = 0 at 17, where A^2u is 0: (z-c_17)q = 0. (U) at 17: f(c_17-z)u_17+om q = 0.
If q != 0, then c_17 = z and om = 0. If q = 0, then (c_17-z)u_17 != 0 and f = 0.
f and om are not both 0: otherwise C nu = 2A nu. With Z nu = 0 this gives CA nu = 3A^2 nu, so y = C nu satisfies Cy = 6A^2 nu = 3Ay. y is 0 where c_i = 0, so y = 3C^+Ay, where C^+ inverts the nonzero nodes. C^+A is nilpotent, so y = 0. But the polynomial t nu0 of y in E_8 is not 0. QED

## 5. The systems Y1 and Y2 [P]

Scale v so that N := nu0 = t+... (Corollary 4). D := deg u0; u0 = J^2v0 has order 3 and v0 is in V_5, so 3 <= D <= 7. D = 3 is impossible, because v0 would be a multiple of t and dim Q_2(v0) = 3. So **D = 4, ..., 7.** N = G u0''-mu u0 by Corollary 4. Let w = f u0 (Y1) or om u0 (Y2); in Y2 I write f for om from here on. Then w = w_3t^3+...+w_Dt^D, w_D != 0, f != 0, and with G = t^2-st+g

    Y1:  tN-2JN = (t-z)w,    Y2:  tN-2JN = Jw;      both:  fN = G w''-mu w,   and (REC) with nu0 = N.

*Coefficients.* N_1 = 1, and for k >= 2 (k-1)N_k = (k+1)(w_k-z w_(k+1)) (Y1) or w_k (Y2), where w_2 = 0. For k >= 1

    f N_k = (k(k-1)-mu) w_k-(k+1)k s w_(k+1)+(k+2)(k+1) g w_(k+2).

k = D gives mu = D(D-1)-a f with a = (D+1)/(D-1) (Y1) or 1/(D-1) (Y2).
*Count for D = 7 [H].* Y1: 9 unknowns w_3..w_7, z, f, s, g and 6 equations leave 3 parameters; (REC) has 7 equations and 3 unknowns, that is 4 conditions. Y2: 2 parameters, 4 conditions. So no solution is expected.
No other condition is used: not x != y, x' != y', nor the equations of the same kind for the other end, nor anything about v0 from the first stages. z = 0 and g arbitrary are allowed.

## 6. Y1 and Y2 have no zero in characteristic 0 [X]

The method is that of [N35b], Section 2 (checked there twice): the equations are made homogeneous in each of four groups of unknowns, M is the integer matrix of all products (monomial)(generator) of a given multidegree, (a) R = rank of M modulo 2^31-19 gives rank_Q M >= R, (b) n-R independent rational vectors K with MK = 0, checked in integers, give rank_Q M <= R, (c) the row of K at the target monomial is 0, so the monomial is in the row space over Q.
Groups: (n2, w_3..w_D), (w1, f, s, g), (w2, S, G^, H), (w3, z); n2, w1, w2, w3 are the homogenizing variables (set to 1), t^2-St+G^ = (1-t)^2-e1(1-t)+e2, H = eta'-12. For Y1 there is a further unknown bb with the generator f z-bb w3.
In the programs the coefficients w_k are called r_k, z is c, bb is b.
**The target is f for Y2. For Y1 it is bb = fz, which excludes z != 0; the case z = 0 is the system Y0 (Y1 with z = 0), with target f.** Each target is multiplied by powers of the homogenizing variables. So f = 0 at every zero, against f != 0.

| system, D | multidegree | rows | columns n | R | k = n-R |
|---|---|---|---|---|---|
| Y2, 4 / 5 / 6 | (2,2,1,0) | 354 / 536 / 750 | 240 / 400 / 600 | 222 / 374 / 567 | 18 / 26 / 33 |
| Y2, 7 | (2,2,2,0) | 3120 | 2100 | 2059 | 41 |
| Y0, 4 / 5 / 6 / 7 | (2,2,2,0) | 1200 / 1760 / 2400 / 3120 | 600 / 1000 / 1500 / 2100 | 582 / 974 / 1467 / 2059 | 18 / 26 / 33 / 41 |
| Y1, 4 | (2,2,2,2) | 4470 | 2700 | 2516 | 184 |
| Y1, 5 | (2,2,2,2) | 6760 | 4500 | 4265 | 235 |
| Y1, 6 | (2,2,2,6) | 25850 | 15750 | 15431 | 319 |
| Y1, 7 | (2,2,3,8) | 99600 | 56700 | 56218 | 482 |

All 12 runs end with "PROVED over Q" (`logs/prove17.log`). **So no tableau with 32 stages exists. QED**

*Cross-checks.*
- `direct17.py` builds the equations from the differential equations and the moments M_k. `prove17.py` uses the formulas for the coefficients and orthogonal test functions. In all 12 cases they span the same space over Q (`compare17.py`) [X].
- The 12 ranks were computed again with another program and the prime 2^31-1: the same numbers (`logs/rank17.log`).
- [M] msolve on `direct17.py`, with f != 0 and all z together: the 8 systems are empty modulo 1073741827 and 1073741789 (`logs/mod17.log`).
- *Controls:* without the last equation of (REC) (Y1, D = 5, 6, 7), or the last two (Y2, D = 5, 6, 7), the Groebner basis modulo 1073741827 is not {1}, so zeros with f != 0 exist (`logs/mod17.log`). This agrees with the count in Section 5. In the four controls of `prove17.py` the target is not in the row space (`logs/control17.log`).

## 7. Tests on stored methods [N] (`stored17.py`, `logs/stored17.log`, 110 digits)

- *Right ends with d_5..d_9 = 5, 7, 9, 11, 14* (one method of order 21 and one each of orders 28, 29, 30): Piv F_9 = {2..14,16}; dim T_7(15), T_7(16) = 2, 1; (U) holds for the columns and for the polynomials, with relative residuals below 1e-47; nu0 has order 1; m_k = f1(t^k) satisfies (REC) with e1 = x+y, e2 = xy for k = 3..9, residuals below 1e-57.
 So the statements about one end describe existing ends. **What fails for these methods:** dim T_7(17) = 0, nu_17 != 0, and f, om are both different from 0. With 32 stages T_7(17) != 0 because of the other end.
- *The four methods of order 17 with 35 stages:* d_5..d_9 = 5, 7, 9, 12, 16 (right) and 5, 7, 10, 13, 17 (left). This agrees with d_9 >= 14 at p = 17; nothing is tight.
- 2.2, the last column of (T) that is used (s = 17), 2.5 and Corollary 4 use 32 stages and cannot be tested at one end. They are short.

## 8. Quoted results, and why they hold at p = 17

Used: lem:min, lem:sep, lem:growth, lem:end, lem:reflection, lem:typezero, lem:two of [SP] (lem:two for k <= 8 <= p-5); dim hat-F_5 >= 6 if bA != b(1-C) (`../../order12/NOTES.md`, Section 2, checked), and lem:two for k = 4 without an end column (`../../checks/order16_end/CHECK.md`, Section 6, and [G9b], Section 6); d_9 >= 14 ([G9b], range in [C9b], Section 5); [G12], 4.1 to 4.5, (5.1), first part of 4.6, with the corrections of [C12a], Section 2; [16b], Lemma 4.

**Range.** [G9b], [G12] and [N35] assume p >= 18 so that polynomials are unique in E_9. At p = 17 they are unique only up to E_8. I looked at each use:
- *Rows.* R_k(m) acts on V_k by r f(C)eta; this needs no uniqueness. (F), (Inj), (E), (K0), (D), (M9) and Proposition 4 of [G9] are statements about rows. Prop. 4 with k = 7 needs K_6(13) = K_7(15) = 0 and the stages 11 to 16 only.
- *Columns.* [16b], Lemma 3 ((L2)), for x in E_k needs uniqueness up to E_(k+2); it is used for k <= 6. (L1) with j <= 6 needs E_7. Lemma 3 (a) of [G9] is used with j <= 6, F_8 exhausted: E_8.
- *Lemma 3 (b) of [G9] with j = 6 and F_9 exhausted at m* ([G9], Proposition 5, used for d_9 >= 14). Here Q_2(U) = Q_2(v) has dimension 6, and every f in it has a column in E_8 that vanishes on 1..m (the word applied to v). If f and tf (or Jf) are in Q_2(U), the column of tf (Jf) is C (A) times the column of f: the difference is in F_9 and vanishes on 1..m.
 So for the columns Y of U the columns AY, CY, A^2Y, CAY are in E_8, ZY = ZAY = 0 and the relations (2.1) of [G9b] hold, and A^2Y != 0 by uniqueness in E_8. The rest of the proof ([G9b], Section 5) uses only these facts.
- In [G12], 4.1 to 4.6, columns occur only in degrees <= 8 (v in E_5, the words of length <= 3 applied to v; U in V_6). F_9 occurs through rows, through (M9), and in the number of stages of order 8.

## 9. What follows, and what does not

- If this is confirmed, order 17 needs at least **33** stages, for classical order and for linear problems. No other order is treated, and nothing here says whether 33 or 34 stages suffice.
- *Order 15 with 27 stages:* the analogous surplus is missing. There d_8 is not forced to be larger than the count needs, so nothing like T_7(17) != 0 follows. This agrees with the pairs found modulo 31, 37, 41 in `../order15_27/`.
- *Remark for other odd orders [H]:* the argument uses that the true minimum of d_(q+1) exceeds d_q by more than 2 although the count uses only d_q. Whether this helps at p = 2q+1 >= 19 was not examined.

## 10. For a checker

1. **2.2 at p = 17**: d_9 >= 14 without uniqueness in E_9 (Section 8), and the upper bound d_9 <= 14 with Pi.
2. **(T), the value dim T_7(17) = 1.** It comes from Ann(E_7+<e>) = hat-F_9 and Piv F'_9 = {2..14,16}. Everything rests on it.
3. 2.3: that [G12], 4.1 to 4.6 (first part) hold at p = 17 with d_9 = 14.
4. Lemma 3 and Corollary 4 with tS in place of K.
5. (U) and Proposition 5 (half a page).
6. `raw` in `prove17.py` and `system` in `direct17.py` against Section 5; that z = 0 is covered by Y0.

## 11. Programs

Python 3 with sympy, numpy, mpmath (numba for `rank17.py`), a C compiler, msolve for the runs modulo a prime. One thread, laptop; the longest case takes 47 s and 0.6 GB. WORK is a scratch folder; the programs delete nothing there. `prove17.py` and `rank17.py` import the linear algebra of `../order18_35b/`.

    WORK=... sh run_all.sh                                all 12 exact proofs                           logs/prove17.log
    WORK=... python3 compare17.py                         two formulations                              logs/compare17.log
    WORK=... python3 rank17.py Y1 7 2,2,3,8               second rank computation                       logs/rank17.log
    WORK=... python3 run_mod.py 1073741827 20 Y1:7:0 ...  msolve; NAME:D:number of dropped equations    logs/mod17.log
    WORK=... python3 prove17.py Y2 7 2,2,2,0 'n2^2*w1*f*w2^2' drop=2     control                        logs/control17.log
    python3 stored17.py FILES                             tests on stored methods                       logs/stored17.log
    WORK=... python3 scan17.py 6 25000 2,2,2,6            search for multidegrees (not part of the proof)

**Not needed or not useful:** the enumeration of patterns modulo 5 and 7 that the task suggested was not made, because Proposition 5 leaves only two patterns. Y1 with the target f for all z at once works for D = 4, 5 with multidegree (3,2,2,2), but not for D = 6, 7 with the multidegrees that I tried ((3,2,2,e), e <= 4 and e <= 5); Y0 and the target fz avoid this.
