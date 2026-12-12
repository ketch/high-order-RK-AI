# Order 12 with 19 stages, all rooted trees

Date: 2026-12-08. Status: **a method was found.** Numerically certain (Section 2); the existence of an exact method is proved. An independent proof with its own certificates for both stored methods is in `../../checks/one_more_order12_nonlinear/CHECK.md`, which also confirms Lemmas 1 to 4 and fills two small omissions (Lemma 1: al != 0; Lemma 2: the case phi_9 A = 0).

**Result.** *There is an explicit Runge-Kutta method with 19 stages and classical order 12 (all 7813 rooted trees).* `methods/s19_p12_first.txt` (removed 2026-12-12; kept copy `search/solutions/s19_p12_realization_first.txt`; see realization/cleanup/METHODS.md), 100 digits. D. K. Zhang states 20 stages. With the lower bound 19 [Q, `../../growth/PROOF.md`], 19 is the minimum.
Labels: [P] proved here (not checked by others); [I] certified with ball arithmetic; [X] exact computation; [N] numerical; [Q] quoted; [C] conjecture or heuristic count.
Notation: `checks/one_more_order12/CHECK.md`, `order12/PROOF_H0.md`. Rows are compared at stages >= 2. nu_k(r) = r C^k 1/k!.
"The row r acts as phi" : r P(C)1 = phi(P) for P(0) = 0 and the degrees available. delta_x: P -> P(x), D_x: P -> P'(x), d_0: P -> P'(0), I_x: P -> int_0^x P.
zeta_i (i = 7, 8, ...): the row on stages 2..6 and i that annihilates F_5. L = L_6' (shifted Legendre).

## 1. The dichotomy for both ends [P] (any field of characteristic 0, n = 19, p = 12)

Let G_2 < G_3 < G_4 < G_5 be spaces of columns, closed as usual (A, C map G_k into G_(k+1)), with F_k <= G_k and G_5 = F_5, dim 5.
**Lemma 1.** If dim G_4 = 4, then c_7 = c_8 = x != 0, c_6 != x, zeta_7 acts as I_x and zeta_8 (after adding a multiple of zeta_7) as delta_x, degrees <= 5, zeta_8 A = zeta_7, zeta_8 C = x zeta_8.
Proof. G_4, G_5 restrict isomorphically to stages 2..5, 2..6 (lem:onestep). w = row on 2..6 annihilating G_4; zeta_7 A = al w, zeta_7(C-c_7) = be w, and be = 0 if c_6 = c_7. No two adjacent numbers among nu_1..nu_4(w) vanish (Step 1 of lem:opening). As in PROOF_H0, al = 1 and (k+1-be) w_k = c_7 w_(k-1), k = 2,3,4.
If c_7 = 0: w_2 = w_4 = 0, w_3 != 0, be = 4, and k = 1 gives 2 w_1 = 4 w_1, so w_1 = w_2 = 0, a contradiction. So x = c_7 != 0 and a_k = nu_k(zeta_7) satisfies (k+1-be) a_(k+1) = x a_k (k = 1..4), a_3, a_4, a_5 != 0.
Rows on 2..7 annihilating G_4: <w, zeta_7>. Normalize zeta_8 A = zeta_7 (zeta_8 A = 0 gives zeta_8 = 0). Then (k+1-be') a_k - c_8 a_(k-1) = be'' a_(k+1), k = 2,3,4, that is (k+1-be'-(c_8/x)(k-be))(k+1-be) = be'' x: an identity in k, so c_8 = x, be'' = 0, be' = 1+be (for be = 3 check k = 2,3,4 directly). Since c_7 = c_8, stage 7 of zeta_8(C-x) = be' zeta_7 gives be' = 0, be = -1. So nu_(k+1) = x nu_k/(k+2), which is I_x. be != 0 gives c_6 != x. QED
**Consequences.** (a) dims 3,4,5 of G_3, G_4, G_5 are impossible (there the rows at stages 6 and 7 force c_6 = c_7, be = 0). So dim F_3 = dim hat-F_3 = 2; the dimensions of F_2..F_5 are 1,2,3,5 (**type A**) or 1,2,4,5 (**type B**), at both ends.
(b) For all trees: hat-Fn_3 (rows of degree <= 3 with weight 0, forests allowed) equals hat-F_3, and **(b_i m_i) is a multiple of hat-m** (otherwise hat-Fn_2..hat-Fn_5 have dimensions 2,3,4,5).
(c) Type A and Fn_4 != F_4 is impossible: Lemma 1 for Fn_k gives zeta_7 = I_x, which is type A3 of PROOF_H0, excluded there over every field. So m^2 is in F_4 always, without the assumption "over the reals".
**Lemma 2 (type B).** zeta_8 annihilates F_6 (the second pivot of F_6 is not stage 8), hence **L(x) = 0**. Proof: otherwise there is phi_9 on 2..9, phi_99 != 0, annihilating F_6, with phi_9 A, phi_9(C-c_9) in <zeta_7, zeta_8>.
If phi_9 A contains zeta_8, then phi_9 = al delta_x + al' D_x + ka d_0; delta_x, D_x, d_0, I_x are independent on tP_4, so c_9 = x, ka = 0, phi_9(C-x) = al' zeta_8, false at stage 8. Otherwise phi_9 A = zeta_7 (scaled), phi_9(C-c_9) = (x-c_9) zeta_8, and phi_9 - zeta_8 is killed by A and C-c_9, so it is 0, a contradiction. e = e_19 is in E_6 with polynomial tL, and zeta_8 e = 0. QED
**Lemma 3.** Type B at both ends is impossible: zeta_8 and the reflected column are supported on stages 2..8 and 12..18, and Sections 4, 5 of PROOF_H0 apply word for word. So at least one end has type A.

## 2. The method: tests

| test | result |
|---|---|
| `hp.py` (construction, about 130 digits, `logs/hp_first.log`) | all 7813 conditions of orders 1..12: errors <= 4.1e-118; order 13: 4.94e-5 [N] |
| `check_trees.py` on the file (mpmath, shares no code with the construction, own tree generator) | <= 1.9e-96 from the 100 stored digits; order 13: 4.94e-5 [N] |
| `checks/moderate_dirk/series_test.py` (the supervisor's power series test) | relative defects <= 8e-94 at orders 1..12; not 0 at order 13 [N] |
| `certify.py` (`logs/certify_first.log`) | the reduced system F1..F8 has an exact real zero within 1e-170 of the stored parameters [I]; at that zero all 7813 residuals are enclosed in intervals that contain 0 and are below 1.5e-115 |

The first method is not practical: max |a_ij| = 24197, nodes between -0.20 and 2.24. The weights are small (max |b_i| = 0.22), and b_2 = b_3 = b_4 = b_6 = 0.

## 3. The branch, and why the order conditions for all trees follow

Z = {2,3,4,6}, W = the other 15 stages. c_4 = c_5 = a, c_3 = a/2, c_6 = c_7, c_2 free. Stages 1..5 are the classical four-stage method on [0,a] (a_52 = 0); n = e_3 - 4e_4 + n_6 e_6 with n_6 = -8c_6^2(c_6-a)/a^3 is in F_3. Opening of type A with stage 7 of type II.
All defects of degree <= 4 vanish on W. F_5 = K^Z + <t>, t = Ac^4 - c^5/5 on W and 0 on Z. F_6 restricted to W is <t, ct, h>, h = A(c^2 n). **h is in general not in <t, ct>.** `zhang_sweep.py` in `../order12` assumed F_6 = <t, ct> on the later stages, and this is why it found nothing: the assumption costs one more equation for each further stage.

**Lemma 4 [P].** *Let a 19-stage tableau satisfy the caterpillar conditions of order 12, let F_5 = K^Z + <t>, F_4 <= K^Z, F_6 on W be contained in <t,ct,h>, m a multiple of e_2, and cL(c) = al t + be ct + ga h on W without stage 19, ga != 0. If t_19 = 0 and sum b_i t_i^2 = sum b_i c_i t_i^2 = 0, then all trees of order <= 12 are satisfied.*
Proof. b is orthogonal to F_5, so b = 0 on Z. (i) sum b_i t_i h_i = 0: e - b_19 c L(c) is in F_6, and b_i t_i is orthogonal to P_6(c) (5 + 6 = 11) and to e (t_19 = 0). So it is orthogonal to al t + be ct + ga h. (ii) By induction on the number k <= 11 of vertices, x(phi) minus its polynomial in c lies in F_k + [k >= 10] <t^2> + [k = 11] <ct^2, A t^2, th>.
For a product of two defects of degrees i, j >= 2: on Z it is in K^Z, which is in F_5, and i+j >= 5 except for m^2, a multiple of m. On W it vanishes unless i, j >= 5, and then i+j is 10 or 11 and it is t^2, or t times an element of <t,ct,h>. Products with polynomials in c, and A, stay in these spaces. b annihilates F_k (k <= 11), t^2, ct^2, A t^2 (bA = b(1-c)) and th. QED
*The hypotheses on F_5, F_6 follow from the first 8 stages:* n = 19 is minimal, so dim F_5 = 5, dim F_6 = 7, F_5 is determined on stages 2..6, and G (the elements of F_6 that vanish there) on stages 7, 8. If y in F_5 has values only at stages 2..6 with one node c_j and vanishes at 7, 8, then (c-c_j)y is in G and vanishes at 7, 8, so it is 0, and y is supported on the stages with node c_j. The remaining nodes are different.

## 4. Construction and existence

Functionals on tP_5 (a = 1 after scaling): zeta_7 = delta_{c7} - t_7 delta_a, zeta_8 = delta_{c8} - t_8 delta_a. Stage 8 was required to have vanishing defects of degree 4; this is one equation, and then it holds at all later stages.
phi_9, phi_10, phi_11: rows on the first 9, 10, 11 stages that annihilate F_6. phi_i J and phi_i(t-c_i) are combinations of zeta_7, zeta_8 and the earlier phi_j, and phi_i(tL) = 0. c_7/a and c_8/a determine c_9, a and c_10 up to finitely many choices; c_11 is free.
Pi_11 in tP_4: killed by zeta_7, zeta_8, phi_9, phi_10. phi^(om) = <om Pi_11>, in the variable s = 1-t. **Reflected end of type A-I:** phi^ J = C(D_c' + ka' d_0). This gives two equations in (c_7/a, c_8/a) (F4, F5), with isolated solutions.
*Join (first 11 | last 8 stages), Theorem J of `../pattern/NOTES.md` [Q, checked].* Residual polynomials: U_5 = 0 on the left, hat-U_4 = 0 on the right, and hat-U_5 is the three-dimensional annihilator of the reflected zeta^_7, zeta^_8 = <phi^ J, phi^(s-(1-c_11))>, that is of J Pi_11 and (t-c_11)Pi_11.
phi_9, phi_10, phi_11 kill both: phi_i J and phi_i(t-c_i) are combinations of functionals that kill Pi_11, and phi_i Pi_11 = 0 for i = 9, 10. So hat-U_5 is the span of the weights of phi_9, phi_10, phi_11. These rows vanish on the last 8 stages and annihilate F_6, so hat-U_5 is orthogonal to U_6. The two blocks have no common node, so a tableau exists. [P, to be checked; ranks of E_5 on 11 and hat-E_4 on 8 stages were seen only numerically]
*Equations:* F1: At in <t,ct,h> at stage 9. F2, F3: phi_9(tL) = phi_10(tL) = 0. F4, F5: as above. F6..F8: t_19, sum b t^2, sum b c t^2. Unknown: c_7/a, c_8/a, c_9/a, a, c_10/a and r3, r6, rs; fixed: c_11, r2, c_2 (r2, r3 = reflected c_2, c_3 divided by c', r6 = reflected c_6, rs = mixing of stages 15, 16).
So on this branch **the methods form families with three free parameters** (c_2, c_11, r2): the scaled 9 x 10 Jacobian with sum b t h included has eight singular values >= 1.6e-6 and one below 2e-20 [N], as Lemma 4 (i) predicts.
*Certificate:* existence of an exact zero [I]; nodes different except (4,5), (6,7), (15,16); b_12..b_19, the 3 x 3 determinant for <t,ct,h> and ga not 0 [I]. `hp.py` solves selected square subsystems of consistent linear systems. At an exact zero the other equations hold by the argument above, and the enclosures agree with it.

## 5. Other solutions [N, double precision]

Middle equations (`search_I1.py`, `logs/middle_*.log`, 2 runs of 25 minutes): about ten real solutions, some equal up to exchanging stages 8 and 9 (a_98 = 0). Which of them give methods:

| (c_7/a, c_8/a, c_9/a, a, c_10/a) | methods found |
|---|---|
| 0.24354, 0.65891, 3.22211, 0.47684, 4.70690 | first method; 54 starts gave 19 methods (all max abs a = 24197, which comes from the first 11 stages) |
| 0.15409, 1.83947, 0.47165, 0.58128, 1.56070 | yes, **max abs a = 137.5**, nodes in [0, 1.07]: `logs/small_coefficients.txt`. Added by the supervisor: refined to 100 digits with `hp.py` (`methods/s19_p12_small.txt` (removed 2026-12-12; kept copy `search/solutions/s19_p12_realization_small.txt`; see realization/cleanup/METHODS.md), `logs/hp_small.log`); all 7813 conditions hold to 1.1e-97 in a separate test. Not certified |
| 0.23603, 0.55234, 1.60182, 0.52686, 1.74284 | one found with max abs a = 3.4e5 |
| 0.17126, 0.50904, 1.92735, 0.43011, 2.20388 | none; few starts passed the accuracy test, so no conclusion |
| 0.45350, 0.21363, ...; 0.36302, 0.15183, ...; 0.25613, 0.23224, ...; 1.06257, -0.46496, ... | none or not tried. Nearly all starts were rejected by the accuracy test; the last two were seen to be degenerate or ill-conditioned. No conclusion |

## 6. Table of cases (both ends)

| left end (all trees) | reflected end | status |
|---|---|---|
| dims 1,3,4,5 at either end | any | impossible [P], Lemma 1 |
| B | B | impossible [P], Lemma 3 |
| A, defects of degree 4 vanish on W, stage 7 of type II | A-I | **methods exist** |
| same | A-II, or c_11 = c_12, or B | not studied; the count for A-II is the same [C] |
| A with stage 7 of type I | any | not studied further (the branch of `../order12`, overdetermined by count [C]) |
| B | A | not studied (overdetermined by count [C]) |

## 7. Failed approaches

- Least squares on residuals normalized by sum |b| t^2: two nodes merge and the normalized residual goes to 0 without a solution (as in CHECK.md, Section 5). What worked: solve the middle equations first, eliminate the mixing parameter of stages 15, 16, then Newton's method for three equations in four unknowns with a lower bound for the node distances.
- Solving all middle equations at once with invariants of the 3 x 3 pencil (`tmp/solve_mid.py`): no convergence in short runs.
- Secant method for rs: diverges, because sum b t^2 is a fractional linear function of rs. `nl4.py` fits this function.
- Interval LU decomposition of the 107 x 107 system for the join: the radii grow by about 1e150. With preconditioning the test passes.

## 8. What a checker should look at first

1. The file `search/solutions/s19_p12_realization_first.txt` with their own tree test. 2. Lemma 4 and the derivation of its hypotheses. 3. Section 4: the spaces U_j, hat-U_l for the split 11 | 8, and that the selected subsystems imply the others at an exact zero. 4. `certify.py`: Cauchy estimates and the use of Brouwer's theorem. 5. Lemmas 1 to 3 are not needed for the existence result.

## 9. Next steps

1. Done: independent check. 2. Done in the check: certify the solution with max |a| = 137.5 (high precision: done, `hp.py OUT DIGITS c11 u1..u9`, order of u: the five middle numbers, r2, r3, r6, rs; the file lists c11, r2, r3, r6, then rs) and certify it. 3. Use the free parameters and c_2 to reduce coefficients and the error constant; study a reflected end of type A-II. 4. The same idea (do not assume that F_(k+1) is <t, ct> on W) at orders 13 and 14.

## 10. Files

`hp.py`, `certify.py` need python-flint; run `certify.py methods/s19_p12_first.txt (removed 2026-12-12; kept copy `search/solutions/s19_p12_realization_first.txt`; see realization/cleanup/METHODS.md) -2013/10000` in this folder (2 minutes, one core). `check_trees.py FILE DIGITS`. Search: `chain.py`, `kii.py`, `search_I1.py`, `refine_s.py` (middle equations), `mid.py`, `build.py`, `fastjoin.py`, `fastjoin_words.py` (tableau), `nl3.py`, `nl4.py`, `run_all.py`, `opt.py` (nonlinear equations), `trees.py`. `supports.py`: defect spaces of a stored method. `tmp/`: scratch, not to be committed.
