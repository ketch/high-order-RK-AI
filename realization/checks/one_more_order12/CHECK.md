# Independent check of `one_more/order12/NOTES.md` (order 12, 19 stages, linear problems)

Date: 2026-12-08. Checked by an AI agent that did not write the notes. Own proofs and own code; nothing is imported from `one_more/order12`, and Theorem J of `one_more/pattern/NOTES.md` is not used. Not peer reviewed, not formalized.
Labels: **[P]** proved here by hand; **[X]** computed exactly; **[I]** certified by interval arithmetic; **[N]** numerical; **[Q]** quoted.

## 1. Verdict

**Theorem 1 of the notes is correct.** Established statement:

> **Theorem [P, X, I].** There are real matrices A (19 x 19, strictly lower triangular) and rows b such that, with c = A1 and C = diag(c), b w(A,C) 1 = <w(J,t)1> for all 4095 words w of length <= 11. With the lower bound 19 [Q, `growth/PROOF.md`, checked in `checks/growth/CHECK.md`], the smallest number of stages for order 12 on linear problems y' = M(t)y is 19 over the reals.

The equalities are exact. Interval arithmetic is used only for (a) the existence of a zero of three equations in three unknowns and (b) a finite list of numbers that must not vanish. Every zero that the construction needs is proved in Section 2. No claim is made about nonlinear problems.

**Errors and omissions in the notes** (none affects Theorem 1):

1. *Free parameters (Section 5): 10, not 9, for each zero.* Stages 11 and 12 have the same node, so they can be mixed: T = I + sigma(e_12 e_11^T - e_12 e_12^T), sigma != 1, commutes with C, fixes 1, and (TAT^-1, bT^-1) satisfies the same conditions [P]. `build_exact.py` fixes sigma by an arbitrary choice of phi_12. My tableau with the same 9 parameters differs from the stored one; after mixing with sigma = -42.69... they agree to 3e-57, and the 10 derivatives are linearly independent [N, `compare.py`].
2. *Consequence for Section 7:* `nonlinear_branch.py` searches a 7-parameter slice of an 8-parameter family. The quadratic form in question does depend on sigma (Section 5 below). So that search does not cover the branch.
3. *Section 3, last bullet: "the row V and the reflected column X overlap" is wrong.* V lives on stages 2..9 and X on 11..18. They do not overlap, and VX = VAX = VCX = 0 still hold; VX = 0 is the equation phi_9(P11) = 0, part of (e1), (e2). What changes is that V and X now have free parameters.
4. *Section 5, missing step:* phi_9 kills P12 and P13. This is needed for the kernels of rho_7..rho_11 and rho_7..rho_12. It follows from f9(P11) = 0 and theta != 0, and theta != 0 always holds over the reals (Section 2, step 3).
5. *Section 6:* "about half" of the conditions of length 12 fail modulo p. In fact 4052 of 4096 (p = 127) and 4092 of 4096 (p = 283) fail [X, rerun of `exact_modp.py`]. Half of *all* 8191 words fail.
6. *Section 7, "b_2 = 0":* proved for the weight of the method only if no stage i in 14..18 has c_i = c_2 and (Ac)_i = 0 (Section 4). It is correct for the second weight of the quadrature formula of the opening.
7. `zhang_sweep.py` never tests the first grid cell of a run (`old` is still `None`), so each of the pieces has a small gap [N].
8. I could not reproduce the "two-parameter" family with a Jordan block (Section 4). In my parametrization the coefficient T of zeta_8' in phi_9'(t-x) gives a one-parameter family for each zero. The phenomenon itself is confirmed (control 4 below).

## 2. Existence: the proof

Notation of the notes. E_k, F_k, L = L_6', J, <.> as there. T = tP_4 with the operators C0, J0: multiplication by t and J, followed by the projection of tP_5 onto T along tL. D_m, d_m: f -> f^(m)(c), f^(m)(0). The *reflected* objects live in the variable 1-t, with the node g in place of c.

**Step 1: (L) and (R) are sufficient [P].** Let V = K eta + F + T + G + H + K e, dimensions 1,5,5,2,5,1, and let A, C have only the blocks eta -> F+T, F -> F+G, T -> T+G+Ke, G -> T+G+H+Ke, H -> H+Ke, e -> Ke, where A eta = C eta = t + (nodes 2..6), T -> T is J0, C0, T -> e is the coefficient of tL (be = 1), Ae = 0, Ce = e. F -> F is the opening (stages 2..6), H -> H the transposed reflected opening (stages 14..18). Let b be 1 on eta, <f> on T, 0 on F+G, 1 on e and at each of the stages 14..18.
*(L): w eta has no G-component for |w| <= 5. (R): bu vanishes on G for |u| <= 5.*
- Columns. If w eta = f + P with f in F and P = w^ in T, 1 <= |w| <= 4, then one more letter gives the T-component J0 P = JP or C0 P = tP (degree <= 5, so nothing is cut off and there is no e-component), and no H. So by (L) every w eta with 1 <= |w| <= 5 is f + w^. For |w| = 6 the components in T + Ke represent w^ in tP_5 (with e = tL), there may be a G-component, and there is no H-component, because only G and H lead to H.
- Rows. Claim: for |u| <= 5 the row r = bu with weight om is <om> on eta, <om f> on T, om(1) on e, 0 on F and G. Induction: (rA)(f) = <om Jf> and (rC)(f) = <om tf> because <om tL> = om(1) for deg om <= 5 [X]. (rA)(e) = 0 = (J*om)(1) and (rC)(e) = om(1). On F, rA and rC only see F+G, where r = 0. On G this is (R).
- A word of length <= 11 is uw with |u| <= 5, |w| <= 6, and (bu)(w eta) = <u~ w^>. Conversely (L), (R) are necessary: E_5 = K eta + F_5 + T, and hat-E_5 annihilates F_6. QED

**Step 2: the ends [P, X].** Opening with c_4 = c_5 = c: rows u4 (stages 4,5) and rho6 (stages 2..6) act on all w eta, 1 <= |w| <= 4, as Z1 = f(c) and Z2 = f'(c) - f(c)/c + mu f'(0), mu = c/c_6 - 1 (for degree 1 this is mu). All identities were verified for symbolic c, c2, c3, s, c6 (`algebra.py`).
So (L) holds if, for a basis gamma_1, gamma_2 of G*, the functionals gamma_k A and gamma_k C on polynomials of degree 1..4 are combinations of Z1, Z2; the block F -> G is then minus the same combinations of u4, rho6. (R) is the reflected statement for the functionals om -> <om, (A g)_T>, <om, ((1-C)g)_T> on (1-t)P_3, g in G. The blocks G -> e and H -> e are fixed by (bA)|_G = (bC)|_G = 0 and bA = b(1-C) on H. The adjoint of J0, C0 for the pairing <om f> of (1-t)P_4 with T is the reflected J0, 1-C0, since <om tL> = 0 and <(1-t)L f> = 0 there.
Identities used [X, all symbolic], with zeta_7 = D_1 + ka d_1, ka = -(c/c_6-1)(c/c_7-1), and zeta_8 = D_2 + la d_2 + w d_1, 1+la = c/c_8, w arbitrary, on degrees 1..4:
 (S7) zeta_7 J = Z1, zeta_7(t-c_7) in <Z1,Z2>; (S8) zeta_8 J - al zeta_7 and zeta_8(t-c_8) - be zeta_7 in <Z1,Z2>, for numbers al, be (denominators c(c-c_6)c_8).
On degrees 1..5, if v is chosen with phi_9(tL) = 0, phi_9 = D_2 + ka d_2 + v d_1:
 (S9) phi_9 J = zeta_7, phi_9(t-c_9) = 2 zeta_7 + (c-c_9) zeta_8, where (la,w) = -c_9/(c-c_9) (ka,v).
Reflected, with c_8' = c_9' = x: phi_9' J = zeta_8' + a zeta_7', **phi_9'(t-x) = theta zeta_7'** (no zeta_8'), with
 theta = 6(5g^2 - 6gx + 2x^2)/(g^2(x-g)), a = 3(3g-2x)/(g(x-g)), and ka' from phi_9'(tL) = 0. (S9')
5g^2 - 6gx + 2x^2 is positive definite (discriminant -4), so theta != 0 over the reals.

**Step 3: the middle [P].** Let P13, P12, P11 in T represent zeta_7', zeta_8', phi_9'. (S9') says J0 P11 = P12 + a P13 and (C0-c_11)P11 = -theta P13, c_11 = c_12 = 1-x. Suppose:
 (Z) zeta_7, zeta_8, phi_9 kill P11, and J0 P10 is in <P11,P12,P13>, where <P10,P11> is the common kernel of zeta_7, zeta_8, phi_9.
- phi_9 kills J0 P11 and (C0-c_9)P11 by (S9) and (Z), hence P12 and P13, since theta != 0.
- Let phi_10 kill P11, P12, P13 and be independent of phi_9. Let phi_10(P10) != 0 and c_10 = phi_10(C0 P10)/phi_10(P10). phi_11 kills P12, P13 with phi_11(P11) = 1; phi_12 kills P13 with phi_12(P12) = 1; phi_13(P13) = 1. Then zeta_7, zeta_8, phi_9, phi_10, phi_11 is a basis of T*, and so is phi_9..phi_13.
- Rows on Q = T+G: rho_7 = zeta_7 + gamma_1, rho_8 = zeta_8 + gamma_2, rho_i = phi_i for i >= 9. Put y13 = (P13, g13), y12 = (P12, g12) with the G-components for which rho_7 and rho_8 vanish on them. g13, g12 are independent: otherwise some P != 0 in <P12,P13> is killed by zeta_7, zeta_8, phi_9, phi_10, phi_11.
- **Definition of A, C on Q** (shorter than in the notes; no free numbers have to be matched): on T by J0, C0 and gamma_1 A = -zeta_7 J0, gamma_2 A = al zeta_7 - zeta_8 J0, gamma_1 C = c_7 zeta_7 - zeta_7 C0, gamma_2 C = c_8 zeta_8 + be zeta_7 - zeta_8 C0; on G by
 A y13 = 0, C y13 = c_13 y13, A y12 = al' y13, (C-c_12) y12 = -be' y13.
- (L) holds by (S7), (S8). (R) holds by the reflected (S7), (S8): (A g13)_T = -J0 P13, (A g12)_T = al' P13 - J0 P12, ((1-C)g13)_T = (C0-c_13)P13, ((1-C)g12)_T = (C0-c_12)P12 + be' P13, and the pairing with om gives -zeta_7' J', -(zeta_8'J' - al' zeta_7'), -zeta_7'(t'-h_7), -(zeta_8'(t'-x) - be' zeta_7'), t' = 1-t.
- *Triangular form:* rho_i A and rho_i(C-c_i) are combinations of rho_j, j < i. On T: i = 7, 8 by definition. i = 9: (S9). i = 10: a functional is in <zeta_7,zeta_8,phi_9> iff it kills P10 and P11; phi_10 J0 P10 = 0 by (Z), phi_10(C0-c_10)P10 = 0 by the choice of c_10, and J0 P11, (C0-c_11)P11 are in <P12,P13>. i = 11: the kernel of the four earlier ones is <P11>, and phi_11 kills P12, P13. i = 12, 13: five earlier ones are a basis. On y12 and y13: rho_7..rho_11 kill y12 and y13, rho_12 kills y13; so for i <= 12 both sides of the relation found on T vanish there. For i = 13 the row rho_13 A (or rho_13(C-c_13)) kills y13, and the rows that kill y13 are <rho_7..rho_12>.
- *C is diagonalizable on the stages 11, 12:* the coefficient of rho_12(C-c_12) at rho_11 is its value at P11, phi_12(C0-c_11)P11 = -theta phi_12(P13) = 0.

**Step 4: the tableau [P].** A is strictly lower and C lower triangular in the basis given by the rows 1, 2..6, rho_7..rho_13, 14..18, 19. The nodes are distinct except c_4 = c_5, c_11 = c_12, c_15 = c_16. These pairs are adjacent, and their entries in C are exactly 0 (the opening, Step 3, the reflected opening). An adjacent entry is not changed by the elimination of the others, so a unit lower triangular matrix makes C diagonal. A stays strictly lower triangular, and A eta = C eta. If all eta_i != 0, scaling the stages gives eta = 1 and c = A1. QED

**What has to be certified:** a real zero (c,g,x) of (Z), and these numbers are not 0: c, g, x, x-g, ka, v, P11'(0), phi_10(P10), the pivots of the linear systems above, 1+la, c/c_7, g/h_7, mu, mu', det(g13,g12), the 168 differences of nodes, 19 numbers eta_i.

*(Z) as three equations.* ka = -P11'(c)/P11'(0); (e1) P11''(c) = 0; (e2) ka P11''(0) + v P11'(0) = 0; (e3) det[J0 P10, P11, P12, P13, q] = 0. For (e3) to imply (Z), P11, P12, P13, q must be independent. The notes take q = t; then v = phi_9(t) != 0 and the independence of P11, P12, P13 are needed, and deg P11 = 5 gives the independence of P10 (no t^5) and P11. So **the conditions v != 0 and deg P11 = 5 are necessary for the test and, with the divisions made later in `certify.py`, complete.** (I checked that each condition in the list above occurs there as a divisor or pivot, except theta != 0, which is automatic.)

## 3. Certification with own code [I]

`certify_own.py`: interval arithmetic written from scratch (integers times 2^-700, outward rounding). The reduced system is different from that of the notes: P10 is normalized by P10'(0) = 0, so P10 = 5c^2t^3 - (15/2)ct^4 + 3t^5, and q = t + t^2 (condition phi_9(q) != 0). The middle block is built as in Step 3.

| | zero 1 | zero 2 |
|---|---|---|
| c, g, x | 0.64069055..., 0.18336888..., 0.60345813... | 0.31182225..., 0.18069353..., 0.56165713... |
| Krawczyk, box radius 1e-60 | image radius <= 5e-109, inside | <= 8e-109, inside |
| quantities certified nonzero | 203; smallest: a difference of nodes, 1.8e-3; smallest eta_i 9.1e-3 | 203; 1.1e-2; 1.1e-2 |
| 4095 conditions of the final tableau | all intervals contain 0, all residuals below 1e-66 | below 2e-52 |

So tableaux exist for **both** zeros (the notes certify the construction only for the first). For zero 1 all 4096 conditions of length 12 are certified to fail, so the order is exactly 12. The zeros agree with the notes. `certify.py` and `check_method.py` of the notes were also run and give the stated results.

Negative controls (`controls.py`), all rejected: shifted centre; c or x off by 1e-30 (A is not triangular at stage 9); a point with (e1) = (e2) = 0 but (e3) != 0 (not triangular at stage 10); tL replaced by another polynomial, also at the zero of the changed system; one entry of A changed by 1e-45 (4072 conditions fail); coinciding nodes.
**Control 4, Jordan block:** for T = 1/50 the changed system has a certified zero (0.64060..., 0.18316..., 0.60144...). All 4095 conditions hold with a triangular C, but C(12,11) = -0.02 and the program stops. So the condition "no zeta_8' in phi_9'(t-x)" is essential and is tested.

## 4. Forced structure, and the case of 18 stages

**Section 2 of the notes [P], correct.** For a minimal generalized tableau with n = 19, p = 12: dim E_6 = 7 + dim F_6, hat-F_5 annihilates E_6, dim F_6 >= 7 (dim F_5 >= 5 and lem:two with k = 5), dim hat-F_5 >= 5. If h != 0, dim hat-F_5 >= 6 [Q, `order12/NOTES.md`, checked earlier], so n >= 20. So h = 0, the reflection applies, and dim F_5 = dim hat-F_5 = 5, dim F_6 = dim hat-F_6 = 7, E_6 = Ann(hat-F_5), hat-E_6 = Ann(F_5). Ann(F_6) = hat-E_5 + K e_1^T: the dimensions are 12 = 11 + 1, and a multiple of e_1^T in hat-E_5 would have a weight om in P_5 with <om t^k> = 0 for k = 1..6, so om = 0, and the row would annihilate eta. Reflected: Ann(hat-F_6) = E_5 + K e.
I also rederived: e in E_6 with polynomial b_19 tL; F_5 is determined on stages 2..6 (dim F_4 is 3 or 4; lem:six or lem:onestep); stage 7 is a pivot of F_6; the decomposition and all block maps. E_6 and H are complementary because hat-F_5 is determined on stages 14..18.
Test [N]: the stored method has dimensions 1,2,3,5,7 for F_2..F_6 and hat-F_2..hat-F_6 and h = 0 (rerun of `check_method.py`).

**Section 3 of the notes.** The summary of the proof for 18 stages agrees with `order12/PROOF_H0.md`. The reasons given for its failure are right (two rows of order 5 before the first row of order 6; the nodes need not be zeros of L; dim F_4 = 3 becomes possible), except the "overlap" (Section 1, item 3). The parameter counts there are heuristic; I did not check them.

**Section 4, stage 7 [P, X]:** the moment equations have rank 4 for c_7 != c_6, with the one solution of type I (for c_7 = 0 it degenerates to d_1, which eq:kill excludes). For c_7 = c_6 the diagonal C selects type II. Moreover c_7 = c is impossible for type I: zeta_7(C-c) = u4 fails at stage 5. I did not check that the lists of alternatives at stages 8 and 9 are complete; the notes do not claim it, and the theorem does not need it.

## 5. All rooted trees

**Proposition [P].** *Let (A,b), c = A1, have 19 stages and satisfy the conditions of order 12 for all rooted trees, over a field of characteristic 0. For a forest phi let x(phi) be its column: x(empty) = 1, A x(phi) for the tree with the branches phi, componentwise products for forests. Its polynomial is formed in the same way with J and products. Let En_k be the span of the columns with at most k vertices, and Fn_k the set of those combinations (of at most k vertices) with polynomial zero. Then h = 0, the dimensions of Section 4 hold, and*
 (a) *Fn_5 = F_5, Fn_6 = F_6, En_5 = E_5, En_6 = E_6. So F_5 and F_6 contain all products y z with y in Fn_i, z in En_j, i+j <= 5 and <= 6, and A of them one degree higher.*
 (b) *sum_i b_i y_i x_i = 0 for y in F_5, x in E_6. In particular sum_i b_i y_i z_i = 0 for y, z in F_5, and y_19 = 0 for y in F_5.*
 (c) *Equivalently to (b): the row (b_i y_i)_i is in hat-F_5 for every y in F_5.*

*Proof.* All trees include the caterpillars, and 19 is the minimum, so Section 4 applies. (bu)x with |u| <= 6, x in Fn_5, or |u| <= 5, x in Fn_6, is a combination of tree conditions of order <= 12 with exact value 0. Columns in Fn_k vanish at stage 1 (the empty forest has coefficient 0). So Fn_5 is in Ann(hat-E_6) = F_5 and Fn_6 in Ann(hat-E_5 + K e_1^T) = F_6. If x has polynomial P, x - P(C)1 is in Fn_k. (b): y x is a combination of forests with at most 11 vertices and polynomial 0. e_19 is in E_6 and b_19 != 0. (c): hat-F_5 = Ann(E_6). QED
These are necessary conditions, not sufficient ones. Given the caterpillar conditions, (b) amounts to 5 equations y_19 = 0, 15 for F_5 x F_5 and 10 for F_5 x G; with m = Ac - c^2/2 a multiple of e_2 and b_2 = 0 these are 4 + 10 + 8, as in the notes.

**Openings with dim F_4 = 3 [P].** m^2, cm^2 and A(m^2) are in F_5, so zeta_7 A and zeta_7(C-c_7) annihilate m^2. They are independent for type I (c_7 != c, see Section 4) and for type II if 6r^2 - 15r + 10 != 0, r = c_6/c, which is always true over the reals. So u4 and rho6 annihilate m^2. If (u4)_4 != 0 and c_2, c_3, c_6 are distinct, then m_4 = m_5 = 0 and (rho6)_i m_i = 0 for i = 2, 3, 6. Since m_2 != 0, (rho6)_2 = 0, so c_3 = c/2, and m_3 = m_6 = 0. This agrees with the notes.
*The weight b_2:* cm - c_2 m and m^2 - m_2 m are in F_5 and vanish on stages 2..6, so they are 0. Hence m = m_2 on a set S of stages with c_i = c_2, (Ac)_i = 0, and m = 0 elsewhere. By (c), (b_i m_i) is in hat-F_5, which is determined on stages 14..18. So b_2 = 0 if S does not meet 14..18. Otherwise I can only prove that the sum of b_i over S is 0. On the branch of Sections 4 and 5 S = {2} when c_2 differs from the later nodes.
The exceptional cases ((u4)_4 = 0; c_2 = c_6 or other equal nodes) are open, as the notes say, and so is dim F_4 = 4.

**Mixing of stages with equal nodes [P].** For c_i = c_j, j < i, the mixing with parameter sigma changes B(y,z) = sum b_k y_k z_k on F_5 to B - sigma b_i (y_i-y_j)(z_i-z_j) and leaves y_19 unchanged (test: error 3e-15). On the branch there are three such pairs, (4,5), (11,12), (15,16). So s, s' and the missing parameter enter *linearly*, and only five parameters (c_6, h_2, h_3, h_6, c_9) enter nonlinearly. 14 equations, 8 parameters.

**How strong is the evidence against a nonlinear method? [N]**

| search | what it covers | strength |
|---|---|---|
| `nonlinear_branch.py` (notes) | one branch, two zeros, sigma fixed. 11 starts for zero 1. Of the 16 starts for zero 2, 6 ended at the penalty value 3742 = 1000 sqrt(14), that is, where no tableau could be built, so 10 count. | very weak: a 7-dimensional slice, few starts, most not converged; the size of the residual (0.13, 0.50) has no scale |
| `nonlinear_own.py` (this check) | the same branch with all 8 parameters, linear ones eliminated | **very weak.** 90 starts (46 + 44) with a normalized residual, and 35 (18 + 17) with the unnormalized one. No solution, but almost all starts ran into degenerate limits; see below |
| `zhang_sweep.py` (notes) | one type of opening, with the assumption G = <t, Ct>, real, first necessary condition only | weak to moderate for that opening; none for others. The smallest distance 2.1e-6 is reproduced and does not change if the root is moved by 1e-9, so it is not a rounding error |

*Own search in detail* (`search_*.log`, `classify.log`, `classify_limit.log`). **No solution of the 14 equations was found, and the runs do not show that there is none.** Neither residual is a good measure:
- *Unnormalized* (basis of F_5 equal to the identity at stages 3..6), stopped by me after 18 + 17 starts (a first version without phase 1 was stopped earlier, and its few starts are discarded). Smallest residual 6.5e-4, not converged; continued in multiprecision it falls further (4.7e-5 in `refine_mp.log`; a longer, unlogged continuation reached 2.3e-6). This is not an approximate solution: b_6 -> 0, stage 6 decouples, and three of the equations are violated by 3 to 8% of their largest terms (`refine_mp.py`).
- *Normalized* (basis of F_5 orthonormal for sum |b_i| y_i z_i), introduced for this reason after I had seen the unnormalized results. 46 + 44 starts; 38 + 35 stopped by a tolerance, the others at 80 evaluations. Smallest residuals 1.5e-5 and 3.1e-10. These are not solutions either: two nodes merge and |b| tends to infinity, which makes the normalized residual small. At the point with 3.1e-10, c_9 = -1.4e-18, max |b_i| = 5e17, and the unnormalized |y_19| stays at 1.31 as c_9 -> 0.
- In 88 of the 90 normalized runs two nodes agree to within 1e-5 at the end point as printed (6 digits); for 28 of these no tableau can be built there. The other two runs ended at residual 1.00.

So there were no informative local minima with separated nodes. A useful search would have to keep the nodes apart, or solve y_19 = 0 (a curve in five unknowns) and follow it. What speaks against a solution on this branch is the count, 14 equations for 8 parameters, and that is heuristic.

t_7 = 10r^3 - 15r^4 + 6r^5 was rederived by hand, and (al + be c_i)t_i = -c_i L(c_i) follows from e in E_6 under the stated assumption [P]. t_7, t_8 = 0.3729410946, 0.2962259939 for Zhang's method agree with the formulas to 10 digits [N, `zhang_values.py`].
**The nonlinear question at 19 stages is open.** The searches say nothing about other branches (other zeros of the reduced system, type II, dim F_4 = 4, second pivot of F_6 after stage 8). The reliable input for further work is the Proposition.
The stored linear method does not have order 12 for nonlinear problems: some y in F_5 has y_19 = 87.6 at its parameter values [N].

## 6. Gaps

None in Theorem 1, given the lower bound. Quoted and not checked again here: the lower bound and "h != 0 implies dim hat-F_5 >= 6" (both have their own checks). Not checked: the heuristic counts, the completeness of the branches, and the statements in Section 7 of the notes about the curves for stage 9.

## 7. Files and commands (one core, seconds each unless noted)

    python3 algebra.py          # exact identities (algebra.log)
    python3 certify_own.py      # certificate, writes own_zero0.txt, own_zero1.txt (certify_own.log)
    python3 controls.py         # negative controls (controls.log)
    python3 compare.py          # comparison with the stored tableau, 10 parameters
    python3 zhang_values.py; python3 stored_y19.py
    python3 nonlinear_own.py test
    python3 nonlinear_own.py 0 100000 7 1500; python3 nonlinear_own.py 1 100000 8 1500      # 25 min each, workstation: search_0.log, search_1.log
    python3 nonlinear_own.py 0 100000 7 2400 unnormalized; the same with 1 and 8            # stopped early: search_unnormalized_0.log, _1.log
    python3 classify.py search_0.log search_1.log; python3 classify.py limit                # end points: classify.log, classify_limit.log
    python3 refine_mp.py 0 1.48418 -1.7774 0.126972 0.55863 0.0147254 60                    # continues the best unnormalized point: refine_mp.log

The searches were run with other library versions than those on the laptop. The first normalized run is reproduced there to all printed digits; the first unnormalized one only in phase 1, after which it takes another path.
