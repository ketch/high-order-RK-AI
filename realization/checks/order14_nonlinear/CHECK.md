# Check of `one_more/order14_nonlinear2/NOTES.md`, and proof of existence: order 14 with 25 stages, all rooted trees

Date: 2026-12-08. One independent checker, who is also the author of the existence proof; nobody else has checked the proof yet. Not peer reviewed, not formalized.
Labels: [P] proved here; [X] exact computation; [I] certified with ball arithmetic (own code); [N] numerical; [Q] quoted.
No code of the notes is used; the stored tableaux give starting values only. `ball.py` is a copy from `../order13_nonlinear`, `halves.py` is adapted from there.

## Verdict

**Theorem 1 [P]+[X]+[I].** *There is an explicit Runge-Kutta method with 25 stages, real algebraic coefficients and classical order 14: all 53272 order conditions of orders 1 to 14 hold exactly. Its order is not 15. One such method lies within 1e-107 (every coefficient) of `methods/s25_p14_small.txt` (removed 2026-12-12; kept copy `search/solutions/s25_p14_realization_small.txt`; see realization/cleanup/METHODS.md) (max |a_ij| = 478), one within 1e-104 of `s25_p14_smaller`, one within 1e-102 of `s25_p14_first`.*

**Theorem 2 [P]+[I].** *Near the method `small` the explicit 25-stage methods of order 14 form a manifold of dimension exactly 3.* Parameters: c_2/c_4, and the mixing of the stages (4,5) and of the stages (6,7), which have equal nodes and weight 0.

- With the lower bound 24 [Q, not rechecked], the minimal number of stages for order 14 is 24 or 25. Nothing here decides between the two.
- The proof: one regular square system (18 equations, 18 unknowns), then proofs by hand. No enclosure that contains 0 is used as an equality.
- **The structural claims of the notes (type T2, the linear part, the reduction to five equations and one for theta) are correct.** No wrong statement was found; Section 8 lists omissions and what was not checked.

## 1. Notation and two lemmas

Words in X, Y: X acts as A on columns and as J (integral from 0) on polynomials, Y as C or t. W_j: combinations of words of length <= j. w^: polynomial of w as a column, u~: as a row, so <u~ v^> = <(uv)^>, where <f> is the integral over [0,1]. P_j: polynomials of degree <= j; V_j = tP_{j-1}. delta_x f = f(x). B(g,f) = int g(1-t)f(t)dt. K^Z: columns supported on the set Z of stages.
A *left system* is (A, C), A strictly lower triangular, C diagonal, A1 = C1; phi(w) = w(A,C)1; F_j = {phi(w): w in W_j, w^ = 0}.
A row r with a functional f *has order j* if r phi(w) = f(w^) for |w| <= j. Such rows annihilate F_j. The row e_1 has every order, with f = delta_0. B_j: common kernel in P_j of the functionals of the rows of order >= j (so B_j is in V_j). If phi(w) = 0 and w is in W_j, then w^ is in B_j.

**Lemma A (one more stage) [P].** *Let nu be a functional on P_j that vanishes on J B_{j-1} + (t-x)B_{j-1}. Then there are combinations sigma, g of the rows of order >= j-1 whose functionals on P_{j-1} are f -> nu((t-x)f) and f -> nu(Jf). Suppose sigma_k = 0 whenever c_k = x. Put tau_k = sigma_k/(x-c_k) (0 if c_k = x), zeta = nu(1) + tau 1, and suppose zeta != 0.
The new stage with node x and row (g + tau A)/zeta gives a left system, and (-tau, zeta) is a row of order j with functional nu.*

*Proof.* sigma and g exist because the functionals vanish on B_{j-1}. Let S(w) = nu(w^) + tau phi(w). Then S(1) = zeta, S(Yv) - xS(v) = nu((t-x)v^) - sigma phi(v) = 0, and S(Xv) = nu(Jv^) + tau A phi(v) = (g + tau A)phi(v) for |v| <= j-1. By induction S(w) is zeta times the new entry of phi(w). S(X) = nu(t) + tau A1 = nu(t) + tau C1 = S(Y), so the row sum is x. QED
(The program finds sigma, g from regular square subsystems. Since solutions exist, these are the solutions. The lemma also holds if only some of the rows of order >= j-1 are used, with their common kernel instead of B_{j-1}.)

**Lemma B (join) [P].** *Let L, R be left systems with 12 and 13 stages, no node c_j of L equal to y_i = 1 - h_i, h_i a node of R, and phi_R(W_12) the whole space. Let U_j, Uh_j be the sets of polynomials w^, w in W_j, phi(w) = 0, for L and R. If B(g,f) = 0 for g in Uh_l, f in U_j, l + j <= 13, there are A21, z2, b1 such that A = [[A1,0],[A21,A2]], C = diag(C1,C2), eta = (1,z2), b = (b1,1...1) satisfy A eta = C eta and b w eta = <w^> for |w| <= 13.* Here A2, C2 is the reflection of R: transposed, stages in reverse order, C2 = 1-h.

*Proof.* Let psi(u) = (1...1)u(A2,C2) and beta(u,v) = <u~ v^> for u in W_l, v in W_j, l+j <= 13.
1. A flag and one subspace have a common adapted basis. Take such bases for (W_l, ker psi) and (W_j, ker phi). beta = 0 on pairs in ker psi x ker phi. So beta = beta1 + beta2, where beta1 = 0 if phi(v) = 0 and beta2 = 0 if psi(u) = 0: give beta1 the pairs of basis vectors with phi(v) != 0.
2. For a letter Z put D_Z(u,v) = beta2(u,Zv) - beta2(uZ,v) = beta1(uZ,v) - beta1(u,Zv), total degree <= 12. It is 0 if psi(u) = 0 (first form) or phi(v) = 0 (second form). So in adapted bases there is a matrix R_Z with D_Z(u,v) = psi(u) R_Z phi(v).
3. Let b1 phi(w) = beta1(1,w), psi(w) z2 = beta2(w,1). The sum of D_Z(u,v) over all factorizations w = uZv is beta2(1,w) - beta2(w,1). So b w eta = beta(1,w) = <w^> for the block matrices with lower left blocks R_X, R_Y.
4. e = R_X 1 + A2 z2 - R_Y 1 - C2 z2 satisfies psi(u)e = beta2(u,X-Y) = beta(u,X-Y) - beta1(u,X-Y) = 0 for |u| <= 12. These rows span, so e = 0.
5. Since there is no common node, a conjugation by [[1,0],[M,1]] removes R_Y. QED

## 2. The right half (reflected variable s = 1-t; 13 stages)

Parameters c, D, w, w' and r_2, r_3, x6, x8, x10, th. Nodes 0, r_2c, r_3c, c, c, x6, ..., x11, w, w'. q = s(s-c), g = 12D(D+1)/c^2, e = -12(D+1).
**The pairs (x6,x7), (x8,x9), (x10,x11) satisfy (c-x)(c-y) + Dxy = 0** ("partners"; y = c(c-x)/(c-(1+D)x)).
*Stages 1..5:* the general classical method of order 4 and its weights as row 5 [X: stage 5 has order 4 with functional delta_c, all 31 words, identity in r_2, r_3]. So row 5 of A has order 3 and functional int_0^c, and B_3 = <qq'>.

| stage | order | functional nu | why Lemma A applies [X, `identities.py`] | afterwards |
|---|---|---|---|---|
| 6 | 4 | f'(c) + ((c-x6)/x6) f'(0) | kills q^2 = 2J(qq'), (s-x6)qq' | B_4 = <q^2, (s-x6)qq'> |
| 7 | 5 | nu_7 = f'(c) + D f'(0) | kills J and (s-x7) of both | nu_7((s-x6)qq') != 0: B_4 = <q^2> |
| 8 | 5 | nu_8 = (c-x9)f''(c) - x9 D f''(0) | kills Jq^2, (s-x8)q^2 | nu_8(q^2) != 0: B_4 = 0 |
| 9 | 6 | nu_9 = f''(c) + D f''(0) | nu_9 J = nu_7, nu_9(s-x9) = 2nu_7 + nu_8 | B_5 = {f''(0) = f''(c) = 0 = nu_7(f)} |
| 10 | 6 | nu_10 = (c-x11)f'''(c) - x11(D f'''(0) + g f'(0)) | kills JB_5, (s-x10)B_5 | |
| 11 | 7 | nu_11 = f'''(c) + D f'''(0) + g f'(0) | nu_11 J = nu_9 + g delta_0, nu_11(s-x11) = 3nu_9 + nu_10 + g delta_0 | B_6 = <om, v0, s v0> |
| 12, 13 | 7 | nu_w, nu_w' | see below | B_6 = <om>, B_5 = 0 |

Here v0 = s + e(s^3/(6c^2) - s^4/(6c^3) + s^5/(20c^4)) and **om = Jv0**. nu_9, nu_10, nu_11 kill om, v0, sv0 [X] and are independent on V_6 [I], so this is B_6 after stage 11.
*Stages 12, 13.* K = tL/56, L the derivative of the shifted Legendre polynomial of degree 7. Partial integration gives <gK> = g(1)/56 for deg g <= 6. **Equation (1): nu_11(K) = 0.**
nu_w is defined modulo nu_11 by: it kills om, Jom, s om, K, (s-w)v0. **Equations (11), (12): nu_w((s-w)sv0) = 0**, for w and for w'. Since J(v0) = om and J(sv0) = s om - Jom, nu_w kills J and (s-w) of <om,v0,sv0>. So both stages can be added with the rows e_1, r_9, r_10, r_11 only.
nu_w(v0), nu_w'(v0) != 0 and w != w' [I], and nu_w(sv0) = w nu_w(v0). So nu_w, nu_w' are independent on <v0,sv0>, and B_6 = <om>. om has degree 6 (e != 0), so B_5 = 0.
**B_7 = <om, Jom, s om, K>:** nu_11, nu_w, nu_w' are independent on V_7 and kill these four polynomials; K'(0) = 1 and e != 0 show that the four are independent.
Finally stage 5 is replaced by (1-th) stage 5 + th stage 4 (same node): A -> SAS^{-1}, rows r -> rS^{-1}. All statements above remain true. From now on R is this system.
*Span.* The rows of order >= 6 are R_1 = e_1 and R_2..R_6 (stages 9..13). Seven elements of F_6 are independent on stages 2..8 [I], so dim F_6 = 7 and **F_6(R) is exactly the common kernel of R_1..R_6**. Their functionals are independent on P_6 [I]. So phi(W_6) = K^13.

## 3. The left half (12 stages)

Parameters d, k, w0, w0', w1, w2, w3, s0 and c_2. Nodes 0, c_2, d/2, d, d, k, k, w0, w0', w1, w2, w3. Z = {2,...,7}, W = the other stages. q = t(t-d).
*Stages 1..5:* row 5 is d(1,0,4,1)/6; with al = c_2/d: a_32 = d/(8al), a_42 = -d/(2al), a_43 = 2d [X: 31 words].

| stage | order | functional | condition of Lemma A | afterwards |
|---|---|---|---|---|
| 6 | 4 | f'(d) + ((d-k)/k) f'(0) | as in Section 2 | B_4 = <q^2, (t-k)qq'> |
| 7, node k | 5 | nu_7 = delta_k - a delta_d, a = r^3(6r^2-15r+10), r = k/d | a = Jq^2(k)/Jq^2(d), and 2J((t-k)qq') = (t-k)q^2 - Jq^2 [X]; tau = a e_5 | B_4 = <(t-k)qq'> |
| 8 | 5 | delta_w0 | **equation (2): J[t(t-d)(t-d/2)(t-k)](w0) = 0**; tau = 0 | B_4 = 0 |
| 9 | 5 | delta_w0' | none; tau = 0 | dim B_5 = 2, B_5 vanishes at w0, w0' |
| 10 | 6 | L1 = delta_w1 - u0 delta_w0 - u1 delta_w0' | kills JB_5: two equations define u0, u1; tau = u0 e_8 + u1 e_9 | L1 = delta_w1 on B_5, not 0: B_5 = <f5> |
| 11 | 6 | L2 = delta_w2 - s0 delta_w0 - s1 delta_w0' | kills Jf5: defines s1; tau = s0 e_8 + s1 e_9 | f5(w2) != 0: B_5 = 0, dim B_6 = 4 |
| 12 | 7 | **nu_12 = B(om, .)** | **equations (3) to (10): nu_12 kills Jf, (t-w3)f for a basis f of B_6** | B_6: kernel of L1, L2, nu_12 in V_6 |

At the stages 9, 10, 11 the condition for (t-x)B_5 holds automatically, because B_5 vanishes at w0 and w0' (at stage 9 already B_4 = 0). If nu_12((t-w3).) is a combination of L1, L2, the row r_12 is supported on W.

*Join [P].* U_j = 0 for j <= 5 and Uh_l = 0 for l <= 5. So only (j,l) = (6,7), (7,6) matter (they include (6,6)).
(7,6): U_7 is in the kernel of nu_12 = B(om,.), and Uh_6 is in <om>. (6,7): let f be in U_6. Then nu_12 kills f, Jf and (t-w3)f, so also tf. Hence B(om,f) = 0, B(Jom,f) = B(om,Jf) = 0, B(s om,f) = B(om,(1-t)f) = 0, and B(K,f) = f(0)/56 = 0. So **Lemma B applies without further equations.**

*Supports [P].* The rows of order >= 6 are e_1, r_10, r_11, r_12; they are 0 on Z, by the formulas for tau. Their common kernel is K^Z + <t_1,t_2>, where t_i = 0 on Z and at stage 1, and (t_1,t_2) is the unit matrix at stages 8, 9. Eight elements of F_6 are independent on stages 2..9 [I]. So **F_6 = K^Z + <t_1,t_2>**.
e_8 and e_9 have order 5, so F_5 is 0 at stages 1, 8, 9, and then at 10, 11, 12: **F_5 is contained in K^Z**.
m = Ac - c^2/2 is a nonzero multiple of e_2 on stages 1..5 [X]. r_6 is built from e_1, e_5 and row 5 of A, which is 0 at stage 2, and r_7 = e_7 - a e_5. Both annihilate m (orders 4 and 5), so m_6 = m_7 = 0. At the stages of W m is 0, since F_2 is in F_5. So **F_2 = <e_2>**.
K^Z is in F_6 and the six nodes on W are different, so phi(W_6) = K^12.

## 4. Exact structure of the joined tableau [P]

*Rows.* Let g_1..g_6 in P_6 be dual to the functionals of R_1..R_6 (defined modulo om; the program takes g_k without the monomial s^2). For each stage i of R there is u_i in W_6 with b u_i = (rho_i, e_i) and u_i~ = f_i(1-t), f_i = sum_k (R_k)_i g_k. (Another choice of f_i adds a multiple of B(om,.), that is of r_12 up to e_1, to rho_i. This changes none of the following statements.)
(a) For |v| <= 6, rho_i(C1-y_i)phi(v) = b u_i(Y-y_i)v eta = <f_i(1-t)(t-y_i)v^> (length 13). So rho_i(C1-y_i) annihilates K^Z, and **rho_i = 0 on Z**. The 6 values on W follow from the moments v = t^0..t^5.
(b) eta_i = <f_i(1-t)> - rho_i 1. In the same way b - sum b u_i = (b1 - sum rho_i, 0) is 0 on Z, and its values on W follow from the moments. So **b1 = 0 on Z**.
(c) If w is in W_7 and w^ = 0, then b u_i w eta = 0 (6+7 = 13). So the right part of y = w eta is -rho_i y_left.

*Columns of the whole method*, F_j = {w eta: w in W_j, w^ = 0}; t_1, t_2 are continued by -rho_i t_left. By (a) and (c):
**F_2 = <e_2>, F_5 is contained in K^Z, F_6 = K^Z + <t_1,t_2>.**
F_7 is contained in G = {y: y_1 = 0, r_12 y_left = 0, y_i = -rho_i y_left}, dim G = 10. K^Z, t_1, t_2, ct_1, ct_2 are in F_7, and the last four are independent on stages 8..11 [I]. So **F_7 = G = K^Z + <t_1, t_2, ct_1, ct_2>.**
*bA = b(1-C).* The word X-1+Y has u~ = 0 and psi = 0 (row sums of R). So b(A-1+C) = (r,0), r phi(v) = 0 for |v| <= 12, and r = 0.
*Scaling.* All eta_i != 0 [I]. Scaling by diag(eta) gives eta = 1, A1 = c, b_i = eta_i on the right half. Products of columns below are taken after the scaling. This is a real explicit method that satisfies all conditions for caterpillars, for all r_2, r_3, x6, x8, x10, th near the given ones.

## 5. All trees [P]

**Equations (13) to (18):** S_ij = sum b t_i t_j = 0 and C_ij = sum b c t_i t_j = 0, for (i,j) = (1,1), (1,2), (2,2).

**Lemma C.** *Under (1) to (18) all conditions of orders 1 to 14 hold.*
*Proof.* Let T = <t_1^2, t_1t_2, t_2^2>, cT = {cx: x in T}, AT = {Ax: x in T}, and
H_k = F_k for k <= 11, H_12 = F_12 + T, H_13 = F_13 + T + cT + AT.
b annihilates H_k for k <= 13: bF_k = 0; T and cT by (13) to (18); bAx = b(1-c)x = 0 for x in T.
*Claim: the product of the stage vectors of a forest with k <= 13 vertices is kappa c^k + d, d in H_k,* with the number kappa of the exact solution. Then b(kappa c^k + d) = kappa/(k+1) is the order condition of the tree with this forest on its root. Induction over k:
- *One tree* (A applied to a forest with k-1 vertices): Ac^{k-1} - c^k/k is in F_k, and AH_{k-1} is in H_k.
- *Product of forests with i >= j >= 1 vertices, i+j = k.* The defect is kappa c^i d_j + kappa' c^j d_i + d_i d_j.
 *j = 1:* d_1 = 0, and cH_{k-1} is in H_k. This includes i = 12.
 *j >= 2:* then i <= 11, so d_i is in F_i, d_j in F_j, and the linear terms are in F_k. For d_i d_j:
 j = 2: a multiple of e_2, in F_2. j = 3, 4, 5: d_j is in K^Z, so the product is in K^Z, which is in F_6, and k >= 6.
 (6,6): t_1, t_2 are 0 on Z, so the product is in K^Z + T. (7,6): in K^Z + T + cT. j >= 7 would give k >= 14. QED

So the products with F_7 bring nothing new: F_7 on W is spanned by t_i and ct_i. Only trees of these classes use (13) to (18): subtrees with {6,6} vertices at the root (order 13: 210 trees), the same with one more leaf (210), {6,7} (20*48 = 960), and a new root below {6,6} (210). In all 1590 of the 53272 trees.

**Lemma D (the dependent equations).** *Let T_i be the value of t_i at stage 25. There are numbers al_j, ga_j, the same for i = 1, 2, with T_i = -sum_j (al_j S_ij + ga_j C_ij), whenever (1) to (12) hold. So (13) to (18) imply T_1 = T_2 = 0, and then b_25 = 1/56.
Conversely, let y = c_22, p_j = al_j + y ga_j and p_2 != 0. If T_1 = T_2 = 0, C_ij = y S_ij for the three pairs, and S_11 = 0, then all S_ij, C_ij are 0.*
*Proof.* Let k = 56K(c) - e_25/b_25. On the left half r_12 annihilates it, since B(om,56K) = om(0) = 0. On the right half (before the scaling) 56K(y_i)eta_i + rho_i 56K(c)_left = <f_i(1-t)56K> = f_i(0) = (e_1)_i, because the functional of R_1 is delta_0. So k is in G, and k = z + sum_j (al_j t_j + ga_j ct_j), z in K^Z.
Multiply by b t_i and add: sum b t_i K(c) = 0, because K(C)t_i is in F_13. This gives the formula for T_i. At stage 25 (c = 1, K(1) = 1) it gives 56 - 1/b_25 = 0 if T_1 = T_2 = 0.
Converse: T_i = -sum_j S_ij p_j = 0, and S_11 = 0 gives S_12 p_2 = 0, then S_22 p_2 = 0. QED

This explains the count in the notes: eight numbers T_i, S_ij, C_ij with two linear relations, rank six. C_ij - yS_ij does not depend on th, since th changes only the two stages with node y.

## 6. The certificate [I]

Unknowns: d, k, w0, w0', w1, w2, w3, s0 | c, D, w, w' | r_2, r_3, x6, x8, x10, th. Fixed: c_2/d = 1/3 (c_2 does not enter the equations). All functions are rational; gradients by forward differentiation; 1600 bits.

| | small | smaller | first |
|---|---|---|---|
| Krawczyk, box radius 1e-90: radius of the image | 4.7e-154 | 6.7e-152 | 2.5e-147 |
| again, box radius 1e-230 | 4.7e-434 | 6.7e-432 | 2.5e-427 |
| smallest node difference | 1.4e-3 | 3.3e-4 | 5.4e-4 |
| minors of F_6, left / right (scaled rows) | 7e-11 / 1e-12 | 3e-11 / 6e-12 | 7e-7 / 1e-10 |
| f5(w2) | 3.1e-9 | 1.5e-8 | 7.8e-9 |
| distance from the stored tableau, A / b | 4.4e-108 / 4.6e-109 | 4.6e-105 / 2.7e-110 | 4.4e-103 / 4.7e-104 |

353 numbers are certified nonzero for each method: all 297 differences of nodes except (4,5), (6,7), (21,22); zeta_6.. of both halves; eta_13..eta_25; det[t_1,t_2,ct_1,ct_2]; the minors; L1 on B_5; f5(w2); nu_w(v0), nu_w'(v0); the divisors in Sections 2 and 3 (also D, D+1, k-d/2, w0-d/2, 1-th, a_76); p_1, p_2 of Lemma D. The radii are below 1e-400.
Every other regular system (kernels, sigma and g, dual basis, the 6 nodes on W) is certified by its solution: no pivot ball contains 0.
At the exact zero the 18 equations hold, and Sections 2 to 5 give all order conditions as equalities. *Algebraic* [P]: the system is rational over Q and regular at the zero, so the zero is isolated and algebraic. This proves the first statement of Theorem 1.
*Order 15 fails* [I]: 1000 trees of order 15 were evaluated; all 1000 residuals exclude 0.

**Not part of the proof:** with the enclosures of the coefficients all 53272 residuals contain 0, with bounds <= 1.4e-281 (1000 bits). The supervisor's tree program on `search/solutions/s25_p14_realization_small.txt`: at most 2.7e-103 at order 14, 41 at order 15 [N].

## 7. The family (Theorem 2)

- *Dimension at least 3 [P]+[I].* c_2/c_4 does not enter the 18 equations. For S = mixing of the stages 4 and 5, or 6 and 7 (S1 = 1, SC = CS, bS = b), the method (SAS^{-1}, b) has the spaces SF_j. S preserves K^Z, e_2, t_1, t_2, so the proof of Lemma C applies. The parameters can be read off the tableau: c_2/c_4; a_54/c_4 = (1-theta)/6; a_76 is multiplied by 1-theta', and a_76 != 0 [I]. So there is an embedded family of dimension 3.
- *Dimension at most 3 [I]* (`tangent.py`, for `small`). The gradients of 322 order conditions with respect to the 325 coefficients are linearly independent, by elimination in ball arithmetic on the enclosure of radius 1e-239. Smallest pivot 8.2e-19, radius 3.7e-143. So the common zeros of these conditions near the method form a manifold of dimension 3. It contains all methods of order 14 nearby, and these contain the family above.
- Control: with rank 323 requested, none of the other 278 candidate trees gives a nonzero pivot.

For `smaller` and `first` only "at least 3" is proved.

## 8. The notes, section by section

**Section 1: correct.** The numbers that I recomputed agree (structure, equal nodes, weights, b_25 = 1/56, max |a_ij|). The errors 1.5e-98 there and 3.4e-103 in `supervisor_alltrees.log` come from the same program with 110 and 130 digits.

**Section 2, elimination [P]: correct.** <L1,L2> = <nu_12(J.), nu_12((t-w3).)> is equations (3) to (10), if these two functionals are independent (not mentioned). The steps 1 to 3 follow from B_5 = {t(t-w0)(t-w0')p: nu_7 = 0} after stage 9 and f5(w1) = 0. My system keeps s0 as an unknown instead.

**Section 4, D0 is impossible: correct, given the quoted facts** [Q: `order14_proof`, Lemma 4: M_6(11) = <f(c), f'(c), f'(0)>, node 0 at stage 12', the form of M_7(12); `order14_enum`, Section 6]. These facts were read, not rechecked.
- x = 0: the functional 3 ep f''(0) is not in M_6(11), so the row r C has a nonzero entry at stage 12', which has node 0. This use of M_6(11) is not written out.
- x = c: step (iii) of the quoted proof applies with r_13' in place of r_12; subtracting rows of M_7(12) does no harm, because every row r(C-c) is 0 at the stages with node c.
- Not used in the existence proof.

**Section 5: correct.**
- The equation between c and e is 12c^2 nu_11(K) = 0 [X]. The functionals and the relation for the three pairs of nodes: Section 2 above [X]. The derivation is not in the notes.
- Reduction to five equations and theta: Lemma D proves that one more equation suffices after T_i = 0 and C_ij = yS_ij. The notes give no reason for this and test all twelve residuals numerically. With S_11 as the last equation the condition is p_2 != 0; it holds [I]. With the six equations T_1, T_2, C_ij - yS_ij, S_11 in place of (13) to (18) Krawczyk's test succeeds too, and gives the same method (`controls.log`, "notes").
- Step 1 (T_i = E_i + b_1K_i), and that D_ij does not contain theta: confirmed to 1e-470; E_1/K_1 - E_2/K_2 does not depend on x6': to 12 digits [N, `notes_check.log`]. Step 2: correct [P].
- Lemma in OLD, Section 2: correct [P]; for this type it reduces to Lemma C.
- Dimension 3 of the family, marked [C]: now Theorem 2.

**Section 8:** also needed are the dimensions of F_6 in both halves, det[t_1,t_2,ct_1,ct_2], f5(w2), L1 on B_5, nu_w(v0) and nu_w'(v0). All are certified.

**Not checked:** Section 3 (modulo primes, the ranks 5 and 6 for the other states), the searches and counts of solutions in Sections 5 to 7, the programs of the notes beyond short reading, the statement on D. K. Zhang's 26 stages, and the lower bound 24.

## 9. Negative controls (`controls.log`, `identities.log`, for `small`)

| control (change 1e-40) | result |
|---|---|
| center shifted; int (1-t)^3 t^4 changed; constant added to (16) | image and box disjoint: no zero in the box |
| S_22 = 0 replaced by T_1 = 0 | Jacobian not certified regular, as Lemma D predicts |
| only S_11 violated (own certificate) | 0 caterpillars; exactly 1380 trees: 210 of order 13, 1170 = 960 + 210 of order 14, all in the 1590 of Lemma C |
| only C_11 violated | 0 caterpillars; exactly 1380 trees, all of order 14, all in the 1590 |
| th, or x6, or r_3, changed after the certificate | **0 of 8192 caterpillars, 0 of 43490 other trees, and all 1590 trees of Lemma C** exclude 0; the relation of Lemma D still contains 0 |
| only (1) violated | all 32973 trees of order 14, none of lower order |
| only (2), (5) or (11) violated | 17055, 49822, 45185 trees exclude 0, among them 2048, 7744, 5632 caterpillars |
| w1 changed after the certificate | 53169 trees, 8128 of them caterpillars; the relation of Lemma D fails |
| singular 2 x 2 systems | rejected by the solver |

479532 random ball operations were compared with rational arithmetic.

## 10. Files and commands (one core; 25 s or less each on the laptop, `tangent.py` 45 to 90 s on the workstation)

    python3 identities.py
    python3 certify.py ../../../search/solutions/s25_p14_realization_small.txt NEWFILE [DIGITS]
    python3 certify.py ../../../search/solutions/s25_p14_realization_small.txt control NAME
          (NAME: shift moment const sixdep notes EQ1 ... EQ18, or the name of an unknown: theta x6 r3 w1 ...)
    python3 structure.py FILE;  python3 notes_check.py
    python3 tangent.py FILE240 [323]          (FILE240: NEWFILE of certify.py with DIGITS = 240)

`ball.py`: ball arithmetic, linear solver, Krawczyk's test. `halves.py`: Sections 2 to 5. `start.py`: starting values. `cert_s25_p14_*.txt`: decimals within 1e-109 of the exact methods. `supervisor_alltrees.*`: the supervisor's numerical test. `tmp/`: scratch, not to be committed.
