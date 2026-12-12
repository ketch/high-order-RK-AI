# Check of `one_more/order13_nonlinear/NOTES.md`, and proof of existence: order 13 with 22 stages, all rooted trees

Date: 2026-12-08. One independent checker, who is also the author of the existence proof; nobody else has checked the proof yet. Not peer reviewed, not formalized.
Labels: [P] proved here; [X] exact computation; [I] certified with ball arithmetic (own code); [N] numerical; [Q] quoted.
No code of the author is used; the stored tableau gives starting values only. `ball.py` is a copy from `../one_more_order12_nonlinear`, `halves.py` is adapted from there, and the plan of the proof is the one of that check.

## Verdict

**Theorem 1 [P]+[X]+[I].** *There is an explicit Runge-Kutta method with 22 stages, real algebraic coefficients, and classical order 13: all 20299 order conditions of orders 1 to 13 hold exactly. Its order is not 14. Every coefficient is within 1e-104 of `search/solutions/s22_p13_realization_first.txt` (max |a_ij| = 1.19e5).*

**Theorem 2 [P]+[I].** *Near this method the explicit 22-stage methods of order 13 form a manifold of dimension exactly 2, with the coordinates c_2/c_5 and (1-c_21)/(1-c_18).*

- With the lower bound 22 [Q: `growth/PROOF.md`, checked in `../growth/CHECK.md`, not rechecked here], **the minimal number of stages for order 13 is 22**.
- **Lemma 1 of the notes is correct**, also the statement that (E) has rank 5. Section 8 lists small omissions; no statement is wrong.
- The proof: one regular square system (17 equations, 17 unknowns), then proofs by hand. No enclosure that contains 0 is used as an equality.

## 1. Notation and two lemmas

Words in X, Y: X acts as A on columns and as J (integral from 0) on polynomials, Y as C or t. W_j: combinations of words of length <= j. w^: polynomial of w as a column, u~: as a row, so <u~ v^> = <(uv)^>, where <f> is the integral over [0,1]. P_j: polynomials of degree <= j. delta_x f = f(x). K^Z: columns supported on the set Z of stages.
A *left system* is (A, C), A strictly lower triangular, C diagonal, A1 = C1; phi(w) = w(A,C)1; F_j = {phi(w): w in W_j, w^ = 0}.
A row r with a functional f *has order j* if r phi(w) = f(w^) for |w| <= j. Such rows annihilate F_j. The row e_1 has every order, with f = delta_0. B_j: common kernel in P_j of the functionals of the rows of order >= j. If phi(w) = 0 and w is in W_j, then w^ is in B_j.

**Lemma A (one more stage) [P].** *Let nu be a functional on P_j that vanishes on J B_{j-1} + (t-x)B_{j-1}. Then there are combinations sigma, g of the rows of order >= j-1 whose functionals on P_{j-1} are f -> nu((t-x)f) and f -> nu(Jf). Suppose sigma_k = 0 whenever c_k = x. Put tau_k = sigma_k/(x-c_k) (0 if c_k = x), zeta = nu(1) + tau 1, and suppose zeta != 0.
The new stage with node x and row (g + tau A)/zeta gives a left system, and (-tau, zeta) is a row of order j with functional nu.*

*Proof.* sigma and g exist because the functionals vanish on B_{j-1}. Let S(w) = nu(w^) + tau phi(w). Then S(1) = zeta, S(Yv) - xS(v) = nu((t-x)v^) - sigma phi(v) = 0, and S(Xv) = nu(Jv^) + tau A phi(v) = (g + tau A)phi(v) for |v| <= j-1. By induction S(w) is zeta times the new entry of phi(w). S(X) = nu(t) + tau A1 = nu(t) + tau C1 = S(Y), so the row sum is x. QED
(The program finds sigma, g from regular square subsystems. Since solutions exist, these are the solutions.)

**Lemma B (join) [P].** *Let L, R be left systems with 11 stages each, no node c_j of L equal to y_i = 1 - h_i, h_i a node of R. Let U_j, Uh_j be the sets of polynomials w^, w in W_j, phi(w) = 0, for L and R. If <g(1-t)f(t)> = 0 for g in Uh_l, f in U_j, l + j <= 12, there are A21, z2, b1 such that A = [[A1,0],[A21,A2]], C = diag(C1,C2), eta = (1,z2), b = (b1,1...1) satisfy A eta = C eta and b w eta = <w^> for |w| <= 12.* Here A2, C2 is the reflection of R: transposed, stages in reverse order, C2 = 1-h.

*Proof* (Theorem 1 of `../one_more_pattern/CHECK.md`, rederived). Let psi(u) = (1...1)u(A2,C2) and beta(u,v) = <u~ v^> for u in W_l, v in W_j, l+j <= 12.
1. A flag and one subspace have a common adapted basis. Take such bases for (W_l, ker psi) and (W_j, ker phi). beta = 0 on pairs in ker psi x ker phi. So beta = beta1 + beta2, where beta1 = 0 if phi(v) = 0 and beta2 = 0 if psi(u) = 0: give beta1 the pairs of basis vectors with phi(v) != 0.
2. For a letter Z put D_Z(u,v) = beta2(u,Zv) - beta2(uZ,v) = beta1(uZ,v) - beta1(u,Zv), total degree <= 11. It is 0 if psi(u) = 0 (first form) or phi(v) = 0 (second form). So in adapted bases there is a matrix R_Z with D_Z(u,v) = psi(u) R_Z phi(v).
3. Let b1 phi(w) = beta1(1,w), psi(w) z2 = beta2(w,1). The sum of D_Z(u,v) over all factorizations w = uZv is beta2(1,w) - beta2(w,1). So b w eta = beta(1,w) = <w^> for the block matrices with lower left blocks R_X, R_Y.
4. e = R_X 1 + A2 z2 - R_Y 1 - C2 z2 satisfies psi(u)e = beta2(u,X-Y) = beta(u,X-Y) - beta1(u,X-Y) = 0 for |u| <= 11. These rows span (Section 3), so e = 0.
5. Since there is no common node, a conjugation by [[1,0],[M,1]] removes R_Y. QED

## 2. The left half (stages 1..11)

Parameters a, c_2, x6, x8, x9, x10, x11, s. q = t(t-a). Z = {2,3,4,6}, W = {1,5,7,8,9,10,11}. Nodes 0, c_2, a/2, a, a, x6, x6, x8, x9, x10, x11.
*Stages 1..5.* Row 5 is a(1,0,4,1)/6; with al = c_2/a: a_32 = a/(8al), a_42 = -a/(2al), a_43 = 2a. Stage 5 has order 4 with functional delta_a (all 31 words [X]). So row 5 of A is a row of order 3 with functional int_0^a, and B_3 = <qq'>.

| stage | order | functional (on tP) | condition of Lemma A | afterwards |
|---|---|---|---|---|
| 6 | 4 | f'(a) + ((a-x6)/x6) f'(0) | kills q^2, (t-x6)qq' [X] | B_4 = <q^2, (t-x6)qq'> |
| 7, node x6 | 5 | delta_x6 - t_7 delta_a, t_7 = Jq^2(x6)/Jq^2(a) | by 2J((t-x6)qq') = (t-x6)q^2 - Jq^2 [X]; tau = t_7 e_5 | B_4 = <(t-x6)qq'> |
| 8 | 5 | delta_x8 - t_8 delta_a, t_8 = (Jq^2 - (t-x6)q^2)(x8)/Jq^2(a) | same identity; tau = t_8 e_5 | B_4 = 0, dim B_5 = 3 |
| 9 | 6 | nu_9 | kills JB_5 + (t-x9)B_5: five vectors define nu_9, the sixth is **equation (1)** | dim B_5 = 2, <f1,f2> |
| 10 | 6 | nu_10, independent of nu_9 | kills Jf1, Jf2, (t-x10)f1, (t-x10)f2 | B_5 = <f5> |
| 11 | 6 | nu_11: moments (t^6,t,t^3,t^2) = (0,0,1,s) | kills Jf5, (t-x11)f5 | B_5 = 0 |

At the end B_6 is the common kernel of nu_9, nu_10, nu_11 in tP_5, of dimension 3. (At order 12 the condition nu(tL) = 0 fixed s. Here s is free.)

*Supports [P].* The rows of order >= 5 are e_1 and r_7..r_11. They are 0 on Z, since each is built from e_1, e_5 and earlier ones. They are six independent rows on 11 stages, so their common kernel is K^Z + <t>, where t = 0 on Z and at stage 1, t_5 = 1. Hence F_5 is contained in K^Z + <t>. The row e_5 has order 4, so F_4 is contained in K^Z.
*Equality.* m = Ac - c^2/2 is -(c_2^2/2)e_2 on stages 1..5 [X]. It is 0 at stages 7..11 (F_4) and at stage 6, because row 5 of A, and so tau, is 0 at stage 2. So m is a multiple of e_2.
n = Am is a nonzero multiple of (1,-4,0) on stages 3,4,5 [X], and then n_6 = -4/(zeta_6(x6-a/2)) times the same factor, not 0. The nodes a/2, a, x6 are different, so m, n, cn, c^2n span K^Z. They are in F_2, F_3, F_4, F_5. And (Ac^4-c^5/5)_5 = a^5/120 [X]. So **F_5 = K^Z + <t>** and F_2 = <e_2>.
*Span.* B_5 = 0, so the functionals of the six rows are independent on P_5, and P_5(c) + F_5 is the whole space: phi(W_5) = K^11.

## 3. The right half (reflected variable; stages 1..11)

Parameters C, ka, v, h10, h11, s' and h6, h9, r_2, r_3, th. q = s(s-C). Nodes 0, r_2C, r_3C, C, C, h6, ..., h11.
*Stages 1..5:* the general classical method of order 4 and its weights as row 5 [X: 31 words, identity in r_2, r_3]. *Stage 6* as on the left with a = C. Put p(h) = C(C-h)/(C-(1+ka)h).

| stage | functional | condition of Lemma A [X] | afterwards |
|---|---|---|---|
| 7, node h7 = p(h6), order 5 | nu_7 = f'(C) + ka f'(0) | kills J and (s-h7) of q^2, (s-h6)qq' | nu_7((s-h6)qq') = C^2(C-(1+ka)h6) != 0, B_4 = <q^2> |
| 8, node h8 = p(h9), order 5 | nu_8 = (C-h9)f''(C) - h9(ka f''(0) + v f'(0)) | kills Jq^2, (s-h8)q^2 | nu_8(q^2) = 2C^2(C-(1+ka)h9) != 0, B_4 = 0 |
| 9, node h9, order 6 | nu_9 = f''(C) + ka f''(0) + v f'(0) | nu_9 J = nu_7 + v delta_0, nu_9(s-h9) = 2nu_7 + nu_8 + v delta_0: **no equation** | dim B_5 = 2 |
| 10, 11 | as on the left, with h10, h11, s' | | B_5 = 0, dim B_6 = 3 |

The span of nu_8 and nu_9 is the span of f''(C) and ka f''(0)+v f'(0), so B_6 depends only on C, ka, v, h10, h11, s'.
Finally stage 5 is replaced by (1-th) stage 5 + th stage 4 (same node): A -> SAS^{-1}, rows r -> rS^{-1}, with S lower triangular, S1 = 1, SC = CS. This is again a left system with the same spaces of polynomials. From now on R denotes this system.
The six rows of order >= 5 annihilate F_5. m, hm, h^2m, h^3m, Ah^4-h^5/5 are independent on stages 2..6 [I], so dim F_5 = 5, **F_5(R) is exactly the common kernel of the six rows**, and phi(W_5) = K^11.

**Join.** U_5 = 0 and Uh_5 = 0. So Lemma B requires only that B_6(R) and B_6(L) are orthogonal: **equations (2) to (10)**.

## 4. Exact structure of the joined tableau [P]

*Rows.* Let R_1..R_6 be the rows of R of order >= 5 and g_1..g_6 in P_5 the basis dual to their functionals. For each stage i of R there is u_i in W_5 with b u_i = (rho_i, e_i), because phi(W_5) = K^11. Its polynomial is u_i~ = f_i(1-t), f_i = sum_k (R_k)_i g_k.
(a) For |v| <= 6, rho_i(C1-y_i)phi(v) = b u_i(Y-y_i)v eta = <f_i(1-t)(t-y_i)v^> (length 12). So rho_i(C1-y_i) annihilates K^Z, and **rho_i = 0 on Z**. The 7 values on W follow from the moments v = t^0..t^6 (7 different nodes).
(b) eta_i = <f_i(1-t)> - rho_i 1. In the same way b - sum b u_i = (b1 - sum rho_i, 0) is 0 on Z, and its values on W follow from the moments. So b1 = 0 on Z.
(c) If w is in W_7 and w^ = 0, then b u_i w eta = 0 (5+7 = 12). So the right part of y = w eta is -rho_i y_left.

*Columns of the whole method*, F_j = {w eta: w in W_j, w^ = 0}. By (a) and (c), with t continued by t_i = -rho_i t_left:
- **F_5 = K^Z + <t>, F_4 is contained in K^Z, F_2 = <e_2>.**
- F_6 is contained in G = {y: y_1 = 0, r_9, r_10, r_11 annihilate y_left, y_i = -rho_i y_left}, dim G = 7. Modulo K^Z an element of G is determined by its values at stages 5, 7, 8. Let h in G be 0 on Z with values 0, 0, 1 there. Since t_7 != 0 [I] and x6 != a, **G = K^Z + <t, ct, h>**.

*bA = b(1-C).* The word X-1+Y has u~ = 0 and psi = 0 (row sums of R). So b(A-1+C) = (r,0), and r phi(v) = 0 for |v| <= 11, so r = 0.
*The row m^ = bCA - b(1-C^2)/2.* Its polynomial is 0, and its right part is -m_R, where m_R = A_R h_R - h_R^2/2 and h_R is the column of nodes of R. m_R is in F_5(R), so sum (m_R)_i f_i = 0. So m^ + sum_i (m_R)_i b u_i has polynomial 0 and right part 0; it is 0 as above: **m^ = -sum_i (m_R)_i (rho_i, e_i)**.

*Scaling.* All eta_i != 0 [I]. Scaling by diag(eta) gives eta = 1, A1 = c, b_i = eta_i on the right half. Products of columns below are taken after the scaling. So sum b x y stands for sum b_j x_j y_j/eta_j in the old coordinates. This is an explicit real method that satisfies all conditions for caterpillars.

## 5. All trees [P]

Let T be the column on R with the scaled values T_i = t_i/eta_i.
**Equations (11) to (17).** (E) R_k T = 0 for five of the six k; (H) sum b h^2 = 0; (M) sum_j m^_j t_j^2 = 0.

**Lemma C (the sixth equation).** *Let N = prod (t-c_j) over the 7 stages of W and q_k = <g_k(1-t)N(t)>. Then sum_k q_k (R_k T) = 0 whenever equations (1) to (10) hold. So if q_k != 0 for the omitted k, all R_k T = 0, and T is in F_5(R).*
*Proof.* Consider the row (b_j t_j) - sum T_i b u_i (old coordinates: b_j t_j/eta_j). It is 0 on the right half by definition and 0 on Z: call it (la,0), la supported on W. Let om = sum T_i f_i = sum_k (R_k T)g_k. For k <= 7, c^k t is in F_{5+k}, so sum b t c^k = 0, and la c^k = -<om(1-t) t^k>. N(c) = 0 on W, so 0 = la N(c) = -<om(1-t)N>. QED

**Lemma D.** *Under (E): sum b t x = 0 for every x = w eta, w in W_7.*
*Proof.* om = 0, so la c^k = 0 for k <= 7. The 7 nodes of W are different, so la = 0. So (b_j t_j) = sum T_i b u_i, a row of length 5 with polynomial 0, and 5+7 = 12. QED

**Lemma E.** *Under (E), (H), (M) all conditions of orders 1 to 13 hold.*
*Proof.* Write tF_j for {tx: x in F_j}. Let
- H_k = F_k for k <= 9,  H_10 = F_10 + <t^2>,  H_11 = F_11 + tF_6 + <At^2>,
- H_12 = F_12 + tF_7 + <h^2> + <cAt^2, A^2t^2> + A(tF_6); if F_6 is not all of G, omit h^2.

*b annihilates H_k, k <= 12.* bF_k = 0. Lemma D gives b(tx) = b(ctx) = 0 for x in F_6, and b(tF_7) = 0. This contains t^2, ct^2, c^2t^2. (H) gives h^2. For x in F_6, bA(tx) = b(1-c)tx = 0; x = t gives At^2, x = ct gives A(ct^2).
bcAt^2 = m^ t^2 + b(1-c^2)t^2/2 = 0 by (M) and Lemma D. bA^2t^2 = b(1-c)At^2 = 0.

*Claim: the product of the stage vectors of a forest with k <= 12 vertices is kappa c^k + d, d in H_k,* with the number kappa of the exact solution. Then b(kappa c^k + d) = kappa/(k+1) is the order condition of the tree with this forest on its root. Induction over k:
- *One tree* (A applied to a forest with k-1 vertices): Ac^{k-1} - c^k/k is in F_k, AH_{k-1} is in H_k for k <= 12.
- *Product of forests with i >= j >= 1 vertices, i+j = k.* The defect is kappa c^i d_j + kappa' c^j d_i + d_i d_j. The defect of degree 1 is 0.
 *Linear terms:* c^i F_j is in F_k. Only i = 10, 11 needs more: c H_10 in H_11, c^2 H_10 in H_12, c H_11 in H_12. All are clear (c^2t^2 and ctF_6 are in tF_7).
 *d_i d_j with j <= 4:* d_j is in K^Z, so the product is in K^Z, which is in F_5. This suffices for k >= 5 (it includes (10,2)). For k <= 4 only (2,2) occurs, a multiple of e_2, in F_2.
 *d_i d_j with j >= 5:* (5,5), (6,5), (7,5), (6,6). Let d = z + al t with z in K^Z. (5,5): K^Z + <t^2>. (6,5): K^Z + tF_6. (7,5): K^Z + tF_7.
 (6,6): both are in F_6. If F_6 = G: modulo K^Z the products are t^2, ct^2, c^2t^2, th, cth, h^2; h and ch are in F_7, so all are in tF_7 + <h^2>. If F_6 is smaller, it is K^Z + <t,ct>, and h does not occur. QED

[N]: here F_6 = G; the dimensions of F_1..F_7 are 0,1,2,3,5,7,10 (`structure.log`).

## 6. The certificate [I]

Unknowns: a, x6, x8, x9, x10, x11, s | C, ka, v, h10, h11, s' | h6, h9, r_3, th. Fixed: r_2 = 0.371914, c_2/a = 1/3. 17 equations: (1); nine pairings of fixed kernel bases; R_kT = 0 for the rows of stages 7'..11' (omitted: the row e_1, T_1 = 0, the value of t at stage 22); (H); (M).
In the program (H) is sum_W b1 h^2 + sum_i h_i^2/eta_i, and (M) is sum_i (m_R)_i (rho_i t_left^2 + t_i^2/eta_i). All functions are rational; gradients by forward differentiation; 1600 bits.

| | |
|---|---|
| Krawczyk, box radius 1e-90 | image radius 6.0e-151, shift 2.6e-471: passed |
| again, box radius 1e-230 | image radius 6.0e-431: passed |
| numbers certified nonzero | 271: all 228 differences of nodes except (4,5), (6,7), (18,19); zeta_6..zeta_11 of both halves; eta_12..eta_22; nu_10 on <f1,f2>, nu_11(f5) (both halves); the divisors in Sections 2, 3; t_7; q_k of Lemma C |
| smallest ones | left zeta_10 4.1e-6; left nu_11(f5) 1.1e-5; left nu_10 1.6e-4; right nu_11(f5) 4.8e-4; c_13-c_20 3.8e-3; q_k 4.2e-3; eta_17 7.8e-3 |
| distance from the stored tableau | A 3.6e-105, b 4.7e-111 |

Every other regular system (kernels, dual basis, 7 nodes, F_5 of the right half) is certified by its solution: no pivot ball contains 0.
At the exact zero the 17 equations hold, and Sections 2 to 5 give all order conditions as equalities. *Algebraic* [P]: the system is rational over Q and regular at the zero, so the zero is isolated and algebraic. This proves the first statement of Theorem 1.
*Order 14 fails* [I]: 1000 trees of order 14 were evaluated; all 1000 residuals exclude 0.

**Not part of the proof:** with the enclosures of the coefficients (radius <= 9.8e-409) all 20299 residuals contain 0, with bounds <= 3.3e-404. The supervisor's tree program on `search/solutions/s22_p13_realization_first.txt`: at most 9.5e-103 at order 13, 2.1 at order 14 [N].

## 7. The family (Theorem 2)

- *Dimension at least 2 [P]+[I].* The system is regular, so the zero is an analytic function of r_2. c_2 does not enter the 17 equations: the rows r_7..r_11, t, h, B_6, and with them rho, eta, b are built without stages 2, 3, 4, 6. All conditions "not zero" are open. The two parameters can be read off the tableau: c_2/c_5 and r_2 = (1-c_21)/(1-c_18). So there is an embedded family of dimension 2.
- *Dimension at most 2 [I]* (`tangent.py`). The gradients of 251 order conditions (chosen in double precision) with respect to the 253 coefficients are linearly independent, by elimination in ball arithmetic on the enclosure of radius 1e-109. The smallest pivot is 1.9e-16, with radius 4.5e-36.
 So the common zeros of these 251 conditions near the method form a manifold of dimension 2. It contains all methods of order 13 nearby, and these contain the family above. So the sets agree near the method.

## 8. The notes, line by line

**Lemma 1: correct [P].**
- *(b_j t_j) is in hat-F_5 and annihilates E_7:* Lemma D. 7 moments suffice; 8 are available. The sentence "By (E) the row ... vanishes on the right half" should be split: it vanishes there by the definition of r_i'; (E) is used for "sum T(i')r_i' is in hat-F_5". *Scaling:* T(i') is the value for eta = 1, but r_i' is the unit row only in the coordinates where b = 1 on the right half.
- *Rank 5 of (E):* correct, Lemma C. This holds only if the join equations hold (control c10 below). The Jacobian of the 17 equations is regular, so the rank is exactly 5 at this point.
- *Products:* the list (5,5), (5,6), (5,7), (6,6) is complete. Not mentioned: (10,2), where t^2 meets F_2. It gives c^2t^2 and an element of K^Z.
- *A and C on the products:* complete: At^2, cAt^2, A(ct^2), A^2t^2, A(th), and c times the products of degree 11. (H) and (M) have exactly the stated roles.
- *h in F_6* is used for sum b t h = 0. It is true [N], and the proof does not need it (last step of Lemma E).

**"Conversely (E), (H), (M) are necessary": correct** for (H), (M) [P, given F_6 = G]. For (E) one needs Ann(E_7) = hat-F_5, that is dim E_7 = 17; the notes do not say this. It holds for this method [N, `structure.log`].

**Section 1:** correct [P, given the quoted dimensions]. The remark that the proof of the growth lemma "uses only that A and C map Fn_5 into Fn_6" is incomplete. It also uses that b annihilates Fn_6 and bC^a Fn_6 = 0 for a <= 3, that rows orthogonal to Fn_5 are orthogonal to F_2, and that Ac^k - c^{k+1}/(k+1) is in Fn_{k+1}. All of this holds at order 13. Not used here.

**Section 2, count:** correct. My system has 12 parameters for the join, minus nine pairings, so 3, as in the notes; (1) determines x9. The reduction to tr MJ = tr MJ^2 = tr MJ MT = 0 is correct if MJ != 0 (a nonzero nilpotent 2 x 2 matrix has one invariant line, and MT preserves it if and only if tr MJ MT = 0). The expected family "with one parameter (and c_2)" is now Theorem 2. phi_9 J is a multiple of zeta_7 at the left end: confirmed [N].

**Section 4, list of numbers that must not vanish:** also needed are dim F_5 = 5 for the right half, c_7 != a/2, 1 - rs != 0 and the divisors of the two openings. All are certified.

**Section 3:** the numbers that I recomputed agree (max |a_ij| at (10,6), nodes, b_10 = -8.5e-10, the counts 45, 270, 1227).

**Not checked:** Sections 5 to 7 (searches, the second zero, other cases), `hp13.py` and the other programs beyond reading, and the statement on D. K. Zhang's 23 stages.

## 9. Negative controls (`controls.log`, `identities.log`)

| control (change 1e-40) | result |
|---|---|
| center shifted; int (1-t)^3 t^4 changed; constant added to (H) | image and box disjoint: no zero in the box |
| all six equations (E), without (H) | Jacobian not certified regular, as Lemma C predicts |
| c_10 changed after the certificate, tableau built anyway | 2048 of 4096 caterpillars (words of length 12) and 8636 of 16203 other trees exclude 0; the relation of Lemma C fails |
| th, or h6, changed after the certificate | **0 of 4096 caterpillars**; 45, 270, 1227 other trees of orders 11, 12, 13 exclude 0; the relation of Lemma C still contains 0 |
| one equation of (E) set to 1e-40, the others kept (own certificate) | the same 0 and 45, 270, 1227; the omitted equation is violated too |
| only (H) violated | **only 210 trees, all of order 13** = 20*21/2, as for products of two defects of degree 6 |
| only (M) violated | **only 90 trees, all of order 13** = 2*45: cAt^2 and A^2t^2 for the 45 trees with t^2 |
| singular 2 x 2 systems | rejected by the solver |

479472 random ball operations were compared with rational arithmetic.

## 10. Files and commands (one core, 35 s or less each, on the laptop)

    python3 identities.py
    python3 certify.py ../../../search/solutions/s22_p13_realization_first.txt NEWFILE
    python3 certify.py ../../../search/solutions/s22_p13_realization_first.txt control NAME      (shift moment const sixE c10 theta h6 E H M)
    python3 structure.py ../../../search/solutions/s22_p13_realization_first.txt
    python3 tangent.py ../../../search/solutions/s22_p13_realization_first.txt

`ball.py`: ball arithmetic, linear solver, Krawczyk's test. `halves.py`: Sections 2 to 5. `start.py`: starting values. `search/solutions/s22_p13_realization_first.txt`: decimals within 1e-109 of the exact method. `supervisor_alltrees.*`: the supervisor's numerical test. `tmp/`: scratch, not to be committed.
