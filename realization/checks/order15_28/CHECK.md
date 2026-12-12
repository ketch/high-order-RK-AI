# An explicit Runge-Kutta method with 28 stages and order 15 exists: proof, and check of `one_more/order15/NOTES.md`, Section 9

Date: 2026-12-08. One independent checker (an AI agent), who also wrote this version of the proof; nobody else has checked it. Not peer reviewed, not formalized.
Labels: [P] proved here by hand; [X] exact computation (`identities28.py`); [I] certified with interval arithmetic (own code); [N] numerical; [Q] quoted.
Version of the notes: SHA-1 begins with 0d43dedba730 (an earlier version was read first; Sections 1 to 8 and 9a to 9c are the same in both).

## 1. Result

**Theorem [P]+[X]+[I].** *There is an explicit Runge-Kutta method with 28 stages and real algebraic coefficients that satisfies c = A1 and all 141,083 order conditions of orders 1 to 15. Its order is exactly 15. Every coefficient differs by less than 4e-111 from the decimals in `one_more/order15/methods/s28_p15_first.txt` (removed 2026-12-12; kept copy `search/solutions/s28_p15_realization_first.txt`; see realization/cleanup/METHODS.md).*

With the lower bound 27 [Q, not rechecked] the minimal number of stages for order 15 is 27 or 28.

The proof has two parts. Sections 3 to 6: a zero of 14 rational equations in 14 unknowns gives such a method, if finitely many numbers are not 0. Section 7: the system has a real zero, and these numbers are not 0. **No enclosure that contains 0 is used as an equality.**
The construction is the author's. The derivations were redone; the programs were written from the text. The author's `tab28.py`, `finish28.py` and the code of the order-14 check were read before mine was written, so the order of the steps is similar, but no code is shared. The method file supplies starting values, three rational parameters and the decimals for the comparison.

## 2. Notation and two lemmas

*Words* in X, Y: on polynomials X acts as J (integral from 0) and Y as multiplication by the variable; on columns X acts as A, Y as C. W_j: linear combinations of words of length <= j. w^: the polynomial w applied to 1 (degree <= j). P_j: polynomials of degree <= j; V_j: those that vanish at 0. <f> = int_0^1 f. B(g,f) = int_0^1 g(1-t)f(t)dt. delta_x f = f(x), I_x f = int_0^x f. K^Z: columns that are 0 outside the set Z of stages. e_i: unit row or column.
A *left system* (A,C): A strictly lower triangular, C diagonal, A1 = C1. phi(w) = w(A,C)1; F_j = {phi(w): w in W_j, w^ = 0}.
A row r with a functional f on P_j *has order j* if r phi(w) = f(w^) for all w in W_j. Such rows annihilate F_j. The row e_1 has every order, with f = delta_0.
B_j: common kernel in P_j of the functionals of the rows of order >= j found so far. If w is in W_j and phi(w) = 0, then w^ is in B_j.

**Lemma A (one more stage) [P].** *Let nu be a functional on P_j that vanishes on JB_{j-1} and on (t-x)B_{j-1}. Then there are combinations sigma, g of the rows of order >= j-1 with the functionals f -> nu((t-x)f) and f -> nu(Jf) on P_{j-1}. Assume sigma_k = 0 whenever c_k = x. Put tau_k = sigma_k/(x-c_k) (0 if c_k = x), and assume zeta = nu(1) + tau 1 != 0. The stage with node x and row (g+tau A)/zeta extends the left system, and (-tau, zeta) is a row of order j with functional nu.*

*Proof.* A functional that vanishes on the common kernel of finitely many functionals is a combination of them; this gives sigma and g. Let S(w) = nu(w^) + tau phi(w), w in W_j. S(1) = zeta. S(Yv) - xS(v) = nu((t-x)v^) + tau(C-x)phi(v) = nu((t-x)v^) - sigma phi(v) = 0. S(Xv) = nu(Jv^) + tau A phi(v) = (g+tau A)phi(v). So S(w) = zeta * (new entry of phi(w)), by induction. The row sum is S(X)/zeta = S(Y)/zeta = x, since X^ = Y^ and A1 = C1. QED
(It is also allowed to use only some of the rows of order >= j-1, with their common kernel.)

**Lemma B (join) [P].** *Let L and R be left systems with 14 stages each, no node of L equal to 1-h for a node h of R, and phi_R(W_13) = K^14. Let U_j = {w^: w in W_j, phi_L(w) = 0}, and Uh_j the same for R. If B(g,f) = 0 for all g in Uh_l, f in U_j, l+j <= 14, then there are A21, b1, z2 such that A = [[A1,0],[A21,A2]], C = diag(C1,C2), b = (b1,1,...,1), eta = (1,z2) satisfy A eta = C eta and b w eta = <w^> for all w in W_14.* Here (A1,C1) = L, and A2, C2 are R transposed, with the stages in reverse order, C2 = 1-h.

*Proof.* Let psi(u) = (1,...,1)u(A2,C2) and beta(u,v) = <(uv)^> for u in W_l, v in W_j, l+j <= 14. The adjoint of J for <.> is the integral from t to 1. So beta(u,v) = B(g,v^), where g = u'^ and u' is u read backwards with Y replaced by 1-Y; and psi(u) is the transpose of phi_R(u'). Hence beta(u,v) = 0 if psi(u) = 0 and phi(v) = 0.
1. A chain of subspaces and one more subspace have a common adapted basis. Take one for (W_l, ker psi) and one for (W_j, ker phi). On pairs of basis vectors let beta1 = beta if phi(v) != 0 and beta1 = 0 otherwise; beta2 = beta - beta1. Then beta1(u,v) = 0 if phi(v) = 0, and beta2(u,v) = 0 if psi(u) = 0.
2. For a letter Q and l+j <= 13 let D_Q(u,v) = beta2(u,Qv) - beta2(uQ,v) = beta1(uQ,v) - beta1(u,Qv). It is 0 if psi(u) = 0 (first form) and if phi(v) = 0 (second form). The basis vectors outside the kernels have independent images, so there is a matrix R_Q with D_Q(u,v) = psi(u)R_Q phi(v).
3. Define b1, z2 by b1 phi(w) = beta1(1,w) and psi(w)z2 = beta2(w,1). Take R_X, R_Y as lower left blocks of A and of a block matrix C. Then b w eta = beta1(1,w) + beta2(w,1) + sum D_Q(u,v) over all w = uQv. The sum telescopes to beta2(1,w) - beta2(w,1), so b w eta = beta(1,w) = <w^>.
4. Let e be the lower part of (A-C)eta. For u in W_13: psi(u)e = beta2(u,X-Y) = beta(u,X-Y) - beta1(u,X-Y) = 0, since X^ = Y^ and phi(X) = phi(Y). These rows psi(u) span, so e = 0.
5. C1 and C2 have no common eigenvalue, so conjugation with some [[1,0],[M,1]] removes R_Y. It changes neither A1, A2, C1, C2 nor the form of b and eta. QED

## 3. Left half (14 stages)

Unknowns: xi, x, w, al, w3, w4, a4. Let d = x/xi, q = t(t-d). c_2 = d/3. Z = {2,...,8,11}, W = {1,9,10,12,13,14}.
Formulas: u4 = (t-k)qq', where k is the solution of (JJu4)(x) = 0 (linear in k); a = (Jq^2)(k)/(Jq^2)(d); Q = t^2(t-x)^2; nu_7 = delta_k - a delta_d; lam_i = nu_7((t^i Q)'), i = 0, 1, 2; y = lam_1/lam_0; F5 = Q(t-y)^2.
**Equation (0): lam_0 lam_2 = lam_1^2.**

*Stages 1 to 5:* nodes 0, c_2, d/2, d, d; with r = c_2/d: a_32 = d/(8r), a_42 = -d/(2r), a_43 = 2d, row 5 = d(1,0,4,1)/6. The row e_5 has order 4 with functional delta_d [X, 31 words]. So row 5 of A has order 3 with functional I_d, and B_3 = <qq'>.

| stage | order | node | functional nu | nu vanishes on JB and (t-x)B, because | afterwards |
|---|---|---|---|---|---|
| 6 | 4 | k | f'(d) + ((d-k)/k)f'(0) | J(qq') = q^2/2; (t-k)qq' has the derivatives (d-k)d^2 at d, -kd^2 at 0 | B_4 = <q^2,u4> |
| 7 | 5 | k | nu_7 | definition of a; 2Ju4 = (t-k)q^2 - Jq^2 [X]; q^2 and u4 vanish at d. tau = a e_5 | nu_7(u4) = 0, nu_7(q^2) = k^2(k-d)^2: B_4 = <u4> |
| 8 | 5 | x | I_x | definition of k; I_x((t-x)f) = -I_x(Jf) | (Ju4)(x) != 0: B_4 = 0 |
| 9 | 6 | x | delta_x | delta_x J = I_x. tau = 0 | B_5 = {(QP)': P in P_2, nu_7((QP)') = 0} |
| 10 | 6 | y | delta_y | by (0) nu_7((QP)') = lam_0 P(y), so QP vanishes at y. tau = 0 | (QP)'(y) = Q(y)P'(y): B_5 = <F5'> |
| 11 | 6 | w | ze = I_w - al I_x - be I_y | be is defined by ze(F5) = 0; ze((t-w)F5') = -ze(F5), since J((t-w)F5') = (t-w)F5 - JF5 and F5(x) = F5(y) = 0 | ze(F5') = F5(w) != 0: B_5 = 0 |
| 12 | 7 | w | delta_w - al delta_x - be delta_y | its composition with J is ze; B_6 vanishes at x, y. tau = al e_9 + be e_10 | B_6 = {t(t-x)(t-y)(t-w)P: P in P_2, ze = 0}, dimension 2 |
| 13 | 7 | w3 | delta_w3 - a3 delta_x - b3 delta_y | a3, b3: two linear equations (kills JB_6). tau = a3 e_9 + b3 e_10 | delta_w3 != 0 on B_6: B_6 = <f6> |
| 14 | 7 | w4 | delta_w4 - a4 delta_x - b4 delta_y | b4: one equation (kills Jf6). tau = a4 e_9 + b4 e_10 | f6(w4) != 0: B_6 = 0 |

*Equal nodes:* (4,5), (6,7), (8,9), (11,12). At the stages 7, 9, 12 the given tau is 0 at the earlier stage with the same node, so Lemma A applies. All other nodes are different.
Let r_j be the row (-tau,zeta) of stage j >= 6. So r_9 = e_9, r_10 = e_10, and r_j = e_j - (al_j e_9 + be_j e_10) for j = 12, 13, 14, with (al_j,be_j) = (al,be), (a3,b3), (a4,b4). **r_12, r_13, r_14 are 0 on Z.**
**U_j = 0 for j <= 6, and U_7 is contained in UU := the common kernel of the functionals of 12, 13, 14 in V_7** (dimension 4).

*Defect spaces [P].*
- F_2 = <Ac - c^2/2>. On the stages 1 to 5 this column is -(c_2^2/2)e_2 [X]. The rows e_1, e_5 and row 5 of A (a_52 = 0) are 0 at stage 2; r_6 and then all r_j, j >= 6, are built from rows of order >= 3 of this kind, so they are 0 at stage 2. They annihilate F_2, so F_2 is 0 at stages 6 to 14: **F_2 = <e_2>**.
- The 12 independent rows e_1, e_5, row 5 of A, r_6..r_14 have order >= 3. So dim F_3 <= 2. Let n = Ae_2. n_2 = 0 and n_3 = a_32 != 0, so **F_3 = <e_2,n>**; and n_5 = a_52 = 0.
- Rows of order >= 6: e_1, e_9, e_10, r_11, ..., r_14, with common kernel {v in K^Z: r_11 v = 0}, dimension 7. Since dim F_6 >= 7 [I], **F_6 = {v in K^Z: r_11 v = 0}**.
- Rows of order >= 7: e_1, r_12, r_13, r_14. Their common kernel is K^Z + <t_1,t_2>, dimension 10: t_1, t_2 are 0 on Z and at stage 1, with values (1,0), (0,1) at stages 9, 10 and al_j, be_j at j = 12, 13, 14. Since dim F_7 >= 10 [I], **F_7 = K^Z + <t_1,t_2>**.

*Mixing.* Stage 5 is replaced by (1-thL) stage 5 + thL stage 4 (same node): A -> SAS^-1, columns v -> Sv, rows r -> rS^-1, with S1 = 1, SC = CS, Se_2 = e_2. All statements above remain true except n_5 = 0. The number r_11 n^2 (n^2: squares of the entries) changes to r_11 n^2 - thL (r_11)_5 n_4^2. So **thL := r_11 n^2/((r_11)_5 n_4^2) gives r_11 n^2 = 0, that is, n^2 is in F_6** (n is in F_6, so n^2 is in K^Z).

## 4. Right half (14 stages, variable s = 1-t)

Unknowns c, D, X, om1 and r2, x8/c, x10/c; fixed rational numbers r3, x6/c, th. Nodes 0, r2 c, r3 c, c, c, x6, x7, ..., x11, om1, om2, X. **(x6,x7), (x8,x9), (x10,x11) satisfy (c-x)(c-x') + Dxx' = 0.** Here q = s(s-c), g = 12D(D+1)/c^2, e = -12(D+1),
v0 = s + e(s^3/(6c^2) - s^4/(6c^3) + s^5/(20c^4)), **om = Jv0**. Primes denote stages of this half; i' is stage 29-i of the method.
*Stages 1' to 5':* the classical method of order 4 with nodes 0, r2, r3, 1, scaled by c, and its weights as row 5' [X, 31 words].

| stage | order | functional | conditions [X; also done by hand] | afterwards |
|---|---|---|---|---|
| 6' | 4 | f'(c) + ((c-x6)/x6)f'(0) | as stage 6 | B_4 = <q^2,(s-x6)qq'> |
| 7' | 5 | nu_7' = f'(c) + Df'(0) | nu_7'((s-x7)(s-x6)qq') = c^2((c-x6)(c-x7)+Dx6x7) = 0; the others have double zeros at 0, c | nu_7'((s-x6)qq') = c^2(c-(1+D)x6) != 0: B_4 = <q^2> |
| 8' | 5 | nu_8' = (c-x9)f''(c) - x9 D f''(0) | same with q^2 | nu_8'(q^2) = 2c^2(c-(1+D)x9) != 0: B_4 = 0 |
| 9' | 6 | nu_9' = f''(c) + Df''(0) | nu_9'J = nu_7', nu_9'(s-x9) = 2nu_7' + nu_8' | B_5: f(0) = f''(0) = f''(c) = 0 = nu_7'(f) |
| 10' | 6 | nu_10' = (c-x11)f'''(c) - x11(Df'''(0)+gf'(0)) | kills JB_5 and (s-x10)B_5; this fixes g | |
| 11' | 7 | nu_11' = f'''(c) + Df'''(0) + gf'(0) | nu_11'J = nu_9' + g delta_0, nu_11'(s-x11) = 3nu_9' + nu_10' + g delta_0 | B_6 = <om, v0, sv0> |

B_6 after 11': the functionals nu_9', nu_10', nu_11' are independent on V_6 and kill om, v0, sv0 [X]; these are independent because e != 0.
Let **ga** in V_7 be defined by B(f,ga) = nu_11'(f) for f in V_7 (the matrix of B on V_7 is regular [X]).
**Equations (1) to (3): the functionals of the left stages 12, 13, 14 vanish at ga.** So ga is in UU. Let H = <h1,h2,h3> be a complement of ga in UU.
**Equations (4) to (9): B(Jom,h) = 0 and B((s-X)om,h) = 0 for h = h1, h2, h3.**
Let N = {h in H: B(om,h) = 0}; dim N = 2 if B(om,.) != 0 on H. Let A_i(h) = B(s^i v0,h) and [ij] = A_i ^ A_j on N (2 x 2 determinants).
**Equation (10): [01]om1^2 - [02]om1 + [12] = 0.** Put om2 = [02]/[01] - om1, the other root.
For om' = om1, om2 the determinant of the two functionals A_1 - om'A_0, A_2 - om'A_1 on N is [12] - om'[02] + om'^2[01] = 0. So there is h != 0 in N with A_1(h) = om'A_0(h), A_2(h) = om'A_1(h). Call it h^(1), h^(2).

- *Stages 12', 13', order 7, nodes om1, om2, functionals B(.,h^(i)):* they kill om; Jom and s om by (4) to (9); Jv0 = om; J(sv0) = s om - Jom [X]; (s-om')v0 and (s-om')sv0. So Lemma A applies to both with the rows e_1, r_9', r_10', r_11' only.
 If A_0(h^(i)) != 0 and om1 != om2, the two functionals are independent on <v0,sv0>, because A_1 = om'A_0. Then B_6 = <om>, and h^(1), h^(2) are a basis of N.
- *Stage 14', order 7, node X, functional B(.,h) for some h in H outside N:* kills Jom and (s-X)om. B(om,h) != 0, so afterwards B_6 = 0.
- The choice of H does not matter: ga kills om, Jom, s om, v0, sv0, s^2v0 [X].

Finally stage 5' is mixed with stage 4' by the number th, as in Section 3.
*Pairing [P].* Uh_j = 0 for j <= 6. Uh_7 is in the common kernel of B(.,ga), B(.,h^(1)), B(.,h^(2)), B(.,h), and these four elements are a basis of UU. So B(Uh_7,U_7) = 0. Pairs with l <= 6 or j <= 6 are trivial.
*Span [P]+[I].* The seven independent rows e_1', r_9'..r_14' have order >= 6, and dim F_6 >= 7 [I]. So F_6(R) is exactly their common kernel. Their functionals have no common zero in P_6 (B_6 = 0), so they are independent on P_6. Hence phi_R(W_6) = K^14.
**Lemma B applies without further equations.**

## 5. The joined method

*Rows [P].* Since phi_R(W_6) = K^14, for each right stage i there is u_i in W_6 with b u_i = (rho_i,e_i). The polynomial of u_i (Section 2, proof of Lemma B) is the f_i in P_6 on which the functionals of e_1', r_9'..r_14' have the values (row)_i. y_i is the node 1-h_i.
(a) For v in W_7: rho_i(C1-y_i)phi(v) = b u_i(Y-y_i)v eta = <f_i(1-t)(t-y_i)v^> (length <= 14). For v^ = 0 this is 0, so rho_i(C1-y_i) annihilates F_7(L), which contains K^Z. Hence **rho_i = 0 on Z**. The six values on W follow from v = Y^0..Y^5, because the six nodes on W are different.
(b) eta_i = <f_i(1-t)> - rho_i 1. The row b - sum_i b u_i = (b1 - sum rho_i, 0) annihilates F_7(L) (length 6+7), so **b1 = 0 on Z**; its values on W follow from six moments.
(c) If w is in W_8 and w^ = 0, then b u_i w eta = 0 (length 14). So the entry of w eta at the right stage i is -rho_i(left part).
(d) In the same way (A21)_i = -rho_i A1 on Z, and on W it follows from b u_i X Y^k eta, k <= 5. This is used only for the numbers in the tableau.

*Scaling.* All eta_i != 0 [I]. Replace A, b, eta by E^-1 A E, bE, 1 with E = diag(eta). Then **A is real and strictly lower triangular, A1 = c, and b w(A,C)1 = <w^> for all w in W_14.**
From now on F_j = {w(A,C)1: w in W_j, w^ = 0} for the whole method. b annihilates F_j for j <= 14. F_{j-1}, AF_{j-1}, CF_{j-1} are contained in F_j. By (c) and (a), for j <= 8 F_j is the space of the left half, continued to the right; the continuation of K^Z is 0. With t_1, t_2 continued:
**F_2 = <e_2>, F_3 = <e_2,n>, n^2 in F_6 contained in K^Z, F_7 = K^Z + <t_1,t_2>.**

## 6. All trees

**Equations (11) to (13): S_11 = S_12 = S_22 = 0, S_ab = sum_j b_j t_{a,j} t_{b,j}.** (Before the scaling the right stages contribute t_a t_b/eta_j.)

**Lemma C [P].** *Then all order conditions of orders 1 to 15 hold.*
*Proof.* Let H_k = F_k for k <= 13 and H_14 = F_14 + <t_1^2,t_1t_2,t_2^2>. Then bH_k = 0 for k <= 14.
*Claim: for a forest with 1 <= k <= 14 vertices the product of the stage vectors of its trees is kappa c^k + d with d in H_k,* where kappa is the product of 1/gamma over the trees (gamma: density). Induction over k. For k = 1 the vector is A1 = c.
- *One tree:* the vector is A(kappa c^{k-1} + d), d in F_{k-1} since k-1 <= 13. Ac^{k-1} - c^k/k and Ad are in F_k.
- *Several trees, one of them a single vertex:* c(kappa c^{k-1} + d), and cd is in F_k.
- *Several trees, none a single vertex:* split into two forests with i >= j >= 2 vertices, i+j = k, i <= 12. The terms c^i d_j and c^j d_i are in F_k. For d_i d_j:
 j = 2: a multiple of e_2, in F_2. i = j = 3: in <e_2,n^2> (e_2 n = 0), in F_6.
 3 <= j <= 6 and k >= 7: d_j is in F_6, so the product is in K^Z, in F_7, in F_k.
 i = j = 7: in K^Z + <t_1^2,t_1t_2,t_2^2>, since t_1, t_2 are 0 on Z. j >= 8 would give k >= 16.

A tree with k+1 <= 15 vertices and this forest on its root has b(kappa c^k + d) = kappa/(k+1) = 1/gamma. (Order 1: b1 = 1.) QED
So (11) to (13) are used only by the 48*49/2 = 1176 trees of order 15 with two subtrees of 7 vertices at the root.

## 7. The certificate [I] (`certify28.py`, `certify28.log`)

Unknowns: xi, x, w, al, w3, w4, a4, c, D, X, om1, r2, x8/c, x10/c. Equations (0) to (13). Fixed: c_2/c_4 = 1/3, r3 = 2738000775754801/2^51, x6/c = 6827623489402253/2^55, th = 2300164064535045/2^52. c_2 and thL do not enter the equations.
All functions are rational with rational coefficients. Intervals with integer endpoints in units 2^-1600, outward rounding; gradients by forward differentiation.

| | |
|---|---|
| Krawczyk's test, box radius 1e-90 | image in the interior; image radius <= 1.3e-128; norm of 1 - YF' <= 1.3e-38 |
| again, box radius 1e-230 (same zero) | image radius <= 1.3e-408 |
| numbers certified nonzero | 442 |
| smallest difference of nodes | 4.65e-4 (stages 22, 24); 373 differences, all except (4,5), (6,7), (8,9), (11,12), (24,25) |
| minors (rows scaled to maximum 1): F_6 left, F_7 left, F_6 right | 3.4e-4, 3.3e-7, 5.5e-8 |
| smallest numbers | A_0(h^(i)) and [01] 1.4e-14, (Jf6)(y) 1.2e-12, f6(w4) 7.2e-12, zeta_13' 2.3e-11, zeta_12' 1.8e-9 (they depend on the arbitrary scaling of h, f6) |
| smallest weight of a right stage | b_15 = 9.554e-6 |
| radius of the enclosures of a_ij, b_i | 1.2e-381, 2.5e-389 |
| distance from the stored decimals | a_ij: 3.8e-111, b_i: 3.9e-111 |
| max abs(a_ij), max abs(b_i) | 2.46e4, 3.58e4 |
| order 16, tree with 15 leaves at the root | 16 b c^15 - 1 = 4.24e-7, radius 1.2e-387: not 0 |

**Hypotheses that are certified**, besides the differences of nodes (which include c_2, c_4, k, k-d, x, y, w, Q(y), om1-om2):
- left: the divisor of k, (Ju4)(x), lam_0, (JF5)(y), F5(w), ze on one t^i t(t-x)(t-y)(t-w), the determinant for (a3,b3), delta_w3 on B_6, (Jf6)(y), f6(w4), zeta_6..zeta_14, a_32, (r_11)_5, n_4, 1-thL;
- right: c, D, D+1, the divisors of the classical method of order 4 (r2, 1-2r2, r3, r3-r2, 1-r2, 1-r3, 6r2r3-4(r2+r3)+3), c-(1+D)x_i, zeta_6'..zeta_14', 1-th;
- join: one coefficient of ga (so that the chosen three of the four basis elements of UU are a complement), B(om,h) for the h of stage 14', [01], A_0(h^(1)), A_0(h^(2)), eta_15..eta_28, the three minors.

om1 and om2 are real because the zero is real and om2 is a rational function of it. The other linear systems (kernel UU, combinations sigma and g, f_i, the six nodes on W) are certified regular by their solution: no pivot interval contains 0. For sigma and g Lemma A gives the existence of the combination; the program computes it from the values on 1, t, ..., which is justified because that square system is regular.

*Conclusion.* At the exact zero the equations (0) to (13) hold as equalities, and Sections 3 to 6 apply. The zero is a regular zero of a rational system over Q, so it is isolated and its coordinates are algebraic. This proves the theorem.

## 8. Consistency tests and negative controls

Not part of the proof. `trees28.py`: all rooted trees of orders 1 to 15 with the enclosures of the coefficients (900 bits, rigorous error bounds). For the certified method all 141,083 residuals gamma b Phi - 1 contain 0; bounds <= 1e-188 (`trees28.log`).

Controls (`controls28.log`; every change is 1e-40). Trees that "fail": the residual interval excludes 0.

| control | result |
|---|---|
| center of the box shifted; constant added to (12); int (1-t)^3 t^4 changed | image and box are disjoint: no zero in the box |
| (12) replaced by 2 S_11 = 0 | Jacobian not certified regular |
| only (11), only (12), or only (13) violated (zero of the changed system, own certificate) | **exactly the 1176 trees of Lemma C fail**; no caterpillar (trees of the words), no other tree |
| r2, x8/c or x10/c changed after the certificate | the same 1176 trees |
| thL changed (n^2 not in F_6) | 727 trees fail, all of order 15, all with two subtrees of 3 vertices at one vertex (5870 trees of order 15 have this property); no caterpillar |
| only (0) violated | 57038 trees of orders 14, 15 fail, 6144 of them caterpillars |
| only (1) violated | 120784 trees: all of orders 14 and 15 |
| only (4), (7) or (10) violated | 102608, 138036, 131316 trees of orders 12 to 15 |
| w3 changed after the certificate | 138036 trees of orders 12 to 15 |
| a_13,9 or a_28,27 of the final tableau changed | 141082 trees: all except the tree of order 1 |
| singular 2 x 2 and 3 x 3 systems | rejected by the solver |

1,011,780 random interval operations (40 bits) were compared with rational arithmetic, and the gradient rules with exact derivatives (`identities28.log`).

## 9. The notes

**Section 9 (28 stages), and what it uses of Sections 2 to 6: the construction is correct. I found no wrong statement in 9b to 9d of the final version.** The 25 values printed in 9d agree with the certified method to the printed digits (`values28.log`; al and a4 are compared through be, a3, b3, b4). The polynomial of degree 14 is a factor of lam_0 lam_2 - lam_1^2 and the formula for k/d is correct [X].

Incomplete or implicit in the notes, supplied here:
1. *Independence of H.* 9c works in a complement H of ga, but stages 12', 13' must satisfy conditions on s^2v0, which is not in B_6. That the complement does not matter needs nu_11'(s^2v0) = 0. It is true [X]. (The existence proof needs only one H.)
2. *Lemma B with 14 + 14 stages* is used by reference ("replace 13 by 14"). The proof is written out in Section 2.
3. *Structure after the join.* 9c refers to Sections 5 and 6, written for 29 stages with other Z, W and row r_10. The argument carries over; it is written out in Sections 5 and 6. In particular the left half now needs six different nodes on W, not seven.
4. An earlier version of 9d listed F5'(y) and F5(y) among the numbers that must not vanish. Both are 0 identically; the condition is Q(y) != 0. The final version is correct.
5. The notes contain no certificate for 28 stages. Section 7 is new.

**Not checked:** the 29-stage method and its 11 equations, Sections 1, 4, 7, 8, the searches and counts (9a, 9e, 9f, 9g), the remarks on 27 stages and order 16, the lower bound 27, the author's programs, and the program of the note in `cgpt/` (that note was read; its lifting criterion is the same argument as Lemma C).

## 10. Files and commands (one core, each run under 1 minute and 1 GB)

    mkdir -p tmp
    python3 identities28.py                                                       (5 s; needs sympy)
    python3 certify28.py ../../../search/solutions/s28_p15_realization_first.txt         (8 s; "out NEWFILE" writes decimals, "control NAME" runs a control)
    python3 trees28.py tmp/tab_cert.pkl                                           (30 s; after certify28.py)
    bash controls28.sh                                                            (all controls, about 10 minutes)
    python3 values28.py NOTES_FILE ../../../search/solutions/s28_p15_realization_first.txt

`iv.py`: interval arithmetic, gradients, linear solver, Krawczyk's test. `build28.py`: the construction. `search/solutions/s28_p15_realization_first.txt`: decimals within 1e-129 of the exact method. Logs: `*.log`. `tmp/`: scratch, not to be committed.
