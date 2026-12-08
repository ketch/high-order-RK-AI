# Check of `dirk/order15/NOTES.md`, and proof of existence: DIRK, order 15 with 23 stages, all rooted trees

Date: 2026-12-08. One independent checker, who is also the author of the existence proof; nobody else has checked the proof yet. Not peer reviewed, not formalized.
Labels: [P] proved here; [X] exact computation; [I] certified with ball arithmetic (own code); [N] numerical; [Q] quoted.
No code of `dirk/order15/` is used; the stored tableaux give starting values only. `ball.py` is a copy from `../dirk_order14_nonlinear`, `halves.py` and `certify.py` are adapted from there, and the plan of the proof is the one of that check and of `../order13_nonlinear/CHECK.md`.

## Verdict

**Theorem 1 [P]+[I].** *There is a DIRK method (A lower triangular, c = A1) with 23 stages, real algebraic coefficients and classical order 15: all 141083 order conditions of orders 1 to 15 hold exactly. Its order is not 16. There is one within 1e-74 (every coefficient) of `methods/s23_p15_second.txt` (max |a_ij| = 1083), and one within 1e-72 of `methods/s23_p15_first.txt`.*

- With the lower bound 23 for order 15 (`dirk/lower/NOTES.md`, Theorem 11 [Q], checked in `../dirk_lower/CHECK.md`, not rechecked here), **the minimum over the reals is 23**.
- **Lemma 1 of the notes is correct**, also "(M) is automatic" and "(E) has rank 5". Section 9 lists omissions and small inaccuracies; no statement that I checked is wrong.
- The proof: one regular square system (20 equations, 20 unknowns), then proofs by hand. No enclosure that contains 0 is used as an equality.
- Near each of the two methods there is a family with at least 4 parameters (Section 7).

## 1. Notation and two lemmas

Words in X, Y: X acts as A on columns and as J (integral from 0) on polynomials, Y as C or t. W_j: combinations of words of length <= j. w^: polynomial of w as a column, u~: as a row, so <u~ v^> = <(uv)^>, where <f> is the integral over [0,1]. P_j: polynomials of degree <= j; tP_{j-1}: those with f(0) = 0. B(f,g) = <f(t)g(1-t)>.
A *half* is (A,C), A lower triangular, C = diag(A1). phi(w) = w(A,C)1, F_j = {phi(w): w in W_j, w^ = 0}. A row r *has order j* and functional nu if r phi(w) = nu(w^) for |w| <= j. Such rows annihilate F_j. The first stage is explicit with node 0; its row e_1 has every order and the functional f(0). All other functionals below satisfy nu(1) = 0, so only polynomials in tP matter.
U(j): common kernel in P_j of the functionals of the rows of order >= j. If phi(w) = 0 and w is in W_j, then w^ is in U(j).

**Lemma A (one more stage) [P].** *Let nu be a functional on P_j that vanishes on (J-k)U(j-1) + (t-x)U(j-1). Then there are rows g, m' of order j-1 with the functionals nu((J-k)f), -nu((t-x)f). Let x differ from the older nodes, m = m'(C-x)^{-1}, z = nu(1)+m1 != 0. The new stage s with the row k e_s + (g+m(A-k))/z has node x, and r_s = (-m,z) has order j and functional nu.*
*Proof.* g and m' exist because the functionals vanish on U(j-1). Put c_s = x. By definition r_sA = k r_s + g and r_sC = x r_s - m'. Also r_s 1 = nu(1). By induction, for |v| <= j-1: r_sA phi(v) = k nu(v^) + nu((J-k)v^) = nu(Jv^), and r_sC phi(v) = x nu(v^) + nu((t-x)v^) = nu(tv^). Row sum: z(A_s1) = r_sA1 + mA1 = nu(t) + mc = r_sC1 + mc = zx. QED

**Lemma B (join) [P].** *Let L, R be halves with no common node (c_j, and y_i = 1-h_i for the nodes h_i of R), each with the property that the phi(w), |w| <= 6, span all columns. Suppose B(f,g) = 0 for f in U_L(j), g in U_R(l), j+l <= 14. Then there are A21, eta2, b1 such that A = [[A1,0],[A21,A2]], C = diag(C1,C2), eta = (1,eta2), b = (b1,1...1) satisfy A eta = C eta and b w eta = <w^> for |w| <= 14.* Here A2, C2 is the reflection of R: transposed, stages in reverse order, C2 = 1-h.
*Proof.* Let psi(u) = (1...1)u(A2,C2) and beta(u,v) = <u~ v^> for u in W_l, v in W_j, l+j <= 14.
1. Take bases of the words adapted to the lengths and to ker psi, and to the lengths and ker phi. beta = 0 on ker psi x ker phi. So beta = beta1+beta2 with beta1(u,v) = 0 if phi(v) = 0 and beta2(u,v) = 0 if psi(u) = 0: give beta2 the pairs of basis vectors with phi(v) = 0.
2. For a letter Z put D_Z(u,v) = beta2(u,Zv) - beta2(uZ,v) = beta1(uZ,v) - beta1(u,Zv), total length <= 13. It is 0 if psi(u) = 0 (first form) or phi(v) = 0 (second form). The psi(u), and the phi(v), of the other basis vectors are independent, so there is a matrix R_Z with D_Z(u,v) = psi(u)R_Z phi(v).
3. Let b1 phi(w) = beta1(1,w) and psi(w)z2 = beta2(w,1). The sum of D_Z(u,v) over all factorizations w = uZv is beta2(1,w) - beta2(w,1). So the block matrices with lower left blocks R_X, R_Y and the vectors (b1,1...1), (1,z2) give beta(1,w) = <w^>, |w| <= 14.
4. e = R_X1 + A2z2 - R_Y1 - C2z2 satisfies psi(u)e = beta2(u,X-Y) = beta(u,X-Y) - beta1(u,X-Y) = 0, since (X-Y)^ = 0 and phi(X-Y) = 0. The psi(u) span, so e = 0.
5. Without a common node, a conjugation by [[1,0],[M,1]] removes R_Y. It keeps A1, A2, the last part of b and the first part of eta. QED
The diagonal of A is used in neither proof.

## 2. Stages 1 to 10 of both halves

They are those of order 14; I went through the conditions of Lemma A again. The rows r_2..r_11 have the orders 2,3,4,5,5,6,6,7,7,7. k_s: diagonal entry, x_s: node, e_j = t^j/j!.

**Stages 2 to 5.** Parameters xi, th, k_3, k_4. nu_5(e_j) = a_j with (j+1-th)a_{j+1} = xi a_j, j <= 4; k_5 = 0, x_5 = xi; nu_4(f) = nu_5(Jf), nu_3(f) = nu_4((J-k_4)f), nu_2(f) = nu_3((J-k_3)f). Then nu_5((t-xi)f) = th nu_4(f) and nu_4((t-x_4)f) = (th-1)nu_3(f) with x_4 = xi+(th-1)k_4 [P, on the e_j]. x_3 comes from a regular 2 x 2 system, k_2 = nu_2(e_2)/nu_2(e_1), x_2 = 2k_2.

**Right half** (reflected variable, general):

| stage | nu must kill | count |
|---|---|---|
| 6 | (J-k_6)U(4)+(t-x_6)U(4), dim U(4) = 2 | 4 vectors in dimension 5, nu_5 kills them too: **equation E6** |
| 7, k_7 = 0 | JU(5)+(t-x_7)U(5), dim U(5) = 3 | 5 vectors (*) in dimension 6: no equation |
| 8 | (J-k_8)U(5)+(t-x_8)U(5), dim U(5) = 2 | 4 vectors in dimension 6, nu_7 too: no equation |
| 9, k_9 = 0 | JU(6)+(t-x_9)U(6), dim U(6) = 4 | 7 vectors (*) in dimension 7: **equation E9** |
| 10 | (J-k_10)U(6)+(t-x_10)U(6), dim U(6) = 3 | 6 vectors in dimension 7, nu_9 too: **equation E10** |

(*) One vector is left out [P]. Let u' span U(j-2) (dimension 1) before this stage, j its order. u', Ju', tu' are in U(j-1), by the relations for the older rows. (t-x)Ju' = J(tu'+Ju'-xu') is in JU(j-1), since tJ-Jt = J^2. So (t-x)g may be left out for one basis vector g in which Ju' has a nonzero coordinate [I].

**Left half.** th = 0, so nu_5(f) = f(a), a = c_5, on tP, and r_5 = e_5-e_1. Let x = c_7, y = c_8.
- Stage 6: nu_6(f) = (Jf)(x) - s7 (Jf)(a), c_6 = x-k_6. On U(4) (f(a) = (Jf)(a) = 0) both conditions read (J^2f)(x) - s7 (J^2f)(a) = k_6 (Jf)(x): two linear equations for s7, k_6.
- Stage 7, k_7 = 0: nu_7(f) = f(x) - s7 f(a). nu_7(Jf) = nu_6(f), and nu_7((t-x)f) is a multiple of f(a): no condition. r_7 is supported on stages 1, 5, 7.
- Stage 8: nu_8(f) = f(y) - s8 f(a); s8, k_8 solve (Jf)(y) - s8 (Jf)(a) = k_8 f(y) on the two-dimensional U(5). r_8 is supported on stages 1, 5, 8.
- Stages 9, 10: as in the table, **equations E9, E10**.

## 3. Stage 11 of both halves, the middle stage, and the join

**Stage 11** (order 7; k_11, x_11 free). After stage 10, dim U(6) = 2. nu_11 must kill (J-k_11)U(6)+(t-x_11)U(6): 4 vectors in dimension 7. nu_9 and nu_10 kill them too. So nu_11 is unique modulo nu_9, nu_10: **no equation**.
Afterwards U(5) = 0 (nu_9 != 0 on the one-dimensional U(5) [I]), dim U(6) = 1, dim U(7) = 4. Let U_L(6) = <u>, U_R(6) = <v>. Then u, Ju, tu are in U_L(7), because nu_s((J-k_s)u) = nu_s((t-x_s)u) = nu_s(u) = 0 for s = 9, 10, 11. Let w be a fourth basis vector of U_L(7), and v, Jv, sv, w' the same for R, s = 1-t (independent [I]).

**Middle stage:** stage 12 of R, explicit, of order 8, with functional nu_12(f) = B(u,f). Let M be the 4 x 4 matrix B(U_L(7),U_R(7)) in these bases, and write M[f,g] for its entries. Let g0 = M[u,v] != 0 [I], y = M[tu,v]/g0, la = M[w,v]/g0.

**Lemma 1 [P].** *Suppose M[Ju,v] = M[Ju,Jv] = M[tu,Jv] = M[Ju,w'] = M[w,Jv] = 0, M[tu,g] = y M[u,g] for g = sv, w', and M[w,g] = la M[u,g] for g = sv, w' (nine equations). Then row Ju of M is 0, row tu is y times row u, and row w is la times row u. The middle stage with k = 0 and node 1-y (node y in the variable t) satisfies Lemma A, and L (11 stages) and R (12 stages) satisfy the orthogonality in Lemma B.*
*Proof.* Partial integration gives B(Jf,g) = B(f,Jg), and B(f,sg) = B(f,g) - B(tf,g). So M[u,Jv] = M[Ju,v] = 0. This gives the entries [tu,Jv] and [w,Jv] of the second and third statement. With tJu = J(tu)+J^2u: M[Ju,sv] = M[Ju,v] - M[tu,Jv] - M[Ju,Jv] = 0. The entries [tu,v], [w,v] hold by definition of y, la.
*Lemma A* for g in U_R(7): nu_12(Jg) = B(Ju,g) = 0 and nu_12((s-(1-y))g) = B((y-t)u,g) = 0.
*Orthogonality:* with the middle stage, U_R(6) = <v> cap ker nu_12 = 0, so U_R(l) = 0 for l <= 6. U_L(j) = 0 for j <= 5. (6,8): U_R(8) is the kernel of nu_12 = B(u,.) in sP_7. (7,7): U_R(7) is now the old one cap ker B(u,.), and all rows of M are multiples of row u. QED

From now on R has 12 stages. Z = {2,3,4,6}, W = {1,5,7,8,9,10,11}, K^Z = columns supported on Z.

**Left half, F_j [P].** The rows r_1, r_7..r_11 have order >= 6 and are 0 on Z: r_7, r_8 by their supports, r_9..r_11 because they are built from rows of order >= 6. These six independent rows on 11 stages have the common kernel K^Z + <t>, where t = 0 on Z and at stage 1, t_5 = 1. So F_6 is contained in it, and dim F_6 >= 5 (a 5 x 5 minor [I]): **F_6(L) = K^Z + <t>**. r_5 = e_5-e_1 has order 5, so **F_5(L) is contained in K^Z**. All rows r_s have order >= 2 and are independent, so **F_2(L) = 0**.
**Right half [P].** r_1, r_7..r_12 have order >= 6; dim F_6(R) >= 5 (minor [I]), so F_6(R) is their common kernel. Also F_2(R) = 0.
**Span [P].** A row that annihilates phi(W_6) annihilates F_6. So it is a combination of the rows of order >= 6, with functional 0 on P_6. Their functionals are independent on P_6 (common kernel of dimension 1 for the 6 of L, 0 for the 7 of R). So phi(W_6) is the whole space for L and for R, and Lemma B applies.

## 4. Exact structure of the joined tableau [P]

*Rows.* For each stage i of R there is u_i in W_6 with b u_i = (rho_i,e_i). Its polynomial is f_i(1-t), f_i = sum_k (R_k)_i g_k, where R_1..R_7 are the rows r_1, r_7..r_12 of R and g_1..g_7 in P_6 is the basis dual to their functionals.
1. For |v| <= 7, rho_i(C1-y_i)phi(v) = b u_i(Y-y_i)v eta = <f_i(1-t)(t-y_i)v^> (length 14). So rho_i(C1-y_i) annihilates F_6(L), and **rho_i = 0 on Z**. The 7 values on W follow from v = Y^0..Y^6 (7 different nodes).
2. eta_i = <f_i(1-t)> - rho_i1. In the same way (b1 - sum rho_i, 0) = b - sum b u_i is 0 on Z and follows on W from its moments. So **b = 0 on Z**.
3. If w is in W_8 and w^ = 0, then b u_i w eta = 0 (6+8 = 14). So the right part of y = w eta is -rho_i y_left.

*Columns of the whole method*, F_j = {w eta: w in W_j, w^ = 0}. By 1 and 3, with t continued by t_i = -rho_i t_left:
**F_2 = 0, F_5 is contained in K^Z, F_6 = K^Z + <t>.** F_7 is contained in G = {y: y_1 = 0, r_9, r_10, r_11 annihilate y_left, y_i = -rho_i y_left}, dim G = 7. Modulo K^Z an element of G is determined by its values at stages 5, 7, 8. Let h in G be 0 on Z with the values 0, 0, 1 there. Since t_7 != 0 [I] and c_7 != c_5, **G = K^Z + <t, ct, h>**.

*bA = b(1-C).* The word X-1+Y has u~ = 0 and psi = 0 (row sums of R). So b(A-1+C) = (r,0) and r phi(v) = 0 for |v| <= 13, so r = 0.
***bCA = b(1-C^2)/2.*** The word YX-(1-Y^2)/2 has row polynomial 0. Its right part is -m_R, where m_R = A_Rh_R - h_R^2/2 (h_R: the nodes of R) is in F_2(R) = 0. The left part is 0 as before. This is why (M) of the explicit method of order 13 is automatic.
*Scaling.* All eta_i != 0 [I]. Scaling by diag(eta) gives eta = 1, c = A1, and b_i = eta_i on the right half. It keeps the diagonal of A. Products of columns below are taken after the scaling, so sum b x y stands for sum b_j x_j y_j/eta_j in the old coordinates.

## 5. All trees [P]

T_i = t_i/eta_i on the right half (the scaled values of t). **(E)** R_kT = 0, k = 1..7. **(H)** sum b h^2 = 0.

**Lemma 2 (two of the equations (E) follow).** *Let N = product of (t-c_j) over the 7 stages of W, q_k = <g_k(1-t)N>, q'_k = <g_k(1-t)tN>. Then sum_k q_k(R_kT) = sum_k q'_k(R_kT) = 0 whenever the equations of Sections 2, 3 hold. So if five of the equations (E) hold and the 2 x 2 determinant of (q,q') for the other two is not 0, all seven hold.*
*Proof.* In the old coordinates the row (b_jt_j/eta_j) - sum_i T_i b u_i is 0 on the right half, where b = 1, and on Z. Call it (la,0), la supported on W. Let om = sum T_if_i = sum_k (R_kT)g_k. For k <= 8, c^kt is in F_{6+k} and 6+k <= 14, so sum b c^k t = 0 and la c^k = -<om(1-t)t^k>. N and tN have degree <= 8 and vanish at the nodes of W, so <om(1-t)N> = <om(1-t)tN> = 0. QED

**Lemma 3.** *Under (E): sum b t x = 0 for every x = w eta, w in W_8.*
*Proof.* om = 0, so la c^k = 0 for k <= 8, and la = 0 (7 different nodes). So the row (b_jt_j) is sum T_i b u_i, of length 6 with polynomial 0, and 6+8 = 14. QED

**Lemma 4 (Lemma 1 of the notes).** *Under (E) and (H) all conditions of orders 1 to 15 hold.*
*Proof.* Write tF_j for {tx: x in F_j}. Let
- H_k = F_k for k <= 11,  H_12 = F_12 + <t^2>,  H_13 = F_13 + tF_7 + <At^2>,
- H_14 = F_14 + tF_8 + <h^2> + <cAt^2, A^2t^2> + A(tF_7); if F_7 is not all of G, omit h^2.

*b annihilates H_k, k <= 14.* bF_k = 0. Lemma 3 gives b(tF_8) = 0; this contains t^2, ct^2, c^2t^2 and tF_7. (H) gives h^2. For x in F_7, bA(tx) = b(1-c)tx = 0; x = t gives bAt^2 = 0. bcAt^2 = b(1-c^2)t^2/2 = 0. bA^2t^2 = b(1-c)At^2 = 0.

*Claim: the product of the stage vectors of a forest with k <= 14 vertices is kappa c^k + d, d in H_k,* with the number kappa of the exact solution. Then b(kappa c^k + d) = kappa/(k+1) is the order condition of the tree with this forest on its root. Induction over k:
- *One tree* (A applied to a forest with k-1 vertices): Ac^{k-1} - c^k/k is in F_k, and AH_{k-1} is in H_k. For k = 13, 14: At^2, and A(tF_7), A^2t^2.
- *Product of forests with i >= j >= 1 vertices, i+j = k.* The defect is kappa c^id_j + kappa'c^jd_i + d_id_j. The defects of degrees 1 and 2 are 0 (A1 = c, F_2 = 0).
 *j <= 2:* only c^jd_i is left. For i <= 11 it is in F_k. cH_12 is in H_13 and c^2H_12, cH_13 are in H_14: ct^2 = t(ct) is in tF_7, c^2t^2 and ctF_7 are in tF_8, and cAt^2 is listed.
 *j >= 3:* then i <= 11, d_i is in F_i, d_j is in F_j, and the linear terms are in F_k. If j <= 5, d_id_j is in K^Z, which is in F_6, and k >= 6. The other cases are (6,6), (7,6), (8,6), (7,7). Let d_6 = z0 + al t, z0 in K^Z; t = 0 on Z.
 (6,6): K^Z + <t^2>. (7,6): K^Z + tF_7. (8,6): K^Z + tF_8.
 (7,7): both are in F_7. If F_7 = G, then modulo K^Z the products are t^2, ct^2, c^2t^2, th, cth, h^2; h, ch are in F_8, so all are in tF_8 + <h^2>. If F_7 is smaller, it is K^Z + <t,ct>, and h does not occur. QED

*Diagonal entries.* The elementary weight of a tree is computed from the leaves; each step is one multiplication by A or one componentwise product. So a stage vector of a tree never depends on itself, and only AF_j in F_{j+1}, bA = b(1-c) and bCA = b(1-c^2)/2 are used for A. That b Phi = 1/gamma characterizes the order also for implicit methods is the standard theorem [Q].

## 6. The certificate [I]

22 unknowns: a, c_7, c_8, c_9, k_10, c_10, k_11, c_11 (left); xi, th, k_3, k_4, k_6, h_6, h_7, k_8, h_8, h_9, k_10, h_10, k_11, h_11 (right, reflected). Two are fixed at the rational numbers in the file. a_33 = 1/10 and a_44 = 3/20 do not enter.
20 equations: E9, E10; E6^, E9^, E10^; the nine equations of Lemma 1; R_kT = 0 for the rows of stages 7..11 of R (omitted: stages 1 and 12); (H) as sum_W b1h^2 + sum_i h_i^2/eta_i. All functions are rational; choices of pivots are made once and kept. Gradients by forward differentiation; 1600 bits.

| | second | first |
|---|---|---|
| fixed | a_11,11 = -1.78829..., a_18,18 = -0.36885... | a_11,11 = -1.81369..., a_21,21 = 0.64503... |
| Krawczyk, box radius 1e-90: radius of the image, shift | 2.2e-123, 5.2e-470: passed | 2.2e-124, 1.3e-469: passed |
| again, box radius 1e-230: radius of the image | 2.2e-403: passed | 2.2e-404: passed |
| B(u,v) (normalization of the program) | 2.0e-9 | 2.0e-9 |
| 2 x 2 determinant of Lemma 2 | 6.2e-7 | 9.3e-8 |
| smallest eta | eta_18 = 9.2e-5 | eta_21 = 5.6e-8 |
| smallest node difference | c_2-c_20: 6.6e-4 | 5.7e-3 |
| minors of F_6, left / right | 1.4e-23 / 1.4e-10 | 1.1e-23 / 1.2e-9 |
| distance from the stored tableau, A / b | 3.2e-75 / 3.6e-111 | 1.1e-73 / 5.9e-111 |

298 numbers are certified nonzero for each method: all node differences, the numbers z of Lemma A (21), eta_12..eta_23, B(u,v), t_7, nu_9 on U(5), the coordinates in (*), the independence of u, Ju, tu, w at both ends, the minors of F_6, and the determinant of Lemma 2. Every other regular system is certified by its solution (no pivot ball contains 0). The small numbers are far above the radii (below 1e-340).
At the exact zero the 20 equations hold, and Sections 2 to 5 give all order conditions as equalities. *Algebraic* [P]: the system is rational over Q and regular at the zero, so the zero is isolated and algebraic.
*Order 16 fails* [I]: 1000 trees of order 16 were evaluated; all 1000 residuals exclude 0. This proves Theorem 1.

**Not part of the proof:** with the enclosures of the coefficients (radius <= 6.4e-349) all 141083 residuals of orders 1 to 15 contain 0, with bounds <= 1.4e-131 (second) and 1.2e-93 (first). The supervisor's program on `cert_s23_p15_second.txt`: at most 3.0e-100 at order 15, 6e-4 at order 16 [N].

## 7. The family

*Dimension at least 4 [P]+[I].* The system is regular, so the zero is an analytic function of the two fixed numbers. a_33 and a_44 do not enter the 20 equations: nu_5.., the rows r_5, r_7..r_11, t, h, and with them rho, eta, b are built without stages 2, 3, 4, 6. All conditions "not zero" are open. The four parameters are diagonal entries, so different values give different methods. This is the count of the notes (2 parameters, a_33, a_44). That the dimension is not larger was not studied.

## 8. Negative controls (`controls_second.log`, `selftest.log`)

| control (change 1e-40) | result |
|---|---|
| center shifted; int (1-t)^3 t^4 changed; constant added to (H) | image and box disjoint: no zero in the box |
| six equations (E), without (H) | Jacobian not certified regular, as Lemma 2 predicts |
| c_9 changed after the certificate, tableau built anyway | both relations of Lemma 2 fail; orders 1..13: 3712 of 4096 caterpillars, 15642 of 16203 other trees exclude 0 |
| a_13,13 + 1e-40, a_13,12 - 1e-40 (row sum kept) | 4083 of 4096 caterpillars, 16203 of 16203 other trees |
| k_3 of the right half changed after the certificate | **0 of 16384 caterpillars**; 210, 1380, 6446 other trees of orders 13, 14, 15; both relations of Lemma 2 still contain 0 |
| one equation (E) set to 1e-40, the others kept (own certificate) | the same 0 and 210, 1380, 6446; the two omitted equations are violated too |
| only (H) violated (own certificate) | **only 1176 trees, all of order 15** |

The counts fit Section 5: 210 = 20*21/2 are the pairs of the 20 trees with 6 vertices (t^2), 1176 = 48*49/2 the pairs of the 48 trees with 7 vertices (h^2).
*Tests of the programs:* 141021 random ball operations compared with rational arithmetic; `alltrees.py` compared with exact rational arithmetic on random tableaux with 4 stages (orders 1 to 8); singular matrices are rejected; the identities for M and for stages 2 to 5 on 50 random rational instances.

## 9. The notes, line by line

**Section 4, Lemma 1: correct [P]** (Lemma 4 above).
- *Products:* the list (6,6), (6,7), (6,8), (7,7) is complete. Not mentioned: (12,2), where t^2 meets a defect of degree 2. F_2 = 0 settles it, and only c^2t^2 is left.
- *A and C on the products:* At^2, cAt^2, A(ct^2), A^2t^2, A(th) is complete.
- *"Fh_6 annihilates F_8, so b annihilates tF_8":* correct; this is where (E) is used, 6+8 = 14.
- *(M) automatic:* correct. It needs Fh_2 = 0 for the right half with the middle stage, and that the left columns span.
- *h in F_7* is assumed. It is true [N, `structure.log`], and the proof does not need it (last step of Lemma 4).
- *"F_7 = <t, ct, h> on W"* needs t_7 != 0 and c_7 != c_5. Both are certified.

**(E) in terms of the halves: correct.** The formulas for b_i, b_it_i, b_ih_i mix the two scalings: t_i in om is the value after scaling (t_i/eta_i in old coordinates), rho_i belongs to b = 1 on the right half.
**Rank 5: correct.** The argument in the notes gives rank <= 5, if the join equations hold. That the two relations are independent needs the 2 x 2 determinant of Lemma 2 [I], and that the rank is not smaller follows from the regular Jacobian [I].

**Section 3: correct [P].** Stage 11 gives no equation; the functional of the middle stage is B(u,.); its node is B(tu,v)/B(u,v). The count "9 equations [C]" for the join is now proved (Lemma 1). It uses that u, Ju, tu are independent modulo w, at both ends. The numbers 14 equations, 20 unknowns, 8 parameters agree with my system; the 14 linear equations are independent at both methods [I].
**Section 2:** 23 = 8+7+7+1 and the cases O,O / O,N / N,N agree with the bounds in LOWER, Lemma E [Q].
**Section 5:** the list of omitted equations and nonzero numbers is right. Also needed: the independence of u, Ju, tu, w, and all differences between left and right nodes.

**Small inaccuracies.** None changes a result.
- **E1.** Table in Section 1, `second`: "smallest distance of two nodes that were kept apart 2.4e-3" is c_10-c_16. The smallest distance of all nodes is 6.6e-4 (c_2, c_20). It also has to be nonzero; a_33 or a_44 could be changed to enlarge it.
- **E2.** The same table, `first`: "one at 1.36" is incomplete. c_18 = -0.038 is also outside [0,1].
- **E3.** "a_33, a_44 (0.1 and 0.15 in the files)": the stored a_33, a_44 differ from 1/10, 3/20 by 2.2e-79 and 8.6e-79. I fix the exact fractions. This explains the distance 3e-75 for A (largest in columns 1 to 4), while b, which does not depend on a_33, a_44, agrees to 4e-111.
- **E4.** The title line and Section 5 ("no existence certificate", "Existence: not proved") can be updated.

**`lin15_s23.txt` [N]:** orders 1 to 12 hold, 210 of 12486 trees of order 13 fail: confirmed with `alltrees.py` (1380 of 32973 at order 14). All 8192 caterpillars of orders 1 to 14 hold; order 15 was not tested for this file.
**Not checked:** the searches (Section 6), the other three zeros, "all 235,381 trees of order 16 violated" beyond 1000 trees, "all 32768 words of length 15 fail", the Julia programs beyond reading a part of `core.jl`, and the statement on D. K. Zhang's 24 stages.

## 10. Files and commands (one core, under 1 minute each, on the laptop)

    python3 selftest.py
    python3 certify.py ../../dirk/order15/methods/s23_p15_second.txt NEWFILE                   (the same with first)
    python3 certify.py ../../dirk/order15/methods/s23_p15_second.txt control NAME              (shift moment const sixE node k3 E H diag)
    python3 structure.py cert_s23_p15_second.txt

`ball.py`: ball arithmetic, linear solver, Krawczyk's test. `halves.py`: Sections 2 to 5. `alltrees.py`: all rooted trees on an enclosure. `cert_*.txt`: decimals within 1e-109 of the exact methods. `supervisor_alltrees_dirk.*`: the supervisor's numerical test. `tmp/`: scratch, not to be committed.
