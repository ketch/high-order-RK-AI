# Proof of existence: DIRK, order 16 with 26 stages, all rooted trees; check of `dirk/order16b/NOTES.md`

Date: 2026-12-08. One independent checker, who is also the author of this existence proof; nobody else has checked the proof yet. Not peer reviewed, not formalized.
Labels: [P] proved here by hand; [X] exact computation; [I] certified with interval arithmetic (own code); [N] numerical; [Q] quoted.
No code of `dirk/order16b/` or of earlier checks is used. The stored tableaux give starting values and the rational numbers that are kept fixed. NOTES = `author_NOTES_copy.md` (final version of the author's file). The plan (halves, Lemmas A and B) is that of `../dirk_order15/CHECK.md`; the proofs are repeated here.

## 0. Result

**Theorem 1 [P]+[I].** *There is a DIRK method (A real and lower triangular, c = A1) with 26 stages and classical order 16: all 376,464 order conditions of orders 1 to 16 hold exactly. Its coefficients are real algebraic numbers. There is one whose coefficients all differ by less than 2e-104 from `methods/s26_p16_small.txt`, and one within 6e-103 of `methods/s26_p16_first.txt`. Neither has order 17.*

With the lower bound 25 (`dirk/lower/NOTES.md`, Theorem 11 [Q], not rechecked) the minimum for order 16 over the reals is 25 or 26.

The proof has two regular square systems (18 equations, then 8) whose real zeros are enclosed with Krawczyk's test, and a proof by hand that the zeros give all order conditions. No enclosure that contains 0 is used as an equality. **My live system differs from the author's** (NOTES, 7.1): the middle stage belongs to the left half, and the join is expressed through the left polynomials.

## 1. Notation

Stages 1..14 are the *left half* L, stages 26, 25, .., 15 are stages 1..12 of the *right half* R, which is written in the variable s = 1-t (transposed matrix, reversed order, nodes h = 1-c). Primes denote numbers of R.
P_j: polynomials of degree <= j. tP_{j-1}: those with f(0) = 0 (dimension j). J: integral from 0. <f>: integral over [0,1]. B(f,g) = int f(t)g(1-t)dt. Then
 (1) B(Jf,g) = B(f,Jg), B(f,sg) = B(f,g)-B(tf,g), tJ = Jt+J^2.
Words in X, Y act on columns as A, C = diag(c) and on polynomials as J, t. W_j: linear combinations of words of length <= j; w^ = polynomial of w applied to 1; u~ = polynomial of u acting as a row, so <u~v^> = <(uv)^>.
For a half (A,C), A1 = c: phi(w) = w(A,C)1 and F_j = {phi(w) : w in W_j, w^ = 0} ("defects"). A row r *has order j and functional nu* if r phi(w) = nu(w^) for all w in W_j. Then r annihilates F_j. Stage 1 is explicit with node 0; r_1 = e_1 has every order and the functional f(0). All other functionals have nu(1) = 0.
U(j): common kernel in P_j of the functionals of all rows of order >= j present so far; it lies in tP_{j-1}. If w is in W_j and phi(w) = 0, then w^ is in U(j).
k_s, x_s: diagonal entry and node of stage s. delta_x: f -> f(x). K: the polynomial of degree 8 in tP_7 with B(K,g) = 0 for all g in sP_6 [X].
Z = {2,..,8}, W = {1,9,..,14}; K^Z: columns supported on Z.

## 2. Two lemmas

**Lemma A (one more stage) [P].** *Let nu be a functional on P_j with nu(1) = 0 that vanishes on (J-k)U(j-1)+(t-x)U(j-1). Then there are combinations g, m' of the old rows of order >= j-1 whose functionals on P_{j-1} are nu((J-k)f) and -nu((t-x)f). Let x differ from the old nodes, m = m'(C-x)^{-1}, z = m1 != 0. The new stage with the row k e_s+(g+m(A-k))/z of A has node x, and r_s = (-m,z) has order j and functional nu.*
*Proof.* g, m' exist because the functionals vanish on the common kernel U(j-1). By definition r_sA = k r_s+g and, with c_s = x, r_sC = x r_s-m'. Also r_s1 = 0 = nu(1). If r_s phi(v) = nu(v^) and |v| <= j-1, then r_sA phi(v) = k nu(v^)+nu((J-k)v^) = nu(Jv^) and r_sC phi(v) = nu(tv^). Row sum: z(A_s1) = r_sA1+mA1 = nu(t)+mc and r_sC1 = nu(t) = -mc+zx, so A_s1 = x. QED

**Lemma B (join) [P].** *Let L, R be halves such that c_i != 1-h_j for all i, j, and phi_L(W_14), phi_R(W_14) are the whole column spaces. Suppose B(f,g) = 0 for f in U_L(j), g in U_R(l), j+l <= 15. Then there are A21, eta2, b1 such that, with A2, C2 = the reflection of R, A = [[A1,0],[A21,A2]], C = diag(C1,C2), eta = (1,eta2), b = (b1,1..1), we have A eta = C eta and b w eta = <w^> for all |w| <= 15.*
*Proof.* Let psi(u) = (1..1)u(A2,C2), beta(u,v) = <u~v^> for |u|+|v| <= 15.
1. Two flags have a common adapted basis: take a basis of the words adapted to the lengths and to ker phi, and one adapted to the lengths and to ker psi. beta = 0 on ker psi x ker phi by hypothesis. Let beta2 be beta on the pairs of basis vectors with phi(v) = 0 and 0 on the others, beta1 = beta-beta2. Then beta1(u,v) = 0 if phi(v) = 0, and beta2(u,v) = 0 if psi(u) = 0.
2. For a letter Q and |u|+|v| <= 14 let D_Q(u,v) = beta2(u,Qv)-beta2(uQ,v) = beta1(uQ,v)-beta1(u,Qv). The first form is 0 if psi(u) = 0, the second if phi(v) = 0. The images of the other basis vectors are independent, so D_Q(u,v) = psi(u)R_Q phi(v) for a matrix R_Q (entries for pairs of total length > 14 are chosen as 0).
3. Define b1, z2 by b1phi(w) = beta1(1,w), psi(w)z2 = beta2(w,1), |w| <= 15. For the block matrices with lower left blocks R_X, R_Y, b = (b1,1..1), eta = (1,z2): b w eta = beta1(1,w)+beta2(w,1)+sum over w = uQv of D_Q(u,v); the sum telescopes to beta2(1,w)-beta2(w,1). So b w eta = beta(1,w) = <w^>.
4. Let e = R_X1+A2z2-R_Y1-C2z2. For |u| <= 14, psi(u)e = beta2(u,X-Y) = beta(u,X-Y)-beta1(u,X-Y) = 0, since (X-Y)^ = 0 and phi(X-Y) = A1 1-c = 0. The psi(u) span, so e = 0, i.e. A eta = C eta.
5. Without common nodes a conjugation by [[1,0],[M,1]] removes R_Y. It keeps A1, A2, the first part of eta and the last part of b. QED
Neither proof uses anything about the diagonal of A.

## 3. Stages 1 to 8 (both halves) and stages 9, 10 of R [P]

Orders of r_2, .., r_8: 2,3,4,5,5,6,6; r_9', r_10': 7,7.

**Stages 2..5**, parameters xi, th, k_3, k_4. Let e_j = t^j/j!, nu_5(e_j) = a_j, a_1 = 1, (j+1-th)a_{j+1} = xi a_j (j = 1..4); k_5 = 0, x_5 = xi; nu_4 = nu_5 J, nu_3 = nu_4(J-k_4), nu_2 = nu_3(J-k_3). Since te_j = (j+1)e_{j+1}: nu_5((t-xi)e_j) = th a_{j+1} = th nu_4(e_j), and nu_4((t-x_4)f) = (th-1)nu_3(f) with x_4 = xi+(th-1)k_4. x_3 and a factor q with nu_3((t-x_3)f) = q nu_2(f) on <t,t^2> solve a 2 x 2 system. k_2 = nu_2(t^2)/(2nu_2(t)), x_2 = 2k_2. So Lemma A applies to each stage.

| stage | the new nu must kill | result |
|---|---|---|
| 6, order 5 | (J-k_6)U(4)+(t-x_6)U(4), dim U(4) = 2 | 4 vectors in ker nu_5 (dimension 4): **equation E6** |
| 7, order 6, k_7 = 0 | JU(5)+(t-x_7)U(5), dim U(5) = 3 | 5 vectors (*) in dimension 6: no equation |
| 8, order 6 | (J-k_8)U(5)+(t-x_8)U(5), dim U(5) = 2 | 4 vectors in ker nu_7, dimension 6: no equation, nu_8 unique modulo nu_7 |
| 9', order 7, k = 0 | JU(6)+(s-h_9)U(6), dim U(6) = 4 | 7 vectors (*) in dimension 7: **equation E9** |
| 10', order 7 | (J-k_10)U(6)+(s-h_10)U(6), dim U(6) = 3 | 6 vectors in ker nu_9, dimension 7: **equation E10** |

The older functional nu (nu_5, nu_7, nu_9) kills these vectors: for f in its kernel and in the relevant U, nu(Jf) and nu(tf) are combinations of values of functionals that vanish at f.
(*) Let <u> be the one-dimensional U(j-2) just before a stage of order j. Then u, Ju, tu are in U(j-1), since every older r_s of order j-1 has nu_s((J-k_s)u) = nu_s((t-x_s)u) = 0 = nu_s(u). By (1), (t-x)Ju = J(tu+Ju-xu) is in JU(j-1). So (t-x)g may be left out for one basis vector g on which Ju has a nonzero coordinate [I].

**The end R with ten stages.** V6 = U_R(6) has dimension 2, V7 = U_R(7) has dimension 5, and V6+JV6+sV6 is in V7 (same argument as in (*)). So these six vectors satisfy a relation Jp+sr+q = 0, p, r, q in V6. One coefficient is set to 1, and the other five vectors are independent [I]. So **V7 = V6+JV6+sV6**. p, r are independent [I].

## 4. Live stages 9 to 14 of L [P]

The nodes c_9..c_13 are different and not 0.

**Residue identity.** For m nodes and a polynomial q of degree <= 2m-8, f in tP_6 and G = Jf (so G has a double zero at 0 and degree <= 8), the residues of q(s)G(s)/(s^2 prod(s-c_i)^2) at the c_i have the sum 0: the degree of the numerator is at most that of the denominator minus 2, and there is no pole at 0. So sum A_if(c_i)+B_i(Jf)(c_i) = 0.
- q = 1, nodes 9..12: A_i = 1/(c_i^2 prod_{j != i}(c_i-c_j)^2), B_i = -A_i(2/c_i+sum_{j != i}2/(c_i-c_j)).
- q = s-c_13, nodes 9..13, with d_i = c_i-c_13: A'_i = A_i/d_i, B'_i = B_i/d_i-A_i/d_i^2 (i <= 12), A'_13 = 0, B'_13 = 1/(c_13^2 prod_{i<=12} d_i^2).

**The vector t** = (t_9..t_13): t_9 = 1 and sum A_it_i = sum B_it_i = sum B_ic_it_i = 0 (regular 3 x 3 system for t_10, t_11, t_12 [I]); sum B'_it_i = 0 defines t_13. **Equation e1: sum_{i<=12} A_it_i/d_i = 0**, i.e. sum A't = 0.
*Then sum B'_ic_it_i = 0 follows:* sum_{i<=12} d_iB'_it_i = sum B_it_i-sum A_it_i/d_i = 0. So A, B, cB, A', B', cB' are all orthogonal to t.

| stage | order | functional | diagonal entry | conditions of Lemma A |
|---|---|---|---|---|
| 9 | 6 | delta_{c_9} | k_9 = (Ju)(c_9)/u(c_9), <u> = U(5), u(c_9) != 0 [I] | (t-c_9)f is killed by definition |
| 10 | 7 | delta_{c_10}-t_10 delta_{c_9} | k_10 | f in U(6), dimension 3: f(c_9) = 0, so (t-c_10)f is killed; **three equations** (Jf)(c_10)-t_10(Jf)(c_9) = k_10f(c_10) |
| 11 | 7 | delta_{c_11}-t_11 delta_{c_9} | k_11 | the same with U(6) of dimension 2: **two equations** |
| 12 | 8 | sum B_i delta_{c_i} | k_12 = -A_12/B_12 | below |
| 13 | 8 | sum B'_i delta_{c_i} | 0 | below |
| 14 | 8 | nu_14 | k_14 | below |

*Stage 12.* f in U(7) has f(c_i) = la t_i for i = 9, 10, 11. nu_12((t-c_12)f) = la sum_{i<=11}B_i(c_i-c_12)t_i = 0. nu_12(Jf) = -sum A_if(c_i) = la A_12t_12-A_12f(c_12), and k_12nu_12(f) = k_12B_12(f(c_12)-la t_12) is the same number. *Stage 13.* Now f(c_i) = la t_i for i <= 12 (B_12 != 0). nu_13((t-c_13)f) = la sum B'_id_it_i = 0, nu_13(Jf) = -la sum A't = 0.
After stage 13, U(7) = {f in tP_6 : f(c_i) = la t_i, i = 9..13} has dimension 3 (basis: tN, t^2N, N = prod(t-c_i), and an interpolation polynomial).
*Stage 14.* nu_14 (modulo nu_12, nu_13) must kill (J-k_14)U(7)+(t-x_14)U(7) and, in addition, K. All seven lie in the 6-dimensional space tP_7 cap ker(nu_12,nu_13) if the next two equations hold. Five of them are independent and determine nu_14 modulo nu_12, nu_13 [I]; the other two give **two equations**. Two more **equations: nu_12(K) = nu_13(K) = 0**.

**Rows.** In Lemma A the rows m' can be taken from r_1, r_9 (stages 10, 11), r_10, r_11 (12), r_10..r_12 (13), r_10..r_13 (14). So, up to multiples of e_1, r_9 = e_9, r_10 = e_10-t_10e_9, r_11 = e_11-t_11e_9, r_12 = sum B_ie_i, r_13 = sum B'_ie_i, and r_14 is supported on W. **All of r_9..r_14 vanish on Z.**

**After stage 14:** U_L(6) = 0: the functionals of r_9..r_13 span delta_{c_9}..delta_{c_13}, with common kernel <tN> in tP_5, and nu_14(tN) != 0 [I]. So U_L(j) = 0 for j <= 6. U_L(7) = <u_1,u_2> = U(7) cap ker nu_14 has dimension 2 [I]. U_L(8) = tP_7 cap ker(nu_12,nu_13,nu_14) has dimension 5. It contains u_i, Ju_i, tu_i (nu_12, nu_13 by the orthogonality to t; nu_14(Ju_i) = k_14nu_14(u_i) = 0, the same for t) and K. u_1, u_2, Ju_1, Ju_2, K are independent [I], so **U_L(8) = <u_i,Ju_i,K>** and
 (2) tu_i = sum_j a_ij u_j+sum_j b_ij Ju_j+ka_i K.
Let y_1 be a zero of the characteristic polynomial of the 2 x 2 matrix (a_ij) (**one equation**, unknown y_1), y_2 = a_11+a_22-y_1, y_1 != y_2, a_21 != 0 [I], and v_m = a_21u_1+(y_m-a_11)u_2. Then v_1, v_2 is a basis of <u_1,u_2> and tv_m = y_mv_m modulo <Ju_1,Ju_2,K>.

## 5. Join [P]

**Lemma 3.** *Suppose B(Ju_i,g) = 0 for g in V6 and B(J^2u_i,r) = 0, i = 1, 2 (**six equations**). Then Ju_1, Ju_2 are orthogonal to V7.*
*Proof.* For g in V6, Jg is in sP_6, so B(K,Jg) = 0. By (1) and (2)
 B(tJu_i,g) = B(tu_i,Jg)+B(J^2u_i,g) = sum_j a_ij B(Ju_j,g)+sum_j b_ij B(J^2u_j,g)+B(J^2u_i,g). (3)
For g = r everything on the right is 0, so B(Ju_i,sr) = B(Ju_i,r)-B(tJu_i,r) = 0. Now Jp = -sr-q gives B(J^2u_i,p) = B(Ju_i,Jp) = -B(Ju_i,sr)-B(Ju_i,q) = 0. V6 = <p,r>, so B(J^2u_i,g) = B(Ju_i,Jg) = 0 for all g in V6. By (3) also B(Ju_i,sg) = 0. V7 = V6+JV6+sV6. QED

**Stages 11', 12' of R**: order 8, explicit, nodes 1-y_m, functionals nu'(g) = B(v_m,g). Lemma A: for g in V7, nu'(Jg) = B(Jv_m,g) = 0 and nu'((s-1+y_m)g) = B((y_m-t)v_m,g) is a combination of B(Ju_j,g) and B(K,g), so 0. (For 12' the space U(7) is smaller.)

**Orthogonality.** U_R(6) = 0, because the functionals of r_1', r_7'..r_12' are independent on P_6 [I]. So U_R(l) = 0 for l <= 6, U_L(j) = 0 for j <= 6, and only (j,l) = (7,7), (7,8), (8,7) remain. U_R(8) is killed by nu_11', nu_12', so it is orthogonal to <u_1,u_2> = U_L(7). U_R(7) is in V7 and in U_R(8), so it is orthogonal to u_i, Ju_i and K, i.e. to U_L(8).

**Defects of the halves.** F_6(L) is in K^Z and killed by r_7, r_8; dim F_6(L) >= 5 (minor [I]), so F_6(L) = {x in K^Z : r_7x = r_8x = 0}. Continue t by t_1 = 0, t = 0 on Z, r_14t = 0. r_1, r_10..r_14 have the common kernel K^Z+<t> (dimension 8), and dim F_7(L) >= 8 (minor [I]), so **F_7(L) = K^Z+<t>**. F_8(L) is in G = ker(r_1,r_12,r_13,r_14) (dimension 10), and G = K^Z+<t,ct,y>, where y = 0 on Z, (y_9,y_10,y_11) = (0,0,1): ct is in G by Section 4 and r_14C = x_14r_14-m', m't = 0; t, ct, y are independent since t_10 != 0 [I]. All r_s have order >= 2 and are independent, so F_2(L) = 0.
**Span.** A row that annihilates phi_L(W_7) annihilates F_7(L), so it is a combination of r_1, r_10..r_14 with functional 0 on P_7. These six functionals are independent there (dim U_L(7) = 2), so the row is 0. In the same way for R with W_6: dim F_6(R) >= 5 (minor [I]), so F_6(R) is the kernel of the seven rows r_1', r_7'..r_12'. So phi_L(W_7) and phi_R(W_6) are the whole spaces, and Lemma B applies.

## 6. The joined tableau [P]

For each stage i of R choose u_i in W_6 with bu_i = (rho_i,e_i). Its row polynomial is f_i(1-t), f_i = sum_k (R_k)_i g_k, where R_1..R_7 are the rows r_1', r_7'..r_12' and g_k in P_6 is the basis dual to their functionals. y_i = 1-h_i.
1. For |v| <= 8: rho_i(C1-y_i)phi(v) = bu_i(Y-y_i)v eta = <f_i(1-t)(t-y_i)v^> (length <= 15). So rho_i(C1-y_i) annihilates F_7(L), which contains K^Z: **rho_i = 0 on Z**. The seven values on W follow from v = 1, Y, .., Y^6, since the nodes of W are different.
2. eta_i = <f_i(1-t)>-rho_i1. The row b-sum_i bu_i = (b1-sum rho_i,0) annihilates F_7(L) too, so **b = 0 on Z**; on W it follows from its moments.
3. If w is in W_9 and w^ = 0, then bu_iw eta = 0. So the right part of x = w eta is -rho_ix_left. (A21)_i = -rho_iA1 on Z in the same way, and on W it follows from moments. So the tableau of Lemma B is determined by the zeros of the two systems; `certify.py` encloses it.

*Defects of the whole method*, F_j = {w eta : w in W_j, w^ = 0}; t, y are continued by -rho_i t, -rho_i y. By 1 and 3:
 **F_2 = 0, F_j is in K^Z for j <= 6, F_6 = {x in K^Z : r_7x = r_8x = 0}, F_7 = K^Z+<t>, F_8 is in K^Z+<t,ct,y>.**
F_3 is in the kernel of r_1, r_3, .., r_14, which is spanned by one vector m; it is supported on Z, since r_9..r_14 vanish on Z.
*bA = b(1-C).* The right part of b(A-1+C) is 0 (row sums of R). Its left part r satisfies r phi(v) = <(X-1+Y)~v^> = 0 for |v| <= 14, so r = 0.
*Scaling.* All eta_i != 0 [I]. With D = diag(eta), D^{-1}AD is lower triangular with the same diagonal, D^{-1}AD1 = c, and the weights are bD. Products of columns are taken after the scaling; sum b x x' is sum_W b_jx_jx'_j+sum_i x_ix'_i/eta_i in the old coordinates.

## 7. All trees [P]

**(M)** r_7(m^2) = r_8(m^2) = 0 (**two equations**). **(T)** sum b t^2 = sum b c t^2 = sum b t y = 0 (**three equations**).

**Lemma 4 (Lemma 1 of NOTES).** *Under (M) and (T) all conditions of orders 1 to 16 hold.*
*Proof.* Let H_k = F_k for k <= 13, H_14 = F_14+<t^2>, H_15 = F_15+<t^2,ct^2,ty,At^2>. Then AH_{k-1} and cH_{k-1} are in H_k for k <= 15. b annihilates H_k: bF_k = 0 for k <= 15 by Lemma B, (T), and bAt^2 = b(1-c)t^2 = 0.
*Claim:* the product of the stage vectors of a forest with k <= 15 vertices is kappa c^k+d with d in H_k and the number kappa of the exact solution. Then b(kappa c^k+d) = kappa/(k+1) is the order condition of the tree with this forest at its root. Induction over k:
- *One tree:* A(kappa c^{k-1}+d) = kappa c^k/k+d', d' in F_k+AH_{k-1}.
- *Two forests with i >= j >= 1 vertices, i+j = k:* the defect is kappa c^id_j+kappa'c^jd_i+d_id_j. d_1 = d_2 = 0 (A1 = c, F_2 = 0).
 j = 1: cH_i is in H_{i+1}. j = 2: i <= 13, c^2F_i is in F_k.
 j >= 3: i <= 12, so d_i is in F_i, d_j in F_j, and the linear terms are in F_k. If 3 <= j <= 6, d_j is in K^Z, so d_id_j is in K^Z, which is in F_7; this suffices for k >= 7. k = 6 means i = j = 3: a multiple of m^2, in K^Z and killed by r_7, r_8, so in F_6.
 j = 7: i = 7 or 8. Columns in K^Z times t or y are 0. (7,7): K^Z+<t^2>, in H_14. (8,7): K^Z+<t^2,ct^2,ty>, in H_15. QED
A stage vector of a tree is computed from the leaves by multiplications with A and componentwise products, so diagonal entries need no extra argument. That the conditions b Phi = 1/gamma characterize the order also for implicit methods is the standard theorem [Q].

## 8. The certificate [I]

**Live system:** 20 numbers c_9..c_13, k_14, x_14, y_1; xi', th', k_3', k_4', k_6', h_6, h_7, k_8', h_8, h_9, k_10', h_10. 18 equations: e1, nu_12(K), nu_13(K), two for stage 14, the characteristic polynomial; E6', E9', E10'; six of Lemma 3; (T). Two numbers are fixed.
**Stages 2 to 8 of L:** 11 numbers xi, th, k_3, k_4, k_6, x_6, x_7, k_8, x_8, k_10, k_11; c_9, c_10, c_11, t_10, t_11 enter as the enclosures from the live system, so the test holds for their exact values. 8 equations: E6, three for stage 10, two for stage 11, (M). Three numbers are fixed. (For (M), m is computed from r_3..r_8.)
All functions are rational. Choices of coordinates are made once and kept. Gradients by forward differentiation, 1500 bits, every rounding error enclosed.

| | small | first |
|---|---|---|
| fixed (rational numbers given by the file) | th' = -0.9586.., k_10' = -0.2853..; th = -1.5937.., k_4 = 0.4084.., c_6 = 0.9239.. | th' = 2.1071.., k_3' = -0.3702..; k_3 = -0.1228.., k_4 = -0.1977.., c_8 = 0.9041.. |
| live system, box radius 1e-70: radius of the image, shift | 1.4e-103, 2.9e-441: passed | 5.9e-97, 3.9e-441: passed |
| again, box radius 1e-200: radius of the image | 1.4e-363: passed | 5.9e-357: passed |
| stages 2 to 8, box radius 1e-70 | 2.9e-124, 3.5e-447: passed | 3.7e-122, 5.0e-448: passed |
| again, box radius 1e-200 | 6.4e-358: passed | 1.8e-351: passed |
| smallest node difference | 2.9e-3 (c_19, c_24) | 4.2e-3 (c_7, c_23) |
| smallest eta | eta_26 = 1.2e-2 | eta_15 = 3.2e-3 |
| minors: F_6(L), F_7(L), F_6(R) | 7.9e-12, 1.0e-26, 3.4e-13 | 9.7e-14, 1.3e-23, 2.6e-10 |
| nu_14(tN); y_1-y_2; a_21; independence of p, r | 1.1e-2; 0.78; 0.93; 5.0e-2 | 2.9e-3; 0.63; 1.0; 1.9e-2 |
| u(c_9); t_10 | 3.6e-5; 1.1 | 1.5e-3; 0.51 |
| smallest z of Lemma A | 4.5e-5 (stage 12') | 3.5e-6 (stage 11') |
| radius of the coefficients, A, b | 7.9e-326, 4.5e-332 | 3.9e-316, 4.9e-322 |
| **distance from the stored decimals, A, b** | 1.2e-104, 7.5e-106 | 5.7e-103, 3.7e-105 |
| max abs a_ij, max abs b_i | 188, 2.05 | 312, 0.82 |

(Absolute values; lower bounds for numbers that must not vanish, rounded down, upper bounds otherwise.)

**Hypotheses and where they are certified.** (a) 377 numbers are listed as nonzero: all 325 differences of two nodes (91 in L, 66 in R, 168 between them); the 24 numbers z of Lemma A (13+11); 12 numbers eta_i; the 3 minors; and 13 others: B_12, B'_13, t_10, nu_14 on U(7), nu_14(tN), a_21, y_1-y_2, z of stage 14 (a second computation), u(c_9), the coordinate of Ju left out at stage 7 of L and at stages 7, 9 of R, the independence of p, r. (b) Every other statement "independent", "dimension" or "regular" in Sections 3 to 6 is the regularity of a matrix in a linear system that the program solves over the enclosures; elimination stops with an error if a pivot interval contains 0. These are: j+1-th, nu_2(t) and the 2 x 2 system for x_3; the functionals that define each U(j); the vectors that define each nu_s; the system for t; the five vectors u_i, Ju_i, K; the relation between p, r, q; the functionals of r_1', r_7'..r_12' on P_6; the Vandermonde matrix of W. (c) Real roots: y_1 is an unknown of a real system and y_2 = a_11+a_22-y_1, so both are real.

**Conclusion.** At the exact zeros the 18+8 equations hold, (a) to (c) give the hypotheses, and Sections 2 to 7 give all order conditions as equalities. *Algebraic* [P]: the live system has rational coefficients and a regular zero, so this zero is isolated and algebraic; the second system has algebraic coefficients, and the same argument applies. *Order 17 fails* [I]: Section 9. This proves Theorem 1.

**Family [P]+[I].** Both systems are regular, so the zeros are analytic functions of the 2+3 fixed numbers, and the conditions "not 0" are open. The fixed numbers are functions of the tableau (th = 1+(x_4-x_5)/k_4), so different values give different methods: there is a family with at least 5 parameters near each method, as the author counted.

## 9. Trees and negative controls

**Order 17 [I]** (`certify_small.log`, `certify_first.log`): of the trees of order 17 the first 1000 with at least two subtrees at the root were evaluated with the enclosures; for both methods all 1000 residuals exclude 0.
**Consistency, not part of the proof:** with the enclosures all 376,464 residuals gamma b Phi-1 of orders 1 to 16 contain 0, with bounds <= 1.1e-115 (small) and 1.0e-116 (first). The definition of "r_s has order j and functional nu_s" was tested on both halves with all words of length <= 8: 3114+2476 enclosures, all contain 0. So do the numbers that vanish by Lemma 3 and the relation (2).

| control with `small` (change 1e-40) | result |
|---|---|
| center shifted; int t^3(1-t)^4 dt changed; first equation (T) changed; second equation (M) changed (each after Newton's method) | image and box disjoint: no zero in the box |
| sum b t^2 = 1e-40, the other equations kept (own certificate) | 1176 trees of order 15 and 6696 of order 16 exclude 0 |
| sum b t y = 1e-40 (own certificate) | 5520 trees, all of order 16 |
| r_8(m^2) = 1e-40 (own certificate) | 6 trees of order 15, 6084 of order 16 |
| k_3' changed after the certificate (violates only (T)) | 1176 trees of order 15, 7872 of order 16 |
| k_3 changed after the certificate (violates only (M)) | 6 trees of order 15, 6084 of order 16 |
| c_10 changed after the certificate | 15 of 18 equations, 880+992 of the tests of the rows, and 374,936 trees (orders 10 to 16) exclude 0 |
| a_13,13 + 1e-40, a_13,12 - 1e-40 (row sum kept) | 376,448 trees, from order 3 on |

The counts for (T) fit Section 7: 1176 = 48*49/2 are the pairs of the 48 trees with 7 vertices (t^2), 5520 = 48*115 the pairs of a tree with 7 and one with 8 vertices (ty), 6696 = 5520+1176 (t^2 in these pairs, and At^2), 7872 = 5520+1176+1176 (also ct^2). The 6 trees of order 15 for (M): if m^2 is not in F_6, then Am^2 is only in F_8, and b y^2 enters with the square of the change; 6 = 3*4/2 are the pairs of the 3 trees with 7 vertices that contain m^2 in this way. I did not derive the number 6084.

*Tests of the programs* (`selftest.log`): 100,900 interval operations and derivatives against rational arithmetic; singular matrices are refused; Krawczyk's test accepts the zero of x^2-2, refuses a shifted equation and does not accept a double zero; `trees.py` agrees with a separate exact evaluation for all trees of orders 1 to 8 on three tableaux; the residue identities and sum_{i<=12} d_iB'_it_i = -e1 at 20 random sets of nodes.

## 10. NOTES, line by line

**What was wrong or incomplete.** I found no false statement among those used for the existence of the methods. Incomplete were:
- *Section 3, "Join"*, steps 1 to 4 [P, sketch]: my Sections 4 and 5 give a proof. Step 4 ("no further equation") is the point where eight equations reduce to six; this needs the relation Jp+sr+q = 0 of the right end with p, r independent, which NOTES does not mention there.
- *7.3 (supports in the joined tableau)* is a sketch. The steps are right; the proof is in my Section 6 (for the split 14+12 instead of 13+13). "F_2 = 0 at both ends; this gives bA = b(1-C)": F_2 = 0 is not what is needed, only the row sums of R and that the left columns span.
- *N2 to N4* were not evaluated by the author. For my system every condition is certified (Section 8).
- *Lemma 1* says "the structure above", which includes equality for F_8. Only the inclusion is needed (the author says so in 7.3). K^Z in F_7 and the exact description of F_6 are needed, so the two minors are essential.

**Checked by hand and correct:** Lemma 1 (my Lemma 4). The residue form of stages 12, 13 and "the third condition follows from e" (Section 3; I had derived this before the author's proof was added, with the same argument). Lemma 2 of 7.1 (two relations between the eight numbers D) and Lemma 3 of 7.1 (middle stage in the right part), read line by line; they are not used in my proof, and I did not certify the author's 17 x 17 system. 7.2 (left system): it is the one I use. The counts 19-17 = 2 and 11-8 = 3 agree with my 20-18 and 11-8.
**Confirmed [I]:** the sizes, smallest node distances and smallest weights of both methods, and the explicit stages 1, 5, 7, 13, 15, 16, 18, 20, 22, 26.
**Not checked:** the searches (Sections 3, 4), Section 5 (25 stages), Section 6, the outlook, the lower bound 25, D. K. Zhang's number 27, the Julia programs.

## 11. Files and commands

    python3 selftest.py                                                               (seconds)
    python3 certify.py ../../dirk/order16b/methods/s26_p16_small.txt                  (the proof; 5 s; the same with first)
    python3 certify.py ../../dirk/order16b/methods/s26_p16_small.txt control=NAME     (shift moment const_T const_M: refused)
    bash run_trees.sh CORE METHOD_DIR                                                 (all trees and the other controls; on the workstation)

`interval.py`: interval arithmetic, linear solver, Krawczyk's test. `stages.py`: Sections 3 to 7. `trees.py`: all rooted trees on an enclosure. `cert_s26_p16_*.txt`: decimals within 1e-119 of the exact methods. `certify_*.log`, `control_*.log`, `selftest.log`: output. `author_NOTES_copy.md`: the version of NOTES that was checked.
