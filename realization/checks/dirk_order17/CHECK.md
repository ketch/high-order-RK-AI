# Proof of existence: DIRK, order 17 with 29 stages, all rooted trees; check of `dirk/order17/NOTES.md`

Date: 2026-12-08. One independent checker, who is also the author of this existence proof. The supervisor then read the proof and the programs line by line and reran the certificate with the same result (2026-12-08). Not peer reviewed, not formalized.
Labels: [P] proved here by hand; [X] exact computation; [I] certified with interval arithmetic; [N] numerical; [Q] quoted.
No program of `dirk/order17/` is used. The stored tableau gives starting values and three rational numbers that are kept fixed. NOTES = `author_NOTES_copy.md` (the version that was checked). The plan and the stages 1 to 10 of each half are those of `../dirk_order16/CHECK.md` (a different checker); I went through those proofs line by line and repeat them here. Copied programs: `interval.py`, `trees.py` (unchanged) and about half of `stages.py`, `certify.py`, `selftest.py` from that folder.

## 0. Result

**Theorem 1 [P]+[I].** *There is a DIRK method (A real and lower triangular, c = A1) with 29 stages and classical order 17: all 1,011,311 order conditions of orders 1 to 17 hold exactly. Its coefficients are real algebraic numbers; those of A differ by less than 1.1e-103 and those of b by less than 3.4e-107 from `dirk/order17/methods/s29_p17_first.txt`. It does not have order 18.*

With the lower bound 28 (`dirk/lower/NOTES.md`, Theorem 11 [Q], not rechecked) the minimum for order 17 over the reals is 28 or 29.

The proof has two regular square systems (25 equations in 25 unknowns, then 8 in 8) whose real zeros are enclosed with Krawczyk's test, and a proof by hand that the zeros give all order conditions. No enclosure that contains 0 is used as an equality. **My live system is not the 22 x 22 system of NOTES, Section 6.** It is the explicit form that NOTES suggests there as an alternative. In it no linear equation is omitted, the equal nodes are built in, and the one omitted tree sum follows from a relation with explicit coefficients (Lemma 5).

## 1. Notation

Stages 1..14 are the *left half* L. Stages 29, 28, .., 15 are stages 1', .., 15' of the *right half* R (i' is stage 30-i), which is written in the variable s = 1-t (transposed matrix, reversed order, nodes h = 1-c).
P_j: polynomials of degree <= j. tP_{j-1}: those with f(0) = 0 (dimension j; sP_{j-1} in the variable s). J: integral from 0. <f>: integral over [0,1] if f is a polynomial; <f,g,..>: span. B(f,g) = int f(t)g(1-t)dt. Then
 (1) B(Jf,g) = B(f,Jg) for all f, g; B(f,sg) = B(f,g)-B(tf,g); tJ = Jt+J^2.
Words in X, Y act on columns as A, C = diag(c) and on polynomials as J, t. W_j: linear combinations of words of length <= j; w^ = polynomial of w applied to 1; u~ = polynomial of u acting as a row, so <u~v^> = <(uv)^>.
For a half (A,C), A1 = c: phi(w) = w(A,C)1 and F_j = {phi(w) : w in W_j, w^ = 0} ("defects"). A row r *has order j and functional nu* if r phi(w) = nu(w^) for all w in W_j. Then r annihilates F_j. Stage 1 is explicit with node 0; r_1 = e_1 has every order and the functional f(0). All other functionals have nu(1) = 0.
U(j): common kernel in P_j of the functionals of all rows of order >= j present so far (r_1 included); it lies in tP_{j-1}. If w is in W_j and phi(w) = 0, then w^ is in U(j).
k_s, x_s: diagonal entry and node of stage s (h_s in R). delta_x: f -> f(x).
Z = {2,..,8}, W = {1,9,..,14}; K^Z: columns supported on Z.

**Polynomials of the live stages.** p_4 = t prod_{i=9..12}(t-c_i), p_5 = (t-c_13)p_4, p_6 = (t-c_14)p_5, p_7 = (t-c_15)p_6, p_8 = (t-c_16)p_7 (degree of p_j: j+1). F = Jp_5 (degree 7), G = (t-a)F, where a is an unknown.
**f\*** = the polynomial of degree 9 with leading coefficient 1, f\*(0) = 0 and B(f\*,g) = 0 for all g in P_7 [X].

## 2. Two lemmas

**Lemma A (one more stage) [P].** *Let nu be a functional on P_j with nu(1) = 0 that vanishes on (J-k)U(j-1)+(t-x)U(j-1). Then there are combinations g, m' of the old rows of order >= j-1 whose functionals on P_{j-1} are nu((J-k)f) and -nu((t-x)f). Suppose that m'_l = 0 for every old stage l with node x. Let m_l = m'_l/(c_l-x) for the other stages, and m_l arbitrary if c_l = x. Suppose z = m1 != 0. The new stage with the row k e_s+(g+m(A-k))/z of A has node x, and r_s = (-m,z) has order j and functional nu.*
*Proof.* g, m' exist because the functionals vanish on the common kernel U(j-1). In all cases m' = m(C-x). So r_sA = -mA+zk e_s+g+m(A-k) = k r_s+g, and with c_s = x, r_sC = x r_s-m'. Also r_s1 = 0 = nu(1). If r_s phi(v) = nu(v^) and |v| <= j-1, then r_sA phi(v) = k nu(v^)+nu((J-k)v^) = nu(Jv^) and r_sC phi(v) = nu(tv^). Row sum: z(A_s1) = r_sA1+mA1 = nu(t)+mc, and nu(t) = -m'1 = r_sC1 = -mc+zx, so A_s1 = x. QED

**Lemma B (join) [P].** *Let L, R be halves such that c_i != 1-h_j for all i in L, j in R, and phi_L(W_15), phi_R(W_15) are the whole column spaces. Suppose B(f,g) = 0 for f in U_L(j), g in U_R(l), j+l <= 16. Then there are A21, eta2, b1 such that, with A2, C2 = the reflection of R, A = [[A1,0],[A21,A2]], C = diag(C1,C2), eta = (1,eta2), b = (b1,1..1), we have A eta = C eta and b w eta = <w^> for all |w| <= 16.*
*Proof.* Let psi(u) = (1..1)u(A2,C2), beta(u,v) = <u~v^> for |u|+|v| <= 16. If psi(u) = 0, u in W_l, then u~(t) = g(1-t) with g in U_R(l).
1. Two flags have a common adapted basis: take a basis of the words adapted to the lengths and to ker phi, and one adapted to the lengths and to ker psi. beta = 0 on ker psi x ker phi by hypothesis. Let beta2 be beta on the pairs of basis vectors with phi(v) = 0 and 0 on the others, beta1 = beta-beta2. Then beta1(u,v) = 0 if phi(v) = 0, and beta2(u,v) = 0 if psi(u) = 0.
2. For a letter Q and |u|+|v| <= 15 let D_Q(u,v) = beta2(u,Qv)-beta2(uQ,v) = beta1(uQ,v)-beta1(u,Qv). The first form is 0 if psi(u) = 0, the second if phi(v) = 0. The images of the other basis vectors are independent, so D_Q(u,v) = psi(u)R_Q phi(v) for a matrix R_Q (entries for pairs of total length > 15 are chosen as 0).
3. Define b1, z2 by b1phi(w) = beta1(1,w), psi(w)z2 = beta2(w,1), |w| <= 16. For the block matrices with lower left blocks R_X, R_Y, b = (b1,1..1), eta = (1,z2): b w eta = beta1(1,w)+beta2(w,1)+sum over w = uQv of D_Q(u,v); the sum telescopes to beta2(1,w)-beta2(w,1). So b w eta = beta(1,w) = <w^>.
4. Let e = R_X1+A2z2-R_Y1-C2z2. For |u| <= 15, psi(u)e = beta2(u,X-Y) = beta(u,X-Y)-beta1(u,X-Y) = 0, since (X-Y)^ = 0 and phi(X-Y) = A1 1-c = 0. The psi(u) span, so e = 0, i.e. A eta = C eta.
5. Without common nodes of L and R a conjugation by [[1,0],[M,1]] removes R_Y. It keeps A1, A2, the first part of eta and the last part of b. QED
Equal nodes inside one half do no harm in Lemma B.

## 3. Stages 1 to 8 (both halves) and stages 9', 10' [P]

Orders of r_2, .., r_8: 2,3,4,5,5,6,6; r_9', r_10': 7,7.

**Stages 2..5**, parameters xi, th, k_3, k_4. Let e_j = t^j/j!, nu_5(e_j) = a_j, a_1 = 1, (j+1-th)a_{j+1} = xi a_j (j = 1..4); k_5 = 0, x_5 = xi; nu_4 = nu_5 J, nu_3 = nu_4(J-k_4), nu_2 = nu_3(J-k_3). Since te_j = (j+1)e_{j+1}: nu_5((t-xi)e_j) = th a_{j+1} = th nu_4(e_j), and nu_4((t-x_4)f) = (th-1)nu_3(f) with x_4 = xi+(th-1)k_4. x_3 and a factor q with nu_3((t-x_3)f) = q nu_2(f) on <t,t^2> solve a 2 x 2 system. k_2 = nu_2(t^2)/(2nu_2(t)), x_2 = 2k_2. So Lemma A applies to each stage.

| stage | the new nu must kill | result |
|---|---|---|
| 6, order 5 | (J-k_6)U(4)+(t-x_6)U(4), dim U(4) = 2 | 4 vectors in ker nu_5 (dimension 4): **equation E6** |
| 7, order 6, k_7 = 0 | JU(5)+(t-x_7)U(5), dim U(5) = 3 | 5 vectors (*) in dimension 6: no equation |
| 8, order 6 | (J-k_8)U(5)+(t-x_8)U(5), dim U(5) = 2 | 4 vectors in ker nu_7 (dimension 5): no equation, nu_8 unique modulo nu_7 |
| 9', order 7, k = 0 | JU(6)+(s-h_9)U(6), dim U(6) = 4 | 7 vectors (*) in dimension 7: **equation E9** |
| 10', order 7 | (J-k_10)U(6)+(s-h_10)U(6), dim U(6) = 3 | 6 vectors in ker nu_9 (dimension 6): **equation E10** |

The older functional nu (nu_5, nu_7, nu_9) kills these vectors: for f in its kernel and in the relevant U, nu(Jf) and nu(tf) are combinations of values of functionals that vanish at f.
(*) Let <u> be the one-dimensional U(j-2) just before a stage of order j. Then u, Ju, tu are in U(j-1), since every older r_s of order >= j-1 has nu_s((J-k_s)u) = nu_s((t-x_s)u) = 0 = nu_s(u). By (1), (t-x)Ju = J(tu+Ju-xu) is in JU(j-1). So (t-x)g may be left out for one basis vector g on which Ju has a nonzero coordinate [I].

**The end R with ten stages.** V6 = U_R(6) has dimension 2, V7 = U_R(7) = sP_6 cap ker(nu_9',nu_10') has dimension 5, and V6+JV6+sV6 is in V7 (as in (*)). So these six vectors satisfy a relation Jp+sr+q = 0, p, r, q in V6. One coefficient is set to 1, and the other five vectors are independent [I]. So **V7 = V6+JV6+sV6**. p, r are independent [I].

## 4. Live stages 9 to 14 of L [P]

The nodes c_9..c_14 are different and not 0. t_i = F(c_i), y_i = (JF)(c_i), t_9 != 0 [I].
**Residue identity.** For f in tP_6, Jf has a double zero at 0 and degree <= 8, so the residues of (Jf)(s)/(s^2 prod_{i=9..12}(s-c_i)^2) at c_9..c_12 have the sum 0 (the denominator has degree 10, there is no pole at 0): sum_{i=9..12} A_if(c_i)+B_i(Jf)(c_i) = 0 with A_i = 1/(c_i^2 prod_{j != i}(c_i-c_j)^2), B_i = -A_i(2/c_i+sum_{j != i}2/(c_i-c_j)).
Use f = p_5, tp_5, F (all in tP_6). p_5 and tp_5 vanish at the nodes, Jp_5 = F, J(tp_5) = tF-JF:
 (2) sum B_it_i = 0, sum B_ic_it_i = sum B_iy_i = -sum A_it_i.
**Equation e: sum_{i=9..12} A_it_i = 0.** So A is orthogonal to t, and B is orthogonal to t, ct, y.
**The row r_13:** (b_9,..,b_13) with b_12 = 0, b_13 = 1, orthogonal to t, ct, y on the stages 9..13; the 3 x 3 matrix of t, ct, y on the stages 9, 10, 11 is regular [I].

| stage | order | functional | diagonal entry | conditions of Lemma A |
|---|---|---|---|---|
| 9 | 6 | delta_{c_9} | k_9 = (Ju)(c_9)/u(c_9), <u> = U(5), u(c_9) != 0 [I] | (t-c_9)f is killed by definition |
| 10 | 7 | delta_{c_10}-(t_10/t_9)delta_{c_9} | k_10 | f in U(6), dimension 3: f(c_9) = 0, so (t-c_10)f is killed; **three equations** (Jf)(c_10)-(t_10/t_9)(Jf)(c_9) = k_10f(c_10) |
| 11 | 7 | delta_{c_11}-(t_11/t_9)delta_{c_9} | k_11 | the same with U(6) of dimension 2: **two equations** |
| 12 | 8 | sum B_i delta_{c_i} | k_12 = -A_12/B_12, B_12 != 0 [I] | below |
| 13 | 8 | sum b_i delta_{c_i} | k_13 = nu_13(Jp_4)/p_4(c_13) | below |
| 14 | 8 | nu_14 | 0 | below |

(The functionals are understood with the multiple of f(0) that makes nu(1) = 0.)
*Stage 12.* f in U(7) has f(c_i) = la t_i for i = 9, 10, 11. nu_12((t-c_12)f) = la sum_{i<=11}B_i(c_i-c_12)t_i = 0. nu_12(Jf) = -sum A_if(c_i) = la A_12t_12-A_12f(c_12), and k_12nu_12(f) = k_12B_12(f(c_12)-la t_12) is the same number.
*Stage 13.* Now U(7) = {f in tP_6 : f(c_i) = la t_i, i = 9..12} has dimension 4 and the basis p_5, tp_5, F, p_4 (p_4(c_13) != 0). nu_13((t-c_13)f) = la sum_{i<=12}b_i(c_i-c_13)t_i = 0. nu_13 vanishes at p_5, tp_5, F, and at Jp_5 = F, J(tp_5) = tF-JF, JF. At p_4 the condition nu_13(Jp_4) = k_13nu_13(p_4) defines k_13.
*Stage 14.* After stage 13, U(7) = {f : f(c_i) = la t_i, i = 9..13} = <p_5,tp_5,F>. With k = 0, x = c_14, the space JU(7)+(t-c_14)U(7) is **<F,tF,JF,p_6,tp_6>**. These five are independent [I] and lie in tP_7 cap ker(nu_12,nu_13) (dimension 6). So nu_14 exists, is unique modulo nu_12, nu_13 and up to a factor, and c_14 is free.

**Rows.** In Lemma A the rows m' can be taken from r_1, r_9 (stages 10, 11), r_10, r_11 (12), r_10..r_12 (13), r_10..r_13 (14). So, up to multiples of e_1, r_9 = e_9, r_10 = e_10-(t_10/t_9)e_9, r_11 = e_11-(t_11/t_9)e_9, r_12 = sum B_ie_i, r_13 = sum b_ie_i, and r_14 is supported on W. **All of r_9..r_14 vanish on Z.**

**After stage 14.** The functionals of r_9..r_13 span delta_{c_9}..delta_{c_13} with the common kernel <p_5> in tP_5, and nu_14(p_5) != 0 [I]. So **U_L(j) = 0 for j <= 6. U_L(7) = <F,p_6>** (= <p_5,tp_5,F> cap ker nu_14). **U_L(8) = <F,tF,JF,p_6,tp_6>** (dimension 8-3 = 5).

## 5. Stages 11' to 15' of R [P]

Unknowns a, a', be, ga. Let
 (3) R = (t-a')G-be JG-ga J^2F (degree 9). **Seven equations: B(R,s^j) = 0, j = 1..7**, i.e. R is orthogonal to sP_6.
From (1), tJF = J(tF)+J^2F and tF = G+aF:
 (4) (t-a)JF = JG+J^2F.

**Lemma 3.** *Suppose B(JG,g) = B(J^2F,g) = 0 for g in V6 and B(J^2G,r) = B(J^3F,r) = 0 (**six equations**). Then V7 is orthogonal to JG and J^2F, hence also to (t-a')G and (t-a)JF.*
*Proof.* Let g be in V6. Then Jg is in sP_6, so B(JR,g) = B(R,Jg) = 0. By (1), (3), (4)
 tJG = J(tG)+J^2G = a'JG+(be+1)J^2G+ga J^3F+JR,  tJ^2F = J(tJF)+J^3F = aJ^2F+J^2G+2J^3F.
So B(tJG,g) and B(tJ^2F,g) are combinations of B(JG,g), B(J^2F,g), B(J^2G,g), B(J^3F,g). For g = r these are all 0. So B(Q,sr) = B(Q,r)-B(tQ,r) = 0 for Q = JG, J^2F, and B(JQ,p) = B(Q,Jp) = -B(Q,sr)-B(Q,q) = 0. Since V6 = <p,r>, B(Q,Jg) = B(JQ,g) = 0 for all g in V6, and then also B(Q,sg) = 0. V7 = V6+JV6+sV6. The last statement is (3) and (4). QED

The five functionals B(Q,.), Q = JG, J^2F, G, JF, F, are independent on sP_6 [I]. So V7, of dimension 5, is the common kernel of the first two. Let **V2** = the common kernel of all five in sP_6 (dimension 2). **Two equations: p_8 is orthogonal to V2.**

| stage | order | functional | node (k = 0) |
|---|---|---|---|
| 11' = 19 | 8 | B(G,.) | 1-a' |
| 12' = 18 | 8 | B(JF,.) | 1-a |
| 13' = 17 | 9 | B(F,.) | 1-a |
| 14' = 16 | 8 | B(p_7,.) | 1-c_16 |
| 15' = 15 | 9 | B(p_6,.) | 1-c_15 |

By (1), for a functional nu = B(f,.), k = 0 and the node 1-x: nu(Jg) = B(Jf,g) and nu((s-1+x)g) = -B((t-x)f,g). Lemma A requires that both vanish for g in U_R(j-1).
- *11'*: g in V7: B(JG,g) = B((t-a')G,g) = 0 by Lemma 3.
- *12'*: g in V7, B(G,g) = 0: B(J^2F,g) = B((t-a)JF,g) = 0 by Lemma 3.
- *13'*: g in U_R(8), the kernel of the functionals of 11', 12' in sP_7: B(JF,g) = 0 and B((t-a)F,g) = B(G,g) = 0. **Equal nodes:** m' has the functional B(G,.), which is that of r_11'. So m' = r_11'-nu_13'(s)r_1' (the second term gives the right value at 1). This row is exactly 0 at stage 12', so Lemma A applies with an arbitrary number **mix** = m_12'.
- *14'*: g in U_R(7) = V2: B(p_8,g) = 0 by the two equations. Jp_7 is a combination of Jp_5 = F, J(tp_5) = tF-JF, J(t^2p_5) = t^2F-2tJF+2J^2F. tF = G+aF and, by (4), tJF are orthogonal to V2; so is tG, hence t^2F = tG+atF, by (3). So B(Jp_7,g) = 0.
- *15'*: g in U_R(8), so g is orthogonal to G, JF, F, p_7: Jp_6 = J(tp_5)-c_14Jp_5 = G+(a-c_14)F-JF, so B(Jp_6,g) = 0; B((t-c_15)p_6,g) = B(p_7,g) = 0.

**Orthogonality.** The functionals of 9', .., 15' are independent on sP_6 [I]. So U_R(7) = 0 and U_R(l) = 0 for l <= 7. U_L(j) = 0 for j <= 6. In Lemma B only (j,l) = (7,8), (7,9), (8,8) remain. U_R(8) is orthogonal to G, JF, F, p_7, p_6, which span the same space as F, tF, JF, p_6, tp_6, i.e. U_L(8), which contains U_L(7). U_R(9) is orthogonal to F, p_6 (rows 13', 15' of order 9), which span U_L(7). **So the hypothesis of Lemma B holds, and no linear equation has been omitted.**

**Defects of the halves.** The rows r_s of a half are independent (triangular, z != 0). All have order >= 2, so F_2(L) = 0, F_2(R) = 0.
F_6(L) is killed by r_1, r_9..r_14, which are independent and supported on W, and by r_7, r_8; so it is in K^Z. dim F_6(L) >= 5 (minor [I]), so F_6(L) = {x in K^Z : r_7x = r_8x = 0}.
Continue t, y by t_i = F(c_i), y_i = (JF)(c_i) on W and 0 on Z. A row r of order 8 that vanishes on Z gives r(f(c_i))_W = nu(f) for f in P_8. nu_12, nu_13, nu_14 vanish at F, tF, JF. So t is killed by r_1, r_10..r_14, whose kernel has dimension 8: it is K^Z+<t>. dim F_7(L) >= 8 (minor [I]), so **F_7(L) = K^Z+<t>**. F_8(L) is in ker(r_1,r_12,r_13,r_14), of dimension 10, which is **K^Z+<t,ct,y>** (t, ct, y are independent).
**Span.** A row that annihilates phi_L(W_7) annihilates F_7(L), so it is a combination of r_1, r_10..r_14 with functional 0 on P_7. These six functionals are independent there (dim U_L(7) = 2), so the row is 0. For R: F_7(R) is in the kernel of the eight rows r_1', r_9'..r_15', and dim F_7(R) >= 7 (minor [I]), so it is this kernel; the eight functionals are independent on P_7 [I]. So phi_L(W_7) and phi_R(W_7) are the whole spaces, and **Lemma B applies.**

## 6. The joined tableau [P]

For each stage i of R choose u_i in W_7 with bu_i = (rho_i,e_i). Its row polynomial is f_i(1-t), f_i = sum_k (R_k)_i g_k, where R_1..R_8 are the rows r_1', r_9'..r_15' and g_k in P_7 is the basis dual to their functionals. y_i = 1-h_i.
1. For |v| <= 8: rho_i(C1-y_i)phi(v) = bu_i(Y-y_i)v eta = <f_i(1-t)(t-y_i)v^> (length <= 16). So rho_i(C1-y_i) annihilates F_8(L), which contains K^Z: **rho_i = 0 on Z**. The seven values on W follow from v = 1, Y, .., Y^6, since the nodes of W are different.
2. eta_i = <f_i(1-t)>-rho_i1. The row b-sum_i bu_i = (b1-sum rho_i,0) annihilates F_7(L) too, so **b = 0 on Z**; on W it follows from its moments.
3. If w is in W_9 and w^ = 0, then bu_iw eta = 0 (length <= 16). So **the right part of x = w eta is -rho_ix_left**. For v in W_8 with v^ = 0 and phi(v) in K^Z the right part of v eta is 0, so 0 = bu_iXv eta gives (A21)_i = -rho_iA1 on Z; on W it follows from moments. So the tableau of Lemma B is determined by the zeros of the two systems; `certify.py` encloses it.

*Defects of the whole method*, F_j = {w eta : w in W_j, w^ = 0}; t, y are continued by -rho_i t, -rho_i y. By 1 and 3:
 **F_2 = 0, F_j is in K^Z for j <= 6, F_6 = {x in K^Z : r_7x = r_8x = 0}, F_7 = K^Z+<t>, F_8 is in K^Z+<t,ct,y>.**
F_3 is in the kernel of r_1, r_3, .., r_14, which is spanned by one vector m; it is supported on Z, since r_9..r_14 vanish on Z.
*bA = b(1-C) and bCA = b(1-C^2)/2.* The right parts of the differences are 0, because A_Rh^j = h^{j+1}/(j+1) for j = 0, 1 (F_2(R) = 0). The left part r of a difference satisfies r phi(v) = <q v^> = 0 for |v| <= 14, where q = 0 is the row polynomial of X-1+Y or of YX-(1-Y^2)/2. phi_L(W_14) is the whole space, so r = 0.
*Scaling.* All eta_i != 0 [I]. With D = diag(eta), D^{-1}AD is lower triangular with the same diagonal, D^{-1}AD1 = c, and the weights are bD. Products of columns are taken after the scaling; sum b x x' is sum_W b_jx_jx'_j+sum_i x_ix'_i/eta_i in the old coordinates.

## 7. All trees [P]

**(M)** r_7(m^2) = r_8(m^2) = 0 (**two equations**), i.e. m^2 is in F_6.
**(E)** sum b t x = 0 for all x in F_9. **(H)** sum b y^2 = 0 (**one equation**).

**Lemma 4 (Lemma 1 of NOTES).** *Under (M), (E) and (H) all conditions of orders 1 to 17 hold.*
*Proof.* tF_j denotes {tx : x in F_j} (componentwise products). Since t = 0 on Z and K^Z is in F_7, t itself is in F_7. Let y' = y if y is in F_8 and y' = 0 otherwise; then F_8 is in K^Z+<t,ct,y'> in both cases, because K^Z, t, ct are in F_8. Let H_k = F_k for k <= 13, H_14 = F_14+<t^2>, H_15 = F_15+tF_8+<At^2>, H_16 = F_16+tF_9+<y'^2>+<cAt^2,A^2t^2>+A(tF_8).
*H_k is stable:* AH_{k-1} is in H_k for k <= 16 and cH_{k-1} is in H_k for k <= 16 (t^2 in tF_8; ct^2 in tF_8, because ct is in F_8; cF_8 in F_9).
*b annihilates H_k:* bF_k = 0 for k <= 16 by Lemma B. tF_8, tF_9: (E). y'^2: (H). For x in F_8, bA(tx) = b(1-c)tx = 0 by (E), because cx is in F_9; x = t gives bAt^2 = 0. bcAt^2 = b(1-c^2)t^2/2 = 0, because c^2t is in F_9. bA^2t^2 = b(1-c)At^2 = 0.
*Claim:* the product of the stage vectors of a forest with k <= 16 vertices is kappa c^k+d with d in H_k and the number kappa of the exact solution. Then b(kappa c^k+d) = kappa/(k+1) is the order condition of the tree with this forest at its root. Induction over k:
- *One tree:* A(kappa c^{k-1}+d) = kappa c^k/k+d', d' in F_k+AH_{k-1}.
- *Two forests with i >= j >= 1 vertices, i+j = k:* the defect is kappa c^id_j+kappa'c^jd_i+d_id_j. d_1 = d_2 = 0 (A1 = c, F_2 = 0).
 j = 1, 2: only c^jd_i is left, in H_{i+j}.
 j >= 3: i <= 13, so d_i is in F_i, d_j in F_j, and the linear terms are in F_k. If 3 <= j <= 6, d_j is in K^Z, so d_id_j is in K^Z, which is in F_7; this suffices for k >= 7. k = 6 means i = j = 3: a multiple of m^2, in F_6 by (M).
 j >= 7: columns of K^Z times t or y' are 0. (7,7): K^Z+<t^2>, in H_14. (8,7): K^Z+tF_8, in H_15. (9,7): K^Z+tF_9, in H_16. (8,8): K^Z+<t^2,ct^2,c^2t^2,ty',cty',y'^2>; t, ct, c^2t, y', cy' are in F_9, so this is in K^Z+tF_9+<y'^2>, in H_16. QED
A stage vector of a tree is computed from the leaves by multiplications with A and componentwise products, so diagonal entries and equal nodes need no extra argument. That the conditions b Phi = 1/gamma characterize the order also for implicit methods is the standard theorem [Q].

**Lemma 5 (the omitted tree sum).** *For j = 9..14 let E_j = sum b t x^j, where x^j is the column with x^j = e_j on L and -rho_ie_j on R. Then*
 (5) sum_{j=9..14} f\*(c_j)E_j = 0,
*and (E) follows from five of the six equations E_j = 0 if f\*(c_j) != 0 for the remaining j.*
*Proof.* x in F_9 is 0 at stage 1, its right part is -rho_ix_left (Section 6, 3), and t and rho_i vanish on Z. So sum b t x = sum_{j=9..14} x_jE_j, and E_9 = .. = E_14 = 0 implies (E). Consider the column f\*(C)eta. Its left part is f\*(c_j), which is 0 at stage 1. For i in R, bu_if\*(Y)eta = B(f\*,f_i) = 0, since f_i is in P_7 (length 7+9 = 16). So its right part is -rho_i times its left part, and the left side of (5) is sum b t f\*(c) = b f\*(C)t. Since t is in F_7, f\*(C)t is in F_16, and b annihilates F_16. QED
This is why the sums in NOTES have rank 5. **Five equations:** E_j = 0 for j = 9, 10, 11, 12, 14.

## 8. The certificate [I]

**Live system:** 25 unknowns c_9..c_13, a, a', be, ga, c_14, c_15, c_16; xi', th', k_3', k_4', k_6', h_6, h_7, k_8', h_8, h_9, k_10', h_10 (of R); mix. 25 equations: e; seven B(R,s^j) = 0; E6', E9', E10'; six of Lemma 3; two for p_8; five E_j; (H). Nothing is fixed.
**Stages 2 to 8 of L:** 11 numbers xi, th, k_3, k_4, k_6, x_6, x_7, k_8, x_8, k_10, k_11; c_9, c_10, c_11, t_10/t_9, t_11/t_9 enter as the enclosures from the live system, so the test holds for their exact values. 8 equations: E6, three for stage 10, two for stage 11, (M). Three numbers are fixed at rational values given by the file: th = -0.2693.., k_3 = -0.2540.., k_4 = -0.3749... (For (M), m is computed from r_3..r_8.)
All functions are rational with rational coefficients. Choices of coordinates are made once and kept. Gradients by forward differentiation, 1500 bits, every rounding error enclosed.

| | `s29_p17_first` |
|---|---|
| live system, box radius 1e-70: radius of the image, shift | 4.6e-94, 2.0e-433: passed |
| again, box radius 1e-200: radius of the image | 4.6e-354: passed |
| stages 2 to 8, box radius 1e-70 | 1.9e-123, 2.6e-446: passed |
| again, box radius 1e-200 | 7.2e-349: passed |
| smallest node differences (without c_17-c_18 = 0) | 6.3e-4 (c_19, c_25), 1.1e-3 (c_20, c_23), 6.1e-3 (c_2, c_27) |
| smallest eta | abs eta_15 = 6.1e-9, also the smallest nonzero weight |
| smallest z of Lemma A | 4.6e-9 (stage 15'), 1.3e-6 (stage 12') |
| minors: F_6(L), F_7(L), F_7(R) | 2.6e-13, 3.3e-24, 4.5e-34 |
| f\*(c_13) (omitted sum E_13); t_9 | 4.3e-6; 6.3e-6 |
| u(c_9); p_4(c_13); nu_14(p_5); independence of p, r | 1.4e-4; 2.7e-3; 1.9e-2; 7.7e-2 |
| radius of the coefficients, A, b | 7.9e-310, 2.6e-319 |
| **distance from the stored decimals, A, b** | 1.1e-103 (a_15,1), 3.4e-107 |
| max abs a_ij, max abs b_i | 3.5e4, 130 |

(Absolute values; lower bounds for numbers that must not vanish, rounded down, upper bounds otherwise.) The small numbers are small compared with 1, but at least 1e270 times larger than the radii of their enclosures.

**Hypotheses and where they are certified.** (a) 460 numbers are listed as nonzero: 405 = 406-1 differences of two nodes (all pairs except 17, 18); the 27 numbers z of Lemma A (13+14); 15 numbers eta_i; the 3 minors; and 10 others: t_9, B_12, p_4(c_13), nu_14(p_5), f\*(c_13), u(c_9), the coordinate of Ju left out at stage 7 of L and at stages 7', 9' of R, the independence of p, r. (b) Every other statement "independent", "dimension" or "regular" in Sections 3 to 6 is the regularity of a matrix in a linear system that the program solves over the enclosures; elimination stops with an error if a pivot interval contains 0. These are: j+1-th, nu_2(t) and the 2 x 2 system for x_3; the functionals that define each U(j); the vectors that define each nu_s; the relation between p, r, q; t, ct, y on the stages 9, 10, 11; F, tF, JF, p_6, tp_6; the functionals of r_10..r_13 on tP_6; B(Q,.) for the five Q that define V2; the functionals of r_1', r_9'..r_15' on P_7; the Vandermonde matrix of W. (c) Reality: all unknowns, also a and a', are unknowns of real systems; no root is taken.

**Conclusion.** At the exact zeros the 25+8 equations hold, (a) to (c) give the hypotheses, and Sections 2 to 7 give all order conditions as equalities. *Algebraic* [P]: the live system has rational coefficients and a regular zero, so this zero is isolated and algebraic; the second system has algebraic coefficients, and the same argument applies. *Order 18 fails* [I]: Section 9. This proves Theorem 1.

**What is proved by hand, what by computer.** By hand: that zeros of the two systems with the properties (a), (b) give a real DIRK method of order 17 (Sections 2 to 7). By computer: existence of the zeros, (a), (b), the exact f\*, and the distances. The tree tests of Section 9 are not used for the order 17.

**Family [P]+[I].** The second system is regular, so its zeros are analytic functions of the three fixed numbers, and the conditions "not 0" are open. The fixed numbers are functions of the tableau (th = 1+(x_4-x_5)/k_4), so there is a family with at least 3 parameters near the method. The live system is regular with nothing fixed: within this structure the live part is isolated. Both statements agree with NOTES.

## 9. Trees and negative controls

**Order 18 [I]** (`certify_first.log`): of the trees of order 18 the first 1000 with at least two subtrees at the root were evaluated with the enclosures; all 1000 residuals exclude 0.
**Consistency, not part of the proof:**
- With the enclosures all 1,011,311 residuals gamma b Phi-1 of orders 1 to 17 contain 0, with bounds <= 1.2e-82.
- The definition of "r_s has order j and functional nu_s" was tested on both halves with all words of length <= j: 3114+5545 enclosures, all contain 0. So do the numbers that vanish by Lemma 3, by Section 5 and by (2), the omitted E_13, and the sum (5).
- `cert_s29_p17_first.txt` (120 decimals) was tested with two programs of the supervisor. `../tools/series_test_own.py` (power series, three random systems, 100 digits): relative defects <= 1.2e-95 at orders 1 to 17; 1.7e-9, 4.5e-9 and 8.4e-5 at order 18 (`series_cert.log`). `../dirk_order15/supervisor_alltrees_dirk.py`: all 1,011,311 trees, largest relative error 9.2e-108 at order 17; 6.6e-8 at order 18 (`alltrees_cert.log`, 12 minutes).

| control (change 1e-40) | result |
|---|---|
| center shifted; int t^3(1-t)^4 dt changed; each of the 25 equations of the live system changed, one at a time; second equation (M) changed (all after Newton's method) | 28 runs, all refused: image and box disjoint, no zero in the box |
| E_9 = 1e-40, the other equations kept (own certificate) | trees that exclude 0: 1176 of order 15, 7872 of order 16, 37,318 of order 17 |
| (H): sum b y^2 = 1e-40 (own certificate) | 6670 trees, all of order 17 |
| r_8(m^2) = 1e-40 (own certificate) | 21 trees of order 16, 17,088 of order 17 |
| k_3' changed after the certificate | exactly the six tree equations and the omitted E_13 exclude 0, the sum (5) still contains 0; trees as for E_9 |
| mix changed after the certificate | the same |
| k_3 changed after the certificate (violates only (M)) | trees as for r_8(m^2) |
| c_10 changed after the certificate | 22 of 25 equations, 1208+3504 of the tests of the rows, and 1,010,615 trees (from order 8 on) exclude 0 |
| c_17 changed, c_18 not (row sum adapted) | 1664 of the tests of the rows and 1,011,294 trees (from order 3 on) exclude 0 |
| a_13,13 + 1e-40, a_13,12 - 1e-40 (row sum kept) | 1,011,294 trees, from order 3 on |

The controls k_3' and mix test Lemma 5: they leave all linear conditions valid and violate (E), and (5) still holds. Counts that fit Section 7: 1176 = 48*49/2 are the pairs of the 48 trees with 7 vertices (t^2); 7872 = 48*115+1176+1176 (ty and t^2 for a tree with 7 and one with 8 vertices; ct^2; At^2); 6670 = 115*116/2 are the pairs of the 115 trees with 8 vertices (y^2). I did not derive the other counts.

*Tests of the programs* (`selftest.log`): 100,900 interval operations and derivatives against rational arithmetic; singular matrices are refused; Krawczyk's test accepts the zero of x^2-2, refuses a shifted equation and does not accept a double zero; `trees.py` agrees with a separate exact evaluation for all trees of orders 1 to 8 on three tableaux; the residue identity, (2), (4) and the formulas for J(t^jp_5) at 20 random sets of nodes.

## 10. NOTES, line by line

**I found no false statement among those used for the existence of the method.** Incomplete or imprecise were:
- *Lemma 1* is correct; the proof is a sketch that I completed (Lemma 4). Small gap: the case (8,8) uses cty in tF_9, i.e. y in F_8, but the hypothesis is only that F_8 is contained in K^Z+<t,ct,y>. If y is not in F_8, no product contains y; my y' covers both cases. For bcAt^2 = 0 the hypothesis bCA = b(1-C^2)/2 is needed; it follows from F_2(R) = 0 and the span of the left columns (Section 6).
- *Section 4, "rank 5 ... numerically"*: proved here; the relation is (5). *"Using only the first five is not enough"* (omitting x = w): correct in general, because the coefficient of w in f\*(c) can be 0. At the stored method none of the six coefficients is 0 [N] (`tmp/fstar_coeff.py`), so there any one of the six sums may be omitted. I did not examine the author's other point.
- *Section 3* is a construction without complete proofs. Every step I needed is right and is proved in Sections 4 and 5. Not mentioned there: the rows of stages 13' and 15' have order 9, not only 8. My proof of the join needs this for the pair (7,9) in Lemma B.
- *Section 6, "four omitted linear numbers"*: I did not prove that they follow in the author's system of 20 numbers of rank 16, because my system does not need it. The corresponding reductions are Lemma 3 (ten numbers B(JG,g), B(J^2F,g), g in V7, reduced to six) and Section 5 (stages 13' to 15').
- *Equal nodes:* al_2+a al_4 = 0 is what makes R in (3) possible with JG = J((t-a)F) (al_2 = a be, al_4 = -be, al_3 = 1, al_0 = aa', al_1 = -(a+a'), al_5 = be-ga). In my system it holds by the choice of the unknowns a, a', be, ga, and then c_17 = c_18 with C diagonal is exact.

**Checked by hand and correct:** the explicit left part (t_i = F(c_i), U(7), the equation e, stages 12, 13, 14); the six-term relation and its special form; the functionals and nodes of stages 15 to 19; the two equations for p_8; the left system (it is the one I use).
**Confirmed [I]:** the stored method (distance above), max abs a_ij, max abs b_i, the smallest weight and node differences, c_17 = c_18, the zero weights, d_6 = 5, d_7 = 8 and the corresponding dimension 7 of F_7(R). The counts (live system isolated, three parameters in stages 2 to 8) agree with the regularity of the two systems.
**Not checked:** the searches (Sections 2, 5, 7), the other zeros (`logs/other_zeros.txt`; no certificate was attempted for them), the outlook to order 18, the lower bound 28, D. K. Zhang's number 30, the Julia programs.

## 11. Files and commands

    python3 selftest.py                                                                   (seconds)
    python3 certify.py ../../dirk/order17/methods/s29_p17_first.txt                       (the proof; 8 s)
    python3 certify.py ../../dirk/order17/methods/s29_p17_first.txt control=NAME          (shift, moment, const_0 .. const_24, const_M: refused)
    bash run_all.sh CORE METHOD_FILE                                                      (all trees and all controls; on the workstation, 24 minutes)

`interval.py`: interval arithmetic, linear solver, Krawczyk's test. `stages.py`: Sections 3 to 7. `trees.py`: all rooted trees on an enclosure. `cert_s29_p17_first.txt`: decimals within 1e-119 of the exact method. `certify_first.log`, `controls_refused.log`, `control_*.log`, `selftest.log`, `series_cert.log`, `alltrees_cert.log`: output. `author_NOTES_copy.md`: the version of NOTES that was checked. `tmp/`: scratch, not needed.
