# Check of `dirk/order14_nonlinear/NOTES.md`: DIRK, order 14 with 20 stages, all rooted trees

Date: 2026-12-08. One independent checker. Not peer reviewed, not formalized.
Labels: [P] proved here; [X] exact computation; [I] certified with ball arithmetic (own code); [N] numerical; [Q] quoted.
No code of the author is used; the stored tableaux give starting values only. `ball.py` is a copy from `../one_more_order12_nonlinear`, and the plan of the proof is the one of that check.
UPPER = `dirk/upper/NOTES.md`, LOWER = `dirk/lower/NOTES.md`.

## Verdict

**Theorem 1 [P]+[I].** *There is a DIRK method (A lower triangular, c = A1) with 20 stages, real algebraic coefficients and classical order 14: all 53272 order conditions hold exactly. There is one within 1e-79 (every coefficient) of each of the three stored tableaux `s20_p14_first`, `s20_p14_second`, `s20_p14_smaller`.*

- The proof is in Sections 1 to 5: one regular square system (16 equations, 16 unknowns), then proofs by hand. It does not use LOWER.
- `smaller` (max |a_ij| = 1.15e4) was not certified in the notes. It is now.
- With the lower bound 20 for order 14 (LOWER, Theorem 11 [Q], checked in `../dirk_lower/CHECK.md`, not rechecked here), **the minimum over the reals is 20**.
- **Lemmas 1 and 2 of the notes and the side result on (b_i m_i) are correct.** Small corrections are in Section 8. No gap remains, given the quoted results.

## 1. Notation and quoted tools

Words in X, Y: X acts as A on columns and as J (integral from 0) on polynomials, Y as C or t. W_j: combinations of words of length <= j; w^: polynomial of w; <f>: integral over [0,1]; P_j: polynomials of degree <= j.
A *half* is (A, C), A lower triangular, C = diag(A1). phi(w) = w(A,C)1, F_j = {phi(w): w in W_j, w^ = 0}. A row r *has order j* and functional nu if r phi(w) = nu(w^) for |w| <= j. Such rows annihilate F_j. The row e_1 has every order and the functional f(0). All other functionals below satisfy nu(1) = 0, so only polynomials in tP matter.
U(j): common kernel in P_j of the functionals of the rows of order >= j. If phi(w) = 0, w in W_j, then w^ is in U(j).

**Adding a stage (UPPER, Lemma 2') [P, rederived].** Let nu be a functional on P_j that vanishes on (J-k)U(j-1) + (t-x)U(j-1). Then rows g, m' of order j-1 with functionals nu((J-k)f), -nu((t-x)f) exist. If x differs from the older nodes, m = m'(C-x)^{-1} and z = nu(1)+m1 != 0, then the stage with diagonal entry k and row k e_s + (g+m(A-k))/z has node x, and r_s = (-m, z) has order j and functional nu.
(r_sA = k r_s + g, r_s(C-x) = -m', and z A_s1 = kz + nu(t) - k nu(1) - nu(t) + x nu(1) + (x-k)m1 = xz.)

**Joining (UPPER, Theorem 3) [P, read line by line].** Let L, R be halves without a common node (nodes c_i and 1-h_k). If <g(1-t)f(t)> = 0 for f in U_L(j), g in U_R(13-j), all j, there are A21, b1, eta2 such that A = [[A1,0],[A21,A2]], eta = (1,eta2), b = (b1,1...1) satisfy A eta = C eta and b w eta = <w^> for |w| <= 13. A2, C2 is R transposed, in reverse order, with C2 = 1-h.
The critical steps: sigma is consistent because the algebra of words is free (if v0+Xv1+Yv2 = 0, then v1, v2 are shorter); the right side of (ii) is solvable exactly by the orthogonality; sigma(X-Y) = 0 is allowed because the polynomial is 0. The diagonal of A is used nowhere.

## 2. The two halves

Both halves have 10 stages; the rows r_2..r_10 have the orders 2,3,4,5,5,6,6,7,7. k_s: diagonal entry, x_s: node, e_j = t^j/j!.

**Stages 2 to 5.** Parameters xi, th, k_3, k_4. nu_5(e_j) = a_j with (j+1-th)a_{j+1} = xi a_j (j <= 4); k_5 = 0, x_5 = xi. nu_4(f) = nu_5(Jf), nu_3(f) = nu_4((J-k_4)f), nu_2(f) = nu_3((J-k_3)f). Then
- nu_5(tf) = xi nu_5(f) + th nu_4(f), and nu_4(tf) = x_4 nu_4(f) + (th-1) nu_3(f), x_4 = xi+(th-1)k_4 [P, on the e_j];
- x_3 comes from a regular 2 x 2 system, k_2 = nu_2(e_2)/nu_2(e_1), x_2 = 2k_2.

**Right half, stages 6 to 10** (reflected variable; general).

| stage | condition on nu | count |
|---|---|---|
| 6 | kills (J-k_6)U(4)+(t-x_6)U(4), dim U(4) = 2; nu_5 does too | **equation E6** |
| 7, k_7 = 0 | kills JU(5)+(t-x_7)U(5), dim U(5) = 3 | 5 vectors in dimension 6: no equation (*) |
| 8 | kills (J-k_8)U(5)+(t-x_8)U(5), dim U(5) = 2; nu_7 does too | no equation |
| 9, k_9 = 0 | kills JU(6)+(t-x_9)U(6), dim U(6) = 4 | 7 vectors in dimension 7 (*): **equation E9** |
| 10 | kills (J-k_10)U(6)+(t-x_10)U(6), dim U(6) = 3; nu_9 does too | **equation E10** |

(*) One vector is left out [P]. Let u span U(j-2) (dimension 1) before this stage, j = 6 or 7. By the relations for the older rows, u, Ju, tu are in U(j-1), and (t-x)Ju = J(tu+Ju-xu) is in JU(j-1). So (t-x)g may be left out for one basis vector g in which Ju has a nonzero coordinate [I].

**Left half.** th = 0, so nu_5(f) = f(a) - f(0), a = c_5, and r_5 = e_5 - e_1. Let x = c_7, y = c_8.
- Stage 6: nu_6(f) = (Jf)(x) - s7 (Jf)(a). For f in U(4) (f(a) = (Jf)(a) = 0) both conditions read (J^2f)(x) - s7 (J^2f)(a) = k_6 (Jf)(x) if c_6 = x-k_6, since J(tf) = tJf - J^2f. Two linear equations for s7, k_6, with the solution k_6 = x(x-a)/(3(2x-a)), s7 = x^4(5a^2-6ax+2x^2)/(a^5(2x-a)) [X, `selftest.py`].
- Stage 7, k_7 = 0: nu_7(f) = f(x) - s7 f(a) for f in tP_5. nu_7(Jf) = nu_6(f) and nu_7((t-x)f) is a multiple of f(a): no condition. r_7 is supported on stages 1, 5, 7.
- Stage 8: nu_8(f) = f(y) - s8 f(a); s8, k_8 solve (Jf)(y) - s8 (Jf)(a) = k_8 f(y) on the two-dimensional U(5). r_8 is supported on stages 1, 5, 8.
- Stages 9, 10 as in the table: **equations E9, E10**.

**Last bounds.** nu_9 != 0 on the one-dimensional U(5) [I], so U(5) = 0 at the end, for both halves. nu_9, nu_10 are independent, so dim U(7) = 5; dim U(6) = 2.

**The joining condition.** Only <U_R(6),U_L(7)> = 0 and <U_R(7),U_L(6)> = 0 are left. With u, v in bases of U = U_L(6), V = U_R(6), and B(v,f) = <v(1-t)f(t)>, let X = B(v,u), Y = B(v,Ju), Z = B(v,tu): 12 numbers. U+JU+tU is contained in U_L(7) and has dimension 5 [I], so it is U_L(7); the same at the other end. Since B(Jv,u) = B(v,Ju) and B(sv,u) = B(v,u)-B(v,tu) (s = 1-t is the variable of R), it suffices that all 12 numbers vanish.
The linear relation between u_i, Ju_i, tu_i gives two linear relations between the 12 numbers, the reflected one two more. **Eight numbers are equations; the 4 x 4 determinant of the relations for the other four is not 0** [I], so these vanish too.

## 3. Exact structure of the joined tableau [P]

Z = {2,3,4,6}, W = the other stages, K^Z = columns supported on Z.
1. *Left half.* r_1 and r_7..r_10 have order >= 6 and are 0 on Z: r_7, r_8 by their supports, r_9, r_10 because they are built from rows of order >= 6. These five rows on ten stages have the common kernel K^Z + <t>, t = 0 on Z and at stage 1, t_5 = 1. So F_6 is contained in it, and equality holds because dim F_6 >= 5 (a 5 x 5 minor of elements of F_6 [I]).
 e_5 - e_1 has order 5, so **F_5 is contained in K^Z**. r_1..r_10 have order >= 2 and are independent, so **F_2 = 0**.
2. *Rows of the method.* In R also dim F_6 = 5 [I], so for each stage i of the right half there is u_i in W_6 with b u_i = (rho_i, e_i). Its polynomial is f_i(1-t), where f_i in P_6 has the values nu_s(f_i) = (r_s)_i for s = 1, 7..10 (regular 5 x 5 system). Let y_i be the node.
 For |v| <= 6, rho_i(C1-y_i)phi(v) = <f_i(1-t)(t-y_i)v^> (length 13). So rho_i(C1-y_i) annihilates F_6 of L, and rho_i = 0 on Z. The six values on W follow from a regular system (five monomials and t). Then eta_i = <f_i(1-t)> - rho_i 1. In the same way b1 comes from 1 - sum u_i.
3. *Columns.* If w is in W_7 and w^ = 0, then b u_i w eta = 0 (6+7 = 13), so the right part of y = w eta is -rho_i y_left. Hence, for the whole method, **F_2 = 0, F_5 is contained in K^Z, F_6 = K^Z + <t>**, where t is continued by -rho_i t.
4. *F_7* is contained in G = {y: y_1 = 0, r_9 y = r_10 y = 0, continued by -rho}, dim G = 7.
 Let K = tL, L = derivative of the shifted Legendre polynomial of degree 7. Partial integration gives <gK> = g(1) for g in P_6. So B(v,K) = v(0) = 0 for v in V. The annihilator of V in tP_6 has dimension 5 and contains U_L(7), so it is U_L(7), and nu_9(K) = nu_10(K) = 0.
 On the right, K(y_i)eta_i + rho_i K(c)_left = <f_i(1-t)K> = f_i(0), which is 1 for stage 20 and 0 otherwise. So **k = K(c)eta - e_20 is in G**.
 t, ct, K(c) are independent on stages 5, 7, 8 [I]. So **G = K^Z + <t, ct, k>**.
5. bA = b(1-C): the polynomial of X+Y-1 as a row is 0, and its right part is 0 because c = A1 in R. The left part annihilates all phi(v), |v| <= 6, which span.
6. All eta_i != 0 [I]. Scaling gives eta = 1, c = A1, and k = K(c) - e_20/b_20.

## 4. All trees [P]

**Lemma.** *If also t_20 = 0 and sum b_i t_i^2 = sum b_i c_i t_i^2 = 0, the method has order 14 for all rooted trees.*

*Proof.* b annihilates F_j for j <= 13. sum b t k = b K(C) t - t_20 = 0, since K(C)t is in F_13. Let H_j = F_j for j <= 11, H_12 = F_12 + <t^2>, H_13 = F_13 + <t^2, ct^2, At^2, tk>. b annihilates all of them: bAt^2 = b(1-c)t^2 = 0.
*Claim:* the product of the stage vectors of a forest with j <= 13 vertices is kappa c^j + d, d in H_j, with the number kappa of the exact solution. Then b(kappa c^j + d) = kappa/(j+1) is the order condition of the tree with this forest on the root.
- *One new vertex below all others:* A H_{j-1} is in H_j, and Ac^{j-1} - c^j/j is in F_j.
- *Product, degrees i + l = j, i, l >= 1.* The defect of degree 1 is 0 (A1 = c) and that of degree 2 is 0 (F_2 = 0). If i >= 12, then l = 1 and cH_12 is in H_13. Otherwise both defects are in F_i, F_l, and c^i d_l, c^l d_i are in F_j. The term d_i d_l is nonzero only for i, l >= 3, so j >= 6.
 If i <= 5 or l <= 5, it is in K^Z, which is in F_6. Otherwise (i,l) = (6,6), (6,7) or (7,6). Since t = 0 on Z, the product is in K^Z + <t^2> or K^Z + <t^2, ct^2, tk>. QED

*Implicit stages.* The elementary weight of a tree is computed from the leaves: each step is one multiplication by A or one componentwise product. A stage vector of a tree never depends on itself, whatever the diagonal of A is. That the conditions b Phi = 1/gamma characterize the order also for implicit methods is the standard theorem [Q]. So the diagonal does not affect the argument.

## 5. The certificate [I]

Unknowns: a, c_7, c_8, c_9, k_10, c_10 (left) and xi, th, k_3, k_4, k_6, h_6, h_7, k_8, h_8, h_9, k_10, h_10 (right, reflected): 18. Two are fixed at rational numbers. Equations: E9, E10, E6^, E9^, E10^, eight pairings, and t_20 = sum b t^2 = sum b c t^2 = 0: 16.
All functions are rational; choices of pivots are made once and kept. Gradients by forward differentiation in ball arithmetic with 1600 bits.

| | smaller | second | first |
|---|---|---|---|
| Krawczyk, box radius 1e-90: radius of the image | 5.4e-148 | 8.8e-147 | 4.4e-146 |
| again, box radius 1e-230: radius of the image | 5.4e-428 | 8.8e-427 | 4.4e-426 |
| smallest node difference | 1.6e-3 | 2.2e-3 | 1.6e-3 |
| 4 x 4 determinant for the other pairings | 0.82 | 0.76 | 0.80 |
| det[t, ct, K(c)] on stages 5, 7, 8 | 0.97 | 0.62 | 0.72 |
| smallest eta (always eta_15 = b_15) | 7.0e-7 | 1.8e-8 | 4.0e-8 |
| minors of F_6, left / right | 6e-27 / 4e-10 | 1e-26 / 3e-14 | 1e-26 / 1e-7 |
| distance of A from the stored tableau | 4.0e-83 | 1.7e-80 | 2.4e-80 |

241 numbers are certified nonzero for each method: all 190 node differences, the numbers z and eta, the determinants above, nu_9 on U(5), the coordinates of Ju in (*), and t_i for i in W except stages 1 and 20. Every other regular system is certified by its solution (no pivot ball contains 0).
The conclusion is exact. At the exact zero the 16 equations hold, and Sections 2 to 4 give all order conditions as equalities; no enclosure that contains 0 is used as an equality.
*Algebraic* [P]: the system is rational over Q and regular at the zero, so the zero is isolated and algebraic.

**Not part of the proof:** with the enclosures of all coefficients (radius <= 1.1e-395) all 53272 residuals contain 0, with bounds <= 4e-390. The 1000 trees of order 15 that were tested all exclude 0, so the order is exactly 14 [I].

**Free parameters** [P]+[I]: the two fixed unknowns, and a_33, a_44. The last two do not enter the 16 equations. So near each certified method there is a family with four parameters (all are diagonal entries or nodes, so different values give different methods). This agrees with the count in the notes.

## 6. Negative controls (`controls_smaller.log`, `selftest.log`)

| control (change 1e-40) | result |
|---|---|
| center shifted; one moment int (1-t)^3 t^4 changed after Newton's method | image and box disjoint: no zero in the box |
| the four numbers X declared superfluous | Krawczyk's test fails (the equations are dependent) |
| c_9 changed after the certificate, tableau built anyway | 4040 of 4096 caterpillars and 16136 of 16203 other trees exclude 0 |
| reflected k_3 changed after the certificate | **0 of 4096 caterpillars**, 210 of 16203 other trees exclude 0 |
| a_13,13 + 1e-40, a_13,12 - 1e-40 (row sum kept) | 4083 of 4096 caterpillars and 16203 of 16203 other trees exclude 0 |
| singular 2 x 2 systems | rejected by the solver |

The three tree counts are for orders 1 to 13. The control with k_3 is what Sections 3 and 4 predict: k_3 of the right half does not influence the linear problem, only the three tree equations. 211362 random ball operations were compared with rational arithmetic.
A mistake of mine, corrected: the first version of the order 15 test used wrong vectors for subtrees of order 14. The test now uses 1000 trees with at least two subtrees at the root. The proof and the test of orders 1 to 14 were not affected.

## 7. The notes, line by line

**Lemma 1: correct [P].**
- Dimensions d_6 = 5, d_7 = 7, F_2 = 0, bA = b(1-c), e_20 in E_7: from n = 20 and LOWER, as in `../dirk_order14/CHECK.md`. (In Section 3 above they are not needed, or proved directly.)
- kappa = b_20: b C^j e_20 = b_20 since c_20 = 1, and <t^j K> = 1 for j <= 6 [X]. The Lobatto remark is right: K(1) = 56, so k_20 = 56 - 1/b_20.
- (i): k vanishes on Z by definition and differs from K(c) - e_20/b_20 by an element of K^Z. The independence on W without stage 20 gives 4+3 = 7 = d_7.
- (ii): t_20 = 0 is used only here. b K(C)t has degree 7+6 = 13.
- (iii): the products of degrees i+j <= 13 are complete: one factor of degree >= 12 forces the other to have degree 1, with defect 0. At^2 occurs only in degree 13. Products of t with the Z-part of a defect are 0. The factor k in degree 7 is needed: F_7 is not K^Z + <t,ct>.
- (iv): correct. The diagonal of A plays no role (Section 4).

**Lemma 2: correct [P].** The rows e_7 - s7 e_5 and e_8 - s8 e_5 annihilate F_6; (C-c_j)y is in F_7 and vanishes on stages 2..8. Step 1 of Section 3 gives the same result without the 7 x 7 minor of F_7.

**Left half, count, weights without the tableau:** correct; they agree with Section 2 and step 2 of Section 3.

**Structure on the tableaux** (`structure.py`, `structure.log`) [N]: for all three methods dim F_1..F_7 = 0,0,1,2,3,5,7 at both ends; F_5 is 0 on W; e_2, e_3, e_4, e_6, t are in F_6; ct and K(c) - e_20/b_20 are in F_7 (1e-97), K(c) is not. supp F_6 has 18 stages: t_i != 0 on W except at stages 1 and 20 [I].

**Side result ((b_i m_i) is a multiple of the reflected defect of degree 3): correct [P]**, given LOWER. I went through the proofs of LOWER, Lemmas 4, 7, 8, C, D(ii) with G_j (rows orthogonal to E_{13-j}) in place of Fh_j. They use:
- G_j is contained in G_{j+1}, contains Fh_j, and is mapped to G_{j+1} by A and C; G_j annihilates the column 1;
- in Lemma 8: the zero row is not of the form b(1-C)^l - g with g in G_k, because g1 = 0 and <(1-t)^l> != 0;
- the rows (here columns) C^a 1, a <= 4, are orthogonal to G_{k+1} for k <= 5, since a <= 12-k;
- *not stated in the notes:* G_j vanishes at the origin stage of this end. This holds for j <= 6, because e_20 is in E_7.

So dim G_6 >= dim G_3 + 4, and dim G_6 = 20-15 = 5 gives G_3 = Fh_3. m x has degree 3+10 = 13 and polynomial 0 for x in E_10. For the methods here b_i m_i = 0, since m is in F_3, which is in K^Z, and b = 0 on Z.

**The author's `certify.py`:** read, not rerun (python-flint is not installed here). The Cauchy estimates for the first and second derivatives, the constant 2*256 and the final inequality are right, and the equations left out are justified as in (*).

**Lower bound [Q]:** LOWER, Theorem 11: order p = 2q >= 12 needs at least 5q-15 stages, 20 for p = 14, already for linear problems and over every field of characteristic 0.

## 8. Errors and remarks

None changes a result.
- **E1.** Section 1: "one node outside [0,1] (c_15 = -0.42)" is true for `second` only. `first` has two (c_15 = -0.416, c_17 = -0.041); `smaller` has c_15 = -0.162.
- **E2.** Section 3: the formula for k6 is labeled [N]; it is exact [X].
- **E3.** Section 5, side result: the proof should say that G_j vanishes at stage 20 for j <= 6 (see above).
- **E4.** Section 6: "`smaller` ... not certified" can be updated.
- **Not checked:** the searches and their counts (Section 6), zero 2 of `logs/zeros.txt`, the statement on D. K. Zhang's 21 stages, Section 8, and "all 87811 trees of order 15 violated" beyond 1000 trees.

## 9. Files and commands (one core, 36 s and 0.2 GB each when the laptop is idle)

    python3 selftest.py
    python3 certify.py ../../dirk/order14_nonlinear/methods/s20_p14_smaller.txt NEWFILE            (the same with second, first)
    python3 certify.py ../../dirk/order14_nonlinear/methods/s20_p14_smaller.txt control NAME       (shift moment pairing node k3 diag)
    python3 structure.py cert_s20_p14_smaller.txt

`halves.py`: Sections 2 and 3. `cert_*.txt`: decimals within 1e-109 of the exact methods. `supervisor_alltrees_dirk.*`: the supervisor's numerical test, not part of this check. `tmp/`: scratch, not to be committed.
