# Check of `one_more/order12_nonlinear/NOTES.md`: order 12 with 19 stages, all rooted trees

Date: 2026-12-08. Labels: [P] proved here; [X] exact computation; [I] certified with ball arithmetic (own code); [N] numerical; [Q] quoted.
Not peer reviewed, not formalized. No code of the author is used; the stored tableaux give starting values only.

## Verdict

**Theorem 1 [P]+[X]+[I].** *There is an explicit Runge-Kutta method with 19 stages, real algebraic coefficients, and classical order 12 (all 7813 rooted trees). One such method lies within 1e-97 (every coefficient) of `methods/s19_p12_small.txt` (removed 2026-12-12; kept copy `search/solutions/s19_p12_realization_small.txt`; see realization/cleanup/METHODS.md) (max |a_ij| = 137.5), another one within 1e-95 of `methods/s19_p12_first.txt` (removed 2026-12-12; kept copy `search/solutions/s19_p12_realization_first.txt`; see realization/cleanup/METHODS.md) (max |a_ij| = 24197).*

With the lower bound 19 [Q: `growth/PROOF.md`, checked in `checks/growth/CHECK.md`; not rechecked here], the minimal number of stages for order 12 is 19.

- The existence proof below is my own (Sections 1 to 5): 9 equations for the linear problem, then 3 equations for the other trees, both regular square systems. The argument of the notes that selected subsystems imply the others is not needed.
- **Lemma 4 of the notes is correct.** Section 5 proves a version with fewer hypotheses. The rank conditions "seen only numerically" are certified.
- Lemmas 1 to 3 are correct (Section 8). No error was found that affects a result. No gap remains open, given the quoted lower bound for "minimal".

## 1. Notation and two lemmas

Words in X, Y: X acts as A on columns and as J (integral from 0) on polynomials, Y as C or t. W_j: combinations of words of length <= j. w^ : polynomial of w as a column, u~ : as a row, so <u~ v^> = <(uv)^>, where <f> is the integral over [0,1]. P_j: polynomials of degree <= j. delta_x f = f(x).
A *left system* is (A, C) with A strictly lower triangular, C diagonal, A1 = C1; phi(w) = w(A,C)1; F_j = {phi(w): w in W_j, w^ = 0}.
A row r with a functional f *has order j* if r phi(w) = f(w^) for |w| <= j. Such rows annihilate F_j. The row e_1 has every order, with f = delta_0. For a given set of such rows, B_j in P_j is the common kernel of the functionals of the rows of order >= j. If phi(w) = 0, w in W_j, then w^ is in B_j.

**Lemma 1 (one more stage) [P].** *Let nu be a functional on P_j that vanishes on J B_{j-1} + (t-x)B_{j-1}. Then there are combinations sigma, g of the rows of order >= j-1 whose functionals on P_{j-1} are f -> nu((t-x)f) and f -> nu(Jf).
Suppose sigma_k = 0 whenever c_k = x. Put tau_k = sigma_k/(x-c_k) (0 if c_k = x) and zeta = nu(1) + tau 1, and suppose zeta != 0. The new stage with node x and row (g + tau A)/zeta gives a left system, and (-tau, zeta) is a row of order j with functional nu.*

*Proof.* The two functionals vanish on the common kernel B_{j-1}, so sigma and g exist. Let S(w) = nu(w^) + tau phi(w). Then S(1) = zeta, S(Yv) - xS(v) = nu((t-x)v^) - sigma phi(v) = 0, S(Xv) = nu(Jv^) + tau A phi(v) = (g + tau A)phi(v) for |v| <= j-1. By induction S(w) is zeta times the new entry of phi(w).
And S(X) = nu(t) + tau A1 = nu(t) + tau C1 = S(Y), so the new row sum is x. QED

In the program sigma and g are found from regular square subsystems. Since solutions exist, these are the solutions.

**Lemma 2 (join) [P].** *Let L, R be left systems with 11 and 8 stages, no node c_i of L equal to 1 - h_k, h_k a node of R. Let U_j, Uh_j be the polynomials w^, w in W_j, with phi(w) = 0 in L and R. If <g(1-t) f(t)> = 0 for g in Uh_l, f in U_j, j + l <= 11, there are A21, z2, b1 such that A = [[A1,0],[A21,A2]], C = diag(C1,C2), eta = (1,z2), b = (b1, 1...1) satisfy A eta = C eta and b w eta = <w^> for |w| <= 11. Here A2, C2 is the reflection of R: transposed, stages in reverse order, C2 = 1 - h.*

This is Theorem J of `one_more/pattern/NOTES.md` [Q]. I went through the proof in `checks/one_more_pattern/CHECK.md`, Section 1, line by line, and it is correct. The steps:
1. Let psi(u) = (1...1)u(A2,C2). The form beta(u,v) = <u~ v^> on sum W_l x W_j, l + j <= 11, is beta1 + beta2, with beta1 = 0 if phi(v) = 0 and beta2 = 0 if psi(u) = 0. This is possible because beta = 0 if both hold, and flags together with one subspace have adapted bases.
2. For a letter Z, D_Z(u,v) = beta2(u,Zv) - beta2(uZ,v) = beta1(uZ,v) - beta1(u,Zv), by beta(uZ,v) = beta(u,Zv). So D_Z depends only on psi(u), phi(v), and D_Z(u,v) = psi(u) R_Z phi(v).
3. With b1 phi(w) = beta1(1,w) and psi(w) z2 = beta2(w,1) the sum over all factorizations w = uZv telescopes: b w eta = beta(1,w) = <w^> for the matrices with lower left blocks R_X, R_Y.
4. The vector e = R_X 1 + A2 z2 - R_Y 1 - C2 z2 is annihilated by psi(u), |u| <= 10. Here these rows span (Section 4), so e = 0. A conjugation by [[1,0],[M,1]] removes R_Y, because there is no common node.

## 2. The left half (stages 1..11)

Parameters a, c_2 != 0, x6, x8, x9, x10, x11. q = t(t-a), so J(qq') = q^2/2. Z = {2,3,4,6}, W = the other stages. Nodes 0, c_2, a/2, a, a, x6, x6, x8, x9, x10, x11.
*Stages 1..5.* Row 5 is a(1,0,4,1)/6; with al = c_2/a the rows 3, 4 have a_32 = a/(8al), a_42 = -a/(2al), a_43 = 2a. Stage 5 has order 4 with functional delta_a, for all 31 words [X, `identities.py`]. Hence row 5 of A is a row of order 3 with functional int_0^a. B_3 = <qq'>.

| stage | order | functional | condition of Lemma 1 | bounds afterwards |
|---|---|---|---|---|
| 6 | 4 | nu_6 = f'(a) + ((a-x6)/x6) f'(0) | kills q^2, (t-x6)qq' [X] | B_4 = <q^2, (t-x6)qq'> |
| 7, node x6 | 5 | delta_x6 - t_7 delta_a, t_7 = Jq^2(x6)/Jq^2(a) | by 2J((t-x6)qq') = (t-x6)q^2 - Jq^2 [X]; sigma = t_7(x6-a)e_5, tau = t_7 e_5 | B_4 = <f_4>, f_4 = (t-x6)qq' |
| 8 | 5 | delta_x8 - t_8 delta_a, t_8 = (Jq^2 - (t-x6)q^2)(x8)/Jq^2(a) | kills Jf_4, (t-x8)f_4; tau = t_8 e_5 | B_4 = 0, B_5 = V8, dimension 3 |
| 9 | 6 | nu_9 | kills J V8 + (t-x9)V8: **equation E1: dimension 5, not 6** | B_5 = V8 ∩ ker nu_9 = <f_1,f_2> |
| 10 | 6 | nu_10, independent of nu_9 | kills Jf_1, Jf_2, (t-x10)f_1, (t-x10)f_2 | B_5 = <f_5> |
| 11 | 6 | nu_11 | kills Jf_5, (t-x11)f_5 and tL | B_5 = 0, B_6 = V11 |

L is the derivative of the shifted Legendre polynomial of degree 6. **Equations E2, E3: nu_9(tL) = nu_10(tL) = 0.** Then V11 = <Jf_5, (t-x11)f_5, tL>: nu_9 and nu_10 kill Jf_5, and (t-x11)f_5 = (t-x9)f_5 + (x9-x11)f_5, the same with x10.

*Supports.* The rows of order >= 5 are e_1 and those of the stages 7..11. They are 0 on Z, since each is built from earlier ones and e_5. Let t' be the column on stages 1..11 with t'_5 = 1, t' = 0 on Z and at stage 1, annihilated by these rows. So **F_5 is contained in K^Z + <t'>** (6 independent rows on 11 stages), and **F_4 in K^Z**, since the row e_5 has order 4.
Equality for F_5: m = Ac - c^2/2 is -(c_2^2/2)e_2 on stages 1..5 [X] and tau_2 = 0 at all later stages (row 5 of A has entry 0 at stage 2), so m is a multiple of e_2. Am is a multiple of n = (1,-4,0) on stages 3,4,5 [X], n_6 = -4/(zeta_6(x6-a/2)) != 0, and n = 0 at stages 7..11.
The nodes a/2, a, x6 are different, so m, n, cn, c^2 n span K^Z. And (Ac^4 - c^5/5)_5 = a^5/120 != 0 [X]. So **F_5 = K^Z + <t'>, F_2 = <e_2>** on the left half.

## 3. The right half (reflected, stages 1..8, nodes 0, h2, h3, d, d, h6, h7, h8)

q = s(s-d), s = 1-t. Stages 1..5: the general classical method of order 4 with nodes 0, h2, h3, d, and its weights as row 5 [X: order 4 for all 31 words, as an identity in h2/d, h3/d]. Stage 6 as above. h7 != h6, so (s-h6)q^2 - (s-h7)q^2 gives q^2, and nu_7 kills V7 = <Jq^2, q^2, sq^2, (s-h6)(s-h7)qq'>. Then B_4 = <q^2>.
nu_8 kills Jq^2, (s-h8)q^2 and (s-h6)(s-h7)qq' + ka q^2, so B_5 is the span of these three, and B_4 = 0.
By s^2qq' = 2sq^2 + d sqq' - d q^2 [X] this span is contained in
 Om = <Jq^2, (s-h8)q^2, (1+rho s)qq' + sig q^2> if h7 = (d-h6)/(1+rho h6) and ka = h6h7 sig - 2h8 + d.
So h2, h3, h6 do not enter Om. After the construction stage 5 is replaced by (1-th) stage 5 + th stage 4 (same node), th != 1.
F_5 has dimension 5, the largest possible: m, hm, h^2m, h^3m, Ah^4 - h^5/5 are independent on stages 2..6 [I].

**The linear problem.** U_5 = 0 and Uh_4 = 0, so the only condition of Lemma 2 is (l,j) = (5,6): Om orthogonal to V11, where tL is orthogonal to all (1-t)P_4 automatically. With E1, E2, E3 these are **9 equations for the 9 unknowns a, x6, x8, x9, x10, d, h8, rho, sig**; x11 is fixed.

**[I]** (`certify.py`, step 1) Krawczyk's test succeeds on a box of radius 1e-60 (image radius 1.6e-99) and again on a box of radius 1e-220. So there is an exact zero.

## 4. Exact form of the joined tableau [P]

P_5(c) + F_5 is the whole space on the left half (7 x 7 determinant on W [I]), and delta_0, nu_7, nu_8 are independent [I], so the same holds on the right half.
*Rows.* For each stage i of the right half take f_i in P_5 on which delta_0, nu_7, nu_8 have the values (e_1)_i, (row 7)_i, (row 8)_i. Since F_5 of the right half is the full annihilator of the three rows, there is u_i in W_5 with b u_i = (rho_i, e_i) and u_i~ = f_i(1-t). Let y_i be the node of stage i in the method.
b u_i (Y-y_i) v eta involves only the left half, so g_i = rho_i(C1-y_i) annihilates F_5 (left) and g_i c^k = <u_i~ (t-y_i)t^k>, k <= 5. So g_i, and with it rho_i, is 0 on Z. Moreover eta_i = <u_i~> - rho_i 1.
*Columns.* If w is in W_6 and w^ = 0, then b u_i w eta = 0 (5 + 6 = 11), so the right part of y = w eta is -rho_i y_left. Hence, with "0 on Z, continued by -rho" for t':
- **F_5 = K^Z + <t'>, F_4 is contained in K^Z, F_2 = <e_2>** for the whole method (spaces of the columns w eta).
- F_6 is contained in G = {y: y_1 = 0, rows 9, 10, 11 of the left half annihilate y_left, y_i = -rho_i y_left}, dim G = 7.
- **v = cL(c)eta - e_19 is in G.** On the left nu_9, nu_10, nu_11 kill tL. On the right (cL(c)eta)_i + rho_i (cL(c))_left = <u_i~ tL> = u_i~(1) = f_i(0), by partial integration (deg (t u~)' <= 5), and f_i(0) = 1 for stage 19, else 0.
- t', ct', v are independent on stages 5, 7, 8 [I]. So **G = K^Z + <t', ct', v>**.
- bA = b(1-C): for u = X - 1 + Y both u~ and psi(u) are 0, so b u = (r,0) with r phi(W_5) = 0, and r = 0.

All eta_i != 0 [I]. Scaling by diag(eta) gives eta = 1, A1 = c. Write t for the scaled t', v for the scaled v, so v = cL(c) - e_19/eta_19. This is a real explicit method that satisfies all conditions for caterpillars, for all h3, h6, th near the stored values.

## 5. All trees [P]

**Lemma 3.** *If in addition t_19 = 0 and sum b_i t_i^2 = sum b_i c_i t_i^2 = 0, the method has order 12.*

*Proof.* sum b t v = sum b t cL(c) - b_19 t_19/eta_19 = 0, because c^k t is in F_{5+k}, k <= 6, and b annihilates F_11. Let H_k = F_k for k <= 9, H_10 = F_10 + <t^2>, H_11 = F_11 + <t^2, ct^2, At^2, tv>. b annihilates H_k for k <= 11: bAt^2 = b(1-c)t^2 = 0.
Claim: for a tree with k <= 11 vertices other than the root, the stage vector is x = kappa c^k + d, d in H_k. (kappa is the factor that occurs for the exact solution, so b x = kappa/(k+1) is the order condition.) Induction:
- *One more vertex below:* A H_{k-1} is in H_k and Ac^{k-1} - c^k/k is in F_k.
- *Product of two vectors of degrees i, j >= 1, i+j = k:* d = 0 in degree 1. If i >= 10, then j = 1 and cH_10 is in H_11. Otherwise d_i, d_j are in F_i, F_j, and c^i d_j, c^j d_i are in F_k. The product d_i d_j matters for i, j >= 2 only.
 If i <= 4 or j <= 4, it is in K^Z, which is in F_5. This suffices for k >= 5; the case k = 4 is m^2, a multiple of e_2, in F_2. If i, j >= 5, then (i,j) = (5,5) or (5,6), and modulo K^Z it is in <t^2> or <t^2, ct^2, tv>. QED

**[I]** (step 2) At the exact zero of step 1, with r_2 = h2/d fixed, the three equations for (h3/d, h6, th) pass Krawczyk's test (box radius 1e-60, then 1e-150). Only the W-part of the left half, rho, eta and b enter. This proves Theorem 1.
*Algebraic:* both systems are rational over Q with rational fixed numbers (c_11, r_2, c_2/a = 1/3) and regular at the zero, so the zero is isolated and its coordinates are algebraic [P].

## 6. Lemma 4 of the notes, line by line

- (i) correct: e_19 - b_19 cL(c) is in F_6 (here: v in G). ga != 0 is needed only because h = A(c^2 n) is used as third basis vector; with v as basis vector it is not needed. The determinant on stages 5, 7, 8 is needed in both versions.
- (ii) correct, including m^2, the product t h in degree 11, and bA = b(1-c). t_19 = 0 is used only for sum b t h = 0.
- The derivation of the hypotheses (a defect with values at one node only) is correct, with the dimensions 5 and 7 that follow from n = 19. It also needs that F_6 is determined on stages 2..8, which is the certified determinant.
- Split 11 | 8: "E_5 on 11 stages" and "Eh_4 on 8 stages" mean U_5 = 0 and Uh_4 = 0. Here they follow from nu_11(f_5) != 0 and nu_8(q^2) != 0, both certified.
- The author's `certify.py`: the Cauchy estimates and the use of Brouwer's theorem are correct (read, not rerun). I did not recheck that the selected linear subsystems in `hp.py` imply the others, since the proof above does not use it.

## 7. Tests and negative controls (`certify_*.log`, `controls_small.log`, `identities.log`)

- 131 numbers certified nonzero for each method (smallest: 9.9e-3 and 2.6e-5). All nodes are different except the pairs (4,5), (6,7), (15,16).
- Not part of the proof: with the enclosures of the final coefficients (radius below 1e-262) all 7813 residuals contain 0, bounds 7.6e-268 and 1.8e-257. At order 13 all of the first 1000 trees exclude 0.
- Controls that must fail, and do:

| control (change 1e-40) | result |
|---|---|
| one coefficient of tL; center of step 1; center of step 2 | image and box disjoint: no zero in the box |
| c_10 after step 1, tableau built anyway | 1984 of 2048 caterpillars and 5744 of 5765 other trees exclude 0 |
| th, or h6, after step 2 | **0 of 2048 caterpillars**, 315 of 5765 other trees exclude 0, as Sections 4 and 5 predict |
| singular 2 x 2 systems | rejected by the solver |

- `ball.py`: 1.4 million random operations compared with rational arithmetic.
- The supervisor's tree program on `search/solutions/s19_p12_realization_small.txt`: 1.8e-102 at order 12 [N].

**Dimension of the family.** c_11, r_2 and c_2 are free. By the implicit function theorem the methods near each certified one contain a family with exactly these three parameters [P]+[I]; different parameters give different nodes. c_2 changes only A, not b or the other nodes.
For the small method the Jacobian of all 7813 conditions in the 190 coefficients has rank 187 in double precision (singular values 1.3e-9, then 2.6e-16) [N, `tangent.log`], so there are no other methods of order 12 nearby [N]. For the first method double precision does not decide the rank.

## 8. Lemmas 1 to 3 of the notes (not needed for existence)

Rederived by hand; correct [P], given the quoted lemmas (lem:onestep, "Opening", "Visible", (K), h = 0 for n = 19).
- *Lemma 1:* al != 0 is not written out; it follows as in PROOF_H0 (otherwise w_2 = w_3 = w_4 = 0). The exceptional case be = 3 works: a_1 = a_2 = 0, be'' = 0, be' = 4, c_8 = x.
- *Consequence (a):* wA = z gives x(k+1-be'') = c_6(k+3) for k = 1, 2, 3, so c_6 = x, against c_6 != x. (b), (c): correct.
- *Lemma 2:* the case phi_9 A = 0 is missing. Then phi_9 = ka d_0 on tP_5 and c_9 ka = 0, so phi_9(C-c_9) = 0 and phi_9 = 0 by (K). Before that one needs that a row on stages 2..8 that annihilates F_6 is a multiple of zeta_8: (al zeta_7 + be zeta_8)A = al w + be zeta_7 annihilates F_5 only if al = 0.
- *Lemma 3:* the dimension count in Section 4 of PROOF_H0 becomes 19 - 7 = 12 = 11 + 1, and the supports 2..8 and 12..18 give VAX = 0. Correct.

## 9. List of errors in the notes

No wrong statement found. Small omissions: the two in Section 8 (al != 0, phi_9 A = 0). Not checked: Section 5 (other solutions) except the method with max |a_ij| = 137.5, the counts [C] in Section 6, and Section 7.

## 10. Commands (one core, under 15 s each)

    python3 identities.py
    python3 certify.py ../../../search/solutions/s19_p12_realization_small.txt cert_s19_p12_small.txt     (the same with first)
    python3 certify.py ../../../search/solutions/s19_p12_realization_small.txt control NAME               (form shift1 shift2 node10 theta h6)
    python3 tangent.py ../../../search/solutions/s19_p12_realization_small.txt

`ball.py`: ball arithmetic, linear solver, Krawczyk's test. `halves.py`: Sections 2 to 4. `cert_*.txt`: decimals within 1e-109 of the exact methods. `tmp/`: scratch, not to be committed.
