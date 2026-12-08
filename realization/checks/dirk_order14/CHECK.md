# Check of `realization/dirk/order14/NOTES.md` (order 14 with 20 stages, linear problems)

Date: 2026-12-08. One independent checker. Not peer reviewed, not formalized.
Labels: [P] proved by hand here (read line by line and rederived); [X] exact computation; [I] proved with interval arithmetic; [N] numerical; [Q] quoted, not checked here.
LOWER = `../../dirk/lower/NOTES.md`, UPPER = `../../dirk/upper/NOTES.md`. No code of the author is used. The only input is the decimal tableau, which gives starting values.

## Verdict

| | statement | verdict |
|---|---|---|
| 1 | A real DIRK tableau with 20 stages and c = A1 satisfies all 16383 caterpillar conditions of order 14 | **correct** [P]+[I], own certificate with another formulation (Section 1) |
| 1' | The minimum for linear problems over the reals is exactly 20 | **correct**, given LOWER, Theorem 11 [Q] (checked in `../dirk_lower/CHECK.md`) |
| 2 | Section 2: forced dimensions, both ends of type O, F_2 = 0; Theorem 2 | **correct** [P]; one sentence is imprecise (E1) |
| 3 | Theorem 3: at least 7 stages, and H = <h,hC> for exactly 7 | **correct** [P] |
| 4 | Lemma 4, and the "simple sufficient structure" | **correct** [P] |

I found no wrong result and no gap that needs repair. Small corrections are in Section 5. The result is for linear problems only, as the notes say; the method has classical order 6 [N].

## 1. The 20-stage tableau

**Formulation.** Basis e_j = t^j/j!, so Je_j = e_{j+1}, te_j = (j+1)e_{j+1}, and B(e_i,e_k) = int (1-t)^i/i! t^k/k! dt = 1/(i+k+1)!.

**Lemma 1 (a half from its structure constants) [P].** *Let r_1, ..., r_10 have orders j_s and functionals nu_s on P_{j_s}: r_1 = origin row (nu_1(f) = f(0), every order), nu_s(1) = 0 for s >= 2. Let numbers k_s, x_s, G_si, M_si (2 <= i < s, only i with j_i >= j_s-1) satisfy for 1 <= j <= j_s-1*
 (J) nu_s(Je_j) = k_s nu_s(e_j) + sum G_si nu_i(e_j), (T) nu_s(te_j) = x_s nu_s(e_j) + sum M_si nu_i(e_j).
*Let AA, CC be the lower triangular matrices with these coefficients, diagonals k_s and x_s, first column nu_s(t), first row 0, and z = e_1. Then row s of w(AA,CC)z is nu_s(w^) for |w| <= j_s.*
Proof. Induction on |w|. For f = 1 both equations hold because of the first column. QED
If the x_s are distinct, CC = T^{-1} diag(x) T with T lower triangular. This gives a lower triangular A, a diagonal C and eta = Tz, with A eta = C eta. If all eta_s != 0, scaling gives eta = 1. A polynomial in U(j) is annihilated by all nu_s with j_s >= j. Call this common kernel Ker_j.

**One half.** j_s = 2,3,4,5,5,6,6,7,7 for s = 2..10; k_5 = k_7 = k_9 = 0.
- *Stages 2 to 5* [P]. Let a_j = nu_5(e_j), (j+1-th)a_{j+1} = xi a_j, j <= 4. With nu_4 = (a_2,..,a_5): r_5A = r_4, r_5C = xi r_5 + th r_4. For arbitrary k_3, k_4: r_4A = k_4r_4 + r_3 and r_4C = (xi+(th-1)k_4)r_4 + (th-1)r_3 define nu_3 consistently. r_3A = k_3r_3+r_2 defines nu_2, and x_3, M_32 solve a 2x2 system; k_2 = nu_2(e_2)/nu_2(e_1), x_2 = 2k_2. So k_3, k_4 are free and do not enter the rest, as claimed.
- *Stages 6 to 10*: (J) and (T), where r_s uses the rows {5,4}, {5,6}, {5,6,7}, {7,8}, {7,8,9}.
- *Count* (unknowns minus equations minus changes of basis): 4 (stages 2-5), 1, 1, 2, 0, 1. This agrees with the table in Section 4 of the notes; 7 relevant parameters per half.
- *One equation (T_j) is superfluous for s = 7 and for s = 9* [P]. Put g = r_sA, M = sum M_si r_i. By (J), the residual of (T_{i+1}) is the value at e_i of D = gC + gA - x_s g - MA. D is a combination of nu_4, nu_5, nu_6 on e_1..e_4 (s = 7), of nu_5..nu_8 on e_1..e_5 (s = 9). If D vanishes at all these e_i but one, and the corresponding 3x3 (4x4) minor is not 0, then D = 0.
- *Kernels.* Ker_6 is spanned by two unknown vectors u, v with nu_s(u) = nu_s(v) = 0, s = 7..10. J Ker_6 and t Ker_6 are in Ker_7 by (J), (T) for s = 9, 10.

**Joining [P].** The second half is transposed and reversed, with its own unknowns. UPPER, Theorem 3, was rederived (consistency of sigma, solvability on a complement, sigma(A-C) = 0, which uses z1 != 0). Its condition (O) is Ker_j orthogonal to Ker'_{13-j}. If Ker_5 = Ker'_5 = 0, only j = 6, 7 are left. If U+JU+tU = Ker_7 for U = Ker_6 (dimension 5) at both ends, the 12 numbers X = B(v,u), Y = B(v,Ju), Z = B(v,tu) are enough, because B(Jv,u) = B(v,Ju) and B(tv,u) = B(v,u)-B(v,tu).
*Eight of them suffice:* the relation sum (al_i u_i + be_i Ju_i + ga_i tu_i) = 0 in Ker_7 gives two linear relations between the 12 numbers, the reflected one two more. If the 4x4 matrix of these relations for the other four numbers is nonsingular, they vanish too. So the logic of Section 4 of the notes is right.

**The system.** All equations are quadratic, with rational coefficients: 2 x 62 for the halves and 8 pairings, 132 equations in 164 unknowns. The difference 32 is 2 x 13 for changes of basis and 6 for the family. 32 unknowns are fixed at rational values.

**Certificate [I]** (`certify.py`, `certify.log`, 19 s, own ball arithmetic `ball.py` with 1000 bits; 79876 random operations compared with rational arithmetic).
- Krawczyk's test: box radius 1e-70, image radius 5.3e-126, contraction 5.3e-56. So there is a unique real zero in the box.
- At the zero the following are certified to be nonzero (smallest absolute values):

| hypothesis | value |
|---|---|
| minors for the superfluous equations, stages 7 and 9 | 4.8e-5, 5.6e-9 |
| Ker_5 = 0; dim Ker_6 = 2; dim Ker_7 = 5; dim(U+JU+tU) = 5 (minors) | 2.4e-11, 5.0e-7, 1.1e-2, 2.0e-6 |
| denominators for stages 2, 3 | 4.4e-3, 3.6e-4 |
| node differences in a half / between the halves | 0.0137 / 0.0131 |
| eta in its own half (before scaling) | 3.2e-3 |
| 4x4 determinant for the other four pairings | 0.0625 |
| eta in the second half of the joined tableau | 1.5e-5 |

- *eta in the second half* [P]+[I]. Let b2 = 1, and let u_i be a combination of words of length <= 6 with b2 u_i(A2,C2) = e_i (it exists: a 10x10 matrix is nonsingular). In the joined tableau b u_i = (rho_i, e_i). Let y_i be the node. Then rho_i(C1-y_i) phi(v) = <u_i^ (t-y_i)v^> for |v| <= 6 (total length 13), where phi(v) is the column of v in the first half; ten such columns span, so rho_i is determined and eta_i = <u_i^> - rho_i 1. So the joined tableau is unique, and the enclosures contain the tableau of Theorem 3. The same equations give the block A21 and b1. After scaling, eta = 1 and c = A1.

*Not used in the proof:* with the enclosures of all entries (widest 1.1e-90) the 16383 residuals contain 0, with radius at most 1.5e-93; all 16384 residuals of length 14 exclude 0, so the order is exactly 14 [I]. The largest difference from the author's decimal file is 5e-78 (the fixed unknowns are rounded values from that file).

**Controls that must fail, and do** (`controls.log`): center shifted by 1e-60; one coefficient of a pairing changed by 1e-60 after Newton's method; the four numbers X declared superfluous (their 4x4 determinant is always 0); a node of the second half set equal to one of the first; two entries of one row changed by 1e-60 with the row sum kept (16356 of 16383 conditions exclude 0); order 15.

**The decimal file** (`tableau_test.py`, `tableau_test.log`) [N]: lower triangular, 20 stages; all 16383 words of length <= 13 have residuals at most 2.96e-90; all 16384 words of length 14 fail; max |a| = 4.98e4, max |b| = 6.68. This agrees with the notes.

**The author's certificate.** Read; it has the same logic with eliminated functionals. The rank arguments (one vector left out at stages 7 and 9 because (t-x)Ju is in JU(j-1); its coefficient is certified to be nonzero) are right. A run gives the stored log exactly. I did not test its interval code separately.

## 2. Section 2 and Theorem 2

A tableau with 20 stages is minimal by Theorem 11, so Lemma 1 of LOWER and its consequences apply.
- *Types* [P]: one O or N,N gives at least 5*7-14 = 21. *Dimensions*: 20 >= 8+d_7+dh_6 >= 8+7+5, and reflected. d_6 >= d_3+4: each step is at least one (Lemma 4(d)) and the steps at 3, 4, 5 are not all one (Lemma D(ii)). So d_3 = 1; F_2 != 0 would give d_3 >= 2. The elements A eta - C eta and 2AC eta - C^2 eta of F_2 vanish. The three dimension sequences are all that is possible.
- *Ends, directly for eta = 1* [P]: Ac = c^2/2 at stage 1 gives a_11 = 0, so stage 1 is the origin **without any change of basis**. At stage 2: c_2 = 0 or c_2 = 2a_22. If c_2 = 0, all words of length >= 1 vanish at stages 1 and 2, and e_1-e_2 annihilates all columns, against minimality. So c_2 = 2a_22 != 0. At the other end in the same way: b_20 != 0, a_{20,20} = 0, c_20 = 1, b_19 != 0, 1-c_19 = 2a_{19,19} != 0.
- *Theorem 2* [P]: every step is right. With |.| for numbers of pivots, dim U_7(s) + dim W_6(s) = 12 - 5 + [r > s]. The annihilator of W_6(s) in tP_6 has dimension 7 - dim W_6(s), since the Gram matrix for the weight t(1-t) on P_5 is rational and nonsingular. So [r > s] = 0 for s = 1, r = 1, and equality holds at all cuts. K spans the annihilator of tP_5.
- *Step relations, classes* [P]: F_6 is orthogonal to Fh_7 and F_7 to Fh_6, only b and d can overlap; 18 = 14-o+(4+o). piv(E_6) is the complement of piv(Fh_7) and stage 20 (reflected statement r = 1). So U_6 drops at x and at b without d, U_7 at x and at d without b (and at stage 20).
- *On the tableau* (`structure.py`, `structure.log`) [N]: d = dh = 0,0,0,1,2,3,5,7; stage 1 is the missed one; sums 7 at all 19 cuts for both pairs; classes aaaaa bb xxxx dd ccccc; |Ac-c^2/2| <= 2.4e-86. Smallest accepted pivot 4.7e-7, largest rejected 3.1e-84.
- Not checked: the calibration with Zhang's order 12 method.

## 3. Theorem 3

Correct [P]. The critical points:
- *Hermite lemma, without a determinant:* let f in tP_5 and F = Jf, so t^2 divides F and deg F <= 7. If F(y_i) = F'(y_i) = 0 for three distinct nonzero y_i, the polynomial t^2 prod (t-y_i)^2 of degree 8 divides F, so F = 0. Six independent functionals on a space of dimension 6. It holds in every characteristic 0 field.
- *Entries:* x - f(C)1 is in F_6 for x in E_6 with polynomial f, so x_i = f(c_i) at live stages and hx = (h1)f(c*) for an eigenrow in H.
- *Enough nodes:* rows orthogonal to F_6 are sums of live unit rows and an element of H, because F_6 is supported on S. Their functionals span the dual of P_6, of dimension 7, and dim H <= 2. So the live stages have at least 5 distinct nodes, at least 4 of them nonzero.
- *Only three nodes occur in rA:* evaluation rows with different nodes have different positions (the node is the node of the last stage in the support). Rows at or before the third position have one of the nodes 0, y_1, y_2, y_3. rA ends where r ends or before. Its live part consists of unit rows there. Its part on S is in H; if it is in the span of eigenrows, its component for each eigenvalue is a projection of it (C is diagonal), so it is an eigenrow in H and does not end later. Nodes 0 and eigenrows with h1 = 0 contribute 0 on tP_5.
- *Equal nodes:* r uses one row per node. Several live stages or eigenrows with the same node in rA only add up to one coefficient of f(y_i). The argument needs only that the coefficients on the side of Jf are not all 0, and e1 != 0 for each evaluation row e.
- *r(Ax):* Ax - (Jf)(C)1 is in F_7, and r is orthogonal to F_7.
- *Conditions:* the rows on S orthogonal to F_6+CF_6 are exactly H1, so dim(F_6+CF_6) = |S|-dim H1. Evaluation rows are orthogonal to it (an eigenrow in H is in H1). At most 7-|S|+dim H1 conditions remain for F_7, then dim(H/eigenrows) conditions for rA. Three unknowns, so a total of 2 is enough.
- *Cases:* |S| = 5: 2+0; |S| = 6: 1+1 or 2+0; |S| = 7: 0+2, 1+1, 2+0. Complete, since eigenrows in H are in H1. If H1 = <h> without an eigenrow, the total is 3, hC is in H and not a multiple of h, so H = <h,hC>.

At order 13 with 18 stages d_7 = 8 (`../dirk_lower/CHECK.md`), so for |S| = 5 three conditions remain and there is no contradiction with Zhang's method. For the 20-stage tableau found here |S| = 19 [N].

## 4. Lemma 4 and the sufficient structure

- *Fn_6 = F_6* [P]: bw times a forest of degree <= 6, |w| <= 7, is a tree of order <= 14. Ann(Eh_7) has dimension 20-15 = 5 = dim F_6.
- *Fn_7 = F_7* [P]: needs that e_1 is not in Eh_6. This is r = 1 in Theorem 2 (or: a weight omega of degree <= 6 with <omega tg> = 0 for all g in P_6 is 0). Then Ann has dimension 20-13 = 7.
- *(b_i y_i) in Fh_6* [P]: yx is a combination of forests of degree <= 13 with polynomial 0. Ann(E_7) has dimension 5 = dim Fh_6.
- m^2 in F_6 and cm^2 in F_7 follow. For the tableau, bm^2 = -1.4e-4 and m^2 is not in F_6 [N]; 3 of 48 trees of order 7 fail, none of order <= 6 [N].
- *F_6 = span(e_2..e_6) implies order 14 for all trees* [P]: by induction every forest of degree k <= 13 has an error in F_k. Terms with one error factor are words applied to it. A product of two errors at stages 2..6 has degree >= 6 and is in F_6; at the other stages errors start at degree 7, so it has degree >= 14. (The remark on rows bw is not needed.)
- Section 8 (Lobatto nodes if F_7 vanishes at the live stages) [P]: 20 is a pivot of E_7 and not of F_7, so e_20 is in E_7 and its polynomial is a nonzero multiple of K. Correct.

## 5. Errors and remarks

None changes a result.
- **E1.** Theorem 2, "The same with U_6(s), W_7(s)": K has degree 7 and cannot be in U_6(s). It should say: the reflected statement, that is W_7(s) is the annihilator of U_6(s) in tP_6, and K is in W_7(s).
- **E2.** Section 3 quotes Theorem 3 of UPPER without the hypothesis z1 != 0 (true here). "Its proof uses only that the diagonal blocks have no common node" should include it.
- **E3.** Section 4: U(7) = U+JU+tU is not automatic. It is certified for this zero, and the sentence should say "if dim(U+JU+tU) = 5 at both ends".
- **E4.** The log of the author's `certify.py` calls the functionals nu6 and nu8; they are nu_7 and nu_9 in the notes.
- **Could be stated more strongly.** The 6-parameter family is labeled [N]; near the certified zero it follows from the nonsingular derivative in Krawczyk's test [I]. Theorem 2 needs no normalization if eta = 1 (Section 2).
- **Strength.** "Exactly 20 over the reals" is for linear problems and rests on LOWER, Theorem 11. "Cannot give order 14" in Result 4 is right for |S| = 5 and 6. The statement about |S| = 7 and more is correctly called open. No statement is too strong.
- **Not checked:** the searches, `calib13.py`, the table entries "root of a quadratic / cubic", the numerical counterpart of Theorem 3, the counts labeled [C], and the statements on Zhang's methods.

## 6. Files and commands (this directory; one core, at most 20 s each)

    python3 ball.py                                                          # ball.log
    python3 tableau_test.py ../../dirk/order14/methods/lin14_s20.txt         # tableau_test.log
    python3 start.py ../../dirk/order14/methods/lin14_s20.txt start.json     # start.json must not exist
    python3 -W ignore certify.py                                             # certify.log
    python3 -W ignore certify.py MODE       # shift, pairing, dropped, node, perturb, order15 must fail: controls.log
    python3 structure.py ../../dirk/order14/methods/lin14_s20.txt            # structure.log

numpy and scipy are used only to choose rows, columns and pivots; every choice is verified with balls.
