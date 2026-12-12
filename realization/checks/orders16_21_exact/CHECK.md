# Check of two existence proofs: order 16 with 31 stages, order 21 with 52 stages

Date: 2026-12-08. One independent checker (an AI agent); nobody else has checked this file. Not peer reviewed, not formalized.
Checked: `cgpt/priority-work/README.md`, first two sections (written by ChatGPT), with `join16.py`, `trees16.py`, `rank16.py`, `tableau16.py` (A) and `opening5.py`, `chain21.py`, `join21.py`, `export21.py` (B).
Labels: [P] proved by hand (here or rederived here); [X] exact; [I] interval or ball arithmetic; [M] modulo primes; [N] numerical; [Q] quoted, not rechecked.

## 1. Verdicts

**(A) Correct.** There is an explicit Runge-Kutta method with 31 stages and real algebraic coefficients that satisfies the order conditions of all rooted trees of orders 1 to 16. Its order is exactly 16. My enclosure is within 4.5e-109 of the decimals in `search/solutions/s31_p16_realization_first.txt`.

**(B) Correct, with one small repair of the program's argument (Section 5), which does not change any number.** The same for order 21 with 52 stages; the order is exactly 21. My enclosure agrees with `search/solutions/s52_p21_cgpt.txt` to 4.4e-85 (difference divided by max(1, abs value)), the rounding of that file.

(B) uses Theorem E and Lemma B of `nonlinear/build/NOTES.md`. I read the proof of Theorem E for n = 10, e = 9 and found no error. Of the predictor I checked the exact output, not the derivation.

## 2. Notation

As in `../order15_28/CHECK.md` (below C15), Section 2: words in A and C, W_j, w^, J (integral from 0), B(g,f) = int_0^1 g(1-t)f(t)dt, F_j (columns of words of length <= j with polynomial 0), rows of order j with their functionals, Lemma A (one more stage), Lemma B (join). Primes: stages of the reflected half.
(A): z = s/c is the variable of the right half. v0, om = Jv0, as in C15, Section 4, with unit c. L: the four-dimensional space of polynomials in tP_6 killed by the functionals of the left stages 12, 13, 14. Z = {2,...,8,11}; K^Z: columns that are 0 outside Z. t_1, t_2: the two further directions of F_7. y_i: nodes of right stages. eta_i: their weights.
(B): q is the reversed physical time. Polynomials u = J^2 v0, b = g v0 and numbers L0, L1, L2 with sb - 2Jb = L0 u + L1 su + L2 Ju, in the unit of the opening. U(j): polynomials of degree <= j killed by all rows of order >= j. f_0..f_6: chain functionals, f_(i-1) = f_i((q-x_i) .). g_i = f_i J.

## 3. Claim (A), statement by statement

| statement | how it is established | result |
|---|---|---|
| the degree-14 polynomial gives lam_0 lam_2 = lam_1^2 | [X] `ident16.py` (1): it divides the numerator | right |
| left half, 14 stages, free ratio 1/3 | C15, Section 3 [P]. The nonzero numbers needed are certified by divisions and regular solves in `left_functionals`, `Half.add` (if one were 0, a pivot would contain 0); also in `b16.py` | right |
| right half, stages 1' to 13' | [X] `ident16.py` (2), (3): hypotheses of Lemma A hold identically in D, x6, x8, x10, w', w'' | right |
| U(7) after 13' is <om, z om, J om, y>, y = (z-w')(z-w'')v0, and Jy is in <om, z om, z^2 om, J om, J(z om), J^2 om> | [X] (4), (5); [P] by partial integration | right |
| ten visible equations: box 1e-80, contraction 1.5e-50 | [I] `join16.py`. All functions rational; strict inclusion | right |
| the determinant equation gives an h in L that kills om, z om, z^2 om, J om | [P]: the 3 x 3 minor of the rows om, z om, J om is regular, so z^2 om depends on them | right |
| functionals of 14' to 17' | [P]: 14': h as above, its node is the quotient of the values on zy and y. 15', 16': values 1, a, a^2 on om, z om, z^2 om and 0 on J om; a^2 = p1 a + p0 gives both nodes. 17': 0, 0, 1 on om, z om, J om, node X. With B(J^2 om, L) = B((s-X)J om, L) = 0 all hypotheses of Lemma A follow from J(z om) = zJ om - J^2 om | right |
| the four functionals B(.,h) come from a basis of L | [P]: normalization of the last coordinate, dual basis, and a, a' different (discriminant > 0 [I]) | right |
| all words of length <= 15 | [P]: left rows of order >= 6 separate P_6 and right rows of order >= 7 separate P_7 [I], so of the cuts (right l, left j), l+j <= 15, only l = 8, j = 7 remains. There the right kernel is orthogonal to L. Left and right nodes are disjoint [I]. The proof of C15, Lemma B, holds for 14+17 stages and length 15 if the right columns of length <= 14 span; they span at length 7 | right |
| spans at length 7 | [P]+[I]: right 9 + 8 = 17; left 10 + at least 4 = 14 | right |
| rho_i = 0 and b = 0 on Z; defects of length <= 8 continue to the right by -rho_i(left part)/eta_i | [P]: as C15, Section 5 (a) to (c); lengths 7+1+7 and 7+8 are <= 15 | right |
| F_2 = <e_2>, F_3 = <e_2,n>, F_6 = {v in K^Z: r_11 v = 0}, F_7 = K^Z + <t_1,t_2> | C15, Section 3 [P], ranks 7 and 10 [I] | right |
| n^2 is in F_6 | [P]: mixing the stages 4, 5 changes r_11 n^2 by -th (r_11)_5 n_4^2; divisors nonzero [I] | right |
| eight hidden equations: box 1e-70, uniform in the visible zero | [I]: the visible enclosures enter F(x0) and F' as intervals and Y is a fixed real matrix, so the inclusion holds for the exact visible parameters | right |
| they imply sum b t_p y = 0 for p = 1, 2 and all y in F_8 | [P]: y is 0 at stage 1, b and rho_i are 0 on Z, so only the five other left coordinates matter. t_1, t_2, ct_1, ct_2 and the last unit vector are a basis there [I]. The exact dimension of F_8 is not needed. rho_i(C-y_i)t_p = 0 (length 15), so the continuation of ct_p is c times that of t_p, and (t_2,ct_1) = (t_1,ct_2) | right |
| bA = b(1-C) | [P]: 0 on the right by consistency of the reflected half; on the left it annihilates the columns of length <= 7, which span | right |
| lemma for all trees with two defects (`one_more/order16_31/NOTES.md`, Section 5), not checked before | [P], rederived: b annihilates H_k for k <= 15; AH_(k-1) and cH_(k-1) are in H_k; the products (2,j), (3,3), (3..6,j), (7,7), (8,7) are complete for at most 15 vertices. K^Z in F_7 is used and holds | right |
| coefficients are real algebraic | [P]: regular isolated zeros of rational systems, one real square root | right |

`has0()` as an acceptance test occurs only in `tableau16.py`. That program compares with the stored decimals and is not part of the existence proof. In `rank16.py` the tests are of the form "does not contain 0". The support test uses intervals [0,0], which are exact.

## 4. Claim (A), own programs

`a16.py` (python-flint balls, 4000 bits) uses other equations.
- *Visible: 19 unknowns* d, x, k, y, w, al, be, w3, a3, b3, w4, a4, b4, c, D, X, e1, e2, t'. L = <P0, tP0, T_1, T_2>, P0 = product of (t-n) over the six live left nodes, T_p = interpolating polynomial of t_p. The determinant is replaced by B(z^2 om - e1 z om + e2 om - t' J om, L) = 0 (four equations).
- *Hidden:* let R^h be the right row with functional B(.,h), h in L, W = R^P0, V_p = R^(T_p). Then eta_i = W_i/P0(y_i) and eta_i(T_p(y_i) - t_p,i) = V_p,i [P: P0(C)1 and (T_p(C)-t_p) are 0 at the live left stages; the rows of words of length <= 7 are 0 on Z]. So sum b c^m t_p t_q = sum_right y_i^m V_p,i V_q,i/eta_i - int t^m T_p T_q, m = 0, 1. These six numbers are set to 0.
 The other two equations are t_p = 0 at stage 31. They suffice [P]: let K be in tP_7 with B(tP_6,K) = 0 and int K = 1. The column K(c) - e_31/b_31 satisfies the continuation rule, because the polynomial f_i of C15, Section 5, has the value delta_(i,1') at 0. Also sum b t_p K(c) = 0 (length 15). So its product with t_p is -t_p,31. It is independent of t_p, ct_p on the five live left stages [I].

| test | result |
|---|---|
| Krawczyk, 19 equations | box 1e-60 passed, norm 2.0e-45; box 1e-390 passed |
| Krawczyk, 8 equations, uniform | box 1e-70 passed, norm 1.1e-49; box 1e-330 passed; center within 3.5e-116 of the stored hidden parameters |
| minors for the ranks 7, 10 (left), 9 (right), functionals 7, 8, five live vectors | nonzero [I] |
| smallest abs eta_i; smallest left-right node distance | 2.27e-6; 3.8e-3 |
| dimensions of F_2..F_9 [N] | 1, 2, 3, 5, 7, 10, 13, 16; F_6 is 0 outside Z |
| all rooted trees by spans [N] | orders 1 to 16: defects <= 7.5e-594; order 17 fails |
| 17 b c^16 - 1 | -4.249297055e-7 [I], nonzero |

## 5. Claim (B), statement by statement

| statement | how it is established | result |
|---|---|---|
| opening: algebra Q[k]/(quintic)[T]/(T^2-disc) | [X] `open21.py`: the quintic is irreducible; the norm of disc is not a square in Q, so this is a field and nonzero elements are invertible. Equalities would carry over to the reals even without this. disc > 0 | right |
| zero tests in `opening5.py` | `abs` returns 0 or 1 by an exact test, and every threshold is a positive rational < 1, so `10**-n` and TOL are exact tests. No tolerance remains | right |
| all rows through length 9, with the extra row of degree 9; Az = Cz | [X] there by spans. [X] `open21.py`: all 1023 words one by one, own arithmetic | right |
| U(7), U(8), U(9) have dimensions 2, 5, 8 and are spanned by u, b; u, su, Ju, b, Jb; these five with their images under J and s | [X] both programs | right |
| identity for sb - 2Jb | [X] all coefficients. `chain21.py` solves five of them; the remaining one is covered by the exact test | right |
| stage 16': 1, y1, 0, b1, 0 on u, qu, Ju, b, Jb | [P]: the only condition is b1 = L1 + dL0/y1 | right |
| reduction: c = D+theta T+BN+beta E, qD = 2E+HN-theta y2 T, H+By1 = 0 | [P], rederived. Modulo U: qT = y2 T, qN = y1 N, qE = y4 E, qc = Xc up to later elements of the flag T, N, E, c, with y4 = y2+Hk3(1-y2/y1); J maps each element to later ones. U is in U(9) | right |
| stages 17' to 20' of order 9 | [P]: Lemma A with that flag | right |
| repeated node y1 at 16', 18' | [P], rederived: the entry is h(T)[1-(y2-y1)l(u)+(y2-y1)(1/(y1-y2)+l(u))] = 0 | right |
| the seven equations and the eliminations give the chain | [P]: f_0 = 0 on U by the choice of c, X, k1, k3, k4. g_1 = 0 on U: f_1J^2c = 0; g_1((q-X)c) = f_0(Jc)+(x_1-X)f_1(Jc)-f_1(J^2c) = 0; choice of b1; choice of k3, k4. g_2, g_3, g_4 are combinations of earlier f_i on U by the five equations. g_5, g_6: the matrix f_i(U_j), i, j <= 4, is regular [I] | right |
| Krawczyk, seven equations: box 1e-95, contraction 2.7e-64 | [I], uniform in the enclosure of k; ratios and x_1 are fixed rational numbers | right |
| predecessor rows from independent minors | exact because the combination exists [P], **if the number of pivots is the exact rank**: see the repair | repair |
| ten rows separate P_9 | [I] | right |
| (H1), (H2) of Theorem E | [P]: rho_i(C-x_i) = rho_(i-1), rho_1..rho_6 of order 10, rho_0 of order 9, I = 6 | right |
| (H3) | [I]: 26 entries of the last row nonzero; no reflected node is a mark | right |
| predictor: dense order 10, marks 0, 1 and three rational ratios | [X] their program: all 1205 trees at these ratios, in a number field of degree 8 (irreducible, checked), exact zero tests. [M] `pred21.py` | right |
| count | n = 10, e = 9 <= n, g = 5 marks, all existing stages, I = n+1-g = 6; p = n+e+2 = 21; 26+15+5+6 = 52 | right |

**Repair.** `join21.lin` skips a column when its pivot interval contains 0. This alone does not prove that the column is dependent. With too few pivots the solution of the minor need not be the exact combination, and `has0()` would not show it. The exact ranks are known from the kernel dimensions: (number of monomials) - (dimension of the kernel). `ranks21.py` logs all 32 systems; in every one the certified number of pivots equals the exact rank. So every minor gives the exact row. An assertion of these ranks in `join21.py` would make the program complete. My own program avoids the question by using only independent rows.

*Tolerances in the join.* `parts.join` (through `rigorous_join`) has the threshold 1e-38, also in the choice "z = rho/pi or z = 1". The second case does not occur: the smallest abs rho is 2.4e-11 and the smallest distance of a node from a mark 6.8e-3. The join gives the enclosure of the tableau and the defect at order 22. Existence follows from Theorem E without it.

## 6. Claim (B), own programs

`b21.py`: 24 unknowns d, a, x_2..x_6, y1, y2, b1, the four coefficients of c, X, k1, k3, k4 and six multipliers. The 24 equations are the conditions themselves (four for the nodes, 20 for f_0, g_1..g_4 on U), without elimination. Own stages, own join written from the text of Theorem E. The exact opening and predictor are taken from the authors' programs (`dump21.py`) and tested separately.

| test | result |
|---|---|
| Krawczyk, 24 equations | box 1e-95 passed, norm 2.1e-77; box 1e-380 passed |
| det f_i(U_j) | 1.0960e-31, nonzero [I] |
| equal nodes in the second part | (4,5), (6,7), (13,14), (12,15), (16,18); all others differ by at least 3.05e-3 |
| (H1), (H2), 300 random words [N] | 7.9e-734; control with one letter more 2.3e-10 |
| predictor, three primes near 2^61 [M] | dense rows and marks right for all trees through order 10; fails at order 11 |
| all rooted trees by spans [N] | orders 1 to 21: defects <= 2.1e-718; order 22 fails |
| 22 b c^21 - 1 | 2.064755705e-8 [I], nonzero |

## 7. Negative controls (`controls.py`)

Center shifted by 1e-40, or 1e-40 added to one equation: Krawczyk's test fails (three cases for (A); none was run for the 24 equations of (B)). One coefficient of each tableau changed by 1e-40: the span test fails at low orders. Unchanged tableaux read back from 320 and 310 digits: defects 1.2e-291 and 5.1e-272.

## 8. Versions, files that must be committed, what was not checked

SHA-1 (first 12 digits): join16 f336af84ac4c, trees16 129606b3f2ab, rank16 836d0eb0b189, tableau16 2e4fee192fb6, opening5 01b26746fa93, chain21 152ac9dd516f, export21 0934c10f2d49, join21 5162e1fbae79, search/solutions/s52_p21_cgpt.txt a3be16b97c47. `join21.py` was changed during the check (before: 14a5fe693f2e). The change adds optional arguments. The new version was read and rerun; it writes the same tableau, byte for byte. `README.md` was also changed (one added link in the part compared).
`opening5.py` needs `realization/moderate/explicit20to22/real.py`, which was not in the repository (identical to `moderate/explicit/real.py`).

Not checked: minimality or lower bounds; orders 14, 22, 23 in `cgpt/priority-work`; the derivation of the predictor; FINDINGS 112, 113, 122, 123; FLINT, sympy and the two older interval libraries (their code was read in part). My programs share the starting values and, for (B), the exact opening and predictor with the authors' programs.

## 9. Files and commands

`ball.py` (gradients, solver, Krawczyk on flint balls), `spans.py` (F_k, all trees). Logs: `logs/`. Python with python-flint and sympy; each run took about a minute or less on one core. COPY is a scratch copy of the repository, because the authors' programs write files. METHOD = `search/solutions/s31_p16_realization_first.txt`, CHAIN = `moderate/explicit20to22/data/s21_52_b1_1.json`.

    python ident16.py
    python a16.py METHOD a16.pkl 4000
    python b16.py a16.pkl METHOD 4000 s31_320.txt
    RK21_FIELD=field.so python dump21.py COPY opening.json predictor.json
    python open21.py opening.json
    python pred21.py predictor.json
    python b21.py CHAIN opening.json predictor.json ../../../search/solutions/s52_p21_cgpt.txt 3600 s52_310.txt
    python ranks21.py COPY
    python controls.py s31_320.txt s52_310.txt METHOD a16.pkl
