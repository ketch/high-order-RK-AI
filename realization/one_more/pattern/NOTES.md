# From "n stages are impossible" to n+1 stages: splitting a method into two halves

Date: 2026-12-08. Not peer reviewed, not formalized.
**Checked independently (`../../checks/one_more_pattern/CHECK.md`):** Theorem J is correct, and its spanning condition is not needed. The check proves, with interval arithmetic, that exact real methods (eta = 1, c = A1) exist near both stored tableaux: order 13 with 22 stages and order 14 with 25 stages, for linear problems. This replaces the weaker labels in results 2 and 3 below. Not checked: the 24-stage searches and the recipe at orders 9 to 11.
Labels: [P] proved here; [I] certified with interval arithmetic; [X] computed exactly; [N] numerical; [Q] quoted; [C] conjecture or heuristic.

## Results

1. **[P] Splitting criterion (Section 2).** A method for linear problems (caterpillar conditions) with given first n1 and last n2 stages exists if and only if two families of residual polynomials are orthogonal ("if" under the hypothesis that the two parts have no common node).
2. **Order 13 needs exactly 22 stages for linear problems y' = M(t)y.** The lower bound 22 is [Q] (`../../growth/PROOF.md`). Existence over the reals: [P]+[I] for generalized tableaux (A, C, eta, b). For an ordinary tableau (eta = 1): [N], `methods/cat13_s22.txt`, all 8191 conditions with errors below 2e-57; max |a_ij| = 231.
3. **[N] Order 14 with 25 stages for linear problems,** `methods/cat14_s25.txt`, all 16383 conditions, errors below 6e-58. Coefficients up to 1.8e10. The lower bound is 24 [Q].
4. Order 14 with 24 stages: **open.** One half exists [N], so the opening alone gives no contradiction. The two halves together give 12 equations for 12 unknowns in the branch studied; 411 starts found no solution [N]. This is weak evidence, not a proof.
5. **Nothing new for nonlinear problems.** Both tableaux have classical order 6 only: 3 of the 48 trees of order 7 fail [N]. Zhang's nonlinear counts 23 and 26 [Q, not checked] are not improved.

## 1. Known minimal methods [N] (`spaces.py`, `split_test.py`)

Notation of `writeup/proof/short_proofs.tex`; d_k = dim F_k, dh_k = dim hat-F_k. Multiprecision; accepted and rejected remainders in every rank decision are separated by at least 19 orders of magnitude (`spaces.log`).

| method | h | d_2, d_3, ... | dh_2, dh_3, ... | count, with equality |
|---|---|---|---|---|
| Cooper-Verner and the rational method (8,11) | 0 | 1,2,4,6,8 | 1,2,4,6,8 | (5+4)+2 |
| Moenius, Khashin (9,13) | 0 | 1,2,4,6,8 | 1,2,3,6,8 | (5+4)+1+3 |
| stored "typeA" (9,13) | 0 | 1,2,3,5,8 | 1,2,4,6,8 | (5+3)+1+4 |
| Stepanov (10,15) | 0 | 1,2,4,6,8 | 1,2,3,5,8 | (6+6)+3 |
| Zhang (11,17) | 0 | 1,2,3,5,8 | 1,2,3,5,8 | (6+5)+1+5 |

(The Cooper-Verner coefficients were written down from memory and not compared with the paper. They satisfy all 200 conditions of order 8 with errors below 3e-74 [N].)
**The spare dimension is always used: every count holds with equality.** In all these methods the pivots of F_k are the first d_k stages after stage 1.

*Which step of the nonexistence proof fails.*
- **Order 8.** With 10 stages d_4 = 3 is forced, so c_4 = c_5, and the row v on stages 1..5 is a multiple of u_4 (evaluation at c). With 11 stages d_4 = 4: the opening lemma does not apply, and v reaches stage 6. No nodes have to coincide. The scalar equation that remains has free parameters (Section 4).
- **Order 9.** With 12 stages d_4 = dh_4 = 3, and v A^2 x = 0 contradicts -<sigma^2 theta^2> < 0. With 13 stages one of d_4, dh_4 is 4. So the special row or column exists at one end only, and the supports overlap in three stages.
- **Order 10.** With 14 stages d_4 = dh_4 = 3, which forces c_6 = c_7 and c_8 = c_9 and then a contradiction. Stepanov's method has d_4 = 4, d_5 = 6 at one end and 3, 5 at the other.
- **Order 11.** Here the bound 17 comes from counting alone, and 17 stages have no spare dimension. Both ends have the opening with c_4 = c_5. There is no further obstruction.

## 2. The splitting criterion

**Setting.** A left system (A1, C1, z1) with n1 stages: A1 strictly lower triangular, C1 diagonal, A1 z1 = C1 z1. A right system (A2, C2, b2) with n2 stages. W_j: combinations of words of length <= j in two letters; w^ is the column polynomial of w, and u~ the row polynomial of u. Put
 N_j = {w in W_j : w(A1,C1) z1 = 0}, U_j = {w^ : w in N_j};  Nh_l = {u in W_l : b2 u(A2,C2) = 0}, Uh_l = {u~ : u in Nh_l}.
So U_j are the polynomials of the columns in E_j that vanish on the first n1 stages, and Uh_l the weights of the rows in hat-E_l that vanish on the last n2 stages.

**Theorem J [P].** *(a) If a tableau of order p (caterpillar conditions) has these first n1 and last n2 stages, then <Uh_l, U_j> = 0 for j+l <= p-1.
(b) Conversely, let this hold, let the two systems have no common node, and let the rows b2 u(A2,C2), |u| <= p-2, span K^{n2}. Then there are A21, b1 and z2 such that A = [[A1,0],[A21,A2]], C = diag(C1,C2), eta = (z1,z2), b = (b1,b2) is a generalized tableau of order p with n1+n2 stages.*

*Proof.* (a) Let w in N_j and u in Nh_l. The column w eta vanishes on the first part and the row b u on the second, so 0 = (bu)(w eta) = <u~ w^>.
(b) Let B(u,v) = <u~ v^> for |u|+|v| <= p-1. Then B(uL,v) = B(u,Lv) for both letters L. Choose a basis of W adapted to the filtration W_l and to the kernel Nh of u -> b2 u(A2,C2), and one adapted to W_j and the kernel N of v -> v(A1,C1)z1. B vanishes on Nh_l x N_j, so B = B1 + B2 in total degree <= p-1, where B1(u,v) depends on v only through v(A1,C1)z1, and B2(u,v) depends on u only through b2 u(A2,C2).
For |u|+|v| <= p-2 put D_L(u,v) = B2(u,Lv) - B2(uL,v) = B1(uL,v) - B1(u,Lv). The first form depends on u only through b2 u, the second on v only through v z1. With the adapted bases there is a matrix R_L with D_L(u,v) = (b2 u) R_L (v z1). Let b1 and z2 satisfy B1(1,w) = b1 (w z1) and B2(w,1) = (b2 w) z2.
For a word w the sum of D_L(u,v) over all factorizations w = uLv telescopes to B2(1,w) - B2(w,1). Hence
 <w^> = B1(1,w) + B2(1,w) = b1 w z1 + b2 w z2 + sum over w = uLv of b2 u R_L v z1.
The right side is b' w(A',C') eta' for the block matrices with the lower left blocks R_A, R_C.
*A'eta' = C'eta':* for |u| <= p-2, (b2 u)(R_A z1 + A2 z2 - R_C z1 - C2 z2) = B2(u, A-C). The word combination A-C is in N_1 and has polynomial J1-t = 0, so B2(u,A-C) = B(u,A-C) - B1(u,A-C) = 0. These rows span.
*C':* the diagonal blocks have no common eigenvalue, so a change of basis [[1,0],[X,1]] makes C' diagonal. It keeps A' strictly lower triangular with the same diagonal blocks. QED

For U_e = 0, Uh_e' = 0 and p = e+e'+2 this is Theorem 2 of `../../quadratic/construct/NOTES.md`. Part (a) was tested on the seven known methods at every split: |<Uh,U>| < 2e-24 (35-digit data), otherwise below 1e-104 except for the 30-digit data of Moenius (1e-25) [N].

**The recipe.** A stage of order j with node x and functional nu can be added to a half iff nu vanishes on JU_{j-1} + (t-x)U_{j-1} [Q, `../../quadratic/lower/NOTES.md`, Lemma 1, for a new node x]. So: take at both ends the orders of the stages that the count forces, keep their nodes and functionals as parameters, and solve <Uh_l,U_j> = 0.

**Old nodes.** If JU_{j-1} + (t-x)U_{j-1} is all of U_j for general x, the node must be a root of a determinant. In random examples modulo 2^61-1 (`leftgame.py`, `tmp/ex1.py`, `tmp/ex2.py`) [X] the roots are
 order 4 after 1,2,3: 0 and the last node; order 6 after 1,2,3,4,4,5,5: 0, the last node and **a new one**; first order 7 after ...,6,6: 0, the last node and **a new one**; second order 7: 0 and the last two nodes only.
A root at an old node gives a Jordan block of C unless one more equation holds. This is the mechanism behind c_4 = c_5 in the nonexistence proofs.

**Number of parameters.** Counting parameters minus equations gives 12, 13, 13 for (9,13), (10,15), (11,17), equal to the dimensions of the tangent spaces of the caterpillar conditions at the known methods [N, `tangent.py`]. For (8,11) the count gives 11 and the tangent spaces have dimension 13 and 14; I did not explain this. The count is a heuristic: it is also positive for (8,10), (9,12), (10,14), which are impossible [Q].

## 3. Orders 13 and 14 (linear problems)

**Order 13, 22 stages.** The count forces, for h = 0, d_5 = dh_5 = 5 and d_6 = dh_6 = 7 [Q]. Each half has 11 stages: stage 1 and the orders 1,2,3,4,4,5,5,6,6,6, with the opening c_4 = c_5 = c. Then U_5 = 0 and dim U_6 = 3, and the criterion is <Uh_6,U_6> = 0: 9 equations, 8 parameters per half that matter. If the second half is the reflection of the first, the form <f(1-t)g(t)> is symmetric, with signature (3,3) on tP_5, and 6 equations for 8 parameters remain.
- `build13.py`: solution with c = 0.4640, further nodes 0.7756, 1.1327, 1.4842, 0.7085, 1.9611, -0.5334. Residual 3e-72 [N].
- `certify13.py` [I]: Krawczyk's test for 7 equations in 7 variables succeeds (radius 1e-40, image 1.4e-44). It also certifies dim U_6 = 3, U_5 = 0, distinct nodes in the half (c counted once) and no common node of the two halves. A centre shifted by 1e-36 is rejected. An earlier run with radius 1e-25 failed because of interval overestimation.
- With Theorem J this gives a real generalized tableau of order 13 with 22 stages. *Used without a separate interval check:* the spanning condition in (b); numerically the rows with |u| <= 5 already span (smallest accepted remainder 7.5e-6, largest rejected 4e-58).
- `finish13.py`: the tableau. At the reflected stage 2, eta = 0. *Repair:* give this stage the node of an earlier stage q of the second half and replace x_s by x_s + x_q; this commutes with C.
- The finished tableau has h = 0, d = dh = 0,1,2,3,5,7,10,13,15,17,19,20 (k = 1..12) [N], as the count requires.
- A second solution (`tmp/start13.npy`) has a Jacobian of rank 6 instead of 7. It was not used.

**Order 14, 25 stages.** Two reflected halves with 12 stages (orders 1,2,3,4,4,5,5,6,6,6,7) and a middle stage with node 1/2 and functional <v(1-t) f>, v in U_6. With S0, S1, S2 = <f(1-t)g>, <f(1-t)tg>, <f(1-t)Jg> on the two-dimensional U_6 the conditions are det S0 = 0, S1 = S1^T, S2 = 0: 5 equations, 9 parameters (`sym25.py`, `hp.py`). Solved to 3e-73 [N]; no interval certificate. 1 success in about 210 starts; `sym25.py 1 50` alone finds none. The successful start used a wider spread of the starting values, and its result is stored in `start25.npy`.

**Order 14, 24 stages.** The count forces h = 0 and d_5, d_6, d_7 = 5, 7, 9 at both ends [Q]. Orders of a half: 1,2,3,4,4,5,5,6,6,7,7.
- The second stage of order 7 must have an old node, which costs one equation per half. This equation has nondegenerate zeros [N, `half14.py`]. So a system with d_7 = 9 and all functionals of degree 7 appears to exist with 17 stages (18 in `../../nonlinear/build/NOTES.md`). I did not build it as a tableau.
- Both halves: 10 orthogonality conditions and 2 node equations, 12 unknowns; 7 conditions against 5 parameters in the symmetric case. `run24.py`: 411 starts, three choices of old nodes, smallest residual 0.1.
- *Not covered:* openings with d_4 = 4; the node 0; the old root instead of the new one at the first stage of order 7; other orders of the stages. A contradiction would have to treat all of them.

Discarded runs: the first 24-stage runs of `join14np.py` used a wrong dimension at order 4 and prove nothing (`selftest14.py` now tests this). Newton's method for the nonsymmetric systems (13,22) and (14,25) did not converge from random starts (about 120 and 38 starts), although solutions of the first exist.

## 4. Orders 8 to 11 from the recipe

**Order 8, 11 stages: one scalar equation.** Left: evaluations of order 3 at al = 3a/2 and be, so U_3 is spanned by u = t(t-al)(t-be). Right, reflected in the same way: uh = (1-t)(t-p)(t-q). One more stage on the left with the functional <f uh>. The criterion reduces to
 **<uh Ju> = 0, node y = <t u uh>/<u uh>, <u uh> != 0.**
The equation is linear in q. Example [X]: al = 1/2, be = 4/5, p = 2/5 give q = 53/44, y = 256/1679. The joined tableau `methods/model8_s11.txt` satisfies all 200 conditions of rooted trees up to order 8 [N, errors below 1e-63]. This is the choice of the extra node in `cgpt/lower-bound-slack-constructions.md` with I = 1, derived here from Theorem J.

**Orders 9, 10, 11** (`recipe_low.py`, double precision, short calibration) [N]: 3 equations with 11 parameters (58 of 116 starts solved), 6 with 15 (3 of 32), 6 with 13 (3 of 34). Only the reduced systems were solved; I did not build these tableaux or test trees.

## 5. Nonlinear problems

Not solved. The criterion uses only words in A and C. With branching trees the products of residual columns are further conditions. At order 8 they hold for the evaluations chosen above. At orders 13 and 14 general functionals are needed at orders 5 to 7, and the conditions fail from order 7 on. I did not set up a reduced system for all trees.

## 6. Files and commands (one core, under a minute each unless noted)

    python3 spaces.py; python3 split_test.py; python3 tangent.py; python3 recipe_low.py 14
    python3 order8_hand.py; python3 trees.py methods/model8_s11.txt 8
    python3 build13.py 1 4 x; python3 finish13.py tmp/half13.pkl methods/cat13_s22.txt 13; python3 certify13.py theta13.txt
    python3 sym25.py 1 50; python3 hp.py 14_25 start25.npy methods/cat14_s25.txt
    python3 check_cat.py methods/cat13_s22.txt 13; python3 perturb_check.py methods/cat13_s22.txt 13      (the same for cat14_s25, 14)
    python3 trees.py methods/cat13_s22.txt 9; python3 selftest14.py; python3 half14.py 1 12; python3 run24.py 1 54

`check_cat.py`, `perturb_check.py` and `trees.py` read only the tableau files and share no code with the construction. No job was run on the workstation: the cores assigned to this task were in use by another task.

## 7. What a checker should look at first

(i) Theorem J (b): the splitting B = B1 + B2 in total degree <= p-1, the existence of R_L, and the spanning condition. (ii) `certify13.py`: that its seven equations are the reduced system, in particular the functional of stage 9. (iii) An own test of `methods/cat13_s22.txt` and `methods/cat14_s25.txt`.
