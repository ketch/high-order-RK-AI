# Order 13 with 22 stages, all rooted trees

Date: 2026-12-08. Status: **a method was found.** Numerically certain (Section 3). The existence of an exact method is proved, and this note was checked, in `../../checks/order13_nonlinear/CHECK.md` (see the supervisor's line below; FINDINGS 71).

**Result [N].** *An explicit Runge-Kutta method with 22 stages satisfies all 20,299 order conditions of orders 1 to 13 (all rooted trees):* `search/solutions/s22_p13_realization_first.txt`, 110 digits. D. K. Zhang states 23 stages. The lower bound is 22 [Q, `../../growth/PROOF.md`], so once existence is certified, 22 is the minimum at order 13.
**Added by the supervisor:** Lemma 1 is confirmed and the existence of an exact method is proved in `../../checks/order13_nonlinear/CHECK.md`, which lists a few omissions here (its Section 8; no statement is wrong).
Labels: [P] proved here; [X] exact computation; [I] interval arithmetic; [N] numerical; [Q] quoted; [C] heuristic count.
Notation: `../order12_nonlinear/NOTES.md`, `../../checks/one_more_order12_nonlinear/CHECK.md`, `../pattern/NOTES.md`. E_k, F_k: columns of words of length <= k, and those with polynomial 0. Fn_k: the same for forests with at most k vertices. Primes: reflected stages 1'..11' (stage i' is stage 23-i). <f>: integral over [0,1].
D_m, d_m: f -> f^(m)(C), f^(m)(0). P_k: polynomials of degree <= k. J: integral from 0. r_i' (right stages): the row of hat-E_5 that is the unit row e_i' on the right half; P_i' its weight, a polynomial in s = 1-x.

## 1. What all trees force [P, given the quoted dimensions; case h = 0]

dim F_5 = dim hat-F_5 = 5, dim F_6 = dim hat-F_6 = 7 [Q]; hat-F_6 = Ann(E_6 + K e_22), F_6 = Ann(hat-E_6 + K e_1^T).
- Fn_6 = F_6: a row of hat-E_6 times a column of Fn_6 is a combination of conditions of order <= 13 with value 0. Fn_5 = F_5: otherwise dim Fn_6 - dim Fn_5 <= 1, which is excluded by the growth lemma (its proof uses only that A and C map Fn_5 into Fn_6).
- Products (degrees add up to at most 12): sum b y x = 0 for y in F_5, x in E_7, and for y in F_6, x in E_6.

## 2. Reduced system

Left half (stages 1..11): the opening of the order-12 method, Z = {2,3,4,6}, W = the other stages, F_5 = K^Z + <t>, F_6 = K^Z + <t, ct, h>, where h is the element of F_6 with values 0, 0, 1 at stages 5, 7, 8. New against order 12: there is no condition nu(tL) = 0.
Parameters (a, p = c_7/a, q = c_8/a, c_10, c_11, s_11). **c_9 is determined by p, q**: phi_9 J = zeta_7, and phi_9(t - c_9) in <zeta_7, zeta_8> is a linear system for c_9.
Right half, reflected, type A with stage 7' of type I: phi_9' = D_2 + ka d_2 + v d_1 at the node C = c'. The functionals of the half depend on (C, ka, v) and stages 10', 11' only. Free besides: c_6', c_9' (they determine c_7', c_8'), r_2 = c_2'/C, r_3 = c_3'/C, and the mixing parameter rs of stages 4', 5'.

**Join.** U_5 = 0 and Uh_5 = 0, so Theorem J requires only that the three-dimensional spaces Uh_6 and U_6 are orthogonal. Given the left half, Uh_6 is the space of the weights of phi_9, phi_10, phi_11. C is a root of a cubic polynomial, ka and v follow, and three equations remain: the 2 x 2 matrices MJ, MT of J and t on Uh_6^perp/phi_9' must satisfy tr MJ = tr MJ^2 = tr MJ MT = 0 (strictly lower triangular A, lower triangular C).
So there are 3 equations for 6 unknowns, and the methods for linear problems with this left end form a family with 3 + 5 = 8 parameters (and c_2).

**Lemma 1 [P].** *Let the 22-stage tableau be built in this way. Let T(i') be the value of t at stage i', and m^ the row bCA - b(1-C^2)/2. If (E) T, as a column of the reflected half, is in F'_5 (that is, T(1') = 0 and the rows zeta_7', zeta_8', phi_9', phi_10', phi_11' annihilate T), (H) sum b_i h_i^2 = 0, (M) sum m^_i t_i^2 = 0, then all trees of order <= 13 are satisfied.*
Proof. Let r_i' be the row of hat-E_5 that is e_i' on the right half. By (E) the row (b_j t_j) - sum T(i') r_i' vanishes on the right half, and sum T(i') r_i' is in hat-F_5. The difference is supported on the 7 left stages of W and kills c^k, k <= 7; the 7 nodes are different, so it is 0. Hence (b_j t_j) is in hat-F_5 and annihilates E_7.
Now use induction as in Lemma 3 of the order-12 check. The new products of defects of degrees i, j have (i,j) = (5,5), (5,6), (5,7), (6,6). They are t F_7, which contains t^2, ct^2, c^2t^2, th, cth, and h^2. With A and C also At^2, cAt^2, A(ct^2), A^2t^2, A(th) occur. b annihilates t F_7 by (E) and h^2 by (H).
bA = b(1-c) gives 0 for bAt^2, bA(ct^2), bA(th), and bA^2t^2 = b(1-c)At^2 = -bcAt^2 = -(b(1-c^2)/2 + m^)t^2 = 0 by (M). QED
Conversely (E), (H), (M) are necessary for this structure.

**(E) has rank 5, not 6 [P].** The polynomial om = sum T(i') P_i' (P_i' = weight of r_i') satisfies <om N> = 0, N = product of (x - c_j) over the seven left nodes of W: the row above is supported on 7 stages, and its moments 0..7 are -<om x^k>. [N: error below 1e-9 relative.]
**Count [C]: 7 equations for 8 parameters.** So this combination is not overdetermined; a family with one parameter (and c_2) is expected, at least over the complex numbers.

## 3. The method: tests

| test | result |
|---|---|
| `check_trees.py` (reads only the file, own tree generator, copied from `../order12_nonlinear/`), 120 digits, `logs/check_first*.log` | 20,299 conditions of orders 1..13: errors <= 1.0e-108. Order 14: 6.7e-7, so the order is 13 [N] |
| `checks/moderate_dirk/series_test.py` (the supervisor's power series test), `logs/series_first.log` | relative defects <= 8e-97 at orders 1..13; 3e-6 to 8e-3 at order 14 [N] |
| reduced equations at 150 digits (`finish.py`) | <= 4e-141 [N] |
| regularity (`regular.py`, `logs/regular_first.log`) | the row-scaled Jacobian of the 11 reduced equations in 11 unknowns has singular values 3.3, ..., 2.1e-9 and then 2.3e-31: rank 10, as Section 2 predicts. So the zero is regular and lies on a curve of zeros [N] |

The stored method is not practical: max |a_ij| = 119291 (entry (10,6)), nodes in [-0.15, 2.09] (c_10 = 2.09). max |b_i| = 0.60; b_2 = b_3 = b_4 = b_6 = 0; b_10 = -8.5e-10 is small but not 0.
Equal nodes: (4,5), (6,7), (18,19). Parameters are in the header of the file; r_2 = 0.371914 and c_2 = a/3 were fixed.

*Tests of the programs.*
- `hp13.py test 13` (`logs/linear_point_test.log`): at a point that satisfies only the three join equations, all 8191 words of length <= 12 hold (2e-48), all trees of order <= 10 hold, and 45, 270, 1227 trees of orders 11, 12, 13 fail. This is what Section 2 predicts (t^2 has degree 10).
- `calibrate12.py` (`logs/calibrate12.log`): the program for the left half, given p, q, a, c_10, c_11 and t_11 of the two stored order-12 methods, reproduces c_9, t and rows 1..11 of A with errors below 1e-71. I did not rerun a search at order 12.

## 4. Existence

Not proved. What a certificate needs: an exact zero of a square subsystem (three join equations, five of the six equations (E), (H), (M); ten unknowns with r_2 fixed) by Krawczyk's test, as in the order-12 check; the sixth equation of (E) follows from <om N> = 0 if the coefficient of the omitted one is not 0.
Numbers that must not vanish: differences of nodes except the three pairs, the diagonal entries of the rows phi_i and phi_i', the determinants of (c^k, t) on W_L and of zeta_7', zeta_8', phi_9', phi_10', phi_11' on tP_4, eta_i, and MJ.

## 5. How it was found, and failed approaches

The equations are rational, with many poles (equal nodes, b_i = 0). A start is useful only in the right region between poles.
1. *Levenberg-Marquardt from random starts* (`full.py`, `full2.py`, `search.py`): a few thousand runs, no zero. **These runs mean nothing:** on a control problem with a planted solution the same program solved 0 of 1123 cases. Most runs ended with merging nodes or a vanishing weight, where a normalized residual becomes small without a solution.
2. *Newton homotopy from random points* (`homot.py`): steps became too small at once.
3. *Sampling plus Levenberg-Marquardt* (`search3.py`): solves about 30% of the planted problems if the planted join point is used (4 of 14), but only 2 of 12 at distance 0.05 and 0 of 9 at distance 0.2. No zero in about 200 join points.
4. *What worked* (`grid.py`, `ezeros.py`, `efast.py`, `branch.py`): for a fixed join point solve only (E), five equations for the five right parameters. The values T(5')..T(11') depend only on c_6', c_9'; T(2') = g(c_2'), T(3') = g(c_3') with the same function g; and (E) is linear in T(4'), which replaces rs. So a grid in (c_2',c_3') costs 0.3 ms.
   Candidates are ranked by the length of the Gauss-Newton step, not by the residual. Between one join point in 80 and none in 306 gave a zero of (E). Then (H), (M) are solved by Levenberg-Marquardt on the three-dimensional set of zeros of (join, E).
   The first zero came from a zero of (E) with (H,M) = (-0.04, 0.08) in 18 steps.
5. *Sub-branch c_3' = C/2* (`special.py`, `searchS.py`): stage 2' is then a copy of another stage, (M) holds automatically, and 6 equations in 6 parameters remain [C]. 77 join points, no zero; not pursued.
6. A search over the complex numbers was planned and not done (the command was refused by a permission check).

## 6. Cases

| left end | reflected end | status |
|---|---|---|
| type A, defects of degree 4 vanish on W, stage 7 of type II | A-I | **zeros found**, one-parameter families (and c_2) [N] |
| same | A-II, type B | not studied; for A-II the count is 7 equations, 7 parameters [C] |
| other left ends; h != 0 without an end column | any | not studied |

## 7. Other zeros and near misses [N, double precision]

- *Second zero:* C = 0.632570, (p, q, a) = (0.223833, 1.678817, 0.483775), c_10 = 2.165; reduced residual 1e-7 (rounding level of double precision); max |a_ij| = 1.5e5. Parameters in `logs/second_zero.txt`. Not refined, trees not tested. It may belong to the same family as the first one or to another one; I did not check.
- `family.py` followed the family of the first method for 60 steps in each direction (C from 0.6309 to 0.6328). max |a_ij| stays between 1.15e5 and 1.22e5, so this family does not give small coefficients near the first method.
- `logs/ezeros.txt`: the 7 zeros of (E) found by the last runs (about 3 minutes on 2 to 3 cores; the two complete reports cover 633 join points). Each line: final |(H,M)|, parameters, C, starting (H,M), starting parameters. Three runs stopped at |(H,M)| about 5e-3; they may be continued.

**Next steps.** 1. Independent check and certificate of the first method. 2. Smaller coefficients: run `efast.py` with several seeds for an hour or more, list the zeros with `sizes.py`, follow their families. The large entries come from the left half (entry (10,6)), so prefer zeros with c_10 in [0,1]. At order 12 another zero reduced the maximum from 24197 to 137.5.

## 8. What a checker should look at first

1. `search/solutions/s22_p13_realization_first.txt` with their own tree test. 2. Lemma 1, in particular that (b_j t_j) is in hat-F_5, and the list of products of degree 12. 3. A certificate for the reduced system (Section 4).

## 9. Files

Needed: `hp13.py` (reduced equations and tableau, mpmath), `finish.py` (Newton, file, tree test), `check_trees.py`, `regular.py`, `calibrate12.py`.
Search: `fast.py` (equations, numba), `grid.py`, `search.py`, `search3.py`, `search4.py` (helpers), `ezeros.py`, `branch.py`, `efast.py`, `first_zero.py`, `walk.py`; `family.py`, `sizes.py` (size of the coefficients along a family). Failed approaches: `fun.py`, `red.py`, `join.py`, `full.py`, `full2.py`, `homot.py`, `special.py`, `searchS.py`. `tmp/`: scratch, not to be committed.

    python3 check_trees.py ../../../search/solutions/s22_p13_realization_first.txt 120 13       (3 s)
    python3 finish.py OUT 110 8 C0 Y1 .. Y11 13                   (8 s; C0 and Y from the header of the method file)
    python3 hp13.py test 13;  python3 calibrate12.py ../../../search/solutions/s19_p12_realization_small.txt;  python3 regular.py ../../../search/solutions/s22_p13_realization_first.txt
    python3 first_zero.py                                         (the run that found the first zero, under 1 minute)
    python3 efast.py SEED SECONDS OUT                             (search)
