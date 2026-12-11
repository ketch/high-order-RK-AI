# Order 16 with 31 stages, explicit, all rooted trees

Date: 2026-12-08. The method file passed the supervisor's own tests (`forest_random.py` and the power-series test; communicated to me). Nothing else here was checked by anyone else; not peer reviewed, not formalized. No job of this folder is needed any more (Section 3: the last search ends by itself).
Labels: [P] proved here; [X] exact; [M] modulo a prime; [N] numerical; [Q] quoted; [C] heuristic count.

**Result [N].** *`methods/s31_p16_first.txt` (31 stages, explicit, 115 digits, max |a_ij| = 1.80e7, max |b_i| = 7007, nodes in [-0.021, 1.205]) satisfies the order conditions of orders 1 to 16 numerically* (Section 1). Known before: 32 stages (`../order16/`); lower bound 29 [Q, `../../growth/PROOF.md`]. (Update 2026-12-11: lower bound now 30, FINDINGS 151.)
It was not certified when this was written (corrected 2026-12-11: an exact method within 5e-109 exists, `../../checks/orders16_21_exact/`, FINDINGS 137).

## 1. Tests

| test | result |
|---|---|
| `supervisor_alltrees.py FILE 31 16` (`logs/alltrees_s31_first.log`) | all 376,464 trees of orders 1 to 16: relative errors <= 3.9e-104; order 17 fails: 6.8e-6 in the first 3000 trees |
| `check_trees.py FILE 130 16`, other tree generator (`logs/check_trees_s31_first.log`) | all 376,464 trees, absolute errors <= 1.1e-110 |
| `../../checks/tools/series_test_own.py FILE 31 16` (`logs/series_s31_first.log`) | three random systems: relative defects <= 5.4e-90 at orders 1 to 16; order 17 fails (7e-4, 3e-3, 9e2) |
| control: a_20,15 changed by 1e-40, same series test (`logs/control_s31_first.log`) | defects 6e-40 at order 2, up to 2e-34 at order 16 |
| dimensions of F_2..F_8 (`logs/structure_s31_first.log`) | 1, 2, 3, 5, 7, 10, 13; F_6 = 0 at all stages with weight != 0; gap 1.2e-6 against 1.5e-99 |

## 2. The right half as a chain of levels

Structure, notation and the nine join equations: `../order16/NOTES.md`, Section 7 (left end (8,2) with 14 stages, right end I alpha with 17 reflected stages). Linear solution 5 of `logs/linear31_usable.txt`.
Hidden parameters: r2, r3, x6, x8, x10, w', w'' (nodes of 2', 3', 6', 8', 10', 12', 13' in the unit c) and the mixing th of 4', 5'. Partners: (1-x)(1-x')+Dxx' = 0 for (x6,x7), (x8,x9), (x10,x11). p0: node of 14'.
Below z = s/c is the node variable of the right half, and y = 1-cz the node in the method. Pi0(t): the product of (t-n) over the six live left nodes n = 0, x, y, w, w3, w4. T_1, T_2: the polynomials of degree 5 with the values t_1, t_2 at these nodes.

**(a) Only three rows matter [P, short].** U_7 of the left half is <Pi0, t Pi0, T_1, T_2>, and every h in it gives a row R^h of order 8 of the right half with the functional B(.,h). With W = R^Pi0 and U_p = R^(T_p), at every right stage i:
 b_i = W_i/Pi0(y_i), b_i t_p,i = T_p(y_i) b_i - U_p,i. (Reason: b Pi0(C) and b(T_p(C) - t_p) are 0 on the left half.)
So sum_all b t_p t_q = sum_right Pi0(y_i) U_p,i U_q,i/W_i - int_0^1 T_p T_q, and the same with the factor (c-y4) on both sides.

**(b) Levels.** The rows of the stages 6'..17' are combinations of rows with these functionals (f^(j)(1) = d_j, f^(j)(0) = o_j):

| level | stages | functionals | parameter |
|---|---|---|---|
| A | 6', 7' | d1, o1 | k6 = -12 x6 x7 |
| B | 8', 9' | d2, o2 | k8 = -12 x8 x9 |
| C | 10', 11' | d3, o3 + 12(D+1) o1 | k10 = -12 x10 x11 |
| D | 12', 13', 14' | N_0, N_1, N_2, dual to v0, z v0, z^2 v0, and 0 on om, J om, z om | q(z) = (z-w')(z-w'')(z-p0); its coefficients satisfy one linear relation |
| E | 15', 16', 17' | fixed | none |

In each level, (rows) C = M (rows) + (rows of the earlier levels), and the parameter enters linearly, as a rank-one change of M along the one linear relation between the functionals (for A: the corrected trapezoidal rule, int f = (f(0)+f(1))/2 - (f'(1)-f'(0))/12 for cubic f). So the equations are symmetric under exchange of partners, under permutations of (w',w'',p0), and of (r2,r3). `lev.jl`: function `chain`.

**(c) r2, r3, x6 enter only through one scalar function [P, short].** With s = r2+r3, p = r2 r3, q6 = (z-x6)(z-x7):
 phi(z) = k6 ((1-s+2p)z - p)/(12 z(z-1) q6(z) (z^2-sz+p)).
The generating function sum_i (row)_i/(z-z_i) is (known function of k8, k10, q) + phi(z) g(z), where g is the value of the rows at a virtual stage z.
The stage 1' has only the combination beta = (1-2s)/p - D + 12/k6.

**(d) T_1 = T_2 = 0** are E_p + beta F_p = 0 with E_p, F_p functions of x8, x10, w', w'' only. Eliminating beta leaves an equation that is quadratic in w''+p0 for given (x8,x10,w'), with the useless root p0 = 0. **So w'' + p0, hence w'', p0 (a quadratic equation), and beta are given by formulas** [the divisibility: N, for ten linear solutions and thousands of points].

**(e) The other equations are linear in six values of phi.** Let g_0, g_1, g_2 be the values of W, U_1, U_2 at the virtual stage. g_0 decays like z^-6, g_p like z^-5 [N], so g_0 has six zeros theta_1..theta_6 (functions of x8, x10, w'). By the residue theorem
 S_pq = cS_pq - sum_k V_pq,k phi(theta_k), D_pq = cD_pq - sum_k c(1-theta_k) V_pq,k phi(theta_k), V_pq,k = Pi0(1-c theta_k) g_p g_q/g_0' at theta_k,
where cS, cD depend only on x8, x10, w'. Here S is the sum without the th-dependent multiple of De De^T.
**(f) th:** S + K De De^T = 0, De_p = difference of t_p between 4' and 5' up to a factor. K is a Moebius function of th/(1-th), so th is real whenever the two equations De_2 S_1q - De_1 S_2q = 0 hold (and K is not 0 or infinite).

**Result of the reduction: five equations (D = 0: three; S: two) in x8, x10, w', k = 12/k6 and p**, rational in k and p of low degree (phi is a quotient of bilinear functions of p for fixed k). Checks [N]: all weights, T, D, S agree with the formulas of `../order16/red8.jl` (300 bits, two linear solutions: 1e-30 and better, limited by the test; `tmp/v1.jl`), and (e) agrees with the direct sums for all ten linear solutions in double precision (`tmp/ttest.cpp`, about 3000 points each, median difference 3e-10 to 5e-5).

## 3. How the five equations were solved

Why plain Newton iteration fails [N]: on T = 0 the sums S, D are almost constant away from points where a weight is nearly 0, because they contain large terms that cancel. At the zero found, the scaled 8 x 8 Jacobian of `../order16/` has smallest singular value 3.9e-16 (300 bits). Newton's method in double precision in the original variables has steps that are partly rounding errors, and on planted problems the version of `lift.cpp` converged for 44 of 300 starts at distance 1e-3 and 5 of 300 at distance 1e-2 from the planted point (linear solution 5).

`grid31.cpp` (with `core.h`, `theta.h`, `red5.h`, `lift.h`):
1. random x8, x10, w'; w'', beta by formulas; theta_k and the coefficients;
2. D_11 = D_12 = 0: scan in x6, p from a polynomial of degree 6, sign changes of D_12, bisection (all real solutions except missed ones; about 1 ms);
3. Newton's method for the five equations with the values phi(theta_k) at the real theta_k as additional unknowns. This removes the poles; the coefficients are smooth functions of x8, x10, w'.

**Planted problems [N, double precision, not refined]** (right-hand sides of D and S from a random point with T = 0; `logs/planted.log`): ten problems each for the linear solutions 5 and 9, 60 s on one core each. In all 20 problems zeros were found, 35 to 84 and 145 to 223 different ones. The planted point itself was found in none of these 20 runs (in 1 of 4 runs of 14 s in an earlier test), so a run finds only a small part of the zeros.

For linear solution 5 the first run (40 s on one laptop core, 4660 points, 27,505 Newton runs) gave six zeros; five of them converge in 300-bit arithmetic to zeros of the original eight equations (relative residuals 1e-67 to 5e-81, `zero7.jl`, `logs/zeros31_first.txt`); the sixth, with a weight 5e-14, is false. The first one is the stored method.

All linear solutions, 120 s each on one core (`logs/search_all.log`): different candidates for the linear solutions 1 to 7: 76, 162, 3, 741, 157, 1, 214 (double precision; the runs for 8 to 10 had not finished when this was written). Not all are zeros: of twelve candidates of solution 1 that were refined, nine converged. Solution 5 was chosen only because it was tried first.

## 4. The stored method

Join unknowns x, w, al, w3, w4, a4, c, D, X = 0.57097919546, 0.31528291594, 0.33569941969, 0.83110668261, 0.11296555473, -0.12950371344, 0.28176861567, -0.028513203431, -0.18913707168 (case 2).
Hidden r2, r3, x6, x8, x10, th, w', w'' = 1.5361240870, -0.72691050075, 0.92284276860, 0.44863506860, 0.061607386648, -0.39827229040, 0.35582306862, 2.0940833580. 115 digits: header of the file.
b = 0 at the stages 2..8 and 11. The smallest other weight is b_29 = -2.27e-6, the smallest distance of nodes that must differ is 5.3e-4. c_2 = d/3 is fixed; it is free.

## 5. For an existence proof

Krawczyk's test for the nine join equations (smallest scaled singular value 2.8e-9 [N]) and for the eight tree equations, or better the seven equations T, D and the two from S in the form of Section 2 (no large cancellation), then th by a formula. Numbers that must not vanish: `../order15/NOTES.md`, Section 9d (left half and opening of the right half), `../order16/NOTES.md`, Section 6.

**Lemma for all trees [P, as in `../order16/NOTES.md`, Section 5, with two defects t_1, t_2].** *Let the conditions for all words of length <= 15 hold (length 15 in A, C between b and 1: order 16 on linear problems), bA = b(1-C), b = 0 on Z = {2,...,8,11}, F_2 = <e_2>, F_3 = <e_2,n>, n^2 in F_6, F_6 in K^Z, F_7 = K^Z + <t_1,t_2>, and sum b t_p y = 0 for p = 1, 2 and all y in F_8. Then all conditions of orders 1 to 16 hold.*
Proof. Put H_k = F_k for k <= 13, H_14 = F_14 + <t_p t_q>, H_15 = F_15 + <t_p t_q, c t_p t_q, A t_p t_q> + t_1 F_8 + t_2 F_8 (all p, q). b annihilates H_k, k <= 15: t_q and c t_q are in F_8, and b A t_p t_q = b(1-c) t_p t_q = 0.
Claim: the product of the stage vectors of a forest with k <= 15 vertices is kappa c^k + d with d in H_k. For one tree: A maps H_(k-1) into H_k. For a product of forests with i >= j >= 1, i+j = k: the terms c^i d_j and c^j d_i are in H_k (for i = 14, j = 1: c t_p t_q). Products d_i d_j: d_1 = 0; j = 2: a multiple of e_2; (3,3): in <e_2, n^2>, which is in F_6; 3 <= j <= 6 with i+j >= 7: in K^Z, which is in F_7; (7,7): in K^Z + <t_p t_q>; (8,7): in K^Z + t_1 F_8 + t_2 F_8. Nothing else has i+j <= 15. QED
F_8 has dimension 13, so dimension 5 on the live stages: t_1, t_2, c t_1, c t_2 and one more. This gives the eight equations (1,1), (1,2), (2,2) with and without c, and two more.

## 6. Fewer stages, other orders

**30 stages at order 16 [C]: unfavorable.** With d_7 + dh_7 = 19 and five stages of orders (8,8), the space Uh_8 of the right part (dimension 3) = <J^2 om, (s-X)J om, (s-a)(s-a')om - th' J om> must be orthogonal to U_7 of the left part (dimension 5): 15 conditions for c, D, X, a, a', th' and four parameters of the left part ((8,2) or (9,1) with two stages of order 7): -5. No computation was made.
**Order 17:** `../order17/NOTES.md` (36 stages).
**Use of the elimination elsewhere.** Section 2 needs only a right end I alpha and a join in which the right rows R^h of order >= 7 are known by their functionals. Pi0 and T_p are the product over the live left nodes and the interpolating polynomials of the live defects; level E contains the stages after 14'. `lev.jl`, `setup`, shows how all constants follow from these functionals by linear systems on P_6 and P_7. For another end, look for the same two facts: a pair (or triple) of stages with one (or two) hidden parameters is a level whose parameter is a rank-one change of M, and the opening enters through one scalar function phi.

## 7. Mistakes and failed attempts

- `mono.cpp`: homotopy for all complex solutions with generic right-hand sides. In double precision the path tracker does not leave the starting point (rounding). Not repeated with more digits, because the elimination worked. No result.
- `lift.cpp`: Newton's method with the reciprocal weights as extra unknowns in the variables r2, ..., w''. No zero in about 49,000 runs on each of three planted problems and on the real problem.
- In Julia `2e2` is the number 200, not 2 times e2. This gave a wrong phi at first.

## 8. Files

`core.h` (rows, sums), `theta.h` (form (e)), `red5.h` (Newton), `lift.h`, `grid31.cpp` (search), `lev.jl` (levels, 300 bits), `export.jl` (constants `logs/const10.txt`), `zero7.jl` (refinement, th), `build31.jl` (tableau; copy from `../order16/`, reads the zeros with all digits).
Unchanged copies from `../order16/`: `o16.jl`, `o31.jl`, `lm.jl`, `nl31.jl`, `red8.jl`, `nl31r.jl`, `lin31b.jl`, `s31.py`, `jl.sh`, `py.sh`, `check_trees.py`, `structure.py`. `supervisor_alltrees.py`: copy. Jobs: `bg.sh`, `sync.sh`. `tmp/`: scratch, not to be committed.

**To commit:** this file, all programs in this folder except as noted, `methods/s31_p16_first.txt`, `logs/` (inputs: `linear31_usable.txt`, `const10.txt`, `zeros31_first.txt`; test logs). Failed programs, only for the record: `mono.cpp`, `lift.cpp`.
Linear part, from `../order16/`: `s31.py`, `lin31b.jl`, `o16.jl`, `o31.jl`, `lm.jl`, `logs/linear31_usable.txt`. I did not rerun `s31.py` and `lin31b.jl`. What I checked of the linear part: the consistency of the functionals for all ten solutions (1e-84 or better, `export.jl`), and the finished method, which tests it for solution 5.

    python3 s31.py SEED SECONDS > Z;  julia lin31b.jl LIN Z           (linear solutions, not rerun)
    julia export.jl logs/linear31_usable.txt CONST
    g++ -O3 -march=native -ffast-math -fno-finite-math-only -std=c++17 grid31.cpp -o grid31
    ./grid31 CONST 5 1 40 GRID 0 1e9                                  (linear solution 5, seed 1, 40 s)
    julia zero7.jl logs/linear31_usable.txt GRID ZEROS
    julia build31.jl logs/linear31_usable.txt ZEROS 1 OUT 115         (10 s)
    python3 ../../checks/tools/series_test_own.py methods/s31_p16_first.txt 31 16
    python3 supervisor_alltrees.py methods/s31_p16_first.txt 31 16    (about 4 minutes)
