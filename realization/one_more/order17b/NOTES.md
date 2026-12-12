# Order 17, explicit, all rooted trees, 36 stages: left part of type (12,2)


Date: 2026-12-08. Labels: [P] proved here; [X] exact; [M] modulo a prime; [N] numerical; [Q] quoted; [C] heuristic count.
Nothing in this folder was checked by anyone else. Numerical methods; that exact methods exist nearby was not proved.

**Result [N].** *Explicit methods with 36 stages satisfy all order conditions of orders 1 to 17 numerically* (known before: 37). 110 digits are stored. The best known methods now have 35 stages (`../order17c/`, FINDINGS 132; exact, FINDINGS 145), and the lower bound is 33 (FINDINGS 166).

| file in `methods/` | max abs a, max abs b | smallest nonzero weight | `forest_random.py`, seed 5: orders 1..17; 18 | `series_test_own.py`, three systems: orders 1..17; 18 |
|---|---|---|---|---|
| `s36_p17_b.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) (best coefficients) | 2.5e4, 2.0e4 | 1.4e-2 | 3.4e-104; 3.5e-3 | 1.7e-90; 2.4e-4, 2.6e-4, 19 |
| `s36_p17_a.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) | 1.8e6, 1.8e3 | 1.9e-4 | 4.2e-103; 1.1e-3 | 6.6e-89; 1.5e-4, 1.9e-4, 11 |
| `s36_p17_first.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) | 1.3e5, 5.0e4 | 1.2e-7 | 1.6e-103; 9.6e-7 | 3.2e-89; 7.2e-5, 1.9e-4, 0.14 |

Continues `../order17/NOTES.md` (below O17), whose notation is used: opening (10,0) with Z = {2,...,11}, live stages 12 to 15 (order 7, nodes w1..w4) and 16 to 19 (order 8, nodes w5..w8, functionals delta_w - sum_p t_p delta_wp), right end I alpha with 17 reflected stages, T_p: polynomial of degree 8 with T_p(0) = 0 and the values t_p at w1..w8, Pi0 = t(t-w1)...(t-w8), R^h: row of the right half with the functional B(.,h), J: integral from 0.

## 1. Dense first part and no tree equations: 36 stages are not possible in this way [C]

Construction of `../../moderate/explicit17to21/NOTES.md`: p = K+e+3 and e <= K+1 (Theorem E there), so K = 6, e = 8 is not allowed; (7,7), (8,6), (9,5) remain.
- (7,7): first part 18, chain 5, so R0 = 13: two stages of order 7 after I alpha. Then w = u_7 = 4 and u_6 = 1. Unknowns D, d, a, w', w'' and five chain nodes: 10. Equations 4 + (4+3+2+1) - 1 = 13 (one relation because u_6 = 1). **Surplus -3.**
- (8,6) and (9,5): first parts with 22 and 26 stages, chains of 5 (or 4), so at most 9 stages would be left for e = 6, where 11 are known, and 5 for e = 5, where 8 are known.

## 2. The idea: give two of the live stages of order 7 the weight 0

**Lemma [P].** *If t_p = 0 at w5,...,w8 for some p <= 4, then t_p is the unit vector of stage 11+p in the whole method, b = 0 at this stage, and sum b t_p t_q = 0 for all q.*
Proof. Then T_p = const Pi0/(t-w_p), normalized so that (t-w_p)T_p = const Pi0. R^(T_p) has order 8, so R^(T_p)(C-w_p) has order 7 and the functional of const R^Pi0. The right half has exactly eight rows of order >= 7 (stages 1', 11'..17'), and their functionals are independent on P_7, so the two rows are equal. With b Pi0(C) = R^Pi0 and b(T_p(C)-t_p) = R^(T_p) (O17, Section 4) this gives b_i t_p,i = 0 at every right stage, and b t_p = 0 gives b = 0 at stage 11+p. QED

So each such p costs four conditions on the left part and removes all tree equations with the index p (Lemma for all trees in O17, Section 5, unchanged):

| indices p with t_p = 0 | type | join: unknowns - equations | tree equations | hidden parameters | total (fixed opening) |
|---|---|---|---|---|---|
| 0 | (10,4) | 19 - 9 = 10 | 10 | 8 | 8 |
| 1 | (11,3) | 6 | 6 | 8 | 8 |
| **2** | **(12,2)** | **2** | **3** | 8 | 7 |
| 3 | (13,1) | -2 (0 with a variable opening) | 1 | 8 | 5 |
| 4 | (14,0) | -6 | 0 | 8 | - |

**Type (12,2).** Let a, b be the nodes of the two stages of order 7 with nonzero weight, U = t(t-w1)...(t-w4)P_2.
- 16: delta_w5 - t_a delta_a - t_b delta_b kills J U: the 3 x 3 determinant with the rows (J f)(w5), (J f)(a), (J f)(b), f in U, is w5^2(w5-a)^2(w5-b)^2 times a quadratic polynomial; w5 is one of its zeros (must be real).
- 17: w6 free, two linear equations for its two values. 18: w7 and one value free. 19: w8 and both values free.

Unknowns d, w4, w6, w7, s7, w8, t8(2), c, D, X: eleven, for the nine join equations of O17, Section 4 (`z12.jl`).

**Mixing of 4' and 5' [P, short].** With r = th/(1-th), and b4, b5 (weights of 4', 5') and de_p = t_p(4')-t_p(5') at th = 0: S(r) = S(0) + r b4 b5/(b4 - r b5) de de^T. So the three equations S = 0 are equivalent to de_2 S_11 = de_1 S_12, de_2 S_12 = de_1 S_22 (two equations in r2, r3, x6, x8, x10, w', w'') and r = k b4/(b5(k-b4)) if S(0) = k de de^T. No condition for a real solution.

## 3. Search [N]

1. `lin12.jl` (double precision, Levenberg-Marquardt, random opening of `logs/openings.txt`, random pair of dead stages, random zero w5): six runs of 240 s on one core each, 279,737 starts, 1,792 zeros, 232 kept (real nodes of 15', 16', smallest gap 1e-4). A part of them does not converge in 220-bit arithmetic. The first 80 are in `logs/linear12.txt`; 49 of them were usable.
2. `nl12.jl` (220 bits): the two equations of Section 2 by damped least-norm steps from random hidden parameters; about one start in 25 gives a zero (0.5 s per start on one core; counted for the first version, a few of these are false, with a weight near 0).
   The first version scaled the equations with the current size of the terms. Points with a weight that tends to 0 then look like zeros. The stored version uses the scale of the starting point. It also multiplied two scales in double precision, so the zeros of the first runs were accurate to 1e-16 only; `build12.jl` refines them.
3. `build12.jl`: refines the opening (7 equations), the join (9), the sums (3), quadratic convergence to 1e-218 or better, and writes the tableau. All seven zeros that were built give methods; six of them were tested with `forest_random.py` (defects <= 2.2e-103 through order 17).
No planted problems were needed.

So `../order17/NOTES.md`, Sections 5 and 6 (ten tree equations, level form, flows) are not needed for 36 stages. The level form at order 17 was not completed.

## 4. 35 stages: a structure with a nonnegative count [C], not solved

O17, Section 2: with the opening (10,0) and the right end I alpha, al >= 4 and ga >= 3, so 35 stages are excluded. **The argument al >= 4 needs F_7 = K^Z. It does not hold for the left types (9,1) and (8,2) of `../order16/NOTES.md`,** which have live defects of degree 7.
With al = 3 live stages of order 7 (14 stages so far, u_7 = 4, u_6 = 0) the first stage of order 8 has count 8 - 2*4 + 0 = 0, so finitely many nodes y. `tmp/e8.jl` [N, 400 bits, four random parameter sets each]: det(y) has degree 4.
- (9,1): zeros 0, w3 (useless: Jordan block) **and two more zeros**, real and different from all nodes in three of four cases.
- (8,2): zeros 0, the second node y of the opening, w4, **and one more real zero** different from all nodes.

So d_8 = 13 is possible at the left, and 13 + 12 + 10 = 35.

**Tree equations for type (9,1) [P, sketch].** F_7 = K^Z + <t>. Products of defects with at most 16 vertices: (7,7), (7,8), (7,9), (8,8). As in O17, Section 5, with H_14 = F_14 + <t^2>, H_15 = F_15 + <ct^2, At^2> + tF_8, H_16 = F_16 + cH_15 + AH_15 + tF_9 + F_8F_8. The new term is b c A t^2. The row bCA - b(1-C^2)/2 is a defect row of degree 2 of the reflected method, so it is a multiple of the unit row of stage 2', and b(1-c^2)t^2 = 0 follows from tF_9. **So t must vanish at stage 2'.**
dim F_9 <= n - dim Fh_7 - 10 = 16 (E_9 is orthogonal to Fh_7). F_8 on the live stages: <t_1..t_4> (values at x, W1, W2, w3), it contains t, ct.

| dead stages among 12, 13, 14 | join: unknowns - equations | tree equations | hidden | total |
|---|---|---|---|---|
| 0 | 14 - 9 = 5 | ten sums S_pq, t(2') = 0: 11 | 8 | +2 |
| 1 | 10 - 9 = 1 | six sums, t(1') = 0, t(2') = 0: 8 | 8 | +1 |
| 2 | -3 | | | |

For type (8,2) the same count gives -2 (no dead stage).
With one dead stage: the mixing th is eliminated as in Section 2 (S = -k de de^T: five equations), so seven equations in seven hidden parameters and one visible one.

**Programs.** `z35.jl` (left part `left35`, 12 equations `eq35` in 13 unknowns x, xi, z1, W1, w3, y5..y8, p8, c, D, X; weights and defects `cols35`), `lin35.jl` (search for linear solutions), `cont35.jl` (follows the curve of linear solutions), `nl35.jl` (the seven equations, 200 bits; PLANT = 1: planted right-hand sides).
[N] `tmp/d35.jl`: the left part alone (three equations) is solved by about one random start in four (327 of 1200, degenerate ones included), so left halves with 18 stages and one dead stage exist numerically.

## 5. The level form at order 17: exact formula [P, short; tested, N]

Notation of `../order16_31/NOTES.md`, Section 2: G_p(z) = sum over right stages i of (row p)_i/(z - z_i) = K_p(z) + phi(z) g_p(z), p = 0 for Pi0, p >= 1 for T_p; theta_k: zeros of g_0; Q_pq = Pi0(1-cz) g_p g_q/g_0.
- At a node z_i of a stage 8',...,17' the residues of K_p and g_p are multiples of one vector v_p (eigenvector of the chain), so the term Pi0 U_p U_q/W is *linear* in phi(z_i), and phi contributes phi(z_i) Res Q_pq. At the poles r2, r3, x6, x7 of phi the contribution is Res(phi Q_pq).
- At z = 0, phi = -1/z + phi_0 + ..., and g_p has a simple pole. The entries at 1' are E_p + beta F_p. Stage 1' gives (E_p + beta F_p)(E_q + beta F_q)/(E_0 + beta F_0) = (linear in beta) + La_p La_q/(F_0^2 (E_0 + beta F_0)), La_p = E_p F_0 - E_0 F_p. The linear part belongs to the residue of phi Q_pq.
- At z = 1 the same happens with the sum of the entries at 4', 5'; the remainder is a multiple of de de^T.

The sum of all residues gives

 S_pq = C_pq - sum_k phi(theta_k) Res_(theta_k) Q_pq + Pi0(1) La_p La_q/(F_0^2 (E_0 + beta F_0)) + kappa de_p de_q,

with C, theta, La, E, F depending only on the visible unknowns and x8, x10, w', w'' (beta = (1-2s)/p - D + 12/k6). There is no contribution from infinity.
*Test* (`levtest.jl`, `logs/levtest.log`; the four linear solutions of O17, 300 bits, two changes of (r2, r3, x6) each): after the sum over theta_k the differences of S are a La La^T + kappa de de^T with a remainder of at most 6e-74, for differences of size 81 to 7151, and the fitted a agrees with the formula in all 16 digits printed.
**O17 is wrong in two points here:** its formula (`tmp/v18.jl`) had F_0 instead of F_0^2, and it left out the multiple of de de^T.
*Use for 35 stages:* t(1') = 0 gives beta. t(2') = 0 is T_t(1-cz)g_0(z) = Pi0(1-cz)g_t(z) at z = r2 (g_t = sum t_p g_p, T_t = sum t_p T_p), an equation for r2 alone for given x8, x10, w', w''. Then k6 = 12/(beta + D - (1-2s)/p), s = r2+r3, p = r2 r3, so phi(theta_k) is a rational function of r3. Five equations remain in x8, x10, w', w'', r3 and the parameter of the curve of linear solutions.

*Jobs* (started 2026-12-08, folder `rk_order17b` on the workstation, PIDs in `pids.txt`, all with time limits; no result yet when this was written):
- 12 processes: `lin35.jl`, 800 s: `out/k0.log` ... `out/k11.log`, solutions `out/k*.txt`. In the first three minutes one zero, with nodes that nearly coincide. An earlier run without the two-phase start gave one zero, which did not converge in 200 bits.
- three processes: `chain35.sh` 0, 1, 2 (at most 2.5 hours): more linear solutions (`out/kk*.log`), curves (`out/cc*.log`), planted tree equations (`out/pp*.log`), real tree equations (`out/rr*.log`, zeros `out/rr*.txt`).
`cont35.jl` and `nl35.jl` have not been tested yet: so far there is no usable linear solution. If the planted runs give no zeros, the runs for the real problem mean nothing.

*Next steps for 35.* (1) Usable linear solutions: if `lin35.jl` gives too few, start from the five-parameter family without a dead stage and drive the four values t_q(y5..y8) to 0. (2) If the planted runs fail: the reduction at the end of Section 5 (five equations), with the values phi(theta_k) as extra unknowns as in `../order16_31/red5.h`. (3) A zero needs a program that builds the tableau: left half from `half91.jl` with w3 and the stages of order 8, the two mixings for n^2, right half and join as in `build12.jl` with 18 instead of 19 left stages. The lemma for all trees in Section 4 is only a sketch; the two test programs decide.
(4) Not examined: right ends other than I alpha with dh_8 = 11.

## 6. Files and commands

36 stages: `z12.jl` (left part of type (12,2), join), `lin12.jl` (search for linear solutions), `nl12.jl` (two tree equations, 220 bits), `build12.jl` (refinement, tableau). Inputs: `logs/openings.txt`, `logs/linear12.txt`, `logs/zeros12.txt` (lines 1, 2, 3: `first`, `a`, `b`). Tests: `logs/forest_s36_*.log`, `logs/series_s36_*.log`.
35 stages: `z35.jl`, `lin35.jl`, `cont35.jl`, `nl35.jl`, `chain35.sh`, `o91only.jl` (functions of `../order16/o91.jl`). Level form: `levtest.jl`, `lev17.jl`, `logs/linear36.txt`.
Copies: `o16.jl`, `o31.jl`, `lm.jl`, `t17.jl`, `half17.jl`, `left17.jl`, `opens.jl`, `lev17.jl` from `../order17/`; `o91.jl`, `half91.jl` from `../order16/`. `bg2.sh`: detached job on one core with a memory cap. `tmp/`: scratch, except `tmp/e8.jl` and `tmp/d35.jl`, which are quoted above.

    julia lin12.jl logs/openings.txt SEED 240 LIN                       (Julia 1.10 with ForwardDiff)
    julia nl12.jl logs/openings.txt logs/linear12.txt SEED 300 ZEROS
    julia build12.jl logs/openings.txt logs/zeros12.txt 3 OUT 110       (about 1 minute)
    python3 ../../checks/tools/forest_random.py methods/s36_p17_b.txt (removed 2026-12-12; see realization/cleanup/METHODS.md) 36 17 5 110
    python3 ../../checks/tools/series_test_own.py methods/s36_p17_b.txt (removed 2026-12-12; see realization/cleanup/METHODS.md) 36 17
    julia lin35.jl SEED 800 LIN35;  julia cont35.jl LIN35 CURVES 60;  julia nl35.jl CURVES SEED 900 ZEROS35 1

**To commit:** this file, all programs in this folder, `methods/s36_p17_*.txt`, `logs/`, `tmp/e8.jl`, `tmp/d35.jl`.
