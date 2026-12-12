# Order 17, explicit, all rooted trees, 35 stages: left part of type (9,1) with one stage of order 7 of weight zero

Date: 2026-12-08. Labels: [P] proved here (short, not checked by anyone else); [X] exact; [M] modulo a prime; [N] numerical; [Q] quoted; [C] heuristic count.
Numerical methods; the existence of exact methods nearby is proved in `../../checks/order17_exact/` (FINDINGS 145). Lower bounds: 33 at order 17 (FINDINGS 166) and 30 at order 16 (FINDINGS 151); the body quotes the bounds of 2026-12-08.

**Result [N].** *Explicit methods with 35 stages satisfy all order conditions of orders 1 to 17 numerically* (known before: 36, `../order17b/`; lower bound 33, FINDINGS 166). 110 digits are stored.

| file in `methods/` | max abs a, max abs b | smallest nonzero weight | `forest_random.py`, seed 5: orders 1..17; 18 | `series_test_own.py`, three systems: orders 1..17; 18 |
|---|---|---|---|---|
| `search/solutions/s35_p17_realization_first.txt` | 9.6e8, 2.6e6 | 5.9e-7 | 6.5e-101; 5.5e-6 | 7.4e-91; 1.6e-7, 1.6e-8, 5.6e-4 |
| `search/solutions/s35_p17_realization_a.txt` | 6.3e10, 1.1e6 | 2.1e-8 | 4.3e-101; 3.5e-6 | 5.2e-91; 1.6e-7, 1.5e-8, 6.3e-4 |
| `search/solutions/s35_p17_realization_c.txt` | 6.8e8, 1.6e6 | 2.7e-5 | 1.3e-103; 9.5e-6 | 5.4e-88; 5.2e-5, 0.00019, 1.5 |
| `search/solutions/s35_p17_realization_b.txt` | 7.0e9, 1.7e7 | 2.7e-6 | 2.0e-105; 1.9e-7 | 6.6e-89; 1.1e-7, 6.0e-7, 0.077 |

`first` and `a` belong to the same linear solution (line 1 of `logs/linear35.txt`) and differ in the hidden parameters; `b` and `c` come from two other linear solutions, found by a different route (Section 4). The supervisor tested `first` and `a` as well.

Continues `../order17b/NOTES.md` (below O17b), Sections 4 and 5. Notation as there and in `../order16/NOTES.md`, `../order16_31/NOTES.md`: left part of type (9,1) (nodes x, W1, W2, w3 of the live stages 9, 12, 13, 14; t: the live defect of degree 7), stages 15 to 18 of order 8 with nodes y5..y8 and functionals nu5..nu8; right end I alpha with 17 reflected stages; om = J v0, J: integral from 0; B(g,f) = int_0^1 g(1-t) f(t) dt. "Dead": weight 0. q: index of the dead stage among 12, 13, 14.

## 1. Corrections to O17b

- **Section 4, tree equations: the condition t(2') = 0 is wrong.** The row rho = bCA - b(1-C^2)/2 is the defect A c - c^2/2 of the reflected method. It is not a multiple of the unit row of 2': the reflected classical opening has defects at 2', 3', 4', and they propagate. The correct condition is **bCA t^2 = 0**. [N] A tableau with t(1') = t(2') = 0 and all six sums zero satisfies the orders 1 to 16 and fails at order 17 (1.5e-8); of the products that O17b lists only bCA t^2 is not zero. If t(2') is changed and t(1') = 0 kept, b F_7 F_9 stays zero; if t(1') is changed, it does not. The count does not change.
- Section 4: dim F_9 <= 16 is wrong. `cond35.jl` gives dim F_2..F_9 = 1, 2, 3, 5, 7, 10, 13, 17 (on the live stages 0, 0, 0, 0, 0, 1, 3, 7).
- `lin35.jl` (twelve core runs of about 11 minutes, stopped) gave four zeros, all useless. Section 2 explains why.

## 2. Linear part: two branches [P], search [N]

Let N2 = <nu5, nu6>, L2 = the two-dimensional space of elements of U_7 killed by N2, r1 = B(J^2 om, .), r2 = B((s-X) J om, .). The join says that r1, r2 and nu5, ..., nu8 span the same space of functionals modulo N2. Let f span L1, the kernel of nu7 on L2. Then r1 and r2 vanish on Jf and on (t-y8)f.
Since J is symmetric for B and J((s-X)Jom) = (s-X)J^2 om - J^3 om, r2(Jf) = B(J^2 om, (1-t-X)f) - r1(Jf). So **(1-X-y8) r1(f) = 0**:
- *Useless branch, y8 = 1-X:* the last left node equals the node of 17'. All zeros of the first reduction (`red35.jl`, `lin35c.jl`) are here, with 1-X = y8 to 1e-87.
- *Good branch, r1(f) = 0:* then **r1 is in <nu5, nu6, nu7>**.

Equations of the good branch (`red35g.jl`; unit d): unknowns xi, z1, W1, w3, y5, y6, d, c, D.
1. three equations for the stages 15, 16 (with t_q = 0 at y5, y6);
2. r1 = 0 on J L2 (two), r1(t .) = y7 r1(.) on L2 (one, and it gives y7), r1(P7) = 0, where P7 = t (product over the live nodes x, two of W1, W2, w3, y5, y6, y7) (r1(t P7) = 0 then follows);
3. 1-X and y8 are the two roots of a quadratic equation (two linear equations for their sum and product, from r2((t-y8)f) = r2((t-y8)P7) = 0);
4. one determinant (a combination of om, s om, s^2 om, J om lies in the span of nu5, nu6, r1, r2).

Eight equations in nine unknowns: curves, as counted in O17b.
*Search* (`lin35g.jl`): solve 1 from a random start, take the best 4 of 400 random (d, c, D), Levenberg-Marquardt for 1 and 2, then for all. 45 s on one laptop core: 21 zeros; eight runs of 240 s: 444 zeros kept. `conv35g.jl` refines them with 300 bits and tests them with the 12 equations of `z35.jl`: 18 of the first 21 are usable (equations 1e-84, moments 1e-87, weight of the dead stage 1e-76 or smaller); for the other three the nodes of 15', 16' are not real or too large.
*Word test* (`words35.jl`, linear solution 1, random hidden parameters): 150 random words of each of the lengths 1 to 16 hold to 5e-174, length 17 fails (1.6e-6).

## 3. Tree equations in level form [P, short; tested, N]

Hidden parameters r2, r3, x6, x8, x10, th, w', w''. **Conditions: six sums, t(1') = 0, bCA t^2 = 0.** On the live stages F_8 = <t, ct, u>, so the sums are b t^2 {1, c, c^2}, b t u {1, c}, b u^2. With l = c - y4 (y4: node of 4', 5') the sums with a factor l do not contain the mixing th; the other three are zero modulo a multiple of De De^T (two equations), and then th is given by a formula and is real.

*Rows.* Let Pi be the polynomial of degree 8 that vanishes at the eight live left nodes (0 included), T_t, T_u the interpolating polynomials of t, u of degree 7. All are in U_8. With the rows W, U_t, U_u of the right half with the functionals B(., Pi), B(., T_t), B(., T_u): b = W/Pi, t = T_t - U_t/b, u = T_u - U_u/b at the right stages. So only three rows are needed, as at order 16. g_0, g_t, g_u: their values at a virtual stage z. g_0 has seven zeros theta_k.
*Sums.* S = C(x8,x10,w',w'') - sum_k V_k phi(theta_k), V_k = Pi(1-c theta) g_p g_q l^j/g_0' at theta_k. phi(z) = h(z) ((1-s+2p)z-p)/(z(z-1)), h(z) = 1/((k z(z-1)+(D+1)z-1)(z^2-sz+p)), s = r2+r3, p = r2 r3, k = 12/k6 = beta+D-(1-2s)/p. beta is given by t(1') = 0.
*bCA t^2.* Let delta be the defect A c - c^2/2 of the reflected method. bCA t^2 = -c^2 sum_right delta b (T_t-t)^2, because rho kills words of length <= 14 and T_t has degree 7. *(With T_t of degree 8 this is false; that mistake gave one wrong tableau.)* All rows of order >= 3 annihilate delta, so sum_i (row)_i delta_i/(z-z_i) = psi(z) g(z) with one scalar function psi = k6 mu z/(q6(z)(z-r2)(z-r3)), q6 = (z-x6)(z-x7), mu = r2(1-2r3)/24. The residue theorem gives, if sum b t^2 = 0 after the mixing:

 **g' sum_k V_tt,k theta_k h(theta_k) + S0_tt + Pi De_t^2/W5 = 0,** g' = 6p-4s+3, S0_tt: the sum without the multiple of De De^T, W5 = entry of W at 5' for th = 0.

*Tests:* sums against the direct sums (`chk35.jl`, two linear solutions); the formula for bCA t^2 against the tableau (`chkX.jl`, linear solutions 1, 10, 16, 17: agreement in 7 to 10 digits, double precision).
**So six equations remain in x8, x10, w', w'', r2, r3** (for a fixed linear solution).

## 4. How the methods were found [N]

1. `grid35.cpp` in a first version with t(2') = 0 instead of bCA t^2 = 0 gave, for linear solution 1 and 20 s on one core, 23 candidates; one of them converged with 400 bits (`zero35.jl`): `logs/zero6_start.txt`.
2. `curve35.jl` follows the curve "five sums = 0, t(1') = 0" from this point (300 bits) and looks for sign changes of bCA t^2. 70 steps in each direction, 27 s: two different zeros of all seven equations, `logs/zeros35.txt`. These are the two stored methods (`build35.jl`).
3. **The direct route also works and is the one to use.** `grid35.cpp` (present version, six equations): random x8, x10, w', w'', r2; zeros r3 of each equation by a scan; Newton's method with h(theta_k) at the real theta_k and 1/W5 as additional unknowns. 25 s on one core for each linear solution: 16 candidates for about 64 linear solutions. The seven that had been found when the refinement was started all converge with 400 bits to zeros of the seven original equations (`logs/zeros35_grid.txt`, `logs/refine35_grid.log`). Lines 1 and 2 are the methods `c` and `b`; the other five were not built.
   Newton's method for the seven equations in the seven hidden parameters converges quadratically at these points, so the count (no free hidden parameter for a fixed linear solution) is confirmed there; the curve of linear solutions gives one more parameter.
*Planted problems* (right-hand sides from a random point, not started near it; `logs/planted35.log`, 60 s each): zeros were found in 6 of 16 problems, the planted point itself in one. So a run finds a small part of the zeros, and a run without zeros means little.

## 5. Conditions for all trees

Type (9,1) with one dead stage: b = 0 on Z' = {2,...,8, 10, 11, 10+q'} (ten stages). Products of defects of degrees i >= j with i+j <= 16 that are not in K^Z: (7,7), (7,8), (7,9), (8,8). Needed: b t^2 times words of length <= 2, b t y (y in F_9), b y y' (y, y' in F_8). Because bA = b(1-C), the first group reduces to b c^j t^2 (j <= 2) and bCA t^2. That b t F_9 = 0 follows from the sums and t(1') = 0 was only observed numerically (`cond35.jl`, `logs/cond_s35_first.log`). The two test programs decide; they do not use any of this.

## 6. What failed

- The old search `lin35.jl` (12 equations in 13 unknowns) and the first reduction `red35.jl`, `lin35c.jl`, `conv35.jl`: only the useless branch (Section 2).
- The version with t(2') = 0: order 16 only (Section 1). Its program was overwritten; its one refined zero is kept as `logs/zero6_start.txt`.
- The first version of `tree35.jl` with T_t of degree 8: zeros, but bCA t^2 was not 0 (Section 3).
- The first version of the present `grid35.cpp` accepted points where only the six main unknowns had converged: all such candidates had large residuals. Now the additional unknowns must converge too.
- In `build35.jl` and `zero35.jl` the second number printed after "X" or "t" belongs to the mixing th != 0, for which the formula does not hold. It is not a residual.

## 7. 34 stages at order 17 [C]: unfavorable with the known ends; no computation was made

n = 10 + d_8 + dh_8; here 13 + 12. For 34 one of them must be smaller by one.
- *Right end with dh_8 = 11:* the six openings with orders 7, 8, 8, 8 after 11' (`../../moderate/explicit20to22/NOTES.md`, Section 3), then 16' of order 8 with a free node y1: 16 right stages. The opening is isolated, so the right half has only two visible parameters, the scale c and y1. The right space Uh_8 has dimension 4 and is then fixed, so "U_8 orthogonal to Uh_8" is 16 equations; the left part (9,1) without a dead stage has 11 parameters. 11 + 2 - 16 = -3 for the linear part. For I alpha the same way of counting gives 11 + 6 - 12 = +5, as in O17b. *Not examined:* relations between the 16 equations. At least three are needed before the linear part is even isolated, and then no parameter is left for a dead stage, so about eleven tree equations would face at most about six hidden parameters.
- *Left part with d_8 = 12,* type (9,1) with two live stages of order 7: the first two stages of order 8 have counts 8 - 2*5 = -2 and 7 - 2*4 = -1, so three conditions on four parameters of the opening, before the join. Linear count at most 4 - 2 - 1 + 0 + 1 + 6 - 12 = -4.

More dead stages do not help: each one costs linear conditions and removes only tree equations, and at 34 the linear part is already negative. A 34-stage method needs new ends. The first thing to compute is the rank of the 16 equations for the openings 1 to 6 (relations).

## 8. 30 stages at order 16 (known: 31; lower bound 29 [Q]) [C]; nothing was computed

n = d_7 + dh_7 + 16 - be, be: number of stages of orders (8,8) in the middle (`../order16/NOTES.md`, Section 2).
- *d_7 + dh_7 = 19, be = 5* (left (8,2) or (9,1) with two live stages of order 7, right end I alpha with two): linear count -4 (`../order16/NOTES.md`) or -5 (`../order16_31/NOTES.md`, Section 6). A stage of weight zero makes this worse. **So the idea of this folder does not help at 30 with these ends:** it trades linear parameters for tree equations, and the linear part is what is missing.
- *d_7 + dh_7 = 18, be = 4:* I alpha, with d_7 = 9, at both ends and three stages of order 7 on each side. From the table in `../order16/NOTES.md`: visible 4 + 4, join 10 minus one relation for each end, so about 0. But the relation of Section 7 there makes w', w'' hidden, so the count has to be made again. The left end I alpha has live defects of low degree, so many products of defects matter; these tree equations have not been counted. I expect them to be the obstacle.

*First steps:* (1) the linear part for I alpha at both ends with 30 stages: equations, rank of the Jacobian, search with the branches separated as in Section 2 here (look for relations that force a left node to equal a right node); (2) if linear solutions exist, build one tableau and use `cond35.jl` (change the order in it) to list dim F_k on the live stages and the products that are not zero; only then count the tree equations against the hidden parameters of both ends; (3) other right ends for the structure with be = 5.

## 9. Jobs

**No job is running.** Workstation folder `rk_order17c`, PIDs in `pids.txt`. All jobs of `rk_order17b` named in O17b were stopped; `out/cc*`, `out/pp*`, `out/rr*` were never produced. Stopped here: `chainA.sh` (eight processes; 8 of 29 to 51 linear solutions each were done) and the planted runs. The refinements finished. 307 refined linear solutions are in `out/c0.txt` to `out/c7.txt` there, candidates in `out/z0.txt` to `out/z7.txt`.

## 10. Files and commands

*Linear part:* `red35.jl`, `red35g.jl` (reduction), `lin35g.jl` (search), `conv35g.jl` (refinement), `words35.jl` (word test; its last two lines, dimensions of F_k, are wrong because rounding errors are counted as defects; use `cond35.jl`). Useless branch: `lin35c.jl`, `conv35.jl`.
*Tree equations:* `export35.jl`, `lev17c.jl` (constants), `core35.h`, `theta35.h`, `grid35.cpp` (search), `tree35.jl` (seven equations in the original unknowns), `zero35.jl` (refinement), `curve35.jl`, `chk35.jl`, `chkX.jl` (tests of the formulas), `cond35.jl` (defect spaces and products for a tableau).
*Tableau:* `tab35.jl`, `build35.jl`. *Jobs:* `chainA.sh`, `bg2.sh`.
*Copies:* `z35.jl`, `t17.jl`, `o16.jl`, `o31.jl`, `o91.jl`, `o91only.jl`, `half91.jl`, `lm.jl`, `bg2.sh` from `../order17b/`.

Rebuild the stored methods (each about 10 s; Julia 1.10 with ForwardDiff):

    julia build35.jl logs/zeros35.txt 1 OUT 110            (first)
    julia build35.jl logs/zeros35.txt 2 OUT 110            (a)
    julia build35.jl logs/zeros35_grid.txt 2 OUT 110       (b)
    julia build35.jl logs/zeros35_grid.txt 1 OUT 110       (c)
    python3 ../../checks/tools/forest_random.py ../../../search/solutions/s35_p17_realization_first.txt 35 17 5 110
    python3 ../../checks/tools/series_test_own.py ../../../search/solutions/s35_p17_realization_first.txt 35 17
    julia cond35.jl ../../../search/solutions/s35_p17_realization_first.txt

From the beginning:

    julia lin35g.jl SEED 240 LIN;  julia conv35g.jl LIN LIN2;  julia export35.jl LIN2 CONST
    g++ -O3 -march=native -std=c++17 grid35.cpp -o grid35;  ./grid35 CONST 0 SEED 25 GRID        (25 s for each linear solution; PLANT = n as sixth argument: n planted problems)
    julia zero35.jl LIN2 GRID ZEROS;  julia build35.jl ZEROS LINE OUT 110
    julia curve35.jl logs/zero6_start.txt 1 ZEROS 70                                             (the route to first and a)

**To commit:** this file, all programs in this folder, `search/solutions/s35_p17_realization_first.txt`, `search/solutions/s35_p17_realization_a.txt`, `search/solutions/s35_p17_realization_b.txt`, `search/solutions/s35_p17_realization_c.txt`, `logs/`. Not `tmp/`.
