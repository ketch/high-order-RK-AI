# Order 14 with 25 stages, all rooted trees

Date: 2026-12-08. Status: **methods were found.** Numerically certain (Section 1). The existence of exact methods is proved, and this note was checked, in `../../checks/order14_nonlinear/CHECK.md` (see the next line; FINDINGS 74).
**Added by the supervisor:** the existence of exact methods near all three stored ones is proved in `../../checks/order14_nonlinear/CHECK.md`, which found no wrong statement here and lists some omissions.

**Result [N].** *An explicit Runge-Kutta method with 25 stages and real coefficients satisfies all 53,272 order conditions of orders 1 to 14:* `methods/s25_p14_small.txt` (removed 2026-12-12; kept copy `search/solutions/s25_p14_realization_small.txt`; see realization/cleanup/METHODS.md), 110 digits, max |a_ij| = 478, max |b_i| = 78, nodes in [0, 1.0065]. D. K. Zhang states 26 stages. The lower bound is 24 [Q].
Two more stored methods: `s25_p14_smaller` (max |a_ij| = 3.1e5, max |b_i| = 2.43) and `s25_p14_first`, the first one found (8.2e7 and 3.5e6).

Labels: [P] proved here; [X] exact computation; [M] exact modulo a prime, not a statement over Q; [N] numerical; [Q] quoted; [C] heuristic count.
Continues `../order14_nonlinear/NOTES.md` (called OLD). Notation as there; h(1-t) reflection, s = 1-t; primes: reflected stages 1'..13' (stage i' is stage 26-i). V_k = tP_{k-1}; J: integral from 0; B(u,f) = int u(1-t)f(t)dt; delta_x f = f(x); K = t(429t^6-1287t^5+1485t^4-825t^3+225t^2-27t+1).
Z = {2,..,7}: stages with weight 0; W: the others. t_1, t_2: basis of F_6 on W.

## 1. Tests of the method

| test | small | smaller | first |
|---|---|---|---|
| supervisor's `supervisor_alltrees.py FILE 25 14`, orders 1..14, relative errors (`logs/alltrees_*.log`) | 1.5e-98 | 9.0e-99 | 1.9e-93 |
| same, order 15 (first 3000 trees): fails | 41 | 27 | 0.44 |
| `check_trees.py` (copy from `../order13_nonlinear`, other tree generator, 130 digits), 53,272 trees, absolute errors | 2.2e-108 | 1.1e-105 | 4.7e-103 |
| smallest scaled singular value, 9 linear-part equations (`regular.py`) | 4.2e-3 | 3.0e-4 | 2.4e-3 |
| same, 5 nonlinear equations | 1.2e-4 | 1.1e-5 | 1.4e-5 |

So both square systems are regular at all three zeros [N]. Predicted and found: b_2 = ... = b_7 = 0, b_25 = 1/56, t_1 = t_2 = 0 at stage 25.
Negative control: a_20,15 of `small` changed by 1e-40 gives errors 3e-39 and 8e-39 at orders 13 and 14.
Equal nodes: (4,5), (6,7), (21,22). Parameters: headers of the files.

## 2. Type T2: structure and reduced linear equations

Dimensions (d_6,d_7 | dh_6,dh_7) = (8,10 | 7,9). Left part: stages 1..12, orders 1,2,3,4,4,5,5,5,6,6,7 at stages 2..12; right part: 13 reflected stages, orders 1,2,3,4,4,5,5,6,6,7,7,7 (for dim F_4 = 3). **The cut 12 | 13 is better than OLD's 13 | 12:** the right part then contains the node w4, and its semisimplicity is tested with the right part.

*Left part* (as OLD, rederived): nodes 0, c_2, d/2, d, d, k, k, w0, w0', w1, w2, w3. Functionals: stage 5 delta_d; 6: f'(d)+(d/k-1)f'(0); 7: delta_k - a delta_d, a = r^3(6r^2-15r+10), r = k/d; 8, 9: delta_w0, delta_w0'; 10, 11: L1, L2 (combinations of values at w0, w0' and w1, or w2); 12: nu_12.
*Elimination [P].* Let om be the weight that spans U_6(13) of the right part, nu_12(f) = B(om,f). Then <L1,L2> = <nu_12(J.), nu_12((t-w3).)> =: P. So, for given om and w3:
1. Pi = (t-w0)(t-w0')(t-w1)(t-w2) is determined by 4 linear equations: P kills t Pi and t^2 Pi.
2. One equation E_A that depends only on which root is w2: the 2 x 2 determinant of P(J.) on t Pi/(t-w2) P_1 vanishes. (E_A does not contain d, k.)
3. N_7 = delta_k - a delta_d kills G = {t(t-w0)(t-w0')p, deg p <= 2 : L1(Jg) = 0} (2 equations), and J[t(t-d)(t-d/2)(t-k)](w0) = 0.

So there are 4 equations for w3, d, k and one parameter of the right part: count 0, as in OLD.
*Trivial zeros of E_A* [N, M]: w3 = node of 12' or 13', and w3 = w2. The first two account for many of the solutions modulo primes listed in OLD; they have equal nodes in the two parts and are not used.

**The code is validated:** it reproduces the D0 solutions of `left8` in OLD (node sets for q = 23, 37, 43), and all complete tableaux of Section 3 satisfy all words.

## 3. Results modulo primes [M]

`halves13` is `../order14_enum/halves.cpp` with two array sizes increased (`fn[16][8]`, `MR=10, MC=14`), run for 13 stages with diagonal C required. Right parts with 13 stages exist, in families with one parameter for each state I/II alpha/beta. `match13.cpp` matches them with the left part (`logs/match13_summary.log`, 17 <= q <= 97). Solutions without common nodes of the two parts exist for q = 47, 67, 71, 79, 83, 97.
(For q = 101, 103, 107, 109 `halves13` was stopped by the memory cap of 16 GB: no result.)

Complete tableaux (`tab.py`, `t2modp.py`, `t2gen.py`: stage by stage, join, tests from the definitions): for every tableau built, **all 16383 words of length <= 13 hold and all 7813 trees of order <= 12 hold.** Dimensions F_2..F_7 = 1,2,3,5,8,10. At orders 13 and 14 only some trees fail (q = 47: 210 of 12486 and 1347 of 32973).

**Rank of the six nonlinear equations** sum b t_i t_j = sum b c t_i t_j = 0 (`rank6.py`). The tangent space of all word conditions has dimension 16; with all trees of order <= 12 dimension 9. On it the derivative of the six equations has rank

| state of the right part | I alpha | I beta | II alpha | II beta |
|---|---|---|---|---|
| rank | **6** (q = 47, 83) | 5 (q = 47, 67) | 5 (q = 79) | 5 (q = 71, 79) |

(One II beta tableau at q = 71 gives 6, with dimension 10 instead of 9. It has the accidental equal node c_2 = w0, which may be the reason; not examined. Each entry rests on one or two linear solutions.)
With rank 5 one combination of t_1, t_2 has a fixed nonzero value at stage 25 (seen for I beta, q = 47), but t_1 = t_2 = 0 at stage 25 is necessary, because K(c) - e_25/(56 b_25) is in F_7. So for these states the total count is -1 [C]. **Only I alpha has count 0.**

## 4. D0 is impossible as right end [P]

*Claim.* For T2 with a right end of type D0 (dim F_4 = 4; U_6(12) = s^3(s-c)^2 P_1) C is not diagonalizable.
*Proof.* Write D_i, d_i for f -> f^(i)(c), f^(i)(0). On V_6, M_6(12) = <D_0, D_1, d_1, d_2>, and M_7(12) = <D_1 + n d_1, d_2 + n' d_1>. Stage 13' has order 7 and a node x: its functional N on V_7 satisfies N(J.), N((s-x).) in M_6(12), and N kills K (K'(0) != 0); N is not in M_7(12).
N(J.) in M_6(12) gives N = al D_1 + be D_2 + ga d_2 + ep d_3 + ka d_1. Then N((s-x).) contains be(c-x)D_2 - ep x d_3, and D_0, D_1, D_2, d_1, d_2, d_3 are independent on V_6 (Hermite interpolation). So be(c-x) = 0 = ep x. If be = ep = 0, N is in M_7(12). Hence ep != 0, x = 0, be = 0, or be != 0, x = c, ep = 0. Subtract elements of M_7(12) so that al = ga = 0.
*x = 0:* N(s.) contains 3 ep d_2, and the rows of order 6 act faithfully on V_6. So the row r(C-x) of stage 13' has a nonzero entry at stage 12', which has the same node 0: Jordan block.
*x = c:* N((s-c).) = 2be D_1 - c ka d_1. This is the situation of `../order14_enum/NOTES.md`, Section 6 (type D1 does not exist) [Q], and the same argument gives a Jordan block at the node c. QED
Computation agrees: in all D0 solutions for 17 <= p <= 109 (`d0modp.cpp`) w4 = 1 or w4 = 1-c.
So the candidate that OLD recommended first does not work. (OLD's fear for T2 was justified for D0 only.)

## 5. Real solutions

**Right part I alpha, F4** (unit c = node of stages 4', 5'): v0 = s + e(s^3/6 - s^4/6 + s^5/20), om = J v0 (type A of `../order14_proof2/NOTES.md`), with one equation
 e^2 + 12e - 1350c^2 e + 1081080c^6 - 1853280c^5 + 1069200c^4 - 237600c^3 = 0 [X, `typeA.py`].
With D = -e/12 - 1: N_7' = f'(1)+D f'(0), N_9' = f''(1)+D f''(0), stage 11': f'''(1)+D f'''(0)+12D(D+1)f'(0); stages 12', 13' have the two nodes w, w' that solve a quadratic equation (`psifun`, `wroots`), with a_{13',12'} = 0.
**The pairs of nodes (x6',x7'), (x8',x9'), (x10',x11') each satisfy (1-x)(1-y) + Dxy = 0**; x6', x8', x10' are free.

*Linear part [N].* `real.py`: along the curve in c all equations but one are solved by one-dimensional root finding on grids; sign changes of the last one, then Newton's method (`find.py`). 1800 values of c: **about 33 different real solutions** with nodes at distance > 3e-4 (`logs/F4_real_linear.txt`, the list contains also degenerate ones near c = 0; `linsol.txt`: 60 digits). `linhp.py` solves the same equations in another form with 50 digits; all converge.
Not searched: I alpha with F1 and F2 (F2: `typeA.py` gives the curve, rational with a = mb).
A complete tableau from solution 18 and arbitrary hidden parameters satisfies all trees of order <= 12 with errors 1.4e-96 and fails at order 13 [N].

*Hidden parameters:* u = c_2'/c, v = c_3'/c, x6', x8', x10', and the mixing th of stages 4', 5'.

**Reduction of the six equations to five, then to three [P, short; compared numerically with the direct formulas, `tmp/t3b.py`].** Let b_1..b_4 be the weights of the classical opening (row 5' of A), y4 the node of 4', 5'.
1. The row with entries b t_i must lie in hat-F_6, so T_i := t_i at stage 25 is 0. T_i = E_i + b_1 K_i, where E_i, K_i do not depend on u, v. E_1/K_1 - E_2/K_2 does not depend on x6' [N]. So **T_1 = T_2 = 0 gives one equation between x8' and x10', and then b_1.**
2. b_1 given means v = (2u-1)/(2au-2), a = 3-6b_1.
3. D_ij = sum b (c-y4) t_i t_j does not contain th (stages 4', 5' drop out). D_ij = C + b_1 K0 + sum_{j=2,3,4} b_j P(u_j). **D_11 = D_12 = D_22 = 0: three equations for x6', x8', u.**
4. If these hold, the sixth equation is linear in 1/(eta_4 - ph eta_5), ph = th/(1-th), and gives th (always real).

`grid5.py`: grid in (x8', x6'), x10' from step 1, u from D_11 = 0, then Newton's method on the five equations (u, v, x6', x8', x10'), started only if the Newton step is < 1. For linear solution 18 it finds zeros in 14 s. The zeros come in groups by exchange of the partners x <-> y in a pair.
`finish.py`: refinement, th, all twelve residuals, tableau.

All trees: Lemma in OLD, Section 2 (six equations suffice), with F_2 = <e_2> because c_3 = d/2. I read it and use it only as motivation; the method is tested directly.

**Dimension of the family [C].** The zero is isolated up to c_2 and two mixings of the stages (4,5) and (6,7), which have weight 0: 3 parameters (tangent dimension 9 minus rank 6).

## 6. Other methods

One run of `grid5.py` (80 x 80 grid, about 30 s) for 24 of the 35 rows of `linsol.txt` (`logs/grid5_summary.log`): 244 zeros for 20 of them (`logs/zeros_grid5.txt`), 84 after identifying the zeros that differ only by the exchange of partner nodes. In the cases I compared, such zeros have the same max |a_ij| and max |b_i|, so they seem to be the same method up to the order of stages [N].
`sizes.py` computed the tableaux with 30 digits (`logs/sizes.log`): 79 have residuals at rounding level; 5 failed (singular matrix), so these 5 may be false zeros. Only the three stored methods were tested on trees.
max |a_ij|: 478, 8808, then 3.1e5 and larger. The two smallest belong to linear solution 29 (c = 0.37027). Free parameters that were not used to reduce the size: c_2 (fixed at d/3) and the mixings of the stages (4,5) and (6,7). **Next step for small coefficients:** finer grids for solution 29, the other 11 rows, and the right parts F1, F2.

## 7. What did not work

- Levenberg-Marquardt (`search6.py`) and damped Newton (`nw6.py`) from random starts for the six equations in six unknowns: no planted problem was solved (`nw6.py`: 6 problems, 14,110 starts; `search6.py`: 2421 starts). These runs mean nothing.
- The planted control of `grid5.py` (one problem, 60 x 60 grid, 10 s) was **not** solved, although the real problem was. So the search misses solutions, and "no zero found" for a linear solution says little.
- First version of the test F1 = F2 = 0 in `real.py`: the two basis elements of G become dependent if v0 = 0, which gave false solutions. The third combination (`F3`) is tested now.

## 8. Existence proof: what is needed

Krawczyk's test for the 9 equations of `linhp.py` and the 5 equations `five` (both regular), and the numbers that must not vanish (node differences between the two parts and inside each part except the equal pairs, eta_i, the 6 x 6 determinants in `joindata`, the pivots in `add`), as in `../../checks/one_more_order12_nonlinear/CHECK.md`. Steps 1 and 2 of Section 5 are needed only for finding the zero, not for the certificate; the linear system and the five equations can be taken together with 14 unknowns, and th comes from a linear equation.
**Check first:** `search/solutions/s25_p14_realization_small.txt` with an own tree program; then Section 4.
For the lower bound: 24 stages are excluded only modulo primes and in cases (`../order14_enum`, `../order14_proof2`), so the minimum at order 14 is 24 or 25.

## 9. Files

Method and tests: `methods/`, `check_trees.py`, `regular.py`, `logs/`. Construction: `linhp.py` (linear part), `rh_src.py` (right part, join; used by `rh.py` in double precision and by `rhmp.py` in mpmath), `dp_src.py`, `dp.py` (five equations), `build.py` (tableau), `finish.py`, `sizes.py`, `linsol.txt`, `linsol.npy`.
Search: `real.py`, `find.py`, `mklin.py`, `grid5.py`, `typeA.py`. Modulo primes: `d0modp.cpp`, `halves13.cpp`, `match13.cpp`, `data/M13_47.txt` (its output for q = 47), `tab.py`, `t2modp.py`, `t2gen.py`, `ranknl.py`, `rank6.py`, `rel6.py`. Failed: `search6.py` (its `sample`, `bad` are used by tests), `nw6.py`. `launch.sh`: detached jobs. `tmp/`: scratch, not to be committed.

    python3 finish.py 29 0.175203467447114 1.13253239220258 1.21191559239933 0.638292839353281 0.756270199971258 115 OUT      (small)
    python3 finish.py 34 0.222825094793606 0.604686546015853 0.408647971900448 0.0709668639425179 0.937200108404804 115 OUT    (smaller)
    python3 finish.py 18 0.425121516259267 0.463567182516992 -0.330947367333755 -0.07814788606547 0.920046149665436 115 OUT    (first)
    python3 ../../checks/one_more_order12_nonlinear/supervisor_alltrees.py ../../../search/solutions/s25_p14_realization_small.txt 25 14
    python3 grid5.py 18 1 60 OUT 50                 (the search that found the first method, 15 s)
    python3 t2modp.py 47 data/M13_47.txt;  python3 rank6.py 47 data/M13_47.txt 2
    ./halves13 47 7 13 3 R13_47.txt 7 1 > R13_47.out;  ./match13 47 R13_47.out > M13_47.txt          (C++, workstation)

Jobs: none running.
