# DIRK methods of order 15 for all rooted trees with 23 stages

Date: 2026-12-08. One agent. **Not checked independently; there was no existence certificate when this was written** (corrected 2026-12-11: checked, and existence proved, in `../../checks/dirk_order15/CHECK.md`, see the next line; FINDINGS 75). Not peer reviewed, not formalized.
**Added by the supervisor:** Lemma 1 is confirmed and the existence of exact methods near both stored ones is proved in `../../checks/dirk_order15/CHECK.md`, which lists five small corrections (none changes a result).
Labels: [P] proved here by hand; [X] exact; [I] interval arithmetic; [N] numerical; [Q] quoted; [C] conjecture or count.
O14 = `../order14_nonlinear/NOTES.md`, CHECK14 = `../../checks/dirk_order14_nonlinear/CHECK.md`, LIN14 = `../order14/NOTES.md`, LOWER = `../lower/NOTES.md`, UPPER = `../upper/NOTES.md`, E13 = `../../one_more/order13_nonlinear/NOTES.md`.
Notation of O14: E_k = columns of words of length <= k, F_k = those with polynomial 0 ("defects"), hats for rows, U(j) = residual polynomials of a half in tP_{j-1}, J = integral from 0, B(f,g) = int f(1-t)g(t)dt, K^Z = columns supported on the stages in Z. Primes or "reflected": quantities of the right half in the variable 1-t.

## 1. Result

**[N] A DIRK method (A lower triangular, c = A1) with 23 stages satisfies all 141,083 order conditions of orders 1 to 15.** The lower bound is 23 (LOWER, Theorem 11 [Q]; it already holds for linear problems). D. K. Zhang states 24 stages [Q]. So 23 is the minimum once existence is certified.

| test | `methods/s23_p15_second.txt` | `methods/s23_p15_first.txt` |
|---|---|---|
| `check_trees.py` (reads only the file; copy from O14), 110 digits | 141,083 trees of orders 1..15: abs(gamma b Phi - 1) <= 1.2e-102 | <= 2.9e-102 |
| the same, order 16 (must fail) | all 235,381 violated | all 235,381 violated |
| `supervisor_alltrees_dirk.py` (copy of the supervisor's program) | <= 2.3e-98 at orders 1..15, 6e-4 at order 16 (3000 trees) | <= 5.8e-98; 1.3e-3 |
| two entries of row 15 changed by 1e-12, row sum kept (control) | orders 3 to 13: all but one tree of each order violated | |
| **max abs a**, max abs b, smallest nonzero abs b | **1083**, 4.95, 9.2e-5 | 8.5e5, 28, 5.6e-8 |
| nodes | all in [-0.032, 1]; smallest distance of two nodes that were kept apart 2.4e-3 | one at 1.36 |

Use `second` for a certificate. Logs: `logs/`. The files have 112 digits; Newton's method stopped at residuals about 1e-150.

**Linear problems [N]:** `methods/lin15_s23.txt` satisfies all 32767 words of length <= 14 (residuals <= 6.1e-106); all 32768 words of length 15 fail. It is not a method of order 15 for all trees: orders 1 to 12 hold, 210 of 12486 trees of order 13 fail.

## 2. Forced dimensions, n = 23, p = 15 [P, from LOWER]

Two ends of type O: 23 = 8 + d_7 + dh_7 + 1, so d_7 = dh_7 = 7. One end of type O and one of type N also gives 23; not studied. Two ends of type N need 24. Here d_6 = 5 is used; d_6 = 6 is not excluded by this count and was not studied.

## 3. The reduced linear system

**Halves.** Both ends are those of order 14 (useful orders of stages 2..10: 12, 23, 34, 345, 45, 456, 56, 567, 67), then
- stage 11: useful orders 6, 7; diagonal entry and node free. Its functional kills (J-k)U(6)+(t-x)U(6), 4 vectors in the 5-dimensional U(7): no equation. Afterwards U(6) = <u>, dim U(7) = 4.
- *one explicit middle stage* with useful orders 6, 7, 8. Seven explicit inner stages have three useful orders, which is the number x >= 7 of `../../moderate/dirk2`, Section 4. Its statement that known seeds give less is no obstruction.

So 23 = 11 + 1 + 11. **Join:** let <u>, U(7) and <v>, V(7) belong to the two halves of 11 stages. The functional of the middle stage is f -> B(u,f). The conditions are: the 4 x 4 pairing of U(7) and V(7) has rank 1, with B(u,v) != 0, and Ju is orthogonal to V(7). The node of the middle stage is B(tu,v)/B(u,v).
**Count:** left half of O14 (Z = {2,3,4,6}; a = c_5, c_7, c_8, c_9, k_10, c_10, k_11, c_11; 2 equations), general right half (12 unknowns, 3 equations), join 9 equations [C]: 14 equations for 20 unknowns. The Jacobian has rank 14 at all linear zeros examined [N]. k_3, k_4 of the right half do not enter here, but they enter the tree equations: **8 parameters.**

## 4. All trees

On the stages W outside Z: F_5 = 0, F_6 = <t>, F_7 = <t, ct, h> (h: the element of F_7 with values 0, 0, 1 at stages 5, 7, 8). b = 0 on Z. F_2 = Fh_2 = 0.

**Lemma 1 [P, given this structure; a checker should go through it].** *If (E) the row (b_i t_i) is in Fh_6 and (H) sum b_i h_i^2 = 0, all trees of order <= 15 are satisfied.*
Proof. Induction over forests as in O14, Lemma 1, and E13, Lemma 1. Products of two defects are 0 on W if one degree is <= 5, and K^Z is in F_6. The other products have degrees (6,6), (6,7), (6,8), (7,7). They are t F_8 (which contains t^2, ct^2, c^2t^2, th, cth) and h^2. With A and C also At^2, cAt^2, A(ct^2), A^2t^2, A(th) occur. Fh_6 annihilates F_8, so b annihilates t F_8; h^2 is (H).
bA = b(1-c) gives 0 for At^2, A(ct^2), A(th). Fh_2 = 0 gives bCA = b(1-c^2)/2, so bCAt^2 = 0 and bA^2t^2 = b(1-c)At^2 = 0. QED
**The equation (M) of the explicit method of order 13 is therefore automatic for DIRK methods of this type.**

**(E) in terms of the halves.** Right half = 12 stages with the middle one, normalized with b = 1 there. f_i in P_6 is the weight of the row of length 6 that is the unit row e_i on the right half; rho_i is its left part, supported on the 7 left stages of W. Then b_i = <f_i(1-t)> - rho_i 1, b_i t_i = -rho_i t, b_i h_i = -rho_i h, and (E) is om := sum t_i f_i = 0: 7 numbers.
**(E) has rank 5 [P].** The row (b_j t_j) minus the combination of these rows with weight om is supported on the 7 left stages of W, and its moments 0..8 are -<om(1-t) t^k> (b c^k t = 0 and 6+8 = 14). With N = product of (t-c_j) over these stages: <om(1-t) N> = <om(1-t) tN> = 0. Conversely om = 0 gives a row on 7 different nodes with moments 0..8 equal to 0, so it is 0.

**Count:** 5 + 1 equations for 8 parameters. At both methods the 22 x 22 singular values show rank 20 and two values at rounding level (`logs/build_*.log`: 1.5e-4, then 4e-12 for `first`): **a family with 2 parameters**, besides a_33 and a_44, which are free (0.1 and 0.15 in the files) [N].

## 5. Existence: not proved

A certificate needs an exact zero of a square subsystem: 22 unknowns (header order in `core.jl`: 8 left, 12 right, k_3, k_4 of the right half), two fixed; 2 + 3 node equations, 9 join equations, 5 of the 7 numbers (E), (H). Then the omitted equations must follow: two of (E) from <om(1-t) N> = <om(1-t) tN> = 0 if the 2 x 2 determinant of the omitted coefficients is not 0; the omitted vectors at the explicit stages as in CHECK14, Section 2 (*); the join equations that `core.jl` has in excess (17 numbers, rank 9).
Nonzero numbers: node differences, the numbers z of UPPER, Lemma 2', B(u,v), the entries eta = b on the right half, the minors that give F_6 and F_7. The refined parameters are in `methods/*.par` (one line, 22 numbers).

## 6. Search, and what failed

1. *Linear zeros* (`search_lin.jl`, double precision): 0 zeros in 545 and in 1612 random starts; 3 in 696 starts from pairs of halves of the 20-stage methods of order 14 (`start14.txt`) with two random added stages. Only one of the 3 has node distance > 1e-3 (`logs/linear_zero.txt`). **Everything below starts from this one zero**, so only one region of the family was explored; the left nodes are always near (0.38..0.40, 0.96..1.02, 0.56, 0.77..0.84, 0.13).
2. *Wrong equations at first:* (E) was coded with b_i t_i in place of t_i. The rank (7 in place of 6) showed the mistake. The first runs of `solve_nl.jl` mean nothing.
3. *Newton's method from random points near this zero:* about 700 runs, no zero. On planted problems (right side taken from a point at distance about 0.1) 136 of 516 runs ended with a step below 1e-5 (the planted right side is not exactly consistent, so the residual stays near 1e-6). So the solver works near a solution, but the starts were bad: c_11 about -1.1, t up to 1e6, weights down to 1e-12.
4. *Walks that prefer a short Gauss-Newton step* (`explore.jl`, first version) are attracted to poles (b_i = 0), where the step is short and the residual is about 1. Scaling (E) by its largest terms attracts Newton's method to merging nodes, because the scale grows there.
5. *What worked:* (a) `pool.jl`: a long walk in the 8-parameter family that prefers separated nodes, moderate t and weights away from 0; max abs t falls from 1e6 to below 100. (b) `explore.jl` from these points, with fixed weights of the equations and a barrier term in the two free directions: **5 zeros in about 3300 Newton runs, 4 cores, about 10 minutes** (two more runs were stopped early). Parameters in `logs/zeros.txt`; lines 1 and 2 are `second` and `first`. The other three were not refined or tested. Whether the five lie in one family is not known.

**Refused command.** A permission check refused one command that would have started four further random-start searches for linear zeros (15 minutes each) and a diagnostic of one zero. It was my mistake: the loop used cores 57 to 60, and core 60 was not assigned to this task. Nothing of it ran. The four searches were left out and not started again. Later work (the diagnostics in `build.jl`, the searches of items 3 to 5) was done with new programs on assigned cores only; the launcher now rejects other cores.
**Another mistake:** a copy of the folder overwrote the list of PIDs on the workstation, so four of my own jobs could not be stopped by PID. They ended at their time limit of 10 minutes on cores assigned to this task.

## 7. Next

Certificate and independent check of `second`; smaller coefficients along the 2-parameter family; the other zeros; (16, 25) with halves one step longer.

## 8. Files

`core.jl`: reduced equations (generic number type). `build.jl`: Newton's method with many digits and the tableau. `search_lin.jl`, `pool.jl`, `solve_nl.jl`, `explore.jl`: searches. `check_cat.py`, `check_trees.py`: tests that read only the tableau file. Julia 1.10 with ForwardDiff.

    python3 check_trees.py methods/s23_p15_second.txt 15 110              (under 2 minutes; a fourth argument "perturb": control)
    python3 check_cat.py methods/lin15_s23.txt 15
    julia build.jl logs/zeros.txt 1 NEWFILE nl 520                        (line 1 = second, line 2 = first; under 1 minute)
    julia build.jl logs/linear_zero.txt 1 NEWFILE lin 500
    julia pool.jl logs/linear_zero.txt SEED SECONDS OUT;  julia explore.jl POOL SEED SECONDS OUT 0.4

**To commit:** `NOTES.md`, `*.jl`, `*.py`, `start14.txt`, `methods/`, `logs/`. Not `tmp/` (scratch).

(Note 2026-12-11: this folder was committed on 2026-12-08, commit 3dce18e.)
