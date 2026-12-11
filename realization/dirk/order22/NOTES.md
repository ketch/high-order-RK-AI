# DIRK methods of order 22, all rooted trees: 47 stages

Date: 2026-12-08. Continues `../order21b/NOTES.md` (N21b). No existence certificate, not peer reviewed, not formalized.

**Update 2026-12-11:** the five tree equations were solved later: a DIRK method of order 22 with 47 stages is in `../order22b/` (FINDINGS 139; numerical). "No method of order 22 for all trees yet" is the state of 2026-12-08.

Labels: [P] proved by hand; [X] exact; [M] modulo a prime; [N] numerical; [Q] quoted; [C] count or conjecture. Notation: `../order18/NOTES.md`, Section 0, `../order20/NOTES.md`, and N21b, Section 3. Primes: stages counted from the end; s = 1-t; J = integral from 0; i' has the diagonal entry k_i and the node x_i (variable s).

## 1. State
**No method of order 22 for all trees yet.** For 47 stages everything except the five tree equations is solved [N]: there are real DIRK tableaux with 47 stages that have order 22 for linear problems and order 20 for all rooted trees (Section 4), in a family with 10 parameters. N21b had no zero of the nodes together with a right end; the step that solved it is Section 2. Lower bound: 40 stages [Q].

## 2. The right end 1'..20' computed backwards from V_2 [P, short; N]
N21b left one step open: the node system together with a right end 1'..20'. The right end can be computed *from* the plane V_2 = V(9) after 20', which every zero of the node system gives. All V below are spaces of polynomials in s that vanish at 0.

**General step.** Let V be the space after a stage and V+<f> the space before it. Then (J-k)f and (s-x)f lie in X = V+JV+sV, where k and x are the diagonal entry and the node of the stage. If C is a basis of the annihilator of X, this is a linear problem for f with two eigenvalue parameters.
- *20' (from V_2, dimension 2 in degree <= 9).* dim X = 6 in ten coordinates, so there are 8 linear equations for f in a space of dimension 7, and two parameters (k,x). Elimination gives a 5 x 4 pencil M_0-kR_1-xR_2. It loses rank at **10 points** (k,x) (complex, with multiplicity; the degree of the determinantal variety is C(5,2)). `solve2` finds all of them (Macaulay matrix, then an eigenvalue problem of size 10).
- *19' (from V_3, dimension 3).* dim X = 7; the pencil is 3 x 3: **a plane cubic curve** in (k,x).
- *17', 18' (from V_4, dimension 4).* V_4+JV_4+sV_4 has dimension 8, so there are four relations, and s V_4 is contained in V_4+JV_4: for a basis v of V_4, s v = Av+JBv, hence (s-A)v' = (B-1)v. v'(0) is an eigenvector of A with the eigenvalue 0. Let U_2 = V(8) after 16'. 17' and 18' are explicit, so JU_2 is in V_4 and U_2 = W v' with a 2 x 4 matrix W. V_4 is contained in U_2+JU_2+sU_2 exactly if the row space of W is invariant under A (and W, W(B-1) span everything). **So U_2 is spanned by w_2 v', w_3 v' for two left eigenvectors of A with nonzero eigenvalues, and these eigenvalues are the nodes x_17', x_18'** (three choices).
- *16' (from U_2).* dim X = 6 in nine coordinates; 6 equations for 6 unknowns: again a plane cubic curve in (k,x). It gives V(8) after 15' = U_2+<h>.
- *Condition for 1'..15'.* The relations (J-k)h = u_1+Ju_2+su_3 and (s-x)h = u_4+Ju_5+su_6 (u_i in U_2) must satisfy **u_3'(0) = 0 and h'(0) = u_6'(0)**. (14' and 15' are explicit; with U = V(7) after 13', JU is in V(8) after 15' and sU is in U + V(8) after 15'. For g = Ju this gives a relation between g, Jg and sg in which all polynomials next to 1 and s lie in JU, so their derivatives at 0 vanish; the derivative of the relation at 0 shows that the condition for the first one is automatic.) These two equations replace the six numbers of `critV`.
- *13'* from U (dimension 2) and V(8) after 13': a 4 x 3 pencil, 6 points (k,x). Then 11', 12' and the six numbers (g',nu') of the ten stages 1'..10'.

**So a node zero needs only two more equations, for two free parameters (the points on the two cubic curves), and a discrete choice.** With the eight parameters of the node zeros: 8+2-2 = 8 parameters, as counted in N21b.

**Tests [N]** (`tmp/pa.jl`, `logs/peel_planted.log`): right ends 1'..20' were computed forwards (`right22.jl`) from the pools; from V_2 alone the backward computation found 20' among its 10 solutions, V_3 up to 1e-8 to 2e-10, the curve point of 19', the eigenvalues of A (0, x_17', x_18' and the third value of the pencil of N21b), U_2 up to 1e-7 to 2e-10, 16', and the two criteria zero up to rounding (about 1e-6 or better) for the right solution and of size 0.4 to 50 for the others. (Three of five ends; the other two were nearly degenerate, with nodes at 1e-5 or fewer than ten solutions found.)

## 3. Nodes, left end and right end together: solved [N]
`Fp` (`peel22.jl`): y (21) = u (13) | k_20,x_20 | k_19,x_19 | x_17 | x_18 | k_16,x_16; rank 13, 8 parameters. All steps are written with least squares and projectors, so that the values do not depend on the choice of bases.
`Fv` (`vl22.jl`): v (31) = y | L (10, left end S'' of `../order21/left43r.jl`); **rank 24** (singular values 2e-5 to 1e-3, then 1e-10 or less), **7 parameters**, as counted.
`tmp/pc.jl` starts from the node zeros with a left end of `../order21b/tmp/nl.jl`, takes all real solutions for 20', random points on the two curves, and solves everything with Newton's method (steps accepted by the simplified correction).
First zeros after 40 s on one core; then about 40% of the Newton runs converge (87 zeros in 193 runs after 80 s), most of them with real nodes 14', 15'. At the zeros the old criterion `critV` (`../order20/visY.jl`) holds up to 1e-9 to 1e-13, although it is not among the equations: this confirms the two new conditions.

**Real stages 1'..10'** (`tmp/pd.jl`, `down22.jl`): V(8) after 15' gives up to six candidates for 13' (real or complex), each with six numbers g = (g',nu') for the ten stages. Walk in the 7-parameter family towards the pools of real ends, then continuation of the ten stages, as in `../order21b/tmp/zy.jl`.
**First joint zero of everything except the tree equations [N]:** after about 90 s of `pd.jl` on one core. Newton's method in 520 bits (`build47.jl` with `lin`) converges quadratically (6e-4, ..., 1e-34, 1e-61, 7e-122).

*The last jobs of N21b:* `oe1`..`oe4` (1500 s each) ended without a zero (about 6700 runs of Newton's method from 736 solutions of level 1); `nu1`..`nu3`: no zero in about 11800 starts.

## 4. Linear tableau with 47 stages [N]
The first joint zero gives a real lower triangular tableau with c = A1 (`methods/s47_linear_p22.txt`, `logs/lin47.log`): words of length <= 21 hold (all words of length <= 8, 300 random words for each longer length), length 22 fails; all rooted trees hold through order 20 (`forest_random.py`: 1.2e-100) and fail at order 21 (1.2e-9), as expected without the tree equations. Rows (`structure.py`): dh_1..dh_11 = 0,0,1,2,3,5,7,9,12,15,19. The sizes are bad (max abs a = 5.6e17, max abs b = 8.5e6, smallest nonzero abs b = 2.6e-22), so the rank decisions of `structure.py` for the columns fail (rounding above its tolerance).

## 5. The five tree equations
(T) sum b t x = 0, x in F_11 (Lemma 6 of N21b). `tmp/pt.jl`: lower a merit function (sizes of weights, distances of nodes) by a walk in the 10-parameter family of a joint zero, choose k_3', k_4' with small sums, then Newton's method of `natN22.jl` on the zero set of `FJ47` (53 unknowns, rank 43) in double-double arithmetic.
*First version (natnewt, the method of orders 20 and 21):* no convergence, neither for the planted problem (right side = the sums at another point of the family, distance 0.2 to 0.8; four runs, last corrections 0.6 to 175) nor for (T) (corrections stay at 0.7 to 0.84 with damping factors near 1e-3).
*Change (`natmet` in `natN22.jl`):* the norm in the 10-dimensional tangent space is |c|^2+|d phi(c)|^2, where phi contains 0.3 times the logarithms of all weights and of the distances of neighboring nodes. The correction is the shortest one in this norm.

With it one of 22 planted problems was solved (distance 1.2, 27 iterations, last correction 1.5e-16), so the derivatives are right, but most runs still stop with corrections between 0.4 and 4. Reason: one combination of the five equations has a derivative that is 1e-4 to 1e-5 times the others (singular values for example 2.0, 0.9, 0.06, 0.025, 1.4e-5). A step that is needed for this combination is long, and its second-order effect on the other four equations is large.
*The projection was the main obstacle [N]* (`tmp/fd.jl`, `logs/tree_derivative.log`): at the joint zeros `FJ47` has **rank 43** (singular values 1e-5 to 2e-4, then 1e-8 to 1e-11), so 10 parameters, as counted, and the derivative of the five sums agrees with difference quotients. But the projection onto `FJ47` = 0 of `../order20c/natN.jl` failed already for steps of length 1e-4 to 1e-2, because it requires decreasing residuals, and the rows of `FJ47` are scaled very differently. `projD` in `natN22.jl` now requires decreasing corrections instead.
This was not enough: in the 53 coordinates of `FJ47` a step of length 0.01 gave a correction of 0.09 and then 88 (the stages 1'..20' computed forwards depend very nonlinearly on their parameters).
*Better coordinates (`fam22.jl`):* z (45) = v (31, Section 3) | 1'..10' (10) | k_13', x_13' | k_3', k_4'. `Fz` = the equations `Fv` (rank 24), 13' from V(8) after 15' (2), the ten stages (9): rank 35 by count, 10 parameters. Rows are scaled by groups; normalizations are renewed at every accepted step. `wofz` and `zofw` convert to and from the 53 numbers of `build47.jl`.
Test (`tmp/fz.jl`, `logs/tree_derivative_fam22.log`): rank 35 at all eight joint zeros (singular value 2e-8 to 1e-5, then 2e-10 or less); for steps of length 0.01 the projection succeeds and moves the point by 6e-6 to 2e-4 at the zeros that I looked at, and the change of the sums agrees with the derivative up to about 15 to 20%.
*Second version (`natwalk` in `tree22.jl`, `tmp/pw.jl`):* the four well-conditioned combinations are solved first and then kept; the fifth one is followed along its gradient inside their zero set (dimension 6) until it changes its sign, as the single equation at order 21. Then Newton's method for all five.

*Check from the file:* `check_T.py FILE 47 15 11` computes F_10, F_11 and the five sums from a tableau alone. For `../order21b/methods/s43_p21_first.txt` (arguments 43 15 11) it gives the dimensions 12, 16, 20 (live 0, 1, 5) and sum b t^2 = 1.1e-102 (relative), as it must be there.

*No shortcut through k_3', k_4' [N]* (`tmp/kd.jl`, `logs/tree_k34.log`): at eight joint zeros the five sums were computed for 40 random pairs (k_3',k_4'). The directions of the differences span all five dimensions or nearly all of them (singular values for example 5.8, 2.3, 0.75, 0.13, 0.010), so these two parameters do not act on one or two fixed combinations of the sums.

**A slip in the programs of N21b.** In Julia `[a;1 .-y[i]]` is read as a row with two entries, not as `1 .- y[i]`, and raises DimensionMismatch. This expression is in `../order21b/tmp/{jv,nm,nu,nz}.jl`, at places that those programs had not reached (they found no zero). Write `vcat(a,1 .- y[i])`.

## 6. Fewer than 47 stages with this left end [C, rough]
46 stages would need dh_10 = 14 and dh_11 = 18 (d_10 >= 16 for this kind of left end: `../order21/NOTES.md`, Section 5). Right end 1'..15' (9 visible parameters), then four stages of order 10: the rule u_j-2u_(j-1)+u_(j-2) gives -1, -1, -1, and 0 for an implicit fourth one, so 6 parameters. V(9) after 19' then has dimension 3 and sV is contained in V+JV; these spaces also form a family of dimension 18-12 = 6. With the 13 node unknowns, 16 conditions for M_3 in M_4 and three for the flag: 6+13-16-3 = 0 visible parameters, before the condition of the left end (-1) and the five tree equations. So 46 stages are overdetermined by about 3, with three hidden parameters already used. No rank was computed.

## 7. Programs and commands
The programs need those of `../order21/` and then `../order21b/` in the same folder (copy them first), Julia 1.10 with ForwardDiff. Start of jobs: `bash tmp/launch.sh CORE SECONDS NAME COMMAND` (log `logs_ws/NAME.log`, PID in `pids.txt`); stop: `bash tmp/stop.sh NAME`. Inputs on the workstation only: `pools/pool1..3.txt` (from `../order16b/`).

    julia tmp/pa.jl pools/pool1.txt                                     planted test of the backward computation
    julia tmp/pb.jl SEED SEC OUT NODEZEROS..                            zeros y (21) of Fp without a left end (not needed for the chain)
    julia ../order21b/tmp/nl.jl ...                                     node zeros with left ends, u | L (23)  (logs of N21b: nodes_left_47.txt)
    julia tmp/pc.jl SEED SEC OUT NODESLEFT..                            zeros v (31) of Fv
    julia tmp/pd.jl SEED SEC OUT V31,.. pools/pool1.txt pools/pool2.txt pools/pool3.txt       joint zeros w (53)
    bash tmp/lt.sh IN TAG LINES..                                       tableaux without the tree equations, tests; OUT.par = w in high precision
    julia tmp/pt.jl SEED SEC OUT JOINED.. ; PLANT=1: planted test       five tree equations, double-double
    julia build47.jl IN LINE NEWFILE 520                                tableau (../order21b/build47.jl)
    bash tmp/pipe47.sh TAG SEED ROUNDS V31                               the last steps and both all-trees tests on one core

## 8. What should come next
- *Order 23 [C, only the number of stages]:* a left end with |Z| = 19 (orders as for the right stages 2'..20'), one live defect in F_11 and five live stages would have d_11 = 20; with the right end 1'..20' (dh_11 = 19) the bound n >= 13+d_11+dh_11 gives 52 stages, with one tree equation sum b t^2 = 0 (as at orders 19+2 = 21 and 43 stages). Neither this left end nor its parameters have been studied.
- The backward computation of Section 2 works for every plane V of this kind, so it should also replace the matching steps at other orders.

## 9. Jobs
Workstation, folder `rk_dirk22` (copies of the programs of `../order21/`, `../order21b/`, and the files here; `pools/`, `in/`). PIDs: `pids.txt` there. Logs `logs_ws/NAME.log`, results `tmp/NAME.txt`.

| job | PID | core | ends at about | meaning |
|---|---|---|---|---|
| pt6_40, pt6_47 | 3617050, 3617039 | 40, 47 | 14:51 | tree equations with `pt.jl` ("SOL": solution, input of `build47.jl`) |
| pw4, pw6 | 3612161, 3617051 | 41, 45 | 14:46, 14:51 | tree equations with `pw.jl` ("SOL") |
| ptp4, pwp1 | 3617053, 3612169 | 42, 46 | 14:34 | planted tests of `pt.jl` and `pw.jl` |
| pf43, pf44, pf61, pf62 | 3609060, 3609064, 3612170, 3612176 | 43, 44, 61, 62 | 14:36 | more joint zeros w (53) with `pd.jl` |

After a "SOL": `bash tmp/launch.sh CORE 1500 NAME bash tmp/bt47.sh tmp/pt6_40.txt TAG 1` builds the tableau and runs both all-trees tests; then `bash realization/dirk/order22/tmp/tests47.sh FILE TAG` from the repository root.

## 10. Files to commit
`NOTES.md`; `methods/`; `logs/`; `peel22.jl`, `solv.jl`, `vl22.jl`, `down22.jl`, `natN22.jl`, `fam22.jl`, `tree22.jl`, `check_T.py`; `tmp/{pa,pb,pc,pd,pt,pw,kd,fd,fz}.jl`, `tmp/{lt,bt47,pipe47,tests47,stop}.sh`. Not `tmp/launch.sh` (unchanged copy).
