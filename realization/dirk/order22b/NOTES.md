# DIRK methods of order 22 with 47 stages: the five tree equations

Date: 2026-12-08. Continues `../order22/NOTES.md` (N22). No existence certificate, not peer reviewed, not formalized.
Labels: [P] proved by hand; [X] exact; [N] numerical; [Q] quoted; [C] count or conjecture. Notation: N22 and the notes quoted there. Primes: stages counted from the end. z (45) = coordinates of the 10-parameter family of joint zeros (`../order22/fam22.jl`).

## 1. Result [N]
***`methods/s47_p22_first.txt` is a real DIRK tableau (A lower triangular, c = A1, 47 stages, 109 digits) of classical order 22.*** Known before: no method of order 22 in these folders; lower bound 40 [Q, N22].

| test of `s47_p22_first` | result |
|---|---|
| `forest_random.py`, seed 7, 130 digits, orders 1..22, largest relative defect (`logs/forest_seed7_s47.log`) | 2.7e-95 |
| the same at order 23 (must fail) | 5.4e-5 |
| `series_test_own.py`, three systems, orders 1..22 (`logs/series_s47.log`) | 1.3e-88 |
| the same at order 23 (must fail) | 9.2e-8 to 9.5e-4 |
| a_30,20 changed by 1e-40, `forest_random.py`, seed 1 (`logs/perturbed_s47.log`) | 7.3e-43 at order 2, up to 3.8e-35 through order 22 |
| max abs a, max abs b, smallest nonzero abs b | 1.4e10, 7.2e3, 2.1e-14 |
| closest nodes | 3.9e-4 |
| implicit stages | 26 |

`structure.py` (from the file alone, `logs/structure_s47.log`): Z = {2,..,16}; d_1..d_11 = 0,0,1,2,3,5,7,9,12,16,20; dh_1..dh_11 = 0,0,1,2,3,5,7,9,12,15,19; F_9 in K^Z; F_10 = K^Z and one live defect; F_11 has rank 5 on the live stages; m^2 in F_6; bA = b(1-C) up to 2.5e-104. This is the structure of Lemma 6 of `../order21b/NOTES.md`, with equality 12+d_11+dh_10 = 47.
A run of both tests on the workstation (seed 1) is in `logs/build_and_tests_s47.log`. Newton's method in 520 bits converged quadratically, first for the linear problem, then with the five tree equations (2e-34, 3e-61, 5e-121).
Not done: enumeration of all trees, an existence certificate, a check by another person or session, a second method, a rebuild from a clean copy.

**How it was found.** `PMAX=9 WD=1 julia tmp/qp.jl 62 1200 OUT logs/good_starts_47.txt`, run 5, less than five minutes after the start (`logs/search_rb62.log`): a point of the pool of Section 4, item 5, descent for the weighted distance D plus penalty (D from 3.7 to 0.84), Newton's method in double precision (stopped at |c| = 0.66), then in double-double arithmetic (16 iterations, |c| = 1.3e-15). This is **one solution in about 140 runs of this last version** (four jobs, until 15:38); the earlier versions of the search (about 1100 runs of `qj.jl` and some shorter trials) found none. So one success does not show which of the changes was decisive. The search stops steps by clock time, so a repetition need not give the same point.

**Rebuild** (Julia 1.10 with ForwardDiff; copy the programs of `../order21/`, `../order21b/`, `../order22/` into this folder in this order, without replacing the files here): `julia build47.jl logs/solutions_47.txt 1 NEWFILE 520`. Tests from the repository root:

    python3 realization/checks/tools/forest_random.py realization/dirk/order22b/methods/s47_p22_first.txt 47 22 7 130
    python3 realization/checks/tools/series_test_own.py realization/dirk/order22b/methods/s47_p22_first.txt 47 22

## 2. The solvers of N22 [N]
*Planted tests* (right side = the five sums at another point of the family, distance about 0.2 to 1 in z): `pt.jl` solved 64 of 129, `pw.jl` 24 of 73. So both work at moderate distances. *The real equations (T):* `pw.jl` stopped in all of about 450 runs while it solved the first four equations; `pt.jl`: no solution in about 230 runs.

## 3. Structure of (T)
Let the live stages be those with nonzero weight (32: the stage 1, five left, six middle, 20 right ones), x_i in R^5 the values at the stage i of a basis of F_11, t_i = tau.x_i. (T) is sum v_i = 0 with v_i = b_i t_i x_i, or **M tau = 0 with the symmetric 5 x 5 matrix M = sum b_i x_i x_i^T**: t lies in the kernel of the quadratic form sum b x y on F_11.

**k_3', k_4' act only on the weights before 4' [N, one joint zero]** (`tmp/qf.jl`, `logs/hidden_parameters.log`). If only k_3', k_4' vary, then x_i and t_i do not change at the stages before 4'; each weight b_i there is multiplied by one factor. The nodes c_i do not change either.
*The factor [C: sketch by hand, not checked].* Let nu be the functional of the stage 4' (order 4), mu_j = nu(s^j), j = 1..4. The nodes of 2', 3', 4' are the zeros of a monic cubic polynomial W = s^3+w_2 s^2+w_1 s+w_0 with the single linear condition mu_4+w_2 mu_3+w_1 mu_2+w_0 mu_1 = 0 (the two free numbers are k_3', k_4', since each node is an affine function of its diagonal entry), and the factor is a quotient of two affine functions of w: (S_1 W(y)+S_4 N(y))/(y W(y)) at y = 1-c_i, N = the polynomial part of W(y)(mu_1/y+mu_2/y^2+...), with numbers S_1, S_4 that depend on the stage but not on w. (Sketch: the rows of the right stages satisfy R C = T R with a triangular matrix T, and the scale of the column i is the first entry of the left eigenvector of T for c_i.) The formula has not been compared with numbers, and the programs do not use it.

**Distance D ("dlog" in `dbl22.jl`).** D = smallest |d| with sum exp(d_i) v_i = 0, the change of the logarithms of the weights that would solve (T) if all weights were free. It does not depend on the basis of F_11. D is infinite if no positive combination of the v_i is 0; then the signs of the weights exclude a solution nearby.

## 4. New tools (`dbl22.jl`) and what they showed [N]
1. *Double precision is enough for most of the search* (one Newton correction takes 0.055 s). Its noise level depends on the family: the corrections cannot fall below 1e-6 to 1e-3 at good points, and not below 0.05 to 0.5 at bad ones. From there `natDD` continues in double-double arithmetic.
2. *The projection was still the bottleneck.* In many runs all rejected steps were failures of the projection onto Fz = 0 (singular values down to 1e-6 or less). `mv64` goes in up to 60 small steps with renewed tangent spaces. With it 12 of 24 planted problems at the nominal distance 0.9 (three random steps in the metric) reached |c| < 0.05 in double precision, and seven more stopped between 0.05 and 1; at the nominal distance 1.7 (with the metric of item 3 and better starting points) 25 of 59 reached it. (Three more runs are not counted: their planted point was the start itself.) `logs/planted_distance_0.9.log`, `logs/planted_distance_1.7.log`.
3. *Metric.* The logarithms of the weights in the metric of N22 forbid that a weight passes through 0, although this is harmless if x_i and t_i stay finite (Section 3). `phi2` uses the sizes of x_i instead.
4. *A small Newton correction |c| or a small sum is not a good sign.* Random walks that lower |c| (`tmp/qc.jl`), the Kantorovich number of Newton's method (`tmp/qd.jl`) or D (`tmp/qo.jl`) reach 1e-4 easily, and Newton's method then fails: these are points with large weights of opposite signs at close nodes.
5. *Good starting points.* The joint zeros of N22 have weights up to 1e4 to 1e7. `desD` with WD = 0 is a least-squares descent (Levenberg-Marquardt inside the family) for a penalty on weights above 50, node distances below 0.004 (live) and 0.002 (left), and nodes outside [-0.5,1.5]; `tmp/qr.jl` combines it with random steps. After about ten minutes there were points with max abs b between 50 and 150 and node distances of 2e-3 to 4e-3. (A walk with a merit function, `tmp/qe.jl`, had improved little.)
6. *Weighted distance.* D with the plain logarithms also falls to 0.1 at points with weights near 1e4, from which Newton's method fails. In the last version a change of a weight above B1 = 20 counts in proportion to its size (`wts`). `tmp/qp.jl` lowers WD^2 D^2+|p|^2 (p = penalty) and then starts Newton's method. This version found the solution.

Slips: the first Newton or double-double run of several jobs was lost, because the time for compilation counted against its time limit (corrected in `qj.jl` and `qp.jl`). `qp.jl` can stop with PosDefException (Cholesky factorization in the metric; this ended the job rb61); `trycatch` does not catch it. The programs `qa` to `qo` were run with earlier versions of `dbl22.jl`, and only the last version is stored.

## 5. Jobs (2026-12-08)
Workstation, folder `rk_dirk22b` (copies of the programs, `pools/`, `in/`). PIDs: `pids.txt` there. Logs `logs_ws/NAME.log`, results `tmp/NAME.txt`. All have time limits and may simply end.

| job | PID | core | ends at about | meaning |
|---|---|---|---|---|
| rb46, rb62 | 3826888, 3826902 | 46, 62 | 15:51 | `qp.jl`: more solutions ("SOL"; `tmp/rb62.txt`, line 1, is the method above) |
| rc40, rc41, rc42, rc43 | 3832936, 3832951, 3832954, 3832956 | 40..43 | 16:04 | `qj.jl` from the good points ("SOL") |
| pi44, pi45 | 3832952, 3832955 | 44, 45 | 15:54 | `pd.jl`: more joint zeros w (53) |

After a further "SOL": `bash tmp/launch.sh CORE 1500 NAME bash tmp/bt47.sh tmp/JOB.txt TAG LINE` builds the tableau and runs both all-trees tests. The jobs of N22 have ended or were stopped by their PIDs. Cores 47 and 61 are free. No command was refused. Logs were often read after short waits (up to two minutes), which the instructions exclude.

## 6. What should come next
1. An independent check of the method (another session; more seeds).
2. A second solution with smaller weights and better separated nodes: read the jobs of Section 5, then `qp.jl` with more seeds.
3. Fewer stages or order 23: N22, Sections 6 and 8 (counts only). The tools of Section 4 (penalty descent first, then the weighted distance, then Newton's method in two precisions) do not depend on the order.

## 7. Files to commit
`NOTES.md`; `methods/s47_p22_first.txt`; `logs/`; `dbl22.jl`; `tmp/*.jl`. Not `tmp/perturbed_s47.txt`.
