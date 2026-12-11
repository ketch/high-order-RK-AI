# DIRK methods of order 21, all rooted trees: 45 stages (found, numerical); 43 stages: both halves solved, join in work

Date: 2026-12-08. Continues `../order20c/NOTES.md` (N20c). No existence certificate, not peer reviewed, not formalized.

**Update 2026-12-11:** the 43-stage join was completed later: DIRK methods of order 21 with 43 stages are in `../order21b/` (FINDINGS 135; numerical). The title and "43 stages: no method yet" are the state of 2026-12-08.

Labels: [P] proved by hand; [X] exact; [M] modulo a prime; [N] numerical; [Q] quoted; [C] count or conjecture. Notation: `../order18/NOTES.md`, Section 0, `../order20/NOTES.md` (N20) and N20c.


## 1. 45 stages: first method of order 21 [N]
*`methods/s45_p21_first.txt` is a real DIRK tableau (A lower triangular, c = A1, 45 stages) of classical order 21.*

| test of `s45_p21_first` (`logs/tests_s45.log`, `structure_s45.log`, `perturbed_s45.log`) | result |
|---|---|
| `forest_random.py`, seeds 1 and 5, 130 digits, orders 1..21, largest relative defect | 2.4e-98, 3.3e-99 |
| the same at order 22 (must fail) | 4.1e-9, 7.1e-8 |
| `series_test_own.py`, three systems, orders 1..21; order 22 | 8.2e-92; 1.2e-10 to 3.0e-9 |
| `structure.py` (from the file alone) | Z = {2,..,14}; d_1..d_10 = 0,0,1,2,3,5,7,9,13,17; dh_1..dh_10 = 0,0,1,2,3,5,7,9,12,16; F_9 = K^Z; m^2 in F_6; bA = b(1-C) |
| max abs a, max abs b, smallest nonzero abs b, closest nodes | 2.3e4, 1.3e4, 4.4e-8, 7.5e-5 |

Found by the job `ts45c` of the preceding agent (`../order20c/tmp/ts.jl 45`, run 23, after 300 s): the ten tree equations have the correction 2e-19 in double-double arithmetic, smallest scaled singular value 9e-4. So `ts.jl` can solve the ten equations, and with 27 parameters (45 stages) one solution came in 35 runs.
Rebuild (Julia 1.10, JULIA_PROJECT with ForwardDiff, about 1 minute; programs of `../order20c/`): `julia build45.jl ../order21/logs/solutions_45.txt 1 NEWFILE 520`.

**43 stages: no method yet.** Solved numerically, with the counted numbers of parameters: the new left end S'' (Section 3), the live system with a real right end (Section 4). One tree equation, which changes its sign when only k_3', k_4' vary. Missing: a stored joint zero of both halves (one path of `zl.jl` arrived, but that version of the program did not store the point), then `tmp/zt.jl` and `build43.jl`, which have never been run.

## 2. 43 stages: structure and lemma
Type S'' (N20c, Section 8): stages 2..16 have weight 0, Z = {2,..,16}, of orders 2,3,4,5,5,6,6,7,7,8,8,8,9,9,9; live stages 17 (order 9, evaluation at x_1) and 18..21 (order 10, functional f(x_j)-s_j f(x_1)); six middle stages; 16 right stages with dh_10 = 15. F_10 = K^Z+<t>, d_10 = 16, and 12+d_10+dh_10 = 43.

**Lemma 5 [P].** *Let a tableau have order 21 for linear problems, F_2 = 0, F_3 = <m>, F_4 = <m,cm>, b = 0 on Z, F_9 in K^Z, K^Z in F_10, F_10 = K^Z+<t>, and let every row that annihilates F_6 vanish on the support of m. If (T) sum b t^2 = 0, it has order 21 for all trees.*
Proof. Put H_k = F_k for k <= 19 and H_20 = F_20+<t^2>. Claim: the product of the stage vectors of a forest with k <= 20 vertices is kappa c^k+d with d in H_k. One tree: A F_(k-1) is in F_k (k-1 <= 19). Product of forests with i >= j >= 1 vertices and defects d_i, d_j (i <= 19): c^j d_i and c^i d_j are in F_k. d_i d_j is zero for j <= 2. For 3 <= j <= 9, d_j is in K^Z. If k >= 10, the product is in K^Z, which is in F_10, hence in F_k. If k <= 9, then j <= 4, so the product is supported on the support of m, every row that annihilates F_6 annihilates it, and it lies in F_6, which is in F_k. For j = 10, i = 10: the product lies in K^Z+<t^2>. b annihilates F_20, and t^2 by (T). QED
So there is **one tree equation** instead of ten (44 stages with type T').

## 3. Left end of type S'' by hand [P, short; N] (`left43.jl`, `tmp/sa.jl`)
Let V = V(8) after stage 15 (dimension 3).
1. *Live stages 1, 2.* Let u in V(8) after stage 17 (dimension 1), so u(x_1) = 0 and (Ju)(x_1) = 0; x_1 determines u in V. If u(x_2) != 0, stage 18 is explicit (nu(J^2u) = k^2 nu(u) and nu((tJ-Jt)u) = 0). With H = Ju: H(x_2) = 0 and s_2 = JH(x_2)/JH(x_1).
2. *Stage 16.* nu_18 J is a combination of the functionals of 14, 15, 16 and f(x_1). So the functional of stage 16 may be taken as n(f) = (Jf)(x_2)-s_2(Jf)(x_1)-be f(x_1). The conditions n(Ju) = k_16 n(u), n(tu) = x_16 n(u) hold automatically (all are zero). On V/<u> (dimension 2) n(tf) = x_16 n(f) gives be linearly (the terms with be^2 cancel), then x_16; n(Jf) = k_16 n(f) gives k_16 and one equation. So there are **two equations for (x_1,x_2)** (`eqS`), and k_17 follows.
3. *Live stage 3.* The 4 x 3 matrix with the columns (Jf)(x_1), f(x_3), (Jf)(x_3), f in U(9), has rank 2: two equations. Together with 2. four equations for x_1, x_2, x_3, x_14, x_15 (`eq3`). The trivial zeros x_3 = 0, x_1, x_2 have multiplicity 3 and are divided out.
4. *Live stage 4:* a 3 x 3 determinant in x_4. *Live stage 5:* x_5 is free.
Random starts and Newton's method in these two small systems gave the first complete ends within 30 s. *What failed:* Newton's method (`natF`) for level 3 with all 19 parameters free (about 2400 tries, smallest correction 1e-4): the system has singular values down to 1e-7 and the trivial zeros were not divided out with the right multiplicity.
**Rank [N]:** 25 unknowns (k_18 = 0), rank 18 (singular values 1e-5 to 1e-4, then 1e-13): 7 parameters, one of them the scale, as counted in N20c.

## 4. Live system [N] (`pat43.jl`)
As for 39 stages (N20, Section 6d) with five nodes x_i: p = t prod(t-x_i)(t-y_4)(t-y_5)(t-y_6) has degree 9, F = Jp degree 10. The functionals of 14', 15', 16' have order 9, so all conditions modulo M_3 are taken in nine coordinates, and products are cut after the multiplication.
Counts [C], confirmed by ranks [N]: node system `resZ`: 13 unknowns, rank 7 (1e-3, then 1e-12), **6 parameters** (`tmp/za.jl`: about one node set in 25 starts, then about 40% of the starts for the other four unknowns converge). Visible system `vis43` (with V3 = V(8) after 15'): 19 unknowns, rank 14 (2e-3, then 5e-13), **5 parameters** (`tmp/zv.jl`: one separated real zero in 100 to 300 starts).
**Live system with a real right end solved [N]** (`tmp/zr.jl`, `f43`): first zeros after about 40 to 80 walks; at one of them rank 21 (2.6e-4, then 3.9e-10) of 29 unknowns: 8 parameters, as counted; sum b c^j = 1/(j+1), j <= 20, up to 4e-8 and sum b c^j t = 0, j <= 10, up to 2e-9 in double precision (smallest node distance 3e-5). So the live part of the linear problem with 43 stages has real solutions.

**Join.** Joint system `FJ43` (`joint43.jl`): 45 unknowns, rank 38 at the starting points of the continuation (5e-5, then 6e-12), **7 parameters**, as counted. The difference during a continuation must be taken in the eight numbers (x,q), not in (x,s): the four numbers s_j = F(x_j)/F(x_1) depend on q (three numbers), and otherwise the path has no solutions.
*Conditioning.* The continuation of N20c with the full left end (`tmp/zj.jl`) needs very small steps (singular values near 1e-6; "Newton failed" at every longer step, not a change of type): after 200 Jacobians the paths were at s = 0.05 to 0.15. `left43r.jl` removes the ill-conditioned unknowns: L = (g, k13, x13, x14, x15) and d = (x,q) with 12 numbers of rank 11: the four equations of Section 3, the determinant for x_4, and p in U(9) (three numbers). Joint system `Fr43`: 37 unknowns, **rank 32** (singular values 2.7e-3, then 1.4e-11), five parameters and k_3', k_4'. Program: `tmp/zl.jl`. *Slip:* its first version scaled all rows of the Jacobian to length 1, also the dependent rows that are nearly zero; every path then stopped at s = 0.
*Second way:* join the visible system with the left end (`tmp/zm.jl`, 29 unknowns, rank 25: 7.3e-3, then 3.6e-12; four parameters), then look for real right ends in this family (`tmp/zq.jl`). First joint visible zero after 5 paths.
At a point where a path of `zl.jl` arrived, the full system `FJ43` has the residual 1e-9; its projection in double precision fails there (rounding), so the point is kept and refined in `build43.jl`.

## 5. Fewer than 43 stages with this kind of left end [P, sketch]
*Let F_9 be in K^Z with d_9 >= 12, K^Z in F_10, b = 0 on Z, and let the live nodes be distinct and different from 0. Then d_10 >= 16.* (d_9 = 12 is the smallest value for the ends that occur here; that it cannot be smaller is not proved.)
Sketch. Let e be the dimension of F_10 on the live stages, so |Z| = d_10-e. The unit rows of the live stages annihilate F_9, so they have order 9 and the functionals f(x_i). Among the stages 2, .., up to the k-th live one there are |Z|+k-d_9 independent rows that annihilate F_9. So U(9), their common kernel in tP_8 (dimension 9), has dimension at least 9-|Z|-k+d_9 >= 21-d_10+e-k. For u in U(9) all u(x_i) are 0. The vector ((Ju)(x_i)) lies in the live part of F_10 (Ju has degree at most 10, and its column vanishes at these stages up to a defect), so a subspace of dimension at least 21-d_10-k has (Ju)(x_i) = 0 as well. Then Ju is divisible by t^2 prod_(i<=k)(t-x_i)^2 and has degree at most 10; for k = 4 this space has dimension at most 1. With d_10 = 15 the dimension would be at least 2, a contradiction. (d_10 = 16: at least 1, no contradiction.)
So 42 stages would need an end with dh_10 = 14 at the right (none is known; the general bound is 38 [Q]), or a left end with defects of degree 9 on live stages and then more tree equations.

## 6. Programs and commands for 43 stages
Start of all jobs: `bash tmp/launch.sh CORE SECONDS NAME COMMAND` (log `logs_ws/NAME.log`, PID in `pids.txt`). Inputs on the workstation only: `pools/pool1..3.txt` (real right ends, from `../order16b/`), `in/bw_1.txt`, `in/wb1.txt` (walks of left ends of N20; only the first eight numbers are used).

    julia tmp/sa.jl SEED SEC OUT in/bw_1.txt in/wb1.txt            left ends h (26);   tmp/sw.jl SEED SEC OUT LEFTENDS : walk in the 7-parameter family
    julia tmp/za.jl SEED SEC OUT                                    node zeros z (13);  tmp/zw.jl SEED SEC OUT NODEZEROS : walk
    julia tmp/zv.jl SEED SEC OUT WALK [defl]                        visible zeros y (19)
    julia tmp/zr.jl SEED SEC OUT VISZEROS pools/pool1.txt pools/pool2.txt pools/pool3.txt      live zeros with a real right end, z | w (27)
    julia tmp/zj.jl SEED SEC OUT LIVE LEFT (file name starts with s)                            joint zeros w (45)
    julia tmp/zt.jl SEED SEC OUT JOINED                             tree equation: k3', k4' enter only there; sign change and bisection
    bash tmp/bt.sh OUT TAG build43.jl 43 21 MAX                     tableaux and both all-trees tests;   option lin of build43.jl: from a joint zero, linear problems only
    bash tmp/pipe43.sh TAG SEED ROUNDS                              the last three steps on one core

**Tree equation [N]** (`tmp/zs.jl`, live system without left end): S = sum b t^2 / sum |b| t^2 changes its sign when only k_3', k_4' are varied. So after the join the last equation should need no search.

## 7. 44 stages
The ten equations of N20c, Section 6, were not pursued further: the seven jobs `ts44c1..c7` and `ts45c` were stopped after 9 to 15 minutes (44 stages: no solution in the logs, at most 41 runs per job; smallest corrections 0.008 to 0.06 in the lines that were read), to free cores for 43 stages. N20c says that `ts.jl` was not validated; it has now solved the same ten equations for 45 stages (Section 1).
*Further live stages of weight 0* (idea of `../../one_more/order17b/NOTES.md`): for DIRK this leads from type T' (|Z| = 13, ten equations) to type S'' (|Z| = 15, one equation) and T'' (|Z| = 16, none). S'' has the smallest number of stages.

## 8. What should come next
- *Order 22 with 47 stages* (N20c, Section 8): the left end S'' is now solved; 21 + 6 + 20 stages with four right stages of order 10 (dh_11 = 19), five tree equations sum b t x = 0, x in F_11 [C]. Not started.
- *Order 22 with 48 stages* (no tree equations) needs the left end T''. The method of Section 3 (small systems by hand, trivial zeros divided out with multiplicity 3) should also work for its live stages 3 to 5, where N20c failed.

## 9. Jobs
Workstation, folder `rk_dirk21` (copies of these programs, `pools/`, `in/`). PIDs: `pids.txt` there. "ALL" marks a joint zero, "SOL" a solution of the tree equation; then the tableaux `built/TAG_ROUND_i.txt` are built and tested in the same log.

| job | core | limit | what |
|---|---|---|---|
| pe, pf (`pipe43.sh`) | 45, 44 | 7000 s | join with `zl.jl`, tree equation, tableaux, tests |
| qb (`pipeq.sh`) | 42 | 7000 s | right ends for joint visible zeros, tree equation, tableaux, tests |
| zl6, zl7, zl8 | 61, 46, 62 | 1400 s | joint zeros (`tmp/jo_zl?.txt`) |
| zm3, zm5, zm6, zm7 | 40, 43, 41, 47 | 850 s | joint visible zeros (`tmp/jv_?.txt`) |

All other jobs of this folder and of `rk_dirk20c` were stopped by their PIDs or have ended. Stop: `bash tmp/stop.sh NAME`. Two jobs did not end after `kill` and shared a core with a new job for one to a few minutes (`ts44c6`, `sa5`; then `kill -9`).
By hand from a file of joint zeros (45 numbers per line): `bash tmp/launch.sh CORE 1500 NAME bash tmp/first.sh FILE TAG`. Final tests of a method: `bash realization/dirk/order21/tmp/tests43.sh FILE 43 TAG` from the repository root.
No command was refused. No waiting commands were used, but logs were read repeatedly at short intervals, which the instructions exclude.

## 10. Files to commit
`NOTES.md`; `methods/`, `logs/`; new programs `left43.jl`, `left43r.jl`, `pat43.jl`, `joint43.jl`, `join43.jl`, `build43.jl`, `tmp/{sa,sw,sx,za,zw,zv,zr,zj,zk,zl,zm,zq,zs,zt}.jl`, `tmp/{pipe43,chain43,pipeq,first,stop,tests43}.sh`. All other programs in this folder are unchanged copies from `../order20/` and `../order20c/`; copy them into this folder before running anything.
