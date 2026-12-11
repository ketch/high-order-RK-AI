# DIRK methods of order 21 with 43 stages, all rooted trees (found, numerical); order 22 with 47 stages: first steps

Date: 2026-12-08. Continues `../order21/NOTES.md` (N21). No existence certificate, not peer reviewed, not formalized.

**Update 2026-12-11:** a DIRK method of order 22 with 47 stages was found later (`../order22b/`, FINDINGS 139; numerical). The jobs described below as "in work" and "running" are the state of 2026-12-08.

Labels: [P] proved by hand; [X] exact; [M] modulo a prime; [N] numerical; [Q] quoted; [C] count or conjecture. Notation: `../order18/NOTES.md`, Section 0, `../order20/NOTES.md` (N20), `../order20c/NOTES.md` (N20c) and N21. Primes: stages counted from the end.

## 1. Result [N]
*`methods/s43_p21_first.txt` and `methods/s43_p21_second.txt` are real DIRK tableaux (A lower triangular, c = A1, 43 stages, 109 digits) of classical order 21.* Known before: 45 stages (N21); lower bound 38 [Q, `../lower/NOTES.md`].

| test (`logs/tests_*`, `structure_*`, `perturbed_*`) | first | second |
|---|---|---|
| `forest_random.py`, seeds 1 and 5, 130 digits, orders 1..21, largest relative defect | 1.8e-98 | 3.2e-97 |
| the same at order 22 (must fail) | 7.8e-5, 1.3e-4 | 1.6e-5, 5.5e-5 |
| `series_test_own.py`, three systems, orders 1..21 | 1.9e-94 | 6.2e-96 |
| the same at order 22 (must fail) | 4.1e-9 to 5.3e-7 | 2.3e-9 to 1.2e-8 |
| a_30,20 changed by 1e-40, `forest_random.py`, seed 1 | 1.6e-42 at order 2, up to 2.8e-34 | 2.9e-42 at order 2, up to 4.1e-34 |
| max abs a, max abs b, smallest nonzero abs b | 5.9e9, 27.7, 8.3e-15 | 5.4e10, 11.5, 1.2e-16 |
| closest nodes | 2.1e-3 | 8.5e-4 |
| implicit stages | 24 | 24 |

`structure.py` (from the file alone, both methods): Z = {2,..,16}; d_1..d_10 = 0,0,1,2,3,5,7,9,12,16; dh_1..dh_10 = 0,0,1,2,3,5,7,9,12,15; F_9 in K^Z; F_10 = K^Z and one live defect; m^2 in F_6; bA = b(1-C). This is type S'' of N21, Section 2, and 12+d_10+dh_10 = 43.
First method: nodes between -1.13 and 2.01.
The supervisor repeated two tests for the first method; it passed.
Not done: enumeration of all trees; an existence certificate; a test of the rebuild command from a clean copy (the second method was rebuilt once on the workstation, with the same entries in the printed summary).

Rebuild (Julia 1.10, JULIA_PROJECT with ForwardDiff; first copy the programs of `../order21/` into this folder): `julia build43b.jl logs/joint_zeros_43_input.txt LINE NEWFILE 520 LINE`, LINE = 1 (first: NEWFILE.2) or 2 (second: NEWFILE.1). Tests from the repository root: `bash realization/dirk/order21b/tmp/tests43.sh FILE TAG`.

## 2. How it was found
1. *Joint zeros with a real right end.* Input: 13 to 15 joint zeros of the visible system and the left end from `zm.jl` (N21), four-parameter families. `tmp/zy.jl` walks in these families towards the pools of real right ends. Changes against `zq.jl` of N21: a random walk first, steps that may increase the distance, smaller node distances allowed on the way. The first hit came after two or three walks (about 40 s); in 250 s one core stored 86 points (many of them close to each other).
   *The last step of `zq.jl` had to be changed too.* `zq.jl` itself had reached no real end in the one log that I read (94 walks from two zeros). The first version of `zy.jl`, with the last step of `zq.jl`, reached two and lost both, because the joint projection in double precision failed (residual 1.5e-6, after a projection of the live part alone). Without any projection the joint residual is 1e-11 to 1.5e-9, and Newton's method in 520 bits converges quadratically from there (`logs/build_s43.log`: 1.5e-9, 5e-18, 8e-32, 8e-62, 1e-114).
2. *Linear tableau [N].* `methods/s43_linear_p21.txt` (the first joint zero without the tree equation): `check_words.py`, all words of length <= 8 and 300 random words of each length 9..20 hold up to 1.9e-99, length 21 fails (0.19). All rooted trees hold through order 20 (1e-100) and fail at order 21 (0.0016), as Lemma 5 of N21 predicts without (T).
3. *Tree equation.* k_3', k_4' enter only this equation. `build43b.jl` evaluates S = sum b t^2 / sum |b| t^2 at 40 random points (k_3',k_4') in 520 bits and uses bisection and the secant method on segments with a change of sign. For the first joint zero S lies between -0.85 and 0.27 (16 of 40 values positive). So this equation needs no search, as N21 expected. At one of four joint zeros (`j2a`, line 1) there was no change of sign (S from -0.042 to -0.0007).

**Tests of the tree sum [N]** (`tmp/zp.jl`, `logs/tree_planted.log`): at four live zeros, double precision and 300 bits differ by at most 1.7e-3 (relative). A planted value S(k*) was recovered on three of six segments, usually at another point (k_3',k_4'); the other three ended at poles. At a pole a weight passes through 0 and S tends to 1 or -1; `build43b.jl` recognizes this by the value after the bisection. `zt.jl` and `build43.jl` of N21 were not run; `build43b.jl` replaces both.
**A false solution [N].** At the second joint zero one segment led to a point where the entries of A are unbounded (max abs a = 5e156). `forest_random.py` printed *small* relative defects for this useless tableau (at most 7e-93 through order 21), but also at order 22 (1e-89), which must fail; `series_test_own.py` failed at order 1. So the failure at order 22 and the second test are both necessary. `build43b.jl` now rejects such points.

**What was slower or failed.** Continuation from live zeros with a real right end to left ends (`zl.jl` of N21, and `tmp/zn.jl`, `tmp/zo.jl` here, which allow complex nodes 11, 12, 11', 12' on the way): no arrival in about 50 paths; most paths stopped because Newton's method no longer contracted. `zo.jl` takes the closest pairs of large pools (`tmp/lw.jl`: 75 steps per second in the live family), but the pools were still not close (smallest distance 0.29). Stopped when `zy.jl` succeeded.

## 3. Order 22 with 47 stages: structure and count
21 left stages (type S'', solved in N21), six middle stages, 20 right stages: 1'..16' as for 43 stages and 17'..20' of order 10. d_10 = 16, d_11 = 20, dh_10 = 15, dh_11 = 19; 12+d_11+dh_10 = 12+dh_11+d_10 = 47. Known upper bound for order 22: none in the folders that I read.

**Lemma 6 [P].** *Let a tableau have order 22 for linear problems, bA = b(1-C), F_2 = 0, F_3 = <m>, F_4 = <m,cm>, b = 0 on Z, F_9 in K^Z, K^Z in F_10, F_10 = K^Z+<t> with t = 0 on Z, and let every row that annihilates F_6 vanish on the support of m. If (T) sum b t x = 0 for all x in F_11, it has order 22 for all trees.*
Proof (Lemma 2 of N20, one degree higher). H_k = F_k for k <= 19, H_20 = F_20+<t^2>, H_21 = F_21+tF_11+<At^2>. b annihilates H_20 and H_21: t is in F_11, so (T) gives sum b t^2 = 0; tF_11 by (T); bAt^2 = b(1-c)t^2 = 0 because t and ct are in F_11. Claim: the product of the stage vectors of a forest with k <= 21 vertices is kappa c^k+d with d in H_k. One tree: AH_(k-1) is in H_k. Forests with i >= j >= 1 vertices, i+j = k, and defects d_i, d_j: for j <= 2, d_j = 0 and c^j d_i is in H_k, since cH_20 is in H_21 (ct^2 = t(ct)). For j >= 3, i <= 18 and the linear terms are in F_k. d_i d_j for 3 <= j <= 9 lies in K^Z; for k >= 10 this is in F_k; for k <= 9, j is 3 or 4, the product is supported on the support of m and lies in F_6. (10,10): K^Z+<t^2>. (11,10): K^Z+tF_11. QED
The live part of F_11 has dimension 5, so (T) is **five equations**.

**The right end 1'..20' [P, short].** Variable s = 1-t. U_2 = V(8) after 16' (dimension 2) gives V(9) after 16' = U_2+JU_2+sU_2 =: V_6 (dimension 6). 17' and 18' are explicit: their functionals annihilate JV_6, and s acts on V_6/JU_2 by a 4 x 4 pencil whose eigenvalues are 0 (the node of 1'; not usable) and three others; two real ones are the nodes x_17', x_18'. 19' is implicit with one parameter, 20' with two. So 11+0+0+1+2 = 14 visible parameters, and V_2 = V(9) after 20' is a plane in a space of dimension 9, which also has 2*7 = 14 parameters: by count **every plane V_2 belongs to finitely many right ends** (complex in general).

**Node system [P, short; N]** (`nod22.jl`). L, p, F = Jp, W = <p,tp,F>, M_3 and the six middle stages as for 43 stages, now in ten coordinates. M_4 = <17',..,20'> contains M_3. M_4+JM_4+tM_4 has dimension 7 in nine coordinates. The part from M_3 is spanned by eight vectors, so it has dimension 7 under two equations; its annihilator n (two functionals) is V_2; and M_4 is the common kernel of n, nJ, nt, so it is determined. Then three equations for the flag (l_4, l_5, l_6). **Five equations for 13 unknowns, eight parameters.** Numerically: rank 5 (1e-2, then 1e-13) and M_3 in M_4 up to 3e-13 at the zeros; `tmp/nb.jl` finds a separated real zero about every 15 s on one core; walks: `tmp/nw.jl`.

*Counts [C] with ranks [N]:*

| system | unknowns | rank | parameters |
|---|---|---|---|
| node system `res22` | 13 | 5 | 8 |
| nodes and left end (`tmp/nl.jl`) | 23 | 16 (1.4e-5, then 1.6e-13) | 7 |
| nodes and real right end 1'..20' (`H22` in `match22.jl`) | 35 | 26 (4e-5, then 6e-12) | 9 (one hidden) |
| everything without tree equations (`FJ47` in `full47.jl`) | 53 | 43 by count | 10 (with k_3', k_4') |

So 10 parameters for the five tree equations.

## 4. Order 22 with 47 stages: programs and state
Visible system `vis22` (`vis22.jl`): the ten stages 1'..10' enter only through the six numbers (g',nu'), so their reality is left to the last step. y (31) = u (13) | g (6) | 12 numbers for 13'..20'; rank 23 and 8 parameters by count.
Chain (arguments: first line of each program):

    tmp/nb.jl -> tmp/nw.jl                node zeros u (13), walk
    tmp/nl.jl                             node zeros joined with left ends, u | L (23)
    tmp/ng.jl (or tmp/nv.jl)              zeros y (31) of the visible system, by continuation in V_2 (or Levenberg-Marquardt)
    tmp/jv.jl                             visible zeros joined with left ends, y | L (41)
    tmp/nz.jl                             real stages 1'..10' from the pools (as tmp/zy.jl for 43 stages), w (53)
    build47.jl IN LINE OUT 520 lin        tableau for linear problems; without lin: with the five tree equations

Other way: `tmp/oe.jl` starts from a real right end 1'..18' of the pools and gives zeros Q (35) of `F22` (`right22.jl`) directly; they would still have to be joined with left ends (no program yet).

**Solved [N]:** node system (`logs/node_zeros_47.txt`, 82 zeros); node zeros joined with left ends (`tmp/nl.jl`, the first one at path 10, 11 in about five minutes; `logs/nodes_left_47.txt`); the two conditions for l_1 with a fixed real right end (level 1, 15 unknowns, rank 11, about one start in 10); M_3 in M_4 with a real right end (`tmp/oc.jl`, level 2a: two zeros in about 150 level-1 solutions, rank 23 of 35 as counted).
**Not solved: the node system together with a right end 1'..20'.** No zero of `F22`, `vis22` or `fU` yet. So there is no linear tableau with 47 stages, and nothing is known about the tree equations. **Never run:** `tmp/jv.jl`, `tmp/nz.jl`, `full47.jl`, `build47.jl`, `fUc` in `visU.jl`.

*What failed, after short runs (1 to 4 minutes each):*
- The equations for the nodes and g together (first form of the node system, `M_4 = M_3+<g>` with six more unknowns): 995 starts, smallest residual 2e-5. Elimination of g (Section 3) solved it.
- `tmp/nm.jl` (continuation in V_2 from random real right ends): the planes are nearly orthogonal (distance 0.7 to 1.4, at most 1.41), and the paths stop at s < 0.01.
- `tmp/ng.jl` (the same with `vis22` and starts that were first walked towards each other, distance 0.14 to 0.9): stops at s < 0.003. The walk leads to points with singular values down to 1e-8: a small distance of the planes is not a good measure.
- `tmp/nv.jl` (Levenberg-Marquardt for `vis22`): about 300 starts per job, smallest residual 5e-3; Newton's method from there failed.
- `tmp/oc.jl`, level 2b (the three flag equations by descent from the two zeros of level 2a): smallest residual 0.013.

*In work:* `tmp/oe.jl` (walk in the 18-parameter family of level 1 that reduces the Newton correction for the other nine equations, then Newton's method), and `tmp/nu.jl` (`visU.jl`: the right end 1'..16' replaced by the plane U_2, which avoids the badly scaled numbers g; 35 unknowns, rank 25 by count).

## 5. What should come next
1. Read the logs of Section 6 ("ZERO" marks a zero).
2. *Zeros of `nu.jl`:* add V_3 = V(8) after 15' (`fUc`: one equation more than unknowns by count), then the planes of 11', 12' and the pools as in `tmp/zy.jl`. *Zeros of `oe.jl`:* the right end is already real; join with left ends by continuation in (x,q) as in `tmp/nl.jl` (45 unknowns, rank 37 by count).
3. First test of `build47.jl` with `lin`: words of length <= 21 must hold. Then five tree equations with ten parameters, with `natN.jl` (N20c) in double-double arithmetic.
4. If the right end resists: 48 stages with the left end T'' (N20c, Section 7), without tree equations.

## 6. Jobs
Workstation, folder `rk_dirk21b` (copies of the programs of `../order21/`, the files here, `pools/`, `in/`). Start: `bash tmp/launch.sh CORE SECONDS NAME COMMAND`; log `logs_ws/NAME.log`, PID in `pids.txt`; stop: `bash tmp/stop.sh NAME`.

| job | PID | core | ends at about | result file | meaning |
|---|---|---|---|---|---|
| oe1 | 3564110 | 46 | 14:22 | `tmp/oe1.txt` | zeros Q (35) of `F22`: nodes and a real right end 1'..20' |
| oe2 | 3564122 | 47 | 14:22 | `tmp/oe2.txt` | the same |
| oe3 | 3564121 | 62 | 14:22 | `tmp/oe3.txt` | the same |
| oe4 | 3564124 | 61 | 14:22 | `tmp/oe4.txt` | the same |
| nu1 | 3565742 | 42 | 14:13 | `tmp/nu1.txt` | zeros y (35) of `fU`: nodes and U_2, real stages not yet required |
| nu2 | 3566576 | 40 | 14:24 | `tmp/nu2.txt` | the same |
| nu3 | 3566578 | 45 | 14:24 | `tmp/nu3.txt` | the same |
| nl1 | 3558266 | 44 | 14:09 | `tmp/nl1.txt` | "ALL": node zero joined with a left end, u, L (23) |
| nb4 | 3558265 | 43 | 14:07 | `tmp/nb4.txt` | "GOOD": node zeros u (13) |

State at 13:57: no "ZERO" in `oe?` and `nu?`; all nine jobs running. Columns of `oe?`: "Newton" = smallest and tenth-percentile size of the last Newton correction (best 0.046 in oe4; a zero needs less than 1e-8); "|c| after the walk" = size of the correction at the start of Newton's method (best 0.089). Columns of `nu?`: residuals after Levenberg-Marquardt (best 0.0075), last Newton corrections (best 0.15). These runs are too short for a conclusion.

The jobs of N21 in `rk_dirk21` were stopped by their PIDs or have ended.
No command was refused. No sleep or polling loop was used, but logs were read repeatedly at short intervals, which the instructions exclude.

## 7. Files to commit
`NOTES.md`; `methods/`; `logs/`; `build43b.jl`, `nod22.jl`, `right22.jl`, `match22.jl`, `vis22.jl`, `visU.jl`, `full47.jl`, `build47.jl`; `tmp/{zy,zn,zo,zp,lw,nb,nw,nl,nm,nv,ng,nu,oc,oe,jv,nz}.jl`, `tmp/{all43,tests43}.sh`. Not: the other files in `tmp/` (`launch.sh` is an unchanged copy; the rest are tableaux and scratch). The programs need those of `../order21/` in the same folder.
