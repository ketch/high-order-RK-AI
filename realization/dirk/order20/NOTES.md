# DIRK methods of order 19 with 36 stages and of order 20 with 40 stages, all rooted trees; state of order 20 with 39 stages

Date: 2026-12-08. Two agents, one after the other (Sections 1 to 6a: the first; 6b to 6d: the second, with the left end and the programs of the first). **Methods were found for (order, stages) = (19,36) and (20,40), numerical. 39 stages at order 20: no method yet.** No existence certificate, not peer reviewed, not formalized. The supervisor repeated both all-trees tests for `s36_p19_first` and `s40_p20_first`.

**Update 2026-12-11:** a DIRK method of order 20 with 39 stages was found later (`../order20c/`, FINDINGS 125; numerical). "39 stages at order 20: no method yet" and the list of jobs "Running at the time of writing" (near the end) are the state of 2026-12-08.

**Result, order 20 [N].** *`methods/s40_p20_first.txt` is a real DIRK tableau (A lower triangular, c = A1, 40 stages, 109 digits) of classical order 20.*

| test of `s40_p20_first` (`logs/tests_20.log`, `structure_s40.log`, `perturbed_s40.log`) | result |
|---|---|
| `forest_random.py`, seeds 1 and 5, orders 1..20, largest relative defect | 2.3e-97 |
| the same at order 21 (must fail) | 3.6e-4, 6.7e-6 |
| `series_test_own.py`, three systems, orders 1..20; order 21 | 2.2e-91; 1.1e-9 to 3.6e-8 |
| a_30,20 changed by 1e-40, `forest_random.py` | defects 6e-41 at order 2, growing to 4e-33 |
| `structure.py` (from the file alone) | Z = {2,..,14}; d_1..d_10 = 0,0,1,2,3,5,7,9,13,17; dh_1..dh_10 = 0,0,1,2,3,5,7,9,12,16; F_9 = K^Z; m^2 in F_6; bA = b(1-C) |
| max abs a, max abs b, smallest nonzero abs b, closest nodes | 1.8e8, 7.4e3, 1.2e-10, 1.3e-4 |

Not done: enumeration of all trees. Known before: 41 stages (`../../moderate/dirk2/NOTES.md` [N]); lower bound 35.

**Result, order 19 [N].** *`methods/s36_p19_first.txt` and `methods/s36_p19_second.txt` are real DIRK tableaux (A lower triangular, c = A1, 36 stages, 109 digits) of classical order 19.*

| | first | second |
|---|---|---|
| `forest_random.py`, seeds 1 and 5, orders 1..19, largest relative defect | 5.7e-97 | 1.3e-100 |
| the same at order 20 (must fail) | 4.5e-5, 2.5e-5 | 1.9e-5, 1.5e-5 |
| `series_test_own.py`, three systems, orders 1..19 | 6.5e-94 | 1.2e-95 |
| max abs a, max abs b, smallest nonzero abs b | 7.1e13, 1.3e3, 6.5e-19 | 4.5e8, 321, 9.7e-13 |

`structure.py` for `second` (`logs/structure_second.log`): Z = {2,..,14}; d_1..d_10 = 0,0,1,2,3,5,7,9,13,17; dh_1..dh_10 = 0,0,1,2,3,5,7,9,12,17; F_9 = K^Z (entries on live stages at most 2.4e-81, rounding); m^2 in F_6; bA = b(1-C). All tests: `logs/tests.log`. Not done: enumeration of all trees, perturbation test.

Known before: 37 stages at order 19, 41 at order 20 (`../../moderate/dirk2/NOTES.md` [N]); lower bounds 33 and 35 (`../lower/NOTES.md` [Q]).
Labels: [P] proved by hand; [X] exact; [M] modulo a prime; [N] numerical; [Q] quoted; [C] count or conjecture. O18 = `../order18/NOTES.md`; notation of O18, Section 0: F_k, d_k (defects of columns), dh_k (rows), Z (stages of weight 0), K^Z, J, B, U(j), V(j), leftT, primes = stages counted from the end.

## 1. Type T' and why it has no tree equations
Left part, 18 stages: 1 | Z = {2,..,14} of orders 2,3,4,5,5,6,6,7,7,8,8,8,8 | live stages 15..18 of order 9, functionals = evaluations at x_1..x_4. F_9 = K^Z, d_9 = 13.
Stages 2..8 are those of `leftT.jl` (O18, Section 5): m (spanning F_3) is supported on {2,3,4,6}, and all rows of order >= 6 vanish there.

**Lemma 1 [P].** *Let a tableau have order p = 19 or 20 for linear problems, F_2 = 0, F_3 = <m>, F_4 = <m,cm>, F_9 = K^Z, and let every row that annihilates F_6 vanish on the support of m. Then it has order p for all trees.*
Proof. Claim: the product of the stage vectors of a forest with k <= p-1 vertices is kappa c^k + d with d in F_k. One tree: AF_(k-1) is in F_k. Product of forests with i >= j vertices and defects d_i, d_j: the terms c^j d_i, c^i d_j are in F_k. d_i d_j: zero if j <= 2; otherwise j <= (p-1)/2 < 10, so d_j is in K^Z, and so is the product; K^Z = F_9 is in F_k for k >= 9. For k <= 8, j is 3 or 4, so d_j is a multiple of m; the product is supported on the support of m, hence in F_6, which is in F_k because k >= 6. b annihilates F_k for k <= p-1. QED
(In O18 the block Z had to satisfy K^Z in F_8.)

## 2. Counts [C]
u_j = dim U(j). One more stage of order j: explicit u_j-2u_(j-1)+u_(j-2) parameters; implicit with U(j-2) = 0: u_j+1-2u_(j-1).
*Left end:* stages 2..10: 4; 11, 12: 0, 0; 13: 1; 14: 2; live stages 15..18: -2, -1, 0, +1. Total 4+0+0+1+2-2-1+0+1 = 5 parameters (one of them the scale) for the four nodes x_1..x_4.
*Right end:* ten stages 6 visible (and one hidden, k_3', k_4'); 11', 12': 0, 0; 13': 1; then order 9: 1, 1, 2, 3, 4.

| p, n | left + middle + right | parameters - equations | tree equations |
|---|---|---|---|
| **20, 40** | 18 + 5 + 17 | 4 + 14 - 10 = **8** visible | none |
| **19, 36** | 18 + 18 | 4 + 18 - 20 = **2** visible | none |
| 20, 39 | type S' : \|Z\| = 12, live orders 8, 9, 9, 9; 17 + 6 + 16 | about 4 - 2 visible, 3 hidden | 4 (as 32 stages at order 18) |

Bounds used: n >= 11+d_10+dh_9 and n >= 11+dh_10+d_9 (p = 20); n >= 11+d_9+dh_9, n >= 10+d_10+dh_8, n >= 10+dh_10+d_8 (p = 19).
**Not promising [C; zero count P, sketch].** The first row of order 10 occurs at the fifth live stage or later (Hermite interpolation, as in O18). If after four live nodes some u != 0 in U(8) vanishes at x_1..x_4 and Ju does too, then Ju has double zeros at 0, x_1..x_4, ten zeros, but degree <= 9.
- *p = 19, n = 35*, d_9 = dh_9 = 12: |Z| = 12 or |Z| = 11 with one live defect of degree 9 are excluded by this (distinct nodes). d_9 = 13 (S'), dh_9 = 11: overdetermined by at least 1, and no right end with dh_9 = 11 is known.
- *p = 17, n = 28*, d_8 = dh_8 = 9: the same count (degree <= 8) excludes |Z| = 9, 8, 7 with 0, 1, 2 live defects in F_8, for distinct live nodes.
- *p = 18, n = 31*: needs d_9 <= 12, so |Z| <= 8; only the type of O18 (overdetermined by about 5) was found.

## 3. Programs
Order 19 and left end: `right.jl` (stages 11'..17'), `mid.jl` (middle stages), `vis.jl` (right end through its six visible numbers), `str.jl`, `e19.jl`, `full19.jl` (Section 4), `leftV.jl`, `lefttab.jl` (left end), `joint19.jl`, `join.jl`, `build36.jl`.
Order 20, 40 stages: `hsys.jl` (node system), `full20.jl` (live system), `match20.jl` (right end), `joint20.jl`, `build40.jl`. 39 stages: `patY.jl`, `match39.jl`, `leftW.jl`, `tmp/ya.jl`, `tmp/yw.jl`, `tmp/ym.jl`. Never run: `el20.jl`, `rightb.jl`. Others: copies from `../order18b/` (originally `../order18/`, `../order17/`, `../order16b/`).

## 4. Live system in explicit form
L = U(9) of the left part = p P_4, p = t prod(t-x_i). M = polynomials of the right functionals of order p-11 (d = 8 coordinates and M = <11',12',13'> for p = 19; d = 9 and M = <14',..,17'> for p = 20). B is diagonal in the basis phi_k, so "modulo the polynomials orthogonal to tP_(d-1)" means: drop the coordinates after the d-th.
Five middle stages (p = 19: 18',..,14') with nodes y_5, .., y_1 from left to right; p_i = p prod_(j>i)(t-y_j). Conditions: p_0 in M and Jp_i in <p_1..p_i>+M. Equivalently (Jf)(y_i) = sum_(j>=i) a_ij f(y_j) modulo M for f in L.
Let Q = {q in P_4 : Jpq in pP_5 + <phi_(d+1)..phi_10>}; dim Q = 3 (p = 19), 2 (p = 20). On Q the numbers a_ij do not depend on M. So y_5, y_4 satisfy 2+1 equations (p = 19) or 1+0 (p = 20), and the remaining a_ij are free (3 or 6 parameters). Then M is known, and it must belong to a right end.
Number of explicit middle stages: CA-AC-A^2 has rank <= 3 (p = 19) or <= 4 (p = 20) on the block of the middle stages, and its diagonal entries are -a_ii^2. So at least two or one of them are explicit, and the equations are singular unless a_ii = 0 is imposed.

**Order 19: pattern found [N].** l_1 = p_1 and l_3 = p_3 are explicit (from left to right: implicit, implicit, explicit, implicit, explicit, the same pattern as in O18). Then M = <Jp_1, p_0, z>; z exists if one equation for the nine nodes holds (`N3of` in `e19.jl`: in seven coordinates Y = <Jp_1, p_0, J^2p_1, tJp_1, tp_0> has dimension 5 and must contain z, Jz, tz). With Jp_i in <p_1..p_i>+M (i = 2, 3, 4) and a = 0 for l_3 this is a system for nine nodes only (`g19`). Rank 7 at regular zeros, so **2 parameters, as counted**. From random starts about 1 in 100 gives a regular zero with separated nodes (`tmp/g1.jl`).
*General position fails:* 2351 starts for p = 19, 967 for p = 20 (`tmp/c1.jl`), no zero. (Those runs used a division by a number that vanishes if l_1 is explicit; corrected afterwards in `mid.jl`.)
*Real right end* (`tmp/w19.jl`): planes <11',12'> in M (`ends.jl`), walk towards entries of the pools of real ends, continuation in (g',nu'). `full19.jl`: 21 unknowns, rank 16: 5 parameters, as counted [N].

## 5. Left end of type T' [N]
`tmp/b3.jl`: branch a_15,15 = 0. With U(7) = <u> and H = Ju: H(x_1) = (JH)(x_1) = 0 and one more equation; then x_2, then x_3 by root finding; x_4 is free. The other possibility is u(x_1) = 0 (if f = u, tu, Ju are put into (Jf)(x_1) = a_15,15 f(x_1), then a_15,15^2 u(x_1) = 0 follows [P]); not searched by steps. Levenberg-Marquardt for all equations at once ends at x_j = 0 or x_i = x_j.
`tmp/bw.jl`: walk in this family; rank 12 of 17 unknowns: **5 parameters, as counted**.

## 6. Joint zeros (19,36) [N]
`joint19.jl`, `tmp/j19.jl`: continuation in the difference of x_1..x_4 between the live part and the left end, 34 unknowns, rank 28 (at `first`: singular values 5.9e-4, then 1.0e-10 in double precision), 6 parameters, as counted. A first run of 120 s gave 6 joint zeros (the first 3 are in `logs/joint_zeros_19_a.txt`), a second one, stopped early, more than 36 (`logs/joint_zeros_19_b.txt`). Five tableaux were built (lines 1 to 3 of `_a`, 1 and 2 of `_b`); I read the all-trees test for three of them, and all three pass (two are stored; the third, line 1 of `_b`, has max abs a 4.2e9).

## 6a. Rebuild and search again
    julia build36.jl logs/joint_zeros_19_a.txt 1 NEWFILE 520          (first; line 2: second; about 1 minute; needs JULIA_PROJECT with ForwardDiff)
    python3 ../../checks/tools/forest_random.py methods/s36_p19_second.txt 36 19;   python3 ../../checks/tools/series_test_own.py methods/s36_p19_second.txt 36 19
    python3 structure.py methods/s36_p19_second.txt 10 36

Chain (through `tmp/launch.sh CORE SECONDS NAME COMMAND`, logs in `logs_ws/`, PIDs in `pids.txt`):

    julia tmp/g1.jl SEED SEC OUT 3                  zeros of the node system (last column must be rewritten from 3.0 to 3 for the next step); result: logs/node_zeros_19.txt
    julia tmp/w19.jl SEED SEC OUT NODEZEROS pools/pool1.txt pools/pool2.txt pools/pool3.txt     real right ends; logs/live_zeros_19.txt
    julia tmp/b3.jl SEED SEC OUT;  julia tmp/bw.jl SEED SEC OUT LEFTENDS                        left ends; logs/left_ends.txt; walk
    julia tmp/j19.jl SEED SEC OUT LIVE LEFT...;  bash tmp/bt.sh IN TAG build36.jl 36 19 MAX     joint zeros; tableaux and tests

The pools of real right ends are those of `../order16b/` (on the workstation only, folders `rk_dirk18/pools`, `rk_dirk20/pools`).

## 6b. Order 20 with 40 stages: the explicit form
Notation: middle stages l_1..l_5 from right to left with nodes y_1..y_5; p = t prod(t-x_i), p_5 = p, p_(i-1) = (t-y_i)p_i; L = U(9) = pP_4; M = M_4 = span of the functionals of 14'..17' as polynomials in t (nine coordinates). Conditions: p_0 in M, Jp_i in <p_1..p_i>+M. a_ij: coefficients of Jp_i.

**Which middle stage is explicit [P, short].** After 17' the space V(8) of the right part has dimension 1; let v span it, and phi(f) = int f(t)v(1-t)dt. Then V(9) (dimension 5) contains v, sv, Jv. Since tJ-Jt = J^2, the matrix of CA-AC-A^2 on the middle stages kills the vector (phi(p_i))_i. So if i is the first index with phi(p_i) != 0, then a_ii = 0. If phi(p_i) = 0 and a_ii != 0, the functional of l_i vanishes on <v,sv,Jv>. Because dim V(9) = 5, i is 1, 2 or 3. With a_ii as unknowns the equations are singular at every zero; this is one reason why the general solvers failed.
**Used here: i = 3**, so l_1 and l_2 vanish on <v,sv,Jv>. Put h = p_2 = t prod(t-x_i)(t-y_3)(t-y_4)(t-y_5), of degree 8. Then:
1. phi(w) = 0 for the six words w = h, th, t^2h, Jh, tJh, J^2h and for t^3h, (t^2J-tJ^2)h, (tJ^2-2J^3)h (from p_1 = (t-y_2)h; y_2 drops out). These are nine vectors in eight coordinates: **two equations for the roots of h, and then v is known.**
2. l_3: phi(Jp_3) = phi(J^2p_3) = 0: two equations.
3. l_4: with P3 = phi(p_3), P4 = phi(p_4), K1 = phi(Jp_4), K2 = phi(J^2p_4): (y_4-y_3)(K1^2-K2 P4)+K2(K1-P3) = 0, one equation; a_44 = K2/K1.
4. l_5: no equation (three numbers a_55, a_54, a_53 from three linear equations).

**So the seven nodes x_1..x_4, y_3, y_4, y_5 satisfy five equations** (`hsys.jl`, `fh`), and neither y_1, y_2 nor the right end occurs in them. Rank 5 at regular zeros [N]: two parameters. From random starts: 4474 starts in 60 s, 830 zeros, 151 of them regular with separated nodes (`tmp/ha.jl`).

**Right end.** It must satisfy V(8) = <v> (7 equations), and then l_1, l_2 need (t-y_1)p_1 in M and Jp_1 in <p_1>+M: two equations with the unknown y_2 (`join20` in `full20.jl`). Count: 2+14-7-1 = 8 visible parameters, as in Section 2, and one hidden one.
*Two steps (`match20.jl`, `tmp/hn.jl`).* Chain C1 is used (14', 15' explicit, 16', 17' implicit).
(a) v lies in V(8) after 15', which has dimension 3: only five equations for the stages 1'..15'. Random real ends are taken from the pools, with the nearest of 22785 points of a walk in the node family (`tmp/hw.jl`); pairs are ranked by the length of the Gauss-Newton step, then v-(1-s)de in V(8) is continued from s = 0 to 1 with all other equations kept (26 arrivals in 116 paths, 150 s).
(b) For fixed nodes and stages 1'..15', the six unknowns y_2, k_16, x_16, k_17, x_17, s_17 satisfy equations of rank 4: Levenberg-Marquardt from random starts (279 zeros in 1000 starts).
*Rank of the live system* (`f20`, 27 unknowns): 18 (singular values 7e-5, then 1e-11), 9 parameters, as counted [N].

**Join with the left end** of Section 5 (`joint20.jl`, `tmp/j20.jl`; continuation in the difference of x_1..x_4): 40 unknowns, rank 30 (at `first`: 1.4e-5, then 6.4e-12). Three jobs of about 165 s: 34 arrivals in 293 paths at the last count read, 36 in the files. `logs/joint_zeros_20_a.txt` has the one that was built; `logs/joint_zeros_20_b.txt` has all 36 joint zeros of the three jobs, also this one. No other tableau was built, so nothing is known about the sizes of the others. No tree equations remain (Lemma 1).

**What failed before.**
- The general systems of the first agent (`v20`, `v20b` in `vis.jl`, `two` in `str.jl`; about 4000 starts together): no zero. The same formulation at order 19 also failed a planted test (`tmp/val19.jl`, `logs/validation_v19.log`), so these runs say nothing.
- Matching all 17 right stages with v at once: a few hundred paths and Levenberg-Marquardt runs, no arrival. These programs (deleted) had errors: the signs of the functionals jump (Householder), and later the continuation had an inconsistent target. They say nothing about the method.
- Positions i = 1, 2 of the explicit middle stage and chain C2 (`rightb.jl`, never run): not tried.

## 6c. Rebuild and search again, order 20

    julia build40.jl logs/joint_zeros_20_a.txt 1 NEWFILE 520          (s40_p20_first; one to two minutes; needs JULIA_PROJECT with ForwardDiff)
    python3 ../../checks/tools/forest_random.py methods/s40_p20_first.txt 40 20;   python3 ../../checks/tools/series_test_own.py methods/s40_p20_first.txt 40 20
    python3 structure.py methods/s40_p20_first.txt 10 40

Chain (through `tmp/launch.sh CORE SECONDS NAME COMMAND`):

    julia tmp/ha.jl SEED SEC OUT                                      zeros of the node system (logs/node_zeros_20.txt: 100 of them)
    julia tmp/hw.jl SEED SEC OUT NODEZEROS                            walk in the two-parameter family
    julia tmp/hn.jl SEED SEC OUT WALK pool1,pool2,pool3               live zeros with a real right end (logs/live_zeros_20.txt: 40 of them)
    julia tmp/b3.jl, tmp/bw.jl                                        left ends (Section 6a)
    julia tmp/j20.jl SEED SEC OUT LIVE LEFT...;  bash tmp/bt.sh IN TAG build40.jl 40 20 MAX     joint zeros; tableaux and tests

## 6d. Order 20 with 39 stages: state
Type S' : |Z| = 12 (orders 2,3,4,5,5,6,6,7,7,8,8,8), live stages of orders 8, 9, 9, 9, so d_9 = 13, d_10 = 16, F_9 = K^Z+<t>. Right: dh_9 = 12, dh_10 = 15 (three stages of order 9). 17 + 6 + 16 = 39, and both bounds of Section 2 are equalities.
**Lemma 2 [P].** *Let a 39-stage tableau have order 20 for linear problems, bA = b(1-C), F_2 = 0, F_3 = <m>, F_4 = <m,cm>, b = 0 on Z, F_8 in K^Z, K^Z in F_9, F_9 = K^Z+<t> with t = 0 on Z, and let every row that annihilates F_6 vanish on the support of m. If (T) sum b t x = 0 for all x in F_10, it has order 20 for all trees.*
Proof. H_k = F_k for k <= 17, H_18 = F_18+<t^2>, H_19 = F_19+tF_10+<At^2>. b annihilates H_k: (T), and bAt^2 = b(1-c)t^2 = 0 because t, ct are in F_10. Claim: the product of the stage vectors of a forest with k <= 19 vertices is kappa c^k+d, d in H_k. One tree: AH_(k-1) is in H_k. Forests with i >= j vertices, defects d_i, d_j: for j <= 2 only c^j d_i occurs, and cH_18 is in H_19. For j >= 3, i <= 16 and the linear terms are in F_k. d_i d_j: if j <= 8, it is in K^Z, hence in F_k for k >= 9; for k <= 8, d_j is a multiple of m or a combination of m and cm, so the product is supported on the support of m and lies in F_6. (9,9): K^Z+<t^2>; (10,9): K^Z+tF_10. QED
The live part of F_10 has dimension 4, so (T) is four equations.
**Explicit form [P, sketch]** (`patY.jl`). U(8) = <p>, p = t prod(t-x_i)q, q of degree 3, F = Jp, L = U(9) = t prod(t-x_i)P_4+<F>, W = <p,tp,F>. Pattern from right to left: l_1 = fF-u (explicit), l_2 = F, l_3 = p (explicit), l_4, l_5, l_6 implicit; u = (t-y_3)p; M_3 as in O18, Section 3, now in nine coordinates, with five numbers w_1, w_2, f, y_1, y_3.
- t acts on L/W as multiplication by t on polynomials modulo q. **So q = (t-y_4)(t-y_5)(t-y_6)**, and the only conditions for l_4, l_5, l_6 are Jp_4 in <p_4>+Y and Jp_5 in <p_4,p_5>+Y with p_4 = p/(t-y_4), p_5 = p_4/(t-y_5), Y = <p,tp,t^2p,F,tF,JF>: **three equations for seven nodes** (`rY3`).
- M_3 belongs to a right end only if M_3+JM_3+tM_3 has dimension 6 in eight coordinates. It is spanned by M_3, four words of length 3 and (tJ-Jt-J^2)l_2: eight vectors, four equations (`rankY`). V2 = V(8) after 16' is the annihilator, of dimension 2.
- *Decoupling.* V2 contains a functional phi_1 with phi_1(t^k p) = y_3^k and phi_1 = 0 on all words of p with a factor J. This gives two equations for the seven nodes and y_3 alone (`rY5`: five equations, eight unknowns). The other two equations are for w_1, w_2, f, y_1.
**Node system solved [N]:** `tmp/ya.jl` finds about one node set in 90 starts, and then about 55% of the starts for (w_1, w_2, f, y_1) converge (94 separated zeros in 180 starts). Rank 7 (singular values 1e-2, then 1e-13), five parameters, as counted. `logs/node_zeros_39.txt`: 100 zeros. Walks: `tmp/yw.jl`.
- *Right end.* V3 = V(8) after 15' must contain V2; k_16, x_16 follow (`stage16` in `match39.jl`). **Criterion for V3 (chain C1) [P, sketch; N]** (`critV` in `visY.jl`): U2 = {f' : f in V3, f'(0) = 0} has dimension 2, and sU2 is in U2+V3. These are 6 equations on the 15-dimensional Grassmannian, so 9 parameters, as counted for 1'..15'. So there are 5+(5-6) = 4 visible parameters by count.
- *Chain C2 cannot be used with this left end [C]:* there V2 = <Ju,(s-x_16)u> for one polynomial u. These are five equations for the node family alone; its points become isolated, and the left end needs two more conditions.
**Left end solved [N]** (`leftW.jl`, `tmp/wa.jl`, branch a_15,15 = 0): x_1 from a 2 x 2 determinant, x_2 from H(x_2) = 0 (u in U(7) with u(x_1) = 0, H = Ju), one equation for the end by Levenberg-Marquardt, x_3 from a 3 x 3 determinant, x_4 free. Rank 13 of 18 unknowns: five parameters (one of them the scale), as counted. They give 5 of the 7 numbers (x,q): minus 2. With three hidden parameters at the right about **5 parameters for 4 tree equations**, as for 32 stages at order 18.
**Visible system solved [N]** (`visY` in `visY.jl`, `tmp/va.jl`): 18 unknowns (node system and V3). The criterion alone also has zeros with y_1 equal to the node of 14' or 15' that are not right ends (rank 13, no stage 16'); the condition that V(9) after 15' has dimension 7 (`e16`, four numbers) excludes them. Then rank 14, four parameters, as counted; about one separated real zero in 100 to 300 starts.
**Live system with a real right end solved [N]** (`tmp/vw.jl`, `full39.jl`): walk towards entries of the pools in (g',nu'), continuation of the ten stages, as at order 19. Rank 21 (5.8e-4, then 8.6e-12): 7 parameters (4 visible, 3 hidden), as counted. At the first zero sum b c^j = 1/(j+1) for j <= 19 up to 7e-13 and sum b c^j t = 0 for j <= 10 up to 2e-10 (double precision). **So the live part of the linear problem with 39 stages has real solutions.**
**Not found by direct matching:** `tmp/ym.jl` (node zeros against V3 of random real ends): about 900 paths, one arrival, on the spurious component.
**Join with left ends** (`joint39.jl`, `tmp/yj.jl`, continuation in the difference of (x,s)): 39 unknowns, rank 34 at the starting points (3.8e-5, then 2e-12), 5 parameters, as counted.
**First joint zero [N]** (`logs/joint_zeros_39.txt`): residual 4e-10, rank 34 (2.5e-5, then 1.5e-10), 39 distinct real nodes between -1.72 and 1.53 (smallest distance 1e-3), moments to 6e-9 in double precision, smallest weight 5e-16, whitened tree sums 1.1e-2. So everything except (T) has a real solution. The job `lin39` builds the tableau from it (option `lin`) and tests it (`logs_ws/lin39.log`).
**Remaining:** more joint zeros (decisive at order 18), then the four tree equations (`tmp/yt.jl`, not tested yet), then the tableau (`build39.jl`, not tested yet; with the option `lin` it builds a tableau from a joint zero without the tree equations, a good first test). `tmp/pipe39.sh` runs these steps in sequence on one core.

*Chain (logs of 39 stages: `logs/*_39.txt`):* `tmp/ya.jl` (node zeros) -> `tmp/yw.jl` (walk) -> `tmp/va.jl` (visible zeros) -> `tmp/vw.jl` (real right end); `tmp/wa.jl` -> `tmp/wb.jl` (left ends, walk); `tmp/yj.jl` -> `tmp/yt.jl` -> `build39.jl`. Arguments: first line of each program.

**Running at the time of writing:** `yj4` to `yj8` (cores 44 to 47, 62; 1300 s each), `lin39` (core 43, at most 900 s) and `pipe_pa` to `pipe_pd` (cores 40, 41, 42, 61; at most 14000 s). Logs: `logs_ws/pipe_p?.log`, `logs_ws/yj?.log` on the workstation, folder `rk_dirk20`. "ALL" marks a joint zero, "SOL" a solution of the tree equations, which is followed by the two all-trees tests of `built/p?_i.txt`.

## 6e. Orders 21 and 22: counts only [C]
Bounds of the same kind: n >= 12+d_10+dh_10 (p = 21), n >= 12+d_11+dh_10 and n >= 12+dh_11+d_10 (p = 22). I extrapolated them from orders 17 to 20 and did not prove them.
- **p = 21, 44 stages:** left end T' (18 stages, solved in Section 5), right end 1'..16' with dh_10 = 15 (solved in Section 6d), ten stages of order 10 (five seen from the left, five from the right). *Tree equations [P, short]:* with the hypotheses of Lemma 1 the only products that are not covered are those of degrees (10,10). F_10 = K^Z+<x_1..x_4>, so the conditions are sum b x_i x_j = 0, i <= j: **10 equations**. *Parameters [C]:* left 4+(1+2+3+4+5), right 11+(0+0+1+2+3); join at most 25 equations (at order 19 the same block costs 20): 4+15+17-25 = 11 or more visible parameters, and three hidden ones. So 14 or more for 10 equations: favorable. The explicit middle stages (pivots of V(8), as in Sections 6b and 6d) must be found first.
- p = 21, left end S' (d_10 = 16): 43 stages, with many more tree equations (t x for x in F_11, and x y for x, y in F_10). Not counted.
- p = 22: with T' the products of degrees (11,10) give too many tree equations; an end with F_10 = K^Z would give about 49 or 50 stages. Rough.

## 7. Jobs, refused commands, slips
- Jobs: see the final lines of Section 6d; everything else has ended or was stopped by PID.
- First agent: one command was refused by the permission check, an ssh command that waited for a job to end (`timeout 50 tail --pid=...`); waiting was excluded by the instructions; not repeated. Before that, a stop command contained `sleep 2` (see `../order18b/NOTES.md`). Some stopped Julia processes went on for a few minutes and shared a core with new jobs: check with `ps` after `kill`, then `kill -9` the same PID.
- Second agent: no command was refused. One command contained `sleep 0` (no waiting time, but excluded by the instructions); not repeated. A build shared a core with another job for about a minute. In zsh, `$W:rk...` is read with the modifier `:r`; a copy command therefore made a wrongly named local folder, which was deleted at once. Write `"${W}:path"`.
- `trycatch` in `walk.jl` hides ArgumentError, so a wrong array size looks like a failed start. Call new functions once without it.

## 8. Files to commit
`NOTES.md`, `*.jl`, `*.py`, `start14.txt`, `methods/`, `logs/`, `tmp/*.jl`, `tmp/*.sh`. Not the other files in `tmp/`.
