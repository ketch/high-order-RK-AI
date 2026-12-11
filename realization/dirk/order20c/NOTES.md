# DIRK methods: order 20 with 39 stages (found, numerical); order 21 with 44 stages (linear problems solved, ten tree equations open)

Date: 2026-12-08. Third agent; continues `../order20/NOTES.md` (N20), Sections 6d and 6e. No existence certificate, not peer reviewed, not formalized. Labels: [P] proved by hand; [X] exact; [M] modulo a prime; [N] numerical; [Q] quoted; [C] count or conjecture. Notation: `../order18/NOTES.md`, Section 0, and N20.

**Update 2026-12-11:** order 21 was reached later with 45 stages (`../order21/`, FINDINGS 130) and then 43 stages (`../order21b/`, FINDINGS 135), both numerical. The title and the statements below on order 21 ("no method yet", next steps) are the state of 2026-12-08.

**Result [N].** *`methods/s39_p20_first.txt` is a real DIRK tableau (A lower triangular, c = A1, 39 stages) of classical order 20.* Known before: 40 stages (N20); lower bound 35 [Q, `../lower/NOTES.md`].

| test of `s39_p20_first` (`logs/tests_39_a.log`, `structure_s39.log`, `perturbed_s39.log`) | result |
|---|---|
| `forest_random.py`, seeds 1 and 5, 130 digits, orders 1..20, largest relative defect | 1.1e-98 |
| the same at order 21 (must fail) | 1.8e-6, 1.2e-6 |
| `series_test_own.py`, three systems, orders 1..20; order 21 | 7.4e-94; 4.6e-9 to 9.7e-8 |
| a_30,20 changed by 1e-40, `forest_random.py` | defects 1.5e-40 at order 2, growing to 1.8e-30 |
| `structure.py` (from the file alone) | Z = {2,..,13}; d_1..d_10 = 0,0,1,2,3,5,7,9,13,16; dh_1..dh_10 = 0,0,1,2,3,5,7,9,12,15; F_8 in K^Z; F_9 = K^Z and one live defect; m^2 in F_6; bA = b(1-C) |
| max abs a, max abs b, smallest nonzero abs b, closest nodes | 1.7e12, 1.5e3, 6.6e-15, 1.1e-3 |

`methods/s39_p20_second.txt` (`logs/tests_39_b.log`): `forest_random.py`, seeds 1 and 5, at most 2.3e-99 through order 20, then 3.1e-5 and 1.6e-6; `series_test_own.py` at most 5.7e-95, then 2.1e-9 to 2.7e-8; max abs a = 8.2e9, max abs b = 2.2e3.

**Order 21: no method yet.** 44 and 45 stages: real tableaux of order 21 for linear problems (Section 5); missing: the ten tree equations (Section 6). Next steps: Section 9.

Not done: enumeration of all trees. The structure, Lemma 2, the live system and the joint zeros are those of N20, Section 6d (second agent); new here: the solution of the four tree equations.

## 1. Order 20 with 39 stages: programs
- `build39.jl` with the option `lin` works [N]: the tableau from the first joint zero of N20 satisfies 300 random words of each length 9..19 (all words of length <= 8) up to 9e-100 and fails at length 20 (0.06) (`logs/lin39.log`). So it is a real DIRK tableau with 39 stages and order 20 for linear problems.

- **`yt.jl` (four tree equations in double precision) is not reliable [N].** It reported five "solutions" (whitened residual 7e-11 to 1e-9). Two of them were projected in double-double arithmetic: their residuals are about 2e-7. For one of these Newton's method in 520 bits was tried (with the old combined step) and diverged. Reason: the smallest singular value of the linear part is about 2e-5, so the whitened sums have an error of about 1e-7; and the smallest singular value of the four equations is often also about 1e-7.
- *A residual test stops in narrow curved valleys.* With double-double arithmetic and the old step test (`tmp/yp.jl`) the iteration crept on with residuals near 5e-9.
- **What worked: `natN.jl`.** Newton's method on the zero set of the linear part, in double-double arithmetic (`dd.jl`), with steps accepted by the size of the simplified Newton correction (affine invariant test of Deuflhard) instead of the residual. About 0.07 s per step. `tmp/yq.jl` applies it to the stopped points of `yt.jl` (first argument negative) or to a walk from joint zeros (first argument positive).
  Results: from 61 stopped points of `yt.jl`, two runs in different orders gave 7 reported solutions (not all different points); from the walk (57 joint zeros, `logs/joint_zeros_39.txt`) the first one came in the third run (`logs/solutions_39.txt`; smallest singular value of the scaled equations 4.6e-4).
- `build39.jl`: the final Newton's method in high precision now takes a normal and a tangential step separately (`newton2`); the combined matrix has singular values down to 2e-10 and failed.

**Rebuild** (Julia 1.10, JULIA_PROJECT with ForwardDiff, a few minutes; tests from the repository root):

    julia build39.jl logs/solutions_39.txt 1 NEWFILE 520            (first;  logs/solutions_39_b.txt, line 1: second)
    python3 realization/checks/tools/forest_random.py realization/dirk/order20c/methods/s39_p20_first.txt 39 20 1 130
    python3 realization/checks/tools/series_test_own.py realization/dirk/order20c/methods/s39_p20_first.txt 39 20
    python3 structure.py methods/s39_p20_first.txt 10 39
Search again: joint zeros with `tmp/yj.jl` (chain: N20, end of Section 6d), then

    julia tmp/yq.jl SEED SECONDS OUT logs/joint_zeros_39.txt        (SEED > 0: walk; SEED < 0: the given points themselves);   bash tmp/bt.sh OUT TAG build39.jl 39 20 MAX

## 2. Order 21: the inequality [P]
n >= 12+d_10+dh_10 (p = 21) and n >= 12+d_11+dh_10 (p = 22) are the lines (O,O), p = 2q+1 and p = 2q, of the table in the proof of Theorem 10 of `../lower/NOTES.md` (q = 10, 11), for tableaux that are minimal in the sense of Lemma 1 there and have an origin row at both ends. The "+1" for odd p is Lemma 3(c) there. So N20, Section 6e, is wrong only in calling them unproved.

## 3. Order 21: trees and structure
**Lemma 3 [P].** *Let a tableau have order 21 for linear problems and satisfy the other hypotheses of Lemma 1 of N20 (F_2 = 0, F_3 = <m>, F_4 = <m,cm>, F_9 = K^Z, rows that annihilate F_6 vanish on the support of m). If (T) sum b x y = 0 for all x, y in F_10, it has order 21 for all trees.*
Proof. As Lemma 1 of N20: the product of the stage vectors of a forest with k <= 20 vertices is kappa c^k+d with d in F_k for k <= 19, and with d in F_20+F_10 F_10 for k = 20. Products d_i d_j, i >= j >= 3: for j <= 9 one factor lies in K^Z, and the argument of Lemma 1 applies; j = 10 occurs only for i = 10, k = 20. b annihilates F_20, and F_10 F_10 by (T). No word is applied to a product of degree 20. QED
With the left end of type T' the live part of F_10 is spanned by the continuations x_1..x_4 of the unit vectors at the live stages 15..18, and b = 0 on Z, so (T) is the matrix equation G = 0, G_ab = sum b x_a x_b (ten equations). So at least four weights of each sign are needed.

**Stages.** 18 left stages (T'), ten middle stages of order 10 from both sides, 16 right stages (44 stages, equality in Section 2) or 17 (45 stages).

## 4. Order 21: the middle block
Notation: L = U(9) = pP_4 after the 18 left stages, p = t prod(t-x_i); X = V(9) after the right stages (dimension 6 for 44 stages, 5 for 45), V(8) (dimension 2 or 1), M' = annihilator of X in tP_9. The middle stages carry operators A^, C^ on tP_9 (dimension 10), triangular and diagonal in the same basis, with A^f = Jf, C^f = tf for f in L, and A^f = Jf, C^f = tf modulo M' for all f [P, short: columns that vanish on the left stages 2..18, rows that vanish on the right stages]. W5 = columns supported on the last five middle stages. R = C^A^-A^C^-A^2 has the diagonal entries -a_ii^2.

**Explicit stages [P, short].** (a) vR = 0 for v in V(8). So 2 (44) or 1 (45) of the five right middle stages are explicit. (b) R maps L into M'. For 44 stages dim M' = 4, so the 5 x 5 block of R of the left middle stages is singular: **one of the five left middle stages is explicit as well.** This was not in N20.

**Left half [P].** nu_k(pq) = q(y_k) and nu_k(J(pq)) = sum_(j<=k) a_kj q(y_j) for the rows of the left middle stages. There is one h in L with Jh in pP_5; it gives one linear equation for each row of a. So x (4), y (5) and the ten strictly lower entries of a are free; W5 is the common kernel (`rowsA` in `op21.jl`).
**Right half [P].** On W5, A^ and C^ are determined by X: A_R, T_R (5 x 5). They must be triangular in the eigenbasis of T_R, in some order of its eigenvalues (real and distinct).
*45 stages:* for fixed real ends 10 equations (one of 11 is dependent) for 15 unknowns. *44 stages:* also t W5, J W5 in W5 modulo M' (ten numbers); rank 19 by count.
Count [C]: 45 stages: 14+15 (right) + 4+15 (left) - 25 = 23 visible parameters; 44 stages: 11+6+4+15-25 = 11, as in N20.

## 5. Order 21: elimination by levels [P, count]
Join condition: n_j(l_i) = 0 for the five left rows n_1..n_5 (numbered from the left) and the five right polynomials l_1..l_5 (numbered from the right), 25 equations. Take them in the order n_1, l_1, n_2, l_2, ... At level k:
- n_k annihilates p_k P_(5-k), J(p_k P_(4-k)) (11-2k vectors, p_k = p prod_(j<=k)(t-y_j)), l_1..l_(k-1), and is taken modulo n_1..n_(k-1): **n_k is unique given y_k.**
- *45 stages:* l_k annihilates (J-a_k)V, (s-c_k)V, V = V(9) after l_1..l_(k-1) (dimension 6-k), and n_1..n_(k-1), modulo l_1..l_(k-1): unique given (c_k, a_k), with one equation. n_k(l_k) = 0 is the second one. So level k is **two equations for (c_k, a_k) with y_k free** (level 1: l_1 explicit, one equation for c_1). For fixed real ends this leaves five parameters, as counted.
- *44 stages:* l_1, l_2 explicit with discrete nodes; levels 2 to 5 have one equation more than unknowns. These four equations are for the outer parameters (x and the right end).
Programs: `lev21.jl`, `tmp/l45.jl`; `lev44.jl`, `tmp/l44.jl`.
**45 stages, linear problem solved [N]** (`tmp/l45.jl`): about one zero in 5 to 10 s per core, with real left and right ends from the pools. Rank of `F45` (`joint45.jl`, 53 unknowns with both ends): 26 (6.3e-4, then 3e-11), 27 parameters. 83 zeros: `logs/linear_zeros_45.txt`.
**Linear tableau [N]** (`logs/lin45.log`, `build45.jl` with `lin` from `logs/linear_45_input.txt`): 45 stages, words of length <= 20 hold up to 2.6e-89 (300 random words for each length >= 9), length 21 fails; max abs a = 4.9e5. So it is a real DIRK tableau with 45 stages and order 21 for linear problems, not a method of order 21.
**What failed for the same equations before** (no zero): the general systems `f21` (390 starts), `g21` (about 900), `f45` with the normalization of `left5` (about 200), 25 cosines `rows21.jl` (about 100 runs of Levenberg-Marquardt and of continuation), the matrix form of Section 4 with Levenberg-Marquardt or Newton's method from random starts (about 1100 and 5000). The matrix form itself is correct (`tmp/val45.jl`, `logs/validation_op21.log`; one of four right ends was too badly conditioned for the check).
**44 stages, linear problem solved [N]** (`tmp/l44.jl`): after each level Newton's method (`natF`) for all equations so far, with x and the right end (from the pools) free. Without a condition on the left diagonal entries, level 5 converged only to corrections near 1e-8: a double root, as Section 4 (b) predicts. With "the fifth left middle stage is explicit" (argument EXL = 5) the first zeros came within 140 s. Rank 21 of 33 unknowns (3e-3, then 7e-11): 12 parameters (11 visible and one hidden), as counted. EXL = 1: level 1 converges, but every zero was rejected (coinciding nodes; not analyzed). EXL = 3: 155 tries at level 5, no zero. EXL = 2, 4: stopped after less than a minute, nothing known. 109 zeros for EXL = 5: `logs/middle_zeros_44.txt` (q (33) | EXL).
*Join with left ends* (`tmp/j44.jl`, continuation in x): 15 of the first 28 paths arrive. `F44` (`joint44.jl`, 48 unknowns): rank 33 (3e-3 to 3e-5, then 2e-11), 15 parameters. 19 different joint zeros: `logs/joint_zeros_44.txt` (z (48) | EXL), many of them from a few middle zeros.
**Linear tableau [N]** (`logs/lin44.log`, `build44.jl` with `lin` from `logs/linear_44_input.txt`): 44 stages, words of length <= 20 hold up to 6.3e-97, length 21 fails (relative error 1.1e2); max abs a = 4.7e5. So it is a real DIRK tableau with 44 stages and order 21 for linear problems. `forest_random.py`: all rooted trees hold through order 20 (2.3e-99) and fail at order 21 (0.002), as Lemma 3 predicts without (T).

## 6. Order 21: the ten tree equations G = 0 (state)
`tmp/ts.jl`: descent in double precision for S = L^-1 G L^-T, LL' = sum |b| x x' (eigenvalues of S between -1 and 1), inside the zero set of the linear part, with a barrier against close nodes; then `natnewt`. Before, `natnewt` alone (`tmp/t45.jl`, 45 stages, about ten runs) stopped with corrections 0.06 to 0.9.
*Count [C]:* 15 parameters (44 stages; 27 for 45 stages), ten equations.
*So far, no solution:* |S| falls from 0.3-1 to values between 3e-5 and 1e-2 in most runs, but a small |S| is not a solution: the Newton corrections afterwards were mostly 0.03 to 2 (smallest 0.008). The last version of `ts.jl` had made only about 20 runs when these notes were closed, so nothing can be concluded. At 39 stages more, and more different, joint zeros and accurate arithmetic were decisive. The programs for G were checked only through the linear tableau: moments of `live21` (1e-10), and order 20 but not 21 for all trees. **A planted test of `ts.jl` has not been done.**
When `ts.jl` prints SOL, the line in OUT is the input of `build44.jl` (45 stages: `build45.jl`): `bash tmp/bt.sh OUT TAG build44.jl 44 21 MAX` builds and runs both all-trees tests. The branch with tree equations of these two builders has never been run.

## 7. Order 22 with 48 stages, no tree equations (structure [P, C]; left end not finished)
**Lemma 4 [P].** *Let a tableau have order p = 21 or 22 for linear problems, F_2 = 0, F_3 = <m>, F_4 = <m,cm>, F_10 = K^Z, and let every row that annihilates F_6 vanish on the support of m. Then it has order p for all trees.* Proof: as Lemma 1 of N20; in a product of forests with i >= j vertices, i+j <= 21, so j <= 10 and d_j is in K^Z = F_10, which is in F_k for k >= 10; for k <= 9 (j = 3 or 4) the product is supported on the support of m, hence in F_6. QED
**Type T''.** Z = 16 stages of orders 2,3,4,5,5,6,6,7,7,8,8,8,9,9,9,9 (the first ten of `leftT.jl`, the others as the stages 11'..17' of `right17`), then five live stages of order 10, functionals = evaluations at x_1..x_5. (A relation sum A_iF'(x_i)+B_iF(x_i) = 0 on t^2P_9, dimension 10, needs six nodes, so rows of order 11 do not occur before the sixth live stage.) d_10 = 16, d_11 = 21.
With the right end 1'..16' (dh_10 = 15) and five right stages of order 10 (dh_11 = 20): n >= 12+d_11+dh_10 = 48 and 12+dh_11+d_10 = 48: 22 + 5 + 21 = **48 stages**.
*Count [C].* Left: 4+0+0+1+1+1+2+3 = 12 for Z, live stages -3,-2,-1,0,+1: 7 parameters (one of them the scale) for the five nodes. Right: 11+(0+0+1+2+3) = 17. Middle: ten equations. So 5+17-10 = 12 visible parameters.
*Middle block:* the same 25 cosines as for 44 stages at order 21, with p = t prod_(i<=5)(t-x_i) and the last coordinate of polynomials of degree 11 dropped; `lev44.jl` with nx = 5, `tmp/l44.jl` with left ends of `tmp/x22.jl`. One middle stage is explicit, as in Section 4 (b).
**Left end by hand [P, short; N]** (`tmp/x22.jl`; branch: first live stage explicit).
- Level 1: the functional of stage 17 may be taken as f -> (Jf)(x_1). With V(8) = <v_1,v_2> after stage 16 the conditions reduce to one equation (J^2v_1 Jv_2-J^2v_2 Jv_1)(x_1) = 0; then k_17 = (J^2v/Jv)(x_1), x_17 = x_1-k_17 (`lev1`; residual 1e-13, rank 7).
- Level 2: V = V(8) after stage 15 (dimension 3). x_1 determines u in V with (Ju)(x_1) = (J^2u)(x_1) = 0. With H = Ju: a_2 = JH/H(x_2), a_21 = a_2H(x_2)/((x_2-x_1)u(x_1)). Two equations for (x_1,x_2): (Ju)(x_2) = a_2u(x_2)+a_21u(x_1), and a common eigenvector of the 2 x 2 matrices of J and t on V/<u>; it gives the stages 16, 17 (`eq2`, `lev2`; several solutions per second). Newton's method from random starts had found none in about 1000 (level 1) and 560 (level 2) starts.
- Levels 3 to 5: one equation more than unknowns, as many, one less; Newton's method with all parameters free. **Not reached: no left end of type T'' exists yet.** The solutions of `lev2` satisfy the equations (residuals 1e-13 to 1e-10, `logs/left_22_levels.log`), but none of about 600 tries per job was accepted: many are rejected by `okl` (real, separated nodes, sizes), and a failure of the `natF` call after it is not counted. This has not been analyzed; it is the first thing to debug.
**The same left end gives order 21 with 44 stages without tree equations [C]:** 22 + 5 + 17, the scheme of (20,40) with five nodes x: 5+14-10 = 9 visible parameters. Not tried.

Never run: `tmp/l44.jl` in its last form with five nodes, `joint48.jl`, `tmp/j48.jl`, `build48.jl` (they contain the plan above), `tmp/t44.jl`.

## 8. Order 21 with 43 stages, order 22 with 47 stages [C; nothing programmed]
Left type S'' (the analogue of S', N20, Section 6d): |Z| = 15 (orders 2,3,4,5,5,6,6,7,7,8,8,8,9,9,9), live stages of orders 9, 10,10,10,10; F_10 = K^Z+<t>, d_10 = 16, d_11 = 20.
- **p = 21: 21 + 6 + 16 = 43 stages**, the 39-stage scheme with five nodes x; 12+d_10+dh_10 = 43. The only product of defects that is not covered is (10,10), so one tree equation, sum b t^2 = 0 (argument of Lemma 2 of N20, sketch). Count: node system of `patY.jl` with 8 instead of 7 nodes: 6 parameters, right end -1, left end -1 (7 parameters with the scale for the 8 numbers (x,q)): 4 visible and 3 hidden parameters for one equation. `wordsY` cuts the words only after multiplication, so it should extend to five nodes; the join needs right functionals on tP_8 and left rows on tP_9.
- p = 22: 21 + 6 + 20 = 47 stages, five tree equations (sum b t x, x in F_11), about 10 parameters.
- *Left end, first steps by hand [P, sketch]:* live stage 1 (order 9): (Jf)(x_1) = a_1f(x_1) on V(8) after stage 16 (dimension 2). Live stage 2 has the functional f(x_2)-s_2f(x_1) and is explicit (or u(x_2) = 0): with u in V(8), u(x_1) = 0, H = Ju: H(x_1) = H(x_2) = 0, s_2 = JH(x_2)/JH(x_1). Taking the functional of stage 16 as f -> (Jf)(x_2)-s_2(Jf)(x_1)-beta f(x_1), everything follows from x_1 by root finding in one variable (u is unique in V(8) after stage 15; a quadratic equation gives k_16+x_16).
These counts should be confirmed with numerical ranks before a long search.

## 9. What should come next
1. Read the logs of Section 10. If there is a solution: build, test. If not: more different middle zeros (`tmp/l44.jl SEED SEC OUT 5 LEFT POOLS`), join them (`tmp/j44.jl`), and a planted test of `ts.jl`.
2. Section 8 (43 stages, one tree equation) is the most promising way past 44, if the left end S'' exists; Section 7 (44 stages at order 21 and 48 at order 22 without tree equations) needs the left end T''.

## 10. Jobs, commands, refused commands
Workstation, folder `rk_dirk20c` (copies of these programs, `pools/`, `tmp/bw_1.txt` = 4942 left ends of type T'; not in the repository). Start: `bash tmp/launch.sh CORE SECONDS NAME COMMAND`. Started 2026-12-08 13:14, limit 3600 s (the programs stop after 3300 s), 3 GB each:

| job | PID | core | log | result file |
|---|---|---|---|---|
| ts44c1 | 3491574 | 40 | `logs_ws/ts44c1.log` | `tmp/ts44c1.txt` |
| ts44c2 | 3491583 | 42 | `logs_ws/ts44c2.log` | `tmp/ts44c2.txt` |
| ts44c3 | 3491584 | 44 | `logs_ws/ts44c3.log` | `tmp/ts44c3.txt` |
| ts44c4 | 3491582 | 45 | `logs_ws/ts44c4.log` | `tmp/ts44c4.txt` |
| ts44c5 | 3491585 | 46 | `logs_ws/ts44c5.log` | `tmp/ts44c5.txt` |
| ts44c6 | 3491581 | 47 | `logs_ws/ts44c6.log` | `tmp/ts44c6.txt` |
| ts44c7 | 3491587 | 62 | `logs_ws/ts44c7.log` | `tmp/ts44c7.txt` |
| ts45c (45 stages) | 3491586 | 41 | `logs_ws/ts45c.log` | `tmp/ts45c.txt` |

Meaning: "|S|" = results of the descent; "Newton ... |c|" = correction after Newton's method in double precision; "finish |c|" = after double-double; "SOL" = solution of all equations in double-double arithmetic. Everything else was stopped or has ended, also the jobs of N20. Cores 43 and 61 are free.
Commands for order 21 (arguments: first line of each program): `tmp/l45.jl` -> `tmp/ts.jl 45`; `tmp/l44.jl` -> `tmp/j44.jl` -> `tmp/ts.jl 44`.
No command was refused. The instructions exclude waiting; none was used, but several logs were read repeatedly at short intervals.

## 11. Files to commit
`NOTES.md`, `*.jl`, `*.py`, `start14.txt`, `methods/`, `logs/`, `tmp/*.jl`, `tmp/*.sh`. Not the other files in `tmp/`.
New here: `dd.jl`, `natN.jl`, `live21.jl`, `mid45.jl`, `tab21.jl`, `rows21.jl`, `node21.jl`, `op21.jl`, `lev21.jl`, `lev44.jl`, `joint44.jl`, `joint45.jl`, `joint48.jl`, `join21.jl`, `leftX.jl`, `build44.jl`, `build45.jl`, `build48.jl`; changed: `build39.jl`, `tmp/yt.jl`; in `tmp/`: `yp`, `yq`, `ts`, `t44`, `t45`, `l44`, `l45`, `j44`, `j48`, `x22`, `val45`, `c45`, `d45`, `k45`, `m45`, `n21`, `ng21`, `o44`, `o45`, `o45w` (`.jl`). `tmp/m4_18.jl`: copy of `../order18b/tmp/m4.jl`. All others: copies from `../order20/`. Unchanged copies are not stored here again; copy them into this folder before running anything.
