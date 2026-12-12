# Explicit methods of orders 23 and 25 to 30 with 61, 72, 77, 84, 90, 96, 102 stages; work on orders 24, 31, 32

Date: 2026-12-08. Continues `../explicit5/NOTES.md` (E5), `../explicit4/NOTES.md` (E4), `../explicit3/NOTES.md` (E3). Work in progress. Numerical; nothing is certified. The supervisor repeated both tests for orders 23 and 27; the derivations were not checked by anyone else.

**Current status (2026-12-12):** the stage counts here are those of 2026-12-08; current best methods: `../../../README.md`. "Work in progress" and the jobs described here as running are the state of 2026-12-08. The series continues to `../explicit32/NOTES.md` (2026-12-10) and then `../../diag32/`, `../../explicit33/` and `../../explicit34/` (2026-12-11/12; FINDINGS 193, 203, 219).

Labels: [P] proved here; [X] exact; [M] modulo a prime; [N] numerical; [Q] quoted; [H] heuristic count.

**Notation** (as in E5). P_j: polynomials of degree <= j. J: integral from 0. E_x: evaluation at x. I_x = E_x J. Order p = K+e+3. K: front of the first part (it has dense order K+1); e: front of the second part, which runs in reversed time s, t = 1-ds.
A(j): functionals on P_j that belong to rows of order >= j. U(j): polynomials in P_j killed by A(j); u_j = dim U(j). A stage of order H with functional g and node y needs g(Jf) = 0 and g((t-y)f) = 0 for f in U(H-1); it has u_H - 2u_(H-1) + u_(H-2) parameters and lowers u_j by one for j <= H. Its multiplication row has to vanish at earlier stages with the same node.
*Seed q*: a method of order q and its endpoint; u_j = 2j-1-q afterwards (q/2 < j <= q). *Marks*: stages of the first part with functional E_x and order K+1; a: their scale. *Chain*: the last I stages of the second part, nodes x_1..x_I, order e+1, functionals psi_k = psi p_k, p_k = product of (s-x_u), u > k; psi(f) = integral over [0,1/d] of pi(1-ds) f(s) ds, pi = product of (t - mark) over the g = K+2-I marks, with the node 0.
*Top stages*: first part T_k = I_xk + span(I_xi, E_xi, i < k); second part W_k = psi_k J + span(psi_i J, psi_i (0 < i < k), psi_0), W_0 = psi_0, built in the order of falling k. "8, 9 (4)" means one stage of order 8 and four of order 9.
w: u_K before the marks, or u_e before the chain; l: u_(K-1) or u_(e-1) at the same moment. nW: number of the W's. *Tight*: u_(e-1) = nW before the top stages; *loose*: u_(e-1) = nW-1.
total = X1(K) + K + R0(e); X1(K), R0(e): stages before the marks, before the chain. Surplus: unknowns minus independent equations.

## 1. Results [N]

| order | before | here | K, e | X1, R0 | file in `methods/` | `forest_random.py` (seed 7, 110 digits) through p; at p+1 | `series_test_own.py` through p; at p+1 |
|---|---|---|---|---|---|---|---|
| 23 | 62 (E3) | **61** | 10, 10 | 26, 25 | `erk23_61_a.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) | 3.1e-60; 4.2e-9 | 1.3e-59; 2e-8 to 3e-4 |
| 25 | 73 (E5) | **72** | 11, 11 | 31, 30 | `erk25_72_a.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) | 2.0e-59; 4.0e-5 | 3.6e-60; 8e-7 to 0.08 |
| 26 | 78 (E5) | **77** | 11, 12 | 31, 35 | `erk26_77_a.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) | 1.3e-69; 1.6e-9 | 2.0e-61; 2e-10 to 0.01 |
| 27 | 85 (E5) | **84** | 12, 12 | 37, 35 | `erk27_84_a.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) | 4.0e-62; 5.9e-13 | 5.4e-61; 1e-10 to 6e-5 |
| 28 | 91 (E4) | **90** | 13, 12 | 42, 35 | `erk28_90_a.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) | 1.3e-66; 3.3e-10 | 5.6e-60; 2e-9 to 0.07 |
| 29 | 97 (E4) | **96** | 13, 13 | 42, 41 | `erk29_96_a.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) | 1.3e-62; 6.2e-12 | 1.3e-55; 8e-9 to 5 |
| 30 | 103 (E4) | **102** | 13, 14 | 42, 47 | `erk30_102_a.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) | 2.5e-58; 0.08 | 1.4e-53; 0.02 to 1e8 |

The numbers are largest relative defects; `series_test_own.py` uses three systems. 80 digits are stored. No existence proofs. max abs a, b: 2.8e12, 1.5e4 (23); 3.5e15, 1.3e8 (25); 7.3e12, 1.6e12 (26); 6.9e9, 1.8e8 (27); 5.7e9, 1.6e5 (28); 1.5e10, 1.3e7 (29); 1.3e17, 2.3e7 (30); not optimized.
First parts: `k10_B1q.json` (23; `k10_B1.json` of E3 with the entries q and w added), `k11_C1b.json` (25, 26), `k12_B1.json` (27), `k13_A1.json` of E4 (28, 29, 30). Seeds of the second parts (reflected): order 12 with 19 stages (25 to 28), order 14 with 25 stages (29), order 16 with 31 stages (30; `seedcheck.py`: it can be used in reflected form).

## 2. First parts with quadratic conditions: K = 11 with X1 = 31, K = 12 with X1 = 37 [N]

| K | dense order, stages | X1, w | seed | free stages, then T's | quadratic conditions | file | all trees through K+1: dense output, marks |
|---|---|---|---|---|---|---|---|
| 11 | 12, **35** | 31, 4 | order 12, 19 stages | 8, 9 (2), 10 (3), 11 (2); T_3..T_1 | 13 | `data/k11_C1.json` | 7,813 trees: 1.1e-68, 4e-76 |
| 12 | 13, **42** | 37, 5 | order 14, 25 stages (`smallcoef`) | 9, 10 (2), 11 (4); T_4..T_1 | 12 | `data/k12_A1.json` | 20,299 trees: 3.2e-68, 8e-77 |
| 12 | 13, 42 | 37, 5 | order 14, 25 stages (`minerr`) | the same | 12 | `data/k12_B1.json` | 20,299 trees: 7.8e-68, 1e-76 |

The solver is `fpq.jl` of E5 (row by row, with the profile values as unknowns). K = 11: 3 solutions in the first 70 starts (200 s). K = 12: one at start 185 (`smallcoef`), one at start 24 (`minerr`).
So the sentence "no admissible zero yet" in E5, Section 8, is out of date: these zeros came from the jobs listed there. All have a Jacobian of full rank (29 of 29, 20 of 20), and converge to 1e-121.
`k11_C1b.json` is `k11_C1.json` without the last mark 0.0026, which is too close to 0; the last mark is 0.8601.

## 3. Order 23 with 61 stages: the structure with the end I alpha, e = 10, w = I = 6 is impossible [P, short; not checked by anyone else]

**Proposition.** Let w = I (every chain stage completes the front) and let the node 1 - d x_I be none of the marks. Let g = K+2-I <= I. Then the last element v of U(e) has V = Jv orthogonal to P_(K+1) on [0,1/d]. Since deg V <= e+1 and V(0) = 0, this is impossible for e <= K+1.
*Proof.* v is killed by psi_0, ..., psi_(I-1) and by psi_k J, k = 1..I, psi_k = psi p_k, deg p_k = I-k. p_1..p_I span P_(I-1), so V is orthogonal to pi P_(I-1). p_0, ..., p_(I-1) span (s-x_I)P_(I-1), so V' is orthogonal to pi (s-x_I) P_(I-1). Partial integration has no boundary terms: V(0) = 0, and pi vanishes at s = 1/d (the mark t = 0). So V is orthogonal to pi P_(I-1) + pi' (s-x_I) P_(I-1).
pi has simple roots and degree g; pi and pi'(s-x_I) are coprime, because x_I is not a root of pi. A relation a pi + b pi'(s-x_I) = 0 with deg a, b <= I-1 has b = pi c, a = -pi'(s-x_I) c, deg c <= I-1-g, so the sum has dimension 2I - (I-g) = I+g = K+2: it is P_(K+1). If e <= K, V = 0. If e = K+1, V is a multiple of the Legendre polynomial of degree K+2 on [0,1/d], which is not 0 at s = 0. QED
(`wI_rank.py`: the dimension in exact arithmetic for four examples; it drops by one if x_I belongs to a mark.)

*Consequences.* (a) E5, Section 7, "End I alpha with l = 1", e = 10, K = 10, I = w = 6: excluded. The positive surplus of 8 in that count is misleading. The zeros of `topscan.jl` for this case have a Jacobian of low rank, with a = 0 or nodes that nearly coincide in several of them. Both jobs were stopped.
(b) l = 1 with e = 12 and K = 11 (I = w = 7), and with e = 13 and K = 12 (w = 5 marks, I = w = 7): excluded as well. l = 1 with K = 13 (I = 8, w = 7) is not excluded.
(c) This generalizes the case e = 9, K = 8 of `../explicit17to21/NOTES.md`, Section 6.

## 4. Second parts by continuation (`cont.jl`) and first parts with prescribed marks (`fmove.jl`)

*Idea.* The equations of the second part (E5, Section 3) contain the first part only in the weight pi(t) (t-x_(w+1))... . A further mark, or a further chain node with index > w, is a factor 1 - rho t of the weight, and rho = 0 is the problem without it. So a tight second part for one first part can be moved continuously to other marks and to larger K.
**This did not succeed:** all paths of `cont.jl` from the known solution (order 26, 78 stages) stopped before 30% of the way, and those of `fmove.jl` before 6%; the starting points are badly conditioned. The direct search of Section 5 was faster.
*Rank.* At the known tight solution e = 12, K = 11 (order 26, 78 stages): 30 equations, rank 15, 32 unknowns, so a 17-dimensional solution set (the surplus 17 of `count5.py`). The stages W_4, W_3, W_2 give three independent equations each, all other equations are independent [N, `relrank.jl`, `logs/rel26.log`].
*Numerics.* Off the solution set the Jacobian has rank > 15. Newton steps must use exactly 15 + (number of prescribed values) singular values; with a threshold the path stops at once. When a path stalls, the point is moved inside the solution set in random tangent directions that improve the condition.

## 5. Tight second parts: the last free stage and the first stage of the top level together [P, short argument; not checked by anyone else] (`sp10.jl`)

Let g (order e-1, node y') be the last free stage and W (order e, node y) the first stage of the top level. Before g: U(e-2) = <f>, S = U(e-1); after g: S' = S, cut by g. W has to kill JS' and (t-y)S'.
*Claim.* If y' and y differ, then W J = 0 on all of S, and g is proportional to W(t-y) on S.
*Proof.* W J and W(t-y), as functionals on S, vanish on S', so both are multiples of g. Jf, (t-y')f and tf-y'f are in S' (g kills them), and f, tf are in S. From tJf = J(tf) + J^2 f, with W(J^2 f) = 0 and W J((t-y')f) = 0, follows W((t-y)Jf) = (y'-y) W(Jf), and the left side is 0. So W(Jf) = 0. But W J = kappa g on S and g(f) is not 0, so kappa = 0. QED
*Use.* W J = 0 on S is linear in the coefficients of W: for nW top stages, nW+1 equations for 2nW-2 homogeneous coefficients, which leaves nW-4 free parameters (after scaling). Then g = W(t-y) on S, y' = g(tf)/g(f). g(Jf) = 0 holds automatically.
This replaces three equations and the parameters of g. Independent equations: 12 instead of 15 for e = 12; 9 instead of 12 for e = 11.

**Two rounds.** `sp9.jl`, `sp10.jl`: a short iteration for every start (`PAT=12`), and a long one (`PAT2=100`, at most 1000 steps) for those that reach 1e-3 (`R1`). Known case e = 11, marks of `k11_A1.json` (`logs/v25geo0.log`): 3 solutions in the first 731 starts; before 2 in 1,400 (E5). Geodesic acceleration (`GEO=1`) found none in the first 500 starts on the same seed, so it is switched off (`GEO=0`); the sample is too small for a general statement.
(Continued, seed 5, marks of `k11_A1.json`: `sp9.jl` with `GEO=0` 3 solutions in 1,000 starts, 99 s; with `GEO=1` none accepted in 1,000; `sp10.jl` 3 in the first 514, and its Jacobian is better conditioned, smallest used singular value 4e-2 to 2e-3.)

## 6. Counts with the proposition of Section 3 [H] (`count6.py`, `logs/count6.log`)

Seeds of orders 8, 9, 11 (11, 13, 17 stages) were added, with an assumed v. They give no gain: X1 = 26, 31, 37 for K = 10, 11, 12 and R0 = 26, 30, 35, 40, 46 for e = 10..14 stay the least numbers with nonnegative surplus and w <= I-1 (34 for e = 12 needs I = 8).
So order 23 with 61 stages is not reachable with the seeds counted here; it needs X1(10) = 25 or R0(10) = 25. **The openings of Section 8 give R0(10) = 25.**
X1(12) = 36 (orders 9^1 10^2 11^3 12^4, w = 5) has surplus -2. The seeds of order 14 have three free parameters (`../../checks/order14_nonlinear/CHECK.md`, Theorem 2), but they belong to stages with weight 0, so they probably do not change the profiles at the live stages (not checked).

**False zeros of the tight second parts** [N], seen with `sp10.jl`: (a) x_w equal to a further chain node x_(w+1). This is the exceptional case "x_w is a root of the remaining weight" of Section 3 (there with w = I and the marks). The coincidence stays when the point moves inside the solution set, so it is a separate, inadmissible branch. (b) Several nodes equal to 1, the endpoint of the seed (rank 11 instead of 12).

**Fast evaluation.** `fast.jl`, `prim.jl` (used by `sp11.jl`, `sp11hp.jl`): the equations of `sp10.jl` with in-place operations; multiplication by t and J are tridiagonal in the Legendre basis. One Jacobian for e = 12 takes 0.58 ms instead of 3.8 ms. Both versions agree (`tmp/t_fast.jl`; gradients of the squared norm to 3e-9).
*Searches* (one core each): order 27 at start 1,345 (`sp10.jl`, 269 s); order 28 at start 1,962 (342 s); with `sp11.jl` order 26 at start 27 (11 s), order 29 at start 192 (17 s), order 30 at start 856 (46 s); three parallel runs with other random numbers had 1,500 to 2,500 starts without success when they were stopped.

## 7. The equations split into three systems [H, derived by counting dimensions; only the first system was ever solved separately, by `topscan.jl` in E5]

Tight case with seed q, r = e - q/2 (here r = 6: e = 12, 13, 14 with q = 12, 14, 16). T = U(e-1) after the seed (dimension 9, fixed), Z0 = U(e) after the seed (dimension 11, fixed).
1. *Chain alone:* 3 equations for d, a, x_1..x_I (E5, Section 6): the last two elements of U(e) are fixed by psi_0..psi_5 and psi_1 J..psi_6 J.
2. *Top stages for a given chain:* W_4, W_3 (12 coefficients, nodes y_4, y_3) determine the last four elements S4 of U(e-1): S4 = the elements of T killed by W_4, W_4 J, W_4 t, W_3 J, W_3(t-y_3). Then W_2, W_1, W_0 give 3+2+1 equations. No free stage is involved.
3. *Free stages for given W's:* the free stages (orders below e) have to cut T down to a space between S4 and the kernel of W_4 J and W_4(t-y_4). With Section 5: 12 equations in 14 unknowns, at least one of them dependent if the total dimension 17 is right.
So the chain can be prepared first. `topwalk.jl` finds zeros of system 1 and spreads them by a random walk; `sp11.jl` takes them as starting values (`CHAIN=file`).

`topwalk.jl` and `CHAIN` were written but not run.

## 8. Orders 23 and 24 with the openings of `../explicit20to22` (suggested by the supervisor)

The second part starts with the 15 stages of `openings.py` (copied unchanged) and the free row of order 9: u_7, u_8, u_9 = 2, 5, 8, u_j = j for j >= 10, no visible parameters, six openings. `sp12.jl` takes these spaces instead of a seed; everything else is as in `sp11.jl`, without the elimination of Section 5. `count12.py`: counts [H].

| order | stages | e, R0 | free stages, top stages | w | unknowns, independent equations | state |
|---|---|---|---|---|---|---|
| 23 | 61 | 10, 25 | 8, 9 (4); 5, loose | 5 | 21 (one, the node of W_0, is free), 5 | **found**: 11 candidates in under a minute (`data/o23a.jsonl`); the first one was built (opening 5) |
| 23 | 60 | 10, 24 | 8, 9 (3); 5, tight | 5 | 16; surplus 4 (`count12.py`), 3 (`../explicit20to22`) | running; about 12,000 starts without the identity below, 3,000 with it, none |
| 24 | 65 | 11, 29 | 8, 9 (3), 10 (4); 6, tight | 5 | 24; surplus 10 (counted by hand) | running; about 3,000 starts without the identity, 2,000 with it, none |
| 24 | 64 | 11, 28 | 8, 9 (2), 10 (4); 6, tight | 5 | surplus 3 | the first stage of order 10 has no parameter: its node is a root of a determinant. Not implemented |

**Second top stage** [P, short]. For 60 and 65 stages one element f of U(e-2) is left when the top level starts; f, sf, Jf are in U(e-1). The first top stage W (node y) kills J U(e-1), hence Jf, and (s-y)f. If W(f) is not 0, the second one, W' (node y'), kills J^2 f, J((s-y)f) and (s-y')Jf, and sJf = J(sf) + J^2 f gives (y-y') W'(Jf) = 0. Only W'(Jf) = 0 is admissible (identity for repeated nodes, E3, Section 4c). `sp12.jl` uses W'(Jf) = 0 instead of W'((s-y')Jf) = 0 (`JFB=0`: the first version). Without this the residuals stopped at 1e-10 to 1e-8 in many starts for opening 5.

In `logs/count12.log` sequences that begin with order 9 are not admissible (`../explicit20to22/NOTES.md`, Section 4), and those that skip orders should not be trusted. With at least one parameter for every stage the program also drops top stages with count 0, although their functionals are prescribed; therefore 65 stages are missing there.

## 9. K = 14 (orders 31, 32)

Seed of order 16 with 32 stages (one profile at h^7, `pr_s32_p16_t1.txt` contains only this profile): free stages 10, 11 (2), 12 (3), 13 (5), then T_5..T_1: 5 quadratic conditions and no other equations, X1 = 49. `fpq.jl` found 30 solutions in a few minutes (`data/f14d.jsonl`). Two of them converge in high precision (`data/k14_D1.json`, `k14_D4.json`); **their tree tests are not finished, so X1 = 49 is not confirmed.**
*Second parts for K = 14, I = 8* (seed of order 16 with 31 stages, reflected; `sp11.jl`):

| order | stages | e, R0 | free stages, top stages | w | unknowns, equations (dependent ones included) | state |
|---|---|---|---|---|---|---|
| 31 | 110 | 14, 47 | 10, 11 (2), 12 (3), 13 (4); 5, tight | 6 | 30, 20 | running; 2,000 starts, none. The same structure gave order 30 |
| 32 | 116 | 15, 53 | 10, 11 (2), 12 (3), 13 (4), 14 (5); 6, tight | 7 | 46, 30 | running; 1,500 starts, none. e = 15 = K+1 is allowed |

With the loose second part e = 14 of E4 (R0 = 48; `pipeK14.sh`, not run) order 31 would have 111 stages. Known at order 31: 113 (ChatGPT, `cgpt/order31`).
X1 = 48: the same with the seed of 31 stages (15 quadratic conditions), or the 32-stage seed with 13 (4) and a tight top level. X1 = 47: the 31-stage seed with 13 (4). `fpt.jl` is `fpq.jl` with a fast evaluation (`fastfp.jl`): 2.3 ms per Jacobian instead of 10 ms; both agree (`logs/fcheck14.log`).
`fp6hp.jl` needs `BITS=520` (now the default) for K = 14; with 430 bits the residual stops at 1e-120, above the threshold.

## 10. State and next steps

**Running on the workstation, folder `rk_explicit6`** (state of 2026-12-08, 12:59; PID = process group, also in `pids.txt` there; one job per core, address space capped at 16 GB; peak memory was not measured). Stop a job with `kill -9 -- -PID`: Julia ignored SIGTERM once. No job of E5 is left.

| log | what it does, limit | what a result means |
|---|---|---|
| `logs/P31a.search.log`, then `.hp0`, `.build`, `logs/{series,forest}_erk31_110_P31a.log` | order 31 with 110; search at most 20,000 s | `methods/erk31_110_P31a.txt` exists: run `take.sh P31a 31 110 erk31_110_a` |
| the same with `P32a`, `erk32_116` | order 32 with 116; 20,000 s | `take.sh P32a 32 116 erk32_116_a` |
| `logs/k14_D1.tree.log`, `k14_D4.tree.log` | all trees through order 15 for the first parts K = 14; 14,000 s | "TEST first part" with defects near 1e-60: X1(14) = 49 is confirmed |
| `logs/o23e.log`, `o23f.log` | order 23 with 60 (all openings; opening 5); 7,000 s | GOOD: candidate in `data/o23e.jsonl`; `post12.sh CORE o23e "1 2 3" 60 "data/k10_B1q.json data/k10_B2q.json" search/solutions/s19_p12_realization_smallcoef.txt` |
| `logs/o24e.log`, `o24f.log` | order 24 with 65; 7,000 s | the same with `o24e`, 65 |
| `logs/g14a.log`, `g14b.log` | K = 14 with X1 = 48; 19,000 s | GOOD: candidate in `data/g14a.jsonl`; `postf.sh CORE data/g14a.jsonl LINE k14_E1 search/solutions/s31_p16_realization_first.txt 0`, then second parts as for `P31a`: 109 and 115 stages |

Only a complete build and both tests decide. A zero marked "zero" or "-" is not admissible.

**Next steps.** 1. Read these logs. 2. Order 23 with 60: if the search fails, apply the elimination of Section 5 to the first top stage and look for further identities. 3. Order 24 with 64: allow a free stage without parameters, with its node as a root of a determinant, and check first that the root is not an earlier node. 4. X1(14) = 48 or 47: one or two stages fewer at orders 31 and 32. The argument of Section 5 also holds for T_n and the last free stage of a tight first part (T_n J = 0 on U(K-1) before g, g = T_n(t-y)); it would remove two of the nine linear equations. 5. The l = 1 second parts of E5, Section 6, with I = 8 (orders 28 to 30 with 89, 95, 101 stages) with `fast.jl`.
6. The openings of Section 8 for e = 9 with other K, and with K = 11 (e = 10, 11: orders 24, 25) were not counted here.

**What failed:** continuation in the marks (Section 4); geodesic acceleration (no success on the test case in 1,000 starts); freeing the marks in the second part (`sp8.jl`: none in 1,000 starts for each of two cases); K = 14 with X1 = 48 and 47 so far (several hundred starts; some false zeros with a first node at 0).

## 11. Files and commands

Programs run in this folder (Julia with ForwardDiff; Python with mpmath). Output files must not exist. `jl.sh`, `py.sh`, `seq.sh`: detached jobs on one core.

    julia fpq.jl 12 11 8,9,9,10,10,10,11,11 3 data/pr_s19_p12_smallcoef.txt 5 1 1 out.jsonl 3600                       # first part K = 11 (data/f11_c.jsonl, line 1)
    julia fpq.jl 14 12 9,10,10,11,11,11,11 4 data/pr_s25_p14_minerr.txt 6 2 2 out.jsonl 14000                          # K = 12 (data/f12b.jsonl; f12a.jsonl: smallcoef, seed 1)
    julia fpq.jl 16 14 10,11,11,12,12,12,13,13,13,13,13 5 data/pr_s32_p16_t1.txt 7 1 1 out.jsonl 14000                 # K = 14, X1 = 49 (data/f14d.jsonl); fpt.jl: the same, faster
    julia fp6hp.jl data/f12b.jsonl 1 data/k12_B1.json; python3 fbuild.py data/k12_B1.json ../../../search/solutions/s25_p14_realization_minerr.txt 0    # high precision; build and tree test (postf.sh does both)
    python3 mkmarks.py data/marks12_B1.txt data/k12_B1.json:0
    GEO=0 R1=3e-3 julia sp11.jl 12 12 11 8,9,9,10,10,10,11,11,11,11 5 data/marks11_C1b.txt 100000000 22 out.jsonl 20000   # order 26; pipe2.sh: search, high precision, tableau, tests
    julia sp11hp.jl data/L26b.jsonl 1 data/L26b.json data/k11_C1b.json 0
    python3 build4.py data/L26b.json data/k11_C1b.json ../../../search/solutions/s19_p12_realization_smallcoef.txt ../../../search/solutions/s19_p12_realization_smallcoef.txt methods/erk26_77_a.txt (removed 2026-12-12; see realization/cleanup/METHODS.md) 0
    julia sp12.jl all 10 10 8,9,9,9,9 5 marks.txt 1000000 1 out.jsonl 900; julia sp12hp.jl data/o23a.jsonl 1 data/o23a_1.json data/k10_B1q.json 0      # order 23
    python3 build12.py data/o23a_1.json data/k10_B1q.json ../../../search/solutions/s19_p12_realization_smallcoef.txt methods/erk23_61_a.txt (removed 2026-12-12; see realization/cleanup/METHODS.md) 0
    python3 ../../checks/tools/forest_random.py methods/FILE STAGES ORDER 7 110; python3 ../../checks/tools/series_test_own.py methods/FILE STAGES ORDER; python3 summ6.py NAME

**Sources of the stored methods** (all files in `data/`; the headers of the method files name the parts):

| method | first part, seed | search of the second part | line, high precision, builder |
|---|---|---|---|
| `erk23_61_a` | `k10_B1q.json`, `s19_p12_smallcoef` | `sp12.jl`, random seed 1, start 8 | `o23a.jsonl` line 1, `o23a_1.json`, `build12.py` (opening 5) |
| `erk25_72_a` | `k11_C1b.json`, `s19_p12_smallcoef` | `sp5.jl 12 11 11 8,9,9,10,10,10 4`, seed 1, start 605 | `B25a.jsonl` line 1, `B25a_1.json` (`sp5hp.jl`), `build4.py` |
| `erk26_77_a` | the same | `sp11.jl`, seed 22, start 27 | `L26b.jsonl`, `L26b.json` (`sp11hp.jl`), `build4.py` |
| `erk27_84_a` | `k12_B1.json`, `s25_p14_minerr` | `sp10.jl`, e = 12, seed 1, start 1,345 | `H27b.jsonl`, `H27b.json` (`sp10hp.jl`), `build4.py` |
| `erk28_90_a` | `k13_A1.json`, `s31_p16_first` | `sp10.jl`, e = 12, seed 1, start 1,962 | `H28a.jsonl`, `H28a.json` (`sp10hp.jl`), `build4.py` |
| `erk29_96_a` | the same | `sp11.jl 14 13 13 9,10,10,11,11,11,12,12,12,12 5`, seed 21, start 192 | `L29a.jsonl`, `L29a.json`, `build4.py` with METHOD2 = `s25_p14_smallcoef` |
| `erk30_102_a` | the same | `sp11.jl 16 14 13 10,11,11,12,12,12,13,13,13,13 5`, seed 22, start 856 | `L30b.jsonl`, `L30b.json`, `build4.py` with METHOD2 = `s31_p16_first` |

METHOD2 = `s19_p12_smallcoef` at orders 25 to 28. `k11_C1.json`: `f11_c.jsonl` line 1; `k12_A1`, `k12_B1`: line 1 of `f12a`, `f12b`; `k14_D1`, `k14_D4`: lines 1 and 4 of `f14d`. All searches with `GEO=0 R1=3e-3`, except order 25.
Attributions: second parts after M. Moenius (doi:10.5281/zenodo.24887326), reflected seeds after ChatGPT (`cgpt/order27`), openings from `../explicit20to22`; see `THIRD_PARTY.md`.

**Before running anything** copy the unchanged programs into this folder: from `../explicit5` `game.jl, fp.jl, fp6.jl, sp.jl, sp5.jl, sp5hp.jl, sphp.jl, build4.py, fbuild.py, first.py, info.py, mkmarks.py, parts.py, real.py, second.py, count5.py, prof.py, jl.sh, py.sh, pipe2.sh, mine.sh, marks.txt` and the files `k1*.json, pr_*, s*_p1*.txt, marks13_A1.txt` of its `data/`; from `../explicit4/data` `s32_p16_first.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md); from `../explicit20to22` `openings.py, data/openings.json`.

**To commit** (no copies of unchanged files):
- `NOTES.md`, `methods/erk*.txt` (seven files)
- programs: `sp8.jl, sp8hp.jl, sp9.jl, sp9hp.jl, sp10.jl, sp10hp.jl, sp11.jl, sp11hp.jl, sp12.jl, sp12hp.jl, cont.jl, fmove.jl, topwalk.jl, relrank.jl, walk.jl, prim.jl, fast.jl, fastfp.jl, lmg.jl, fpq.jl, fpt.jl, fp6hp.jl, build12.py, count6.py, count12.py, wI_rank.py, seedcheck.py, summ6.py, files.py, post2.sh, postf.sh, post12.sh, pipeK14.sh, seq.sh, take.sh, sync.sh` (`fpq.jl, fp6hp.jl, sync.sh` are changed copies of E5)
- `data/`: `B25a.jsonl, B25a_1.json, L26b.*, H27b.*, H28a.*, L29a.*, L30b.*, o23a.jsonl, o23a_1.json, f11_c.jsonl, f12a.jsonl, f12b.jsonl, f14d.jsonl, k10_B1q.json, k11_C1.json, k11_C1b.json, k11_C2.json, k12_A1.json, k12_B1.json, k14_D1.json, k14_D4.json, marks11_C1b.txt, marks13_all.txt, pr_s32_p16_t1.txt`
- `logs/`: all files.
`sp8`, `sp9`, `cont.jl`, `fmove.jl`, `topwalk.jl` gave no result and may be left out. Not `tmp/`, `__pycache__/`.
