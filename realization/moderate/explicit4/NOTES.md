# Explicit methods of orders 27, 28, 29, 30 with 86, 91, 97, 103 stages

Date: 2026-12-08. Continues `../explicit3/NOTES.md` (below E3). Numerical; nothing is certified; not peer reviewed. The supervisor repeated both tests for order 29.

**Current status (2026-12-12):** the stage counts here are those of 2026-12-08; current best methods: `../../../README.md`.

Labels: [P] proved here; [X] exact; [M] modulo a prime; [N] numerical; [Q] quoted; [H] heuristic count.
BUILD = `../../nonlinear/build/NOTES.md`.

## 1. Notation (from E3 and BUILD)

P_j: polynomials of degree <= j. J: integral from 0. E_x: evaluation at x. I_x: integral over [0,x]. Order p = K+e+3; K: front of the first part (dense order K+1); e: front of the second (reversed) part.
A(j): functionals on P_j that belong to rows of order >= j. U(j): polynomials in P_j killed by A(j); u_j = dim U(j).
*Seed q*: a method of order q on [0,1] with M(q) stages, followed by its endpoint; u_j = 2j-1-q for q/2 < j <= q.
*Marks*: stages of the first part with functional E_x and order K+1. *Chain*: the last stages of the second part, order e+1. w: value of u_K just before the marks (first part), or of u_e just before the chain (second part).
**total = X1(K) + K + R0(e)**: X1(K) = stages of the first part before its w marks, including the seed and its endpoint; R0(e) = stages of the second part before the chain.
v: the stage errors of the seed at its live stages (weight not 0) are O(h^v).

## 2. Seeds with large stage errors in the first part

Lemma A of BUILD needs 2v >= j+1 for rows of order j. If this fails, the linear theory is unchanged and only the terms (h/2) f''(y)(e_s,e_s) have to be removed. Write the stage errors of the live stages as
e_s = h^v sum_i t_i(s) D_i + h^(v+1) (terms with c t_i, and sum_a ta_a(s) D'_a) + ..., where t_i, ta_a are vectors over the stages (*profiles*) and D_i, D'_a elementary differentials.

**Conditions** [P, short argument]. A row r of order j is a k-row if in addition
- j = 2v: r (t_i t_k) = 0 for all i <= k (products taken stage by stage);
- j = 2v+1: the same, and r (t_i ta_a) = 0.
Reason: the quadratic term has valuation 2v+1, and a k-row of order j is needed modulo h^(j+2). At h^(2v+2) the term r C (t_i t_k) also occurs; but r (C-y) = -m' for a stage with node y, and m' is a combination of rows of order j-1 >= 2v that satisfy the conditions, so it vanishes. Cubic terms have valuation 3v+1 > 2v+2. The profiles of a new stage are t(new) = m t / z (notation of Lemma A), because r e = O(h^(j+1)).

Profiles of our seeds [N] (`prof.py`):

| seed | v | profiles at h^v | new ones at h^(v+1), modulo t, ct |
|---|---|---|---|
| order 12, 19 stages (five methods) | 5 | 1 | 1 |
| order 14, 25 stages (three methods) | 6 | 2 | 0 |
| order 15, 28 stages | 7 | 2 | 1 |
| order 16, 32 stages | 7 | 1 | 3 |
| order 16, 31 stages | 7 | 2 | 1 |

## 3. Solvers

*Structure.* Both parts: seed, free stages (functional = projection of a random one, so its conditions hold exactly), then n stages of the top level in reverse order of need:
first part T_k = I_xk + span(I_xi, E_xi, i < k), k = n..1, then the marks x_1..x_n and a last mark x_w (w = n+1), a zero of Ju, u the last element of U(K);
second part W_k = P_k + span(P_i, i < k; psi_i, 1 <= i < k), k = n-1..0 (P_0 = psi_0, P_i = psi_i J), then the chain.
*Elimination of the coefficients* (`elim` in `game.jl`). Let m = u_{K-1} (or u_{e-1}) when the stage is added. Its 2m conditions are linear in its 2k-2 (first part) or 2k-1 (second part) coefficients, for given nodes. With them eliminated only the differences remain as equations. *Tight* top level (as many stages as u_{K-1}): 2 equations per stage in the first part, 3 (2 for W_0) in the second part, and w(w+1)/2-like remainders of the chain. *Loose* level (one stage more): 0 in the first part, 1 in the second.
*Normalizations that matter* [N]. (a) T_k and W_k must be scaled by their values on U(K-1) (U(e-1)), not on U(K): otherwise the iteration tends to functionals that vanish on U(K-1). With this and the elimination the known case K = 10 went from 0 solutions in 4,400 starts to 97 in 1,666 starts. (b) The quadratic sums must be divided by the norm of the functional, not by the norm of the row: a row grows without bound when its node approaches an earlier one, which creates false zeros.
(c) The functional of a free stage is taken in the span of U(H) (H its order) with norm 1. A functional may be changed by elements of A(H) without any effect on the conditions, and without this normalization the iteration tends to functionals that are already available (nodes 0 and 1).
(d) The chain equations are divided by the values of psi_k on the rest of U(e).
(e) Profiles are made orthogonal (t_2 to t_1; ta to t and ct), since otherwise pairs of quadratic conditions are nearly dependent. The quadratic conditions are solved in stages (lowest rows first), with equations divided by the norms of their Jacobian rows (`lmw`).
Before (c) and (d) a first candidate for order 29 turned out to be a false zero (`sphp.jl`: no convergence, rank 3).

## 4. Results [N]

| order | before | here | K, e | X1 + w marks, chain, R0 | file in `methods/` | `forest_random.py` through p; at p+1 | `series_test_own.py` through p |
|---|---|---|---|---|---|---|---|
| 29 | 106 (BUILD, modulo a prime) | **97** | 13, 13 | 42+5, 8, 42 | `erk29_97_a.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) | 5e-67; 6e-12 | 8e-53 |
| 29 | | 98 | 13, 13 | 43+5, 8, 42 | `erk29_98_a.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) | 7e-68; 7e-14 | 3e-57 |
| 30 | 111 (BUILD, modulo a prime) | **103** | 13, 14 | 42+5, 8, 48 | `erk30_103_a.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) | 1.2e-66; 0.0035 | 2e-56 |
| 28 | 99 (BUILD, modulo a prime) | **91** | 13, 12 | 42+5, 8, 36 | `erk28_91_a.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) | 1.4e-61; 2.5e-10 | 7e-49 |
| 27 | 88 (`cgpt/order27`, exact) | **86** | 13, 11 | 42+5, 8, 31 | `erk27_86_a.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) | 5.8e-57; 3.7e-12 | 3.5e-47 |

In all tests order p+1 fails. `summ.py` reads the logs.
80 digits are stored. No existence proofs. Coefficients are large: up to 3.9e16, 1.7e12, 8.5e8, 6.1e9 at orders 27 to 30, weights up to 1.8e12. This explains the weaker agreement at orders 27 and 28; it was not optimized (`data/s27y.jsonl` and `s28x.jsonl` contain many other second parts).

**Dense order 14 with 47 stages and seven marks** (K = 13; BUILD: 49 stages): seed of order 16 with 31 stages and its endpoint, stages of orders 10, 11, 11, 12, 12, 12, T_4..T_1 (order 13), five marks (order 14). Functionals and nodes (`data/k13_A1.json`) depend only on the order of the seed, so the 32-stage seed can be replaced by the 31-stage one. v = 7, so there are no quadratic conditions. The last mark may be 0.0957 or 0.9025. 11 solutions in 1,914 starts.

**Second parts used:** loose top levels. e = 13: seed of order 14, free stages 9, 10 (2), 11 (3), 12 (4), 13 (2), then W_3..W_0; w = 5, R0 = 42. e = 14: seed of order 14, free stages 9, 10 (2), 11 (3), 12 (4), 13 (5), 14 (2), then W_4..W_0; w = 6, R0 = 48. e = 12: seed of order 12, free stages 8, 9 (2), 10 (3), 11 (4), 12 (2), W_3..W_0; w = 5, R0 = 36 (as in E3). e = 11: free stages 8, 9 (2), 10 (3), 11 (2), W_2..W_0; w = 4, R0 = 31 (as in E3). Solutions appear within 20 to 200 starts.

**Reflected seeds in the second part** (idea from `cgpt/order27/README.md`): A* = P A^T P, C* = 1 - P C P, z* = P b, output row all ones. The stored methods of orders 12, 14, 15 and 16 (32 stages) satisfy the identities needed [N, random words], zero weights do no harm, and no special linear seed is needed. Control: the second part of E3 at order 25 with a reflected seed gives a 74-stage method of order 25 again.

## 5. Counts

Let r = k - q/2 for a seed of even order q (k = K or e). The levels below k need 1, 2, ..., r-1 stages, and r functionals are missing at the top:
**M(q) + 1 + r(r-1)/2 + (r-w) stages before the marks or the chain.** First part: w <= (K-2)/2 [P, E3 and EXPLICIT: double zeros], q >= K+1.
Second part: w <= e/2 was assumed in `counts.py`. The reason is dim A(e) = e+1-w >= w+1, if the w+1 functionals that the chain needs are independent. This is **not** proved, and for 2w > e+1 they need not be independent.
*Tight*: w = r. *Loose*: w = r-1 in the second part; only 7 or 8 equations remain, and all loose searches for e = 12, 13, 14 succeeded.

| k | 10 | 11 | 12 | 13 | 14 |
|---|---|---|---|---|---|
| X1(k) | 26 (E3) | 32 (E3), 31 [H] | 37 [H]; 36 looks overdetermined | **42** | 48 [H] |
| R0(k), loose | 26 (E3) | 31 (E3) | 36 (E3) | **42** | **48** |
| R0(k), tight [H] | | 30 | 35 | 41 | 47 |

- *X1(11) = 31 [H]:* seed of order 12 instead of 14; free stages 8, 9 (2), 10 (3), 11 (2), then T_3..T_1. No linear equation is left. 13 quadratic conditions (3 rows of order 10: r t^2; 5 rows of order 11: r t^2, r (t ta)) in 19 unknowns. It would give 73 and 78 stages at orders 25, 26.
- *X1(12) = 37 [H]:* seed of order 14, free stages 9, 10 (2), 11 (3), 12 (2), T_3..T_1; 5 rows of order 12 with 3 quadratic conditions each = 15, in 19 unknowns. It would give 85 and 91 at orders 27, 28. With w = 5 (36 stages): 12 quadratic conditions, but only 10 free parameters.
- *X1(13):* the seed of order 14 (25 stages) would give 26+16 = 42, the same as the seed of order 16 with 31 stages, but with 30 quadratic conditions. No gain.

**All orders, [H]** (`counts.py`, `logs/counts.log`): tight counts; "with layers": the layers of BUILD, with the last r_k functionals (r_k(r_k+1)/2 >= k) supplied by marks or chain, which nobody has tried. The table takes X1(12) = 36, so it is too optimistic by at least one at orders 27 and 28.

| p | 24 | 26 | 28 | 30 | 31 | 32 | 33 | 34 | 35 | 36 | 37 | 38 | 39 | 40 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| tight | 66 | 77 | 89 | 102 | 108 | 114 | 122 | 129 | 139 | 148 | 156 | 166 | 174 | 182 |
| loose | 67 | 78 | 90 | 103 | 109 | 115 | 123 | 130 | 141 | 150 | 158 | 168 | 177 | 185 |
| with layers | 66 | 77 | 89 | 102 | 108 | 114 | 122 | 128 | 137 | 144 | 153 | 159 | 167 | 173 |
| BUILD [M] | 76 | 87 | 99 | 111 | 119 | 124 | 130 | 137 | 145 | 152 | 160 | 166 | 174 | 180 |
| (2/3)p^(3/2)+4p, rounded; proved in BUILD | 174 | 192 | 211 | 230 | 239 | 249 | 258 | 268 | 278 | 288 | 298 | 308 | 318 | 329 |

*Raising an order.* With fixed q one more level costs r stages in either part, and r grows by one each time. So the scheme with seeds is quadratic for fixed q; it is good up to about p = 36, and the layers of BUILD (about sqrt(2k) stages per level) win afterwards. Nothing here changes the constant 2/3. **Proved is only the bound of BUILD;** the new entries at orders 29 and 30 (and the rows of Section 4) are numerical, all others are counts.

**Relations** [P]. For every x, (t-x)U(H-2) is contained in U(H-1): a row g in A(H-1) with node s has g((t-x)f) = g((t-s)f) + (s-x)g(f), and both terms vanish for f in U(H-2). Since (t-x)Jf = J((t-x)f) + J^2 f, the space J U(H-1) + (t-x)U(H-1) has dimension at most 2u_(H-1) - u_(H-2). So a stage of order H has at least u_H - 2u_(H-1) + u_(H-2) parameters. `nfree` and `stages` in `game.jl` count without u_(H-2).

*End I alpha* (11 stages, `../explicit17to21/NOTES.md`) as start of the second part [H] (`countIa.py`, `logs/countIa.log`, with these relations; least R0 with nonnegative surplus). u_5 = 1, u_6 = 3, u_7 = 6, u_j = j for j >= 8.

| e | 8 | 9 | 10 | 11 | 12 | 13 |
|---|---|---|---|---|---|---|
| I alpha | **17** | **21** | 26 | 32 | 38 | 45 |
| best seed, tight | 18 | 22 | 26 | 30 | 35 | 41 |
| best seed, reached | 18 | 22 | 26 | 31 | 36 | 42 |

It reproduces the gains at e = 8 and 9 of the other folder. **For e = 10 it only equals the seeds, and for e >= 11 it is worse. So it does not help at orders 23 to 27 with our first parts.** An end that is larger than I alpha (orders up to 8 or 9) might; not studied.

## 6. What failed (each run on one core)

- **K = 11 and K = 12 with quadratic conditions: no admissible solution.** Last version of the solver, state when these notes were written: K = 12 (`smallcoef`) 907 + 2,964 starts; K = 11 (`smallcoef`) 926 + 2,974 and (`balanced`) 2,569 starts. Some residuals are below 1e-12, but no zero passed the tests. The zeros looked at for K = 12 have a new node equal to a node of the seed (distance 1e-8 or less) and a Jacobian of low rank. In `rows` (`fp.jl`) the multiplication row is set to 0 at stages closer than 1e-9, which is wrong unless it vanishes there. *Control:* an earlier version of the solver found one admissible solution for K = 10 (3 quadratic conditions) in 1,666 starts. The present version also found one there (start 476, residual 7e-13, rank 9 as expected), so the solver works with 3 quadratic conditions. With 13 and 15 it is not validated. **These failures say nothing about existence.**
- K = 12, seed of order 15, no quadratic conditions, 38 stages before the marks (`NX=1`): 2,009 starts, none. The option `NX` was not validated on a known case.
- *Tight second parts.* Order 24 with 66 stages (e = 11, w = 5; 14 equations, 22 unknowns): 5,500 starts, best residual 2e-5; with `TOP=1` (starting values satisfy a necessary condition on d, a and the chain) 2,000 starts, best 9e-5. Order 29 with 96 (e = 13, w = 6): 500 + 500 starts, best 1e-4. The tight structure was not validated on a known case, so nothing can be concluded.
- Orders 25 and 26 with 73 and 78 need X1(11) = 31 or a tight second part: not reached.

## 7. Next steps
1. K = 11, 12 with quadratic conditions: give up starts when a new node comes closer than 1e-4 to an old one with a nonzero entry of m', or add a factor that penalizes this; or solve the quadratic conditions stage by stage. Gains: 25 with 73, 26 with 78, 27 with 85.
2. Tight second parts, e = 11, 12, 13, 14 (one stage each at all orders from 24 on). Validate on a known tight case first.
3. Other second parts at orders 27 and 28 with smaller coefficients.
4. Orders 31, 32 with the same loose tools: K = 14, seed of order 16, r = 6, w = 6: X1 = 48, 109 and 115 stages [H].

## 8. Files and commands
Programs run in this directory (Julia environment with ForwardDiff; Python with mpmath). `jl.sh`, `jq.sh`: detached jobs (one job; a queue from a file `q*.txt`). Output files must not exist; searches append.

    python3 prof.py ../../../search/solutions/s25_p14_realization_smallcoef.txt 25 data/pr_s25_p14_smallcoef.txt                   # profiles of a seed
    julia fp.jl 12 10 8,9,9 3 data/pr_s19_p12_smallcoef.txt 5 1 100000 1 out.jsonl 60             # known case K = 10
    julia fp.jl 16 13 10,11,11,12,12,12 4 - 7 1 1000000 1 k13q16.jsonl 200                        # first part K = 13
    julia fphp.jl k13q16.jsonl 3 data/k13_A1.json                                                 # high precision
    python3 mkmarks.py data/marks13_A1.txt data/k13_A1.json:0 data/k13_A1.json:1
    julia sp.jl 14 13 13 9,10,10,11,11,11,12,12,12,12,13,13 4 data/marks13_A1.txt 1000000 1 s29b.jsonl 600
    julia sphp.jl s29b.jsonl 2 data/s29_2.json data/k13_A1.json 1
    python3 build4.py data/s29_2.json data/k13_A1.json ../../../search/solutions/s31_p16_realization_first.txt ../../../search/solutions/s25_p14_realization_smallcoef.txt methods/erk29_97_a.txt (removed 2026-12-12; see realization/cleanup/METHODS.md) 1
    julia sp.jl 14 14 13 9,10,10,11,11,11,12,12,12,12,13,13,13,13,13,14,14 5 data/marks13_A1.txt 1000000 1 s30b.jsonl 900
    julia sphp.jl s30b.jsonl 1 data/s30_1.json data/k13_A1.json 0
    python3 build4.py data/s30_1.json data/k13_A1.json ../../../search/solutions/s31_p16_realization_first.txt ../../../search/solutions/s25_p14_realization_smallcoef.txt methods/erk30_103_a.txt (removed 2026-12-12; see realization/cleanup/METHODS.md) 0
    julia sp.jl 12 12 13 8,9,9,10,10,10,11,11,11,11,12,12 4 data/marks13_A1.txt 1000000 1 s28x.jsonl 150; julia sphp.jl s28x.jsonl 2 data/s28_x2.json data/k13_A1.json 1
    python3 build4.py data/s28_x2.json data/k13_A1.json ../../../search/solutions/s31_p16_realization_first.txt ../../../search/solutions/s19_p12_realization_smallcoef.txt methods/erk28_91_a.txt (removed 2026-12-12; see realization/cleanup/METHODS.md) 1
    julia sp.jl 12 11 13 8,9,9,10,10,10,11,11 3 data/marks13_A1.txt 1000000 5 s27y.jsonl 60; julia sphp.jl s27y.jsonl 23 data/s27_y23.json data/k13_A1.json 0
    python3 build4.py data/s27_y23.json data/k13_A1.json ../../../search/solutions/s31_p16_realization_first.txt ../../../search/solutions/s19_p12_realization_smallcoef.txt methods/erk27_86_a.txt (removed 2026-12-12; see realization/cleanup/METHODS.md) 0
    bash test_both.sh erk30_103_a 103 30; python3 summ.py erk30_103_a 30

`k13_A1.json` was computed before the last changes of `game.jl` and `fp.jl`: a new search gives other solutions. The methods can be rebuilt exactly from the json files in `data/` with `build4.py`.
*New:* `fp.jl, fphp.jl` (first parts), `sp.jl, sphp.jl` (second parts), `prof.py, fbuild.py, build4.py, mkmarks.py, counts.py, countIa.py, summ.py, test_both.sh, jq.sh, mine.sh, sync.sh`. *Copied from `../explicit3`, changed:* `game.jl`. *Copied, unchanged:* `real.py, info.py, first.py, second.py, parts.py, jl.sh, py.sh`; the other copies are not needed (`gen.jl, genhp.jl, mix.jl, build*.py` except `build4.py`, `first10.py, red7b.py, refine*.py, rev2.py, seed8.py, seedlin.py, moveseed.py, marks.py, series_test.py`).
`q*.txt`: queues of the searches (not needed). `logs/search/`: search logs without warnings.
*Still running when these notes were finished* (they stop by themselves after at most 50 minutes; folder `rk_explicit4` on the workstation): `k12f2.log`, `k11k2.log` (26), `k11k3.log` (27), `s24t1.log` (28), `s24t2.log` (29), `s29t2.log` (31), `s29t.log` (53), `k10v.log` (30). A line with GOOD is a candidate, stored in the jsonl file named in `q*.txt`; continue with `fphp.jl` or `sphp.jl`.
**To commit:** the new programs, `game.jl`, the unchanged copies, `NOTES.md`, `methods/`, `data/`, `logs/`. Not `tmp/`.
