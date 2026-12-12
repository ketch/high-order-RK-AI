# Order 32 with 118 stages; a first part with K = 15; searches for order 32 with 113, 114 and order 33

Date: 2026-12-09. Continues `../explicit13/NOTES.md` (E13) and the notes cited there (E6 to E12), whose notation is used: p = K+e+3, total = X1(K) + K + R0(e), I = K - (number of marks), w = u_e before the chain.
Labels: [P] proved; [N] numerical; [H] heuristic count; [Q] quoted (file, section). Numerical; nothing is certified. The derivations of Sections 1 to 3 were not checked by anyone else.

**Current status (2026-12-12):** the jobs of Section 8 all ended (read-only check of the workstation logs on 2026-12-11): the logs of `V32e1_1` to `V32e4_1` and `X33e1_1` contain no line "ZERO", `h16a` ended with 4 accepted first-part points (as in Section 6), and the log of the delayed `auto32` is empty; so this folder has no result beyond the 118-stage methods of order 32 (FINDINGS 170). Later work: order 32 with 115 stages (`../../diag32/`, FINDINGS 193), order 33 with 122 stages (`../../explicit33/`, FINDINGS 203; exact methods nearby, FINDINGS 219) and order 34 with 131 stages (`../../explicit34/`, FINDINGS 219). "Order 33 (in progress)" and the next steps below are the state of 2026-12-10.

## 1. Which constructions reach order 32 and higher [H, Q]

1. **Order 32 needs K >= 14** [Q]: e <= K+1 (Theorem E, `../../nonlinear/build/NOTES.md`; E8, Section 5) and p = K+e+3, so p <= 2K+4. With the first part `k14_E1` (K = 14, X1 = 48, six marks, I = 8; E7) order 32 means e = 15.
2. **Bound of E13, Section 3** [Q]: w <= (K+1)/2, so w <= 7 for K = 14.
3. **Counts** (`../explicit8/count13.py`, run for e = 15 and the word structures; w and the stage orders of the second part) [H]:

| word | orders of the second part from 11 on | R0 | w | visible surplus | stages | program |
|---|---|---|---|---|---|---|
| TEPTt | 11 (4), 12 (5), 13 (6), 14 (6), 15 (8) | 52 | 7 | 36 | 48+14+52 = **114** | `popup.jl` / `redup.jl` unchanged (E8 had searched it with `rsk.jl` for about 2,000 s, no zero) |
| TEPEt | 11 (4), 12 (5), 13 (5), 14 (6), 15 (8) | 51 | 7 | 26 | **113** | letter E at level 14: new code, Section 2 |

   No word with R0 <= 50 and w <= 7 was found by `count13.py` for e = 15, I = 8 (R0 = 50 needs w = 8, l = 1, excluded by the bound for K = 14).
4. **Orders 33 and 34 need K = 15** (p <= 2K+4). `../explicit5/count5.py` [H]: first part K = 15 with the seed of order 16 (31 stages): X1 = 55 (w = 6; free stages 10, 11 (2), 12 (3), 13 (5), 14 (5), 15 (2), then T_5..T_1; 12 rows with 50 quadratic conditions; surplus 13) or X1 = 56 (14 (6); 13 rows, 53 conditions; surplus 28). With w = 6 marks, I = 9. Expected totals: order 33 with 55+15+51 = 121 (TEPEt) or 122 (TEPTt); order 34 with 55+15+58 = 128 (e = 16, w = 8, e.g. the word TEPEPt by `layout`). No first part with K = 15 existed before this run.

## 2. Letter E at level 14 (`redue.jl`) [P, short]

After .., 13 (5) the pencil M1 - y M0 (dim A = dim R = 6) has the eigenvalues 0, the last node y_l and four new ones (E8, Section 4). Left eigenvectors a_i and right eigenvectors u_j of different eigenvalues satisfy a_i M0 u_j = 0, so the span of the left eigenvectors of three of the four new eigenvalues is the complement of M0 u for the eigenvalues 0, y_l and the dropped one. `redue.jl` drops the new eigenvalue number ESEL (1..4, ordered by real part; it must be real); it is computed in double precision and refined by two-sided Rayleigh quotients in the working type (seven steps), so that derivatives and the high-precision step see a smooth function. The four choices are four searches (`V32e1` .. `V32e4`). `auto32.sh` = `auto12.sh` that sets ESEL from these names.

## 3. A first part with K = 15 from a seed of order 17 [N]

*Seed.* The methods of order 17 with 36 stages (`../../one_more/order17b/methods/s36_p17_{first,a,b}.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md)) have stage errors of valuation v = 8, with two profiles at h^8 and two new ones at h^9 (`../explicit5/prof.py`; the 35-stage methods of `order17c` have v = 7). Quadratic conditions appear only for rows of order >= 2v = 16 > K, so **a first part with K = 15 from this seed has no quadratic conditions** [H, from the rule of E4, Section 2].
*Count* (`count5.py` with this seed added; stages without parameters, which `fp6.jl` does not support, excluded): X1 = 58, w = 6, free stages 10, 11 (2), 12 (3), 13 (4), 14 (5), 15, then T_5..T_1; surplus 62. (With the pencil stages of `count5.py`: X1 = 55, not programmed.) The seed of order 16 gives X1 = 55 with 12 rows and 50 quadratic conditions: `fpt.jl` reached at most 5 of the 12 rows in about 2,000 s (jobs `f15*`, `g15*`, stopped).
*Programs.* `fpt.jl` and `fp6hp.jl` were changed (rk_explicit32 only) so that they accept an empty set of equations. Then every random start is a solution: 41,499 accepted points in 600 s (`k15a`). Chosen: the points with the smallest coefficients and well separated marks and nodes (`data/k15sel.jsonl`, lines 9546, 10252, 15395, 26030 of `k15a`); high precision: `data/k15_S1.json` .. `k15_S3.json`.
*Test* of `k15_S1` (`fbuild.py`, which = 0, `logs/k15_S1.tree.log`): 64 stages (58 + 6 marks), **all 376,464 rooted trees through order 16: dense output defect 2.7e-80, at the marks 2.8e-91.** Largest coefficient 1.7e14. Marks file `data/marks15_S1.txt` (I = 9).
So orders 33 (e = 15) and 34 (e = 16) are open to the construction: 58+15+52 = 125 (TEPTt) or 124 (TEPEt) stages at order 33.

## 4. Order 32 with 118 stages [N]

**`methods/erk32_118_a.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md)**: word TEPt, K = 15, e = 14 (32 = 15+14+3), first part `k15_S1` (Section 3, 64 stages, X1 = 58), second part with 54 stages (R0 = 45, I = 9); 58+15+45 = 118. 110 digits (`build12d.py`), largest coefficient 1.4e35, largest weight 1.2e10. Zero: line 1 of `Y32a.zeros.jsonl` (`data/Y32a_zero1.jsonl`), high precision `data/Y32a_1.json` (`hpr.jl`, RED=redup; residual 4e-97 at the last printed iteration), logs `logs/Y32a_1.*`.
**`methods/erk32_118_b.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md)**: zero 2 of the same search (`data/Y32a_zero2.jsonl`, `Y32a_2.json`; residual 3.7e-102); largest coefficient 1.0e37, weight 1.2e10.

| test (from the project root) | `erk32_118_a`: through order 32 | at order 33 | `erk32_118_b`: through 32 | at 33 |
|---|---|---|---|---|
| `forest_random.py FILE 118 32 11 110` | 9.1e-74 | 2.6e-14 | 1.6e-72 | 3.5e-15 |
| `series_test_own.py FILE 118 32`, three systems | 4.8e-49, 3.9e-50, 1.8e-43 | 4.1e3, 9.6e2, 2.9e9 | 1.0e-47, 4.2e-49, 2.9e-41 | 2.3e3, 7.0e2, 1.4e9 |
| own pipeline (`forest_random.py` seed 4711, 140 digits; series) | 2.6e-74; 1.8e-43 | 2.6e-14; 2.9e9 | 1e-72; 2.9e-41 | 3.5e-15; 1.4e9 |

The relative defect 2.6e-14 at order 33 of the forest test is small, but 60 orders of magnitude above the defects through order 32; the series test fails clearly at order 33. That an exact method exists near these decimals is not proved.
*Search.* `popup.jl` (= `popu.jl` of E11 for `redup.jl`), word TEPt, K = 15, marks `data/marks15_S1.txt`, NAME Y32a: two processes from 22:57, five from about 00:00 (common pool). First zero after 14,447 s of process 2 (about 02:58), at a time when five processes had run for 3 to 4 hours; ten zeros by 03:20. The last group (W_2 J f_2 = W_2 J f_3 = 0) was the bottleneck: the pools of the first seven groups were full after about one hour. `popup2.jl` with starting points from the zeros of order 30 and 31 (u30P, j31P; one random chain node x_9 inserted; `INIT=data/init32.jsonl`, NAME Y32b, 4 to 11 processes for 1 to 2 hours) reached the last group faster but found no zero. One sample each; no difference in rate is shown.

## 5. Searches without a zero (no conclusion about existence)

| name | word, K, e | order, stages | program | cores, time | furthest |
|---|---|---|---|---|---|
| T32a..c, U32a | TEPTt, 14, 15 | 32, 114 | `popup.jl`, `popu.jl` | 9 cores, up to 12,400 s | group 3 of 8 never solved (best residual 2e-5) |
| V32e1..4 | TEPEt, 14, 15 (ESEL = 1..4) | 32, 113 | `popupe.jl` with `redue.jl` | 8 cores, about 18,500 s | groups 1 to 3 solved a few times; group 4 best 2e-4 |
| W33a | TEPTt, 15, 15 | 33, 125 | `popup.jl` | 2 to 4 cores, up to 13,500 s | group 2 of 8 |
| X33e1 | TEPEt, 15, 15 (ESEL = 1) | 33, 124 | `popupe.jl` | 1 core, 18,000 s | group 3 of 8 |
| f15*, g15* | first part K = 15 with the seed of order 16 | | `fpt.jl` | 5 cores, up to 2,000 s | 5 of 12 rows |

For TEPTt the program reports all groups independent at random points (`logs/to_TEPTt_up.log`, double precision only; the derivative check there is limited by the double-precision error 1e-3 of the residual at a random point). Why group 3 is never solved was not examined.

## 6. Order 33: first part K = 16 (in progress)

e <= K+1 with the working word TEPt (e = 14) needs K = 16 for order 33: 33 = 16+14+3. `count5.py` with the 36-stage seed [H]: X1 = 65, w = 7 (so I = 9, the same number of unknowns as for Y32a, which allows `INIT` from its zeros), free stages 10, 11 (2), 12 (3), 13 (4), 14 (5), 15 (6), 16, then T_6..T_1; 7 rows with 21 quadratic conditions; surplus 70. Expected total 65+16+45 = 126.
`fpt.jl` (jobs `h16a`, `h16b`, `h16_*`) found four accepted points in about 3 hours on 2 to 10 cores; all have nearly degenerate rows (z = 1e-9 to 2e-7) and a numerical rank (15, 27, 29 of 49) that differs between points. `fp6hp.jl` did not converge for any of them (four points) (chord iteration with the double-precision Jacobian: stagnation at 2e-10 or divergence, for every rank cut tried, also with Levenberg-Marquardt damping, `LMD`). So no K = 16 first part is available yet [N, negative, nothing excluded]. The varying rank suggests that these points are near a degenerate set rather than regular zeros [H]. Started 03:25 on seven cores for 9,000 s: the same with X1 = 66 (15 (7); surplus 88), jobs `i16_*`.

## 7. Programs (copies in this folder; the workstation folder `rk_explicit32` has the rest, copied from `rk_explicit13`)

| file | what |
|---|---|
| `redue.jl` | `redup.jl` with letter E also where four new special nodes exist (Section 2) |
| `popupe.jl`, `popup2e.jl` | `popup.jl`, `popup2.jl` (INIT) in which an error in `cplx` (singular span of a block E) counts as complex nodes; without this, processes stopped with SingularException |
| `fpt.jl`, `fp6hp.jl` | changed: empty set of equations allowed; `fp6hp.jl`: equations scaled by their Jacobian rows (`SCALE`), options `HPTOL` (rank cut), `LMD` (damping), `NIT`, `NJ` |
| `auto32.sh` | `auto12.sh` that sets ESEL from the job name |
| `post32.sh` | high precision, tableau with 110 digits (`build12d.py`), tests through order 33 |
| `st.sh`, `wt.sh` | state of the jobs; wait for a zero |
| `data/k15_S1.json`, `marks15_S1.txt`, `k15sel.jsonl`, `pr_s36_p17_*.txt` | first part K = 15, its marks, the four chosen points, profiles of the seeds |

Commands (in `rk_explicit32`): first part `fpt.jl 17 15 10,11,11,12,12,12,13,13,13,13,14,14,14,14,14,15 5 data/pr_s36_p17_first.txt 8 2 701 data/k15a.jsonl 600 10`; high precision `fp6hp.jl data/k15sel.jsonl 1 data/k15_S1.json`; marks `mkmarks.py data/marks15_S1.txt data/k15_S1.json:0`; tree test `fbuild.py data/k15_S1.json data/s36_p17_first.txt (removed 2026-12-12; see realization/cleanup/METHODS.md) 0`; second part `jl.sh CORE 25200 LOG popup.jl TEPt 5 15 data/marks15_S1.txt SEED Y32a 25000`; build `post32.sh Y32a LINE`.

Attributions: second parts after M. Moenius (doi:10.5281/zenodo.24887326), as in E13; the seed of order 17 is the method of `../../one_more/order17b`.

## 8. Jobs left running (workstation folder `rk_explicit32`, state 04:00 on 2026-12-10)

PIDs are process groups, recorded in `pids.txt` there. All end by themselves.

| jobs | what | end (about) |
|---|---|---|
| V32e1_1 .. V32e4_1 | order 32 with 113 (TEPEt) | 05:10 |
| X33e1_1 | order 33 with 124 (TEPEt, K = 15) | 05:25 |
| h16a, h16b | first part K = 16, X1 = 65 | 08:00, 06:55 |
| h16_9 .. h16_20 | the same | 05:45 |
| i16_* | first part K = 16, X1 = 66 | 06:00 |
| auto32 | builds and tests zeros named in `auto.cfg` | 05:15 |
| delayed auto32 | starts about 05:20, runs 21,600 s | 11:20 |

The K = 16 jobs only write candidates (`data/h16*.jsonl`, `data/i16_*.jsonl`); none has passed `fp6hp.jl` so far (`logs/k16_*.hp*.log`), so they can be stopped if the cores are needed. W33a_1 was meant to be stopped at about 02:00 with W33a_2 but kept running; it was stopped at 03:58.

**Next steps.** 1. Order 33: a regular first part with K = 16 (then `popup2e.jl` TEPt, K = 16 with `INIT` from `data/Y32a.zeros.jsonl`, which has the same unknowns, I = 9: 126 stages). Before more random starts, check whether the accepted points of `fpt.jl` for K = 16 are regular at all (rank of the equations at a point found to high accuracy), or whether the count of Section 6 hides a degenerate structure as in E8, Section 7. The first part with pencil stages (X1 = 55 for K = 15) would also need new code. 2. Fewer stages at order 32: TEPTt (114) and TEPEt (113) with K = 14 did not get past groups 3 to 4; the same words with K = 15 would give 119 and 117 only. 3. Order 34 needs e = 16 with K = 15 or 16 (words TEPEPt, TEPTTt of `layout`; not run).
**To commit:** `NOTES.md`; `methods/`; the programs of Section 7; `data/` and `logs/` here.
