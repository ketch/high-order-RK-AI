# A larger, better-aimed search for an explicit 7-stage method of effective order 7 (2026-12-11)

Checked twice (checks/seff7_search_a, checks/seff7_search_b); corrections applied 2026-12-12.

Research agent for the realization supervisor, 2026-12-11. Workstation folder `rk_seff7_search`.
Status (updated 2026-12-12, corrections A-10, B-1): all searches finished, real (Sections 2-4) and complex (Section 6);
all jobs of this folder have ended. No 7-stage method of effective order 7 found, within the scope stated in Section 0.
Checked by two independent agents: `../../checks/seff7_search_a/CHECK.md` (formulation, recount of every number,
power) and `../../checks/seff7_search_b/CHECK.md` (own code throughout, smaller-scale reproduction). Corrections from
these checks are marked "A-n" / "B-n" (numbered as in Section 5 of check A and Section 6 of check B).

Labels: [P] proved; [X] exact computation; [N] numerical; [H] heuristic or judgment; [Q] quoted (location given).
A failed search proves nothing; every negative statement below is a search result with its measured power.

## 0. Result, scope and power in brief (added 2026-12-12 from the two checks)

- Result [N]: no candidate (res < 1e-10) in 130,683 real (7, 7) starts (calibration 7,526, main 115,189, structured
  restarts 7,968) and 24,676 complex (7, 7) starts. The earlier figures "8,128", "about 123,300" and "about 131,300"
  were wrong (A-1; see Section 7 for the reconciliation with check B's 131,285). Check B's own code found no candidate
  in a further 22,303 real and 3,382 complex (7, 7) starts [Q: check B Section 4].
- Scope (A-2, A-3): the search covers only methods with **all node gaps >= delta** (1e-3 in most runs, 3e-3 or 1e-2 in
  some) and **max|A, b| <= R** (100; 300 in E1), and **mostly D(1) methods with c_s = 1**: 114,249 of the 130,683 real
  and 20,622 of the 24,676 complex starts are in mode d1. Supporting fact for the D(1) restriction: all 32 genuine
  (8, 7) controls found in mode full (K1, K2, K7, K15) satisfy D(1) to 1e-59 [N; Q: check A Section 1.4]; but D(1)
  is not implied by effective order [Q: `../NOTES.md` Section 2]. The gap barrier excludes not only the confluent
  limits (which are not RK methods) but also **legitimate methods with a repeated node** c_i = c_j; such methods occur
  among the genuine (8, 7) controls: `K3.sol.line42` (d1, no barrier) has c_2 = c_3 to 77 digits with different rows
  of A, and the one genuine K11 point (complex, no barrier, start 149) has c_2 = c_3 to Float64 accuracy [N; Q: check A
  Section 1.4]. Only M4 (1,388 real d1 starts) ran without barrier, so for repeated-node (7, 7) methods this search
  has little power. A follow-up search with prescribed repeated nodes is in progress in `../seff7_repeated/`.
- Power (A-4, A-5, B-2): at 95%, the data exclude a (7, 7) per-start success rate smaller than the matched (8, 7)
  control's by a factor of about 300 (A1-A4), 60 (D1), 26 (C1), 15 (E1), 230 (complex d1, X1), at least 45 (complex
  d1 unif, X3) and only 4 (complex full, X2); B1 has no matched control (table in Section 4). The premise "as easy to
  find as (8, 7) ones" is optimistic: the (8, 7) solution sets are 1- or 2-dimensional, while (7, 7) D(1) solutions, if
  any, would most likely be isolated (Section 4).
- Independent residual (B-4): the search residual, refinement and `verify.py` come from the earlier checker B of
  FINDINGS 200; check A (`fo_check.py`, own composition code) and check B (`effb.jl`, own code throughout) each agree
  with it (rows to relative 5e-16; stored and refined (8, 7) methods to 1e-65..1e-143) [N; Q: check A Section 1.2,
  check B Sections 1-2].

## Notation

As in `../NOTES.md` and FINDINGS 171, 194: alpha(t) = b^T Phi(t) (character of the method), e(t) = 1/gamma(t)
(exact flow), beta = conjugating character with beta(.) = 0; effective order p means
E(t) := (alpha*beta)(t) - (beta*e)(t) = 0 for all trees with |t| <= p ("alpha first, then beta"; beta = d^(-1) in the
notation of Butcher and Sanz-Serna 1996 used in `../seff6/NOTES.md`). "(s, p)" = s stages, effective order p.
c = A1 (nodes, c_1 = 0); gap = min_{i<j} |c_i - c_j|; max|A,b| = max(|a_ij|, |b_i|).
"res" = max_t gamma(t) |E(t)| over the 85 trees with |t| <= 7 at the end point of a start (Float64, joint unknowns
A, b, beta on the 36 trees of order 2..6). "candidate" = res < 1e-10. "genuine" = the BigFloat refinement
(`refine_b.jl`, 256 bits, full system, c_2 free) converges quadratically to res < 1e-60; "spurious" otherwise.

## 1. Code (this folder; workstation copies in `rk_seff7_search`)

- `eo7.jl`: the search driver. Residual and term tables as in checker B's `eobj.jl` (`../../checks/seff7_b/`, own
  code of that check, tested there at stored methods to 1e-14 / 1e-142), joint unknowns (A, b, beta), Jacobian by
  ForwardDiff, NonlinearSolve `LevenbergMarquardt()` (project default solver), 2000 iterations per start (K1: 3000;
  A-11).
  Options: `mode=d1` (D(1) reduction: c_s = 1, b from b^T (A + C - I) = 0 and sum b = 1, so 20 tableau unknowns at
  s = 7 instead of 28); `delta=g` (hinge rows max(0, g/|c_i - c_j| - 1) for all 21 pairs i < j, c_1 = 0 included:
  zero when every node gap is >= g, so a zero of the augmented system is an exact zero of the original one; the
  converse fails: every method with a node gap below g is excluded, including legitimate methods with a repeated
  node c_i = c_j, which occur among genuine (8, 7) controls (A-2, Section 0)); `R=r` (hinge rows max(0, |x|/r - 1)
  on all a_ij, b_i); `c2=` (a_21 fixed); `nodes=unif` (starts with
  c_i uniform on [-0.25, 1.25], other a_ij normal with standard deviation `isc`); `start=file:` (structured
  starts plus relative noise); `hom=K` (homotopy: weight of the non-caterpillar rows 0, 1e-3, ..., 1); `cplx=1`
  (complex unknowns, LM on real and imaginary parts, bilinear b^T Phi; the conjugation bug of `../eosearch*.jl`
  does not arise).
  `test_eo7.jl`: at the stored (8, 7) method `../methods/s8_p7_eff_p7s8A_1.txt` the residual is 1.2e-14 in mode full
  and 7.7e-13 in mode d1 (b recomputed from A by D(1), differs from the stored b by 7e-13), 1e-16 in BigFloat for
  both (limited by the Float64 1/gamma); same at `s6_p6_eff_p6test_2`; the hinge rows vanish for delta below the
  smallest gap and R above max|A, b| and not otherwise [N].
- `refine_b.jl`, `eobj.jl`, `ceref.jl`, `check_method.py`, `eob.py`: copied unchanged from checker B
  (`../../checks/seff7_b/`): BigFloat refinement (256 bits, damped Gauss-Newton with mu = ||r||^2, full system,
  c_2 free), its complex version, and the independent 150-digit Python check. So the search residual, the
  refinement and `verify.py` are not independent of that earlier check; independent residuals written by check A
  (`../../checks/seff7_search_a/fo_check.py`) and check B (`../../checks/seff7_search_b/effb.jl`) agree with them
  (B-4; Section 0).
- `verify.py` (from `check_method.py`): 150-digit residual with the stored beta, classical order, nodes, gap,
  max|A, b|, D(1) defect, s! b A^(s-1) 1. Test: `s8_p7_eff_p7s8A_1` gives 2.1e-142, classical order 4; the (6, 6)
  method `p6test_2` at p = 7 gives 3.81 (negative control).
- `cont87.jl`: continuation from an (8, 7) method toward a 7-stage one: b_8 = t b_8^0 fixed, t from 1 to 0, other
  unknowns follow by LM (secant predictor, step halving, accepted if res < 1e-11).
- `export_tabs.py`, `make_starts.py`, `summarize.py`, `classify.py`, queue scripts `q.sh`, `launch.sh`, `refq.sh`,
  `crefq.sh`, `contq.sh`.

## 2. Calibration (2026-12-11, 17:16-17:47, one core per row, 900 s each unless noted) [N]

"genuine" = refined to < 1e-60 with quadratic convergence (`classify.py`); "slow" = refinement still converging
(linearly) below 1e-15 after 25 steps, not counted as genuine; the rest spurious (stall or cycle near 1e-11).
A-11: most of these refinement histories cycle with jumps up to 1e-2 (damped Gauss-Newton near a singular point), so
"not confirmed" describes them better than "spurious"; counting them as non-genuine makes the control rates lower
bounds, the safe direction for the power argument.

**(8, 7) controls** (8 stages, effective order 7; solutions known to exist; all trees, c_2 free):

| run | mode | delta | R | start distribution | starts | candidates | genuine | slow | genuine per start | genuine per CPU hour |
|---|---|---|---|---|---|---|---|---|---|---|
| K1 | full | - | - | normal, isc 0.5 | 497 | 17 | 3 | 0 | 0.6% | 12 |
| K2 | full | 1e-3 | 100 | normal, isc 0.5 | 693 | 14 | 8 | 3 | 1.2% | 32 |
| K7 | full | 1e-3 | 100 | unif nodes | 705 | 18 | 5 | 4 | 0.7% | 20 |
| K3 | d1 | - | - | normal, isc 0.5 | 822 | 47 | 15 | 5 | 1.8% | 60 |
| K4 | d1 | 1e-3 | 100 | normal, isc 0.5 | 777 | 29 | 10 | 6 | 1.3% | 40 |
| K5 | d1 | 1e-2 | 100 | normal, isc 0.5 | 789 | 15 | 11 | 2 | 1.4% | 44 |
| K6 | d1 | 1e-3 | 100 | unif nodes | 778 | 33 | 19 | 4 | 2.4% | 76 |

K1 is the setting of checker B's free runs (there: 6 candidates in 190 free starts, the 3 refined ones spurious
[Q: `../../checks/seff7_b/CHECK.md`, C1; corrected per A-11]; 1 per 150 with c_2 fixed).
The D(1) reduction gives a gain of 1.25-5 times per CPU hour (K4/K2 1.25, K6/K7 3.8, K3/K1 5.0); the hinge rows
change the d1 rate by 0.67-1.27 times (K4/K3, K6/K3) and give about 2.7 times in mode full (K2/K1). These ratios rest on
3-19 genuine methods per run and are uncertain by a factor of about 2 (A-7; earlier text said "3-6 times").
All refined genuine (8, 7) methods are listed in `runs/` on the workstation (`K*.sol.line*.ref`); they are controls,
not new results.

**(6, 6) controls** (450 s each, not yet refined): K8 (d1, delta 1e-3, R 100): 4367 starts, 2709 candidates;
K9 (full, no hinge): 2271 starts, 677 candidates.

**(7, 7)** (same code and settings, 900 s each): no candidate in 7,526 starts (A-1; earlier text said 8,128, which
does not match the sum of the rows below or `summary/summarize_all.txt`):

| run | setting | starts | best res | best res among interior end points (gap > 1.05 delta, max|A,b| < 0.95 R) | end points at the gap barrier |
|---|---|---|---|---|---|
| M1 | d1, delta 1e-3, R 100, normal | 1374 | 1.6e-7 | 1.2e-6 | 697 |
| M2 | full, delta 1e-3, R 100, normal | 1156 | 4.2e-8 | 6.1e-7 | 639 |
| M3 | d1, delta 1e-2, R 100, unif | 1405 | 3.6e-6 | 2.3e-5 | 1281 |
| M4 | d1, no hinge | 1388 | 8.2e-10 (gap 7.8e-6, max|A,b| 1.4e4) | - | - |
| M5 | d1, delta 1e-3, R 100, starts: the 30 linear (7, 7) methods + noise 0.2, homotopy on non-caterpillar rows (4 steps) | 819 | 4.0e-7 | 2.9e-6 | 421 |
| M6 | d1, delta 1e-3, R 100, starts: the 7 stored (8, 7) methods with stage 8 dropped + noise 0.2 | 1384 | 5.4e-7 | 8.5e-7 | 669 |

So in every setting the best (7, 7) end points lie on the barrier (a pair of nodes at distance delta) or, without
barrier, at confluent nodes with large coefficients, as in the earlier searches; the interior end points stay at
res >= 6e-7. M3 (delta 1e-2, unif) and the main run B1 (Section 4) have no matched (8, 7) control: K5 has the same
delta but normal starts (A-11).

**Complex controls** (pending refinement at the time of writing): K10 ((8, 7), complex, d1, delta 1e-3, R 100):
188 starts, 44 candidates; K11 ((8, 7), complex, full, no hinge, checker B's setting): 161 starts, 12 candidates.

**Continuation b_8 -> 0** (first results, `cont/` on the workstation): from 26 (8, 7) methods, the path with
b_8 = t b_8^0 either stops early (tracking failure, t > 0.9) or reaches t between 2e-5 and 0.6 with max|A, b| growing
to 1e3-1e4 (and in some paths a node gap falling to 1e-4). None reached t = 0.

## 3. Main phase: status when this agent was told to hand back (about 18:05, 2026-12-11)

**Interim report, superseded by Sections 4-6** (A-11): its gap-bin table was made from partial logs and cannot be
reproduced from the final logs; use `summary/gapbins.txt` instead.

Running on the workstation (`rk_seff7_search/pids.txt` has the queue PIDs; stop only by those PIDs and their julia
children):
- (7, 7) main searches, 3 h each (tmax 10800 s), started 17:37 and 17:48:
  A1-A4 (d1, delta 1e-3, R 100, unif nodes), B1 (d1, delta 1e-2), C1 (full, delta 1e-3), D1 (d1, delta 1e-3, normal
  starts isc 1), E1 (d1, delta 3e-3, R 300, isc 1). Logs `runs/{A1..A4,B1,C1,D1,E1}.log`; candidates (if any) in
  the `.sol` files. End about 20:37 and 20:48.
- (8, 7) controls in the main settings (queue `ctl1_c9.q`: K12 1 h, K13-K15 30 min each), end about 20:20.
- Complex refinement of the complex-control candidates K10, K11 (`ceref.jl`, output
  `runs/K10.sol.crefout`, `runs/K11.sol.crefout`), duration unknown (more than 15 min).
- b_8 -> 0 continuation from all (8, 7) methods (`contq.sh`, output `cont/*_k8.path`), about 1 h.

Interim (7, 7) result at 18:00: about 7,300 more starts in the main settings (A1, A2, B1, C1, D1, E1 at 11 min each),
no candidate. Pooled near-miss statistics by node gap (`gapbins.py`; A1, A2, D1, M1 for (7, 7) against K4, K6, K12
for (8, 7), same setting d1, delta 1e-3, R 100):

| smallest node gap | (7, 7): end points / candidates / best res | (8, 7): end points / candidates / best res |
|---|---|---|
| [1e-3, 1.5e-3) (at the barrier) | 2355 / 0 / 9.2e-8 | 900 / 17 / 7e-14 |
| [1.5e-3, 3e-3) | 485 / 0 / 5.9e-7 | 206 / 8 / 1.3e-13 |
| [3e-3, 1e-2) | 612 / 0 / 6.2e-7 | 210 / 19 / 1.7e-13 |
| [1e-2, 3e-2) | 511 / 0 / 1.3e-5 | 139 / 9 / 1.2e-13 |
| [3e-2, 1e-1) | 268 / 0 / 3.0e-5 | 44 / 10 / 4.3e-14 |
| >= 0.1 | 14 / 0 / 1.7e-4 | 1 / 0 / 2.8e-4 |

The (7, 7) near-misses with res < 1e-5 have their closest pair at (c_1, c_2) in most cases (342), then (c_6, c_7)
(44), (c_5, c_6) (21), (c_3, c_4) (20) [N]. The best (7, 7) residual grows as the allowed node gap grows (about
1e-7 at gap 1e-3, 1e-5 at 1e-2, 1e-4 at 0.1), while (8, 7) candidates occur in every gap bin up to 0.1.

Not done: final counts of the main phase, refinement of any (7, 7) candidates, the complex (7, 7) search (to be
decided by the complex control), c_2-fixed scans beyond [-0.5, 1], refinement of the (6, 6) control candidates.
No 7-stage method of effective order 7 was found; nothing is stored in `methods/`.

## 4. Main phase, final real-search results (runs ended 20:37-20:48, 2026-12-11) [N]

Summary files copied here: `summary/summarize_all.txt` (per-run statistics, `summarize.py`), `summary/gapbins.txt`
(near-misses by node gap for every setting, (7, 7) against (8, 7)), `summary/cont_k8.txt` (b_8 -> 0 paths),
`summary/classify_*.txt` (refinement classes of the control candidates). Raw logs stay on the workstation
(`rk_seff7_search/runs/`, about 2.3 MB per main log).

**(7, 7), real, 3 h per core** (2000 LM iterations per start; all trees; c_2 free):

| run | setting | starts | candidates | best res | best res with gap >= 3e-3 (from `gapbins.txt`, pooled per setting) |
|---|---|---|---|---|---|
| A1-A4 | d1, delta 1e-3, R 100, unif nodes | 58,818 | 0 | 9.4e-8 (at the barrier) | 5.8e-7 (pooled with D1, M1) |
| D1 | d1, delta 1e-3, R 100, normal isc 1 | 14,463 | 0 | 9.2e-8 (at the barrier) | (pooled with A) |
| B1 | d1, delta 1e-2, R 100, unif | 14,738 | 0 | 2.0e-6 (at the barrier) | 1.4e-5 (gap >= 3e-2) |
| C1 | full, delta 1e-3, R 100, unif | 12,739 | 0 | 3.2e-8 (at the barrier) | 3.4e-7 |
| E1 | d1, delta 3e-3, R 300, unif, isc 1 | 14,431 | 0 | 3.4e-7 | 1.5e-5 (gap >= 1e-2) |
| total main | | **115,189** | **0** | | |

With calibration (7,526 starts, Section 2) the real (7, 7) searches here total 122,715 starts, no candidate (A-1;
earlier text said "8,128" and "about 123,300").
In the d1 / delta 1e-3 / R 100 pool (A1-A4, D1, M1) the best residual rises with the allowed node gap: about 1e-7 at
gap 1e-3, 5e-7 at 3e-3 to 1e-2, 5e-6 at 1e-2 to 3e-2, 1.4e-5 at 3e-2 to 0.1, 1.6e-4 above 0.1 (across all real runs
the bin [1e-2, 3e-2) reaches 2.0e-6, in B1; A-11 / check A Section 2). The pools behind the last column of the table
are: A1-A4 with D1 and M1; B1 with M3; C1 with M2 (A, Section 2).
B-3: the best near-misses sit at the size bound R as well as at the gap barrier, so the rise of the best residual is a
statement about node gap and coefficient size together. In `summary/gapbins.txt` (same pool) the barrier bin has best
residual 9.2e-8 overall but 8.6e-7 among end points with max|A, b| <= 20 [N]. Check B's runs with its own code
[N; Q: check B Section 4]: in full mode, 24 of the 70 end points with res < 3e-7 have max|A, b| = 100 (at the cap);
lowering delta alone to 1e-4 (R 100, 2,917 starts) does not lower the best residual (1.25e-7 at gap 8.6e-4,
max|A, b| = 100); lowering both (delta 1e-4, R 1000, 2,225 starts) gives 3.9e-8, with all 87 end points below 3e-7 at
gap 1e-4 to 9e-4 and max|A, b| 120-1000, closest pair mostly (c_1, c_2). [H] This fits the confluent limits of
FINDINGS 200 (a pair of nodes closing up while coefficients grow), not a solution at a small positive gap with moderate
coefficients; the power of the delta = 1e-4 runs was not measured by an (8, 7) control.
The closest pair at near-misses (res < 1e-5) in that pool is (c_1, c_2) in 8,115 of 10,749 cases (240 M1 lines have
no pair field), then (c_6, c_7) 802, (c_3, c_4) 576, (c_5, c_6) 521. But the single best near-misses are at (c_6, c_7)
(A-11): best real d1 / delta 1e-3 near-miss 8.9e-8 at (c_6, c_7) (G2), against 9.4e-8 at (c_1, c_2) (A1); best complex
3.95e-8 at (c_6, c_7) (X1_3) [N; Q: check A `pairs_by_res.txt`]. Under D(1), c_6 -> 1 = c_7 is a second confluent
limit (b_6 contains the factor 1/(1 - c_6)) [P, check A Section 1.4]. Whether these near-misses approach a confluent
limit or a repeated-node method is not decided by the data (max|A, b| at them is 40-100) [H].

**Power on (8, 7) controls in the same settings** (genuine = refined below 1e-60, quadratic convergence; sample
re-checked with `verify.py` in 150 digits: residuals 1e-63 to 1e-76, classical order 3 or 4, all D(1)):
- d1, delta 1e-3, R 100: K4 (normal) 10/777, K6 (unif) 19/778, i.e. 1.3-2.4% of starts, 40-76 per CPU hour.
  K12 (unif, 1 h, 3048 starts, 106 candidates) and K13 (normal isc 1, 1584 starts, 61 candidates): refinement
  not finished at hand-back.
- d1, delta 1e-2: K5 11/789 (1.4%). d1, delta 3e-3, R 300, isc 1: K14 10/1563 (0.6%; 2 slow, 1 spurious).
- full, delta 1e-3: K2 8/693, K7 5/705 (0.7-1.2%); K15 (1447 starts, 36 candidates) not refined at hand-back.
So in each setting the (8, 7) search finds a genuine method in about 1 of 40-170 starts, while (7, 7) gave none in
12,700-58,800 starts per setting [N]. [H] Read as power: a (7, 7) solution set with a basin like that of the (8, 7)
solutions would have been found many times over. The earlier sentence "one with a basin smaller by a factor of 1e3 or
more would not necessarily have been" was too strong (it suggested that every factor below 1e3 is excluded) and is
replaced (A-4) by the per-setting 95% factors from check A (`../../checks/seff7_search_a/power.txt`) [N]:

| setting | (7, 7) starts | q95 | matched (8, 7) control: genuine / starts | expected (7, 7) genuine at the control rate (95% CI) | excluded factor |
|---|---|---|---|---|---|
| real d1, delta 1e-3, unif (A1-A4) | 58,818 | 5.1e-5 | K12 + K6: 75 / 3,826 | 1,153 (909-1,442) | 300 |
| real d1, delta 1e-3, normal isc 1 (D1) | 14,463 | 2.1e-4 | K13: 30 / 1,584 | 274 (185-389) | 60 |
| real d1, delta 3e-3, R 300 (E1) | 14,431 | 2.1e-4 | K14: 10 / 1,563 | 92 (44-169) | 15 |
| real d1, delta 1e-2, unif (B1 + M3) | 16,143 | 1.9e-4 | none matched | - | - |
| real full, delta 1e-3, unif (C1) | 12,739 | 2.4e-4 | K15 + K7: 21 / 2,152 | 124 (77-190) | 26 |
| real d1, no barrier (M4) | 1,388 | 2.2e-3 | K3: 15 / 822 | 25 (14-42) | 5 |
| complex d1, normal (X1) | 16,646 | 1.8e-4 | K10: 14 / 188 | 1,240 (688-2,027) | 230 |
| complex full (X2) | 4,054 | 7.4e-4 | K16: 5 / 579 | 35 (11-81) | 4 |
| complex d1, unif (X3) | 3,976 | 7.5e-4 | K17: >= 37 / 775 (lower bound) | >= 190 (135-259) | >= 45 |

Here q95 = 1 - 0.05^(1/N) (about 3/N) is the one-sided 95% upper bound of the (7, 7) per-start success rate after N
starts without success, and the excluded factor = (lower end of the 95% Clopper-Pearson interval of the control rate)
/ q95: a (7, 7) rate smaller than the control's by more than this factor is compatible with the data. The controls
match the (7, 7) runs in code, solver, iteration limit, hinge settings and start distribution; only s differs
[Q: check A Section 3.1].

Premise (A-5) [H]: "as easy to find as (8, 7) ones" is optimistic. The (8, 7) solution sets are 1- or 2-dimensional
at the stored methods (27 D(1) parameters, 28 conditions, Jacobian rank 25-26) [Q: `../NOTES.md` Section 2 table],
while a (7, 7) D(1) solution has 20 parameters for the same 28 conditions and would most likely be isolated; the basin
of an isolated solution under LM from random starts can be much smaller than that of a curve or surface of solutions.
Partial evidence that one dimension less does not change the rate much: with c_2 fixed, (8, 7) was found at about 1
per 150 starts [Q: `../../checks/seff7_b/CHECK.md`], close to the free rates here (0.6-2.4%). Repeated-node (7, 7)
methods are excluded by construction in all but 1,388 real starts (Section 0). This is not a proof of nonexistence.

**b_8 -> 0 continuation** (`summary/cont_k8.txt`, 78 paths from 7 stored and 71 control (8, 7) methods): 19 paths
reach t < 0.1 (down to 2.2e-5), and 18 of these end with max|A, b| between 7.7e2 and 1e4; one (from control
`K6.sol.line48`) stops at t = 0.026 with max|A, b| = 35 while its node gap falls quickly (1.4e-2 -> 1.1e-2), most
likely a fold of the path. No path reached t = 0. Its 7-stage part and those of the 29 end points with t < 0.5 are
used as structured (7, 7) starts in runs G1-G3 (queued, see below). Two of the 78 paths had no accepted step
(check A Section 2).

**Complex controls**: K10 ((8, 7), complex, d1, delta 1e-3, R 100): 188 starts, 44 candidates, **14 genuine**
(7.4% of starts, about 56 per CPU hour), all non-real with distinct nodes (max|Im A, b| 1.05-14.2; A-6: the earlier
"1.2-16" was the range of max|A, b|, 1.2-15.8); K11 (complex, full, no barrier: checker B's setting): 161 starts,
12 candidates, 1 genuine (with a repeated node c_2 = c_3; A-2). So a complex (7, 7) search in the K10 setting has a
good control, and was started (below).

## 5. Jobs at hand-back (about 20:56, 2026-12-11; PIDs in `rk_seff7_search/pids.txt`)

(Historical; all these jobs had ended by 01:00, 2026-12-12. Results in Sections 6-7.)

- Complex (7, 7) searches X1_1..X1_5 (d1, delta 1e-3, R 100), X2_6, X2_7 (full),
  X3_1 (d1, unif), 3 h each, started 20:54, end about 23:55. In the first 70 s: 105 starts, no candidate,
  best 1.2e-7 at the barrier.
- Four processes: refinement of the K12-K15 control candidates (`refq.sh`), then queues `f_c0.q`..`f_c3.q`: real (7, 7)
  from continuation end points (G1-G3), complex (8, 7) controls K16 (full) and K17 (d1, unif), and more complex
  (7, 7) (X1_6..X1_8, X3_2); all end by about 00:20 (within the 4 hours allowed).
- To finish: `python3 summarize.py runs/X*.log runs/G*.log`; complex candidates (if any) in `runs/X*.sol`, refine with
  `bash crefq.sh CORE tabs/s7p7.json runs/X1_1.sol ...` (ceref.jl) and the real ones (G*) with `refq.sh CORE
  tabs/s7p7.json`; control rates with `classify.py runs/K1[2-7].sol.refout` (complex: `.crefout`).

**Addendum (after hand-back): refinement of the main-setting (8, 7) controls** (`summary/classify_controls_K12-K15.txt`)
[N]: K12 (d1, delta 1e-3, R 100, unif, 1 h): 56 genuine of 3048 starts (1.8%, 56 per CPU hour); K13 (d1, delta 1e-3,
normal isc 1, 30 min): 30 of 1584 (1.9%, 60 per CPU hour); K14 (d1, delta 3e-3, R 300): 10 of 1563 (0.6%);
K15 (full, delta 1e-3, unif, 30 min): 16 of 1447 (1.1%, 32 per CPU hour). Against these rates, the (7, 7) main runs
(58,818 + 14,463 starts in the d1 / delta 1e-3 settings, 12,739 in full / delta 1e-3, 14,431 in E1's setting)
correspond to an expected 1,000-1,400, 140 and 90 genuine methods respectively if (7, 7) solutions were as easy to
find as (8, 7) ones; none was found [N, H]. A-8: for A1-A4 + D1 the point estimate is about 1,350-1,430 (depending on
whether K6 is pooled with K12; 95% range about 1,100-1,800), so "1,000-1,400" is on the low side; 140 and 90 agree.
See the power table in Section 4 and the premise caveat (A-5) there.

## 6. Complex (7, 7) search and structured restarts (2026-12-11 20:54 to 2026-12-12 00:20) [N]

Summaries: `summary/summarize_complex_and_G.txt`, `summary/gapbins_complex.txt`. All these jobs had ended by
00:47 (no recorded PID alive, no eo7/ceref/refine/cont87 process of this folder running).

| runs | setting | starts | candidates | best res (all at the gap barrier 1e-3) |
|---|---|---|---|---|
| X1_1..X1_8 | complex, d1, delta 1e-3, R 100, normal isc 0.5, isci 0.3 | 16,646 | 0 | 4.0e-8 |
| X2_6, X2_7 | complex, full, delta 1e-3, R 100 | 4,054 | 0 | 4.2e-8 |
| X3_1, X3_2 | complex, d1, delta 1e-3, R 100, unif nodes | 3,976 | 0 | 1.3e-7 |
| G1 | real, d1, starts: 7-stage parts of the two continuation end points with t < 0.1, max|A,b| < 1e3, noise 0.02 | 1,798 | 0 | 2.2e-6 |
| G2, G3 | real, d1 / full, starts: 7-stage parts of the 29 continuation end points with t < 0.5, noise 0.05 | 6,170 | 0 | 8.8e-8 |

Complex (7, 7): 24,676 starts, no candidate. At complex near-misses (res < 1e-5) the closest pair is (c_1, c_2) in
about 95% of cases (then (c_6, c_7)); the best residual rises with the allowed gap (4e-8 at 1e-3, 5e-7 at 3e-3 to 1e-2,
4e-6 at 1e-2 to 0.1, 1.3e-5 above 0.1), as in the real case.

Complex (8, 7) controls in the same settings: K10 (d1, normal) 14 genuine of 188 starts (7.4%; all non-real, distinct
nodes); K16 (full, 1 h): 579 starts, 36 candidates; K17 (d1, unif, 1 h): 775 starts, 245 candidates. The refinement
of K16 (all 36) and of the first 80 K17 candidates was running at hand-back (12 jobs, started
00:48, about 10 min each; outputs `runs/cx/K16_*.sol.crefout`, `runs/cx/K17_*.sol.crefout`; classify with
`python3 classify.py runs/cx/*.crefout`). Using the K10 rate alone, the 16,646 complex (7, 7) starts in the K10
setting correspond to about 1,200 genuine solutions if complex (7, 7) solutions were as easy to find as complex (8, 7)
ones [N, H]. None was found, so (with the low-power caveat of checker B's earlier complex search removed for this
setting) the data give no sign of complex D(1) (7, 7) solutions with node gaps >= 1e-3 and max|A, b| <= 100 either.
A-9, B-2: this holds for the d1 settings X1 (expected 1,240 at the K10 rate) and X3 (expected at least 190 at the K17
lower bound); it is weak for complex non-D(1) methods: the full-mode search X2 (4,054 starts) has low power (K16 rate
5/579 = 0.86%, expected about 35, 95% CI 11-81, excluded factor 4; check B's own complex full control gave 1 genuine in
304 starts, 0.3%, i.e. about 10-25 expected) [N; Q: check A Sections 3-4, check B Section 3]. This does not decide
whether a Groebner basis of the (7, 7) system is [1].

## 7. Overall (7, 7) total

Real: 130,683 starts (calibration 7,526; main 115,189; structured restarts 7,968). Complex: 24,676 starts.
Candidates: 0. Genuine 7-stage methods: 0. Nothing in `methods/`. Scope: all node gaps >= delta (1e-3 to 1e-2; this
also excludes repeated-node methods), max|A, b| <= R (100, or 300 in E1), and mostly D(1) with c_s = 1 (114,249 real
and 20,622 complex starts in mode d1) (A-2, A-3; Section 0). Only M4 (1,388 starts) ran without barrier.

Start total, reconciled (A-1): the earlier text said "about 131,300 (calibration 8,128)". Check B states "131,285 real"
(Section 6, item 5 there), which is 8,128 + 115,189 + 7,968, i.e. check B verified the addition but took the
calibration figure 8,128 from this note. The calibration runs M1-M6 have 1,374 + 1,156 + 1,405 + 1,388 + 819 + 1,384 =
7,526 starts in `summary/summarize_all.txt` (whose own line "calibration (7,7) M1-M6 starts 7526" agrees) and in check
A's independent recount of the logs (`../../checks/seff7_search_a/recount.txt`). So **130,683 is right** and 131,285
is not [X: sum of logged per-run counts]. Main: A1-A4 58,818 + B1 14,738 + C1 12,739 + D1 14,463 + E1 14,431 = 115,189;
structured: G1 1,798 + G2 3,631 + G3 2,539 = 7,968.

Follow-up: a search for (7, 7) methods with a prescribed repeated node (the case excluded by the gap barrier here) is in
progress in `../seff7_repeated/` (not summarized here).

**Addendum 2 (2026-12-12, 01:00): complex (8, 7) controls K16, K17 refined** (`summary/classify_complex_K16_K17.txt`) [N]:
K16 (complex, full, delta 1e-3; 579 starts): 5 genuine of 36 candidates (2 slow, 29 spurious), i.e. 0.9% of starts.
K17 (complex, d1, delta 1e-3, unif nodes; 775 starts): of the first 80 of 245 candidates, 37 genuine (4 slow, 39
spurious); extrapolated about 110 genuine, i.e. roughly 15% of starts (at least 37/775 = 4.8%). Check A's
classification with a stricter criterion gives the same counts [N; Q: check A Section 4]. In the matching (7, 7)
settings X2 (4,054 starts) and X3 (3,976 starts) there was no candidate, against about 35 and 600 genuine solutions
expected at the control rates (X3: at least 190 at the K17 lower bound) [N, H]. As power factors (A-4, A-9): X2
excludes only a rate 4 times below the K16 rate, X3 at least 45 times below the K17 rate.
All refinement jobs had ended by 01:00; no process of this folder is running, and
