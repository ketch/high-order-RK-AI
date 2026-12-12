# Check B of `effective_order/seff7_repeated/NOTES.md`: independent smaller-scale reproduction (2026-12-12)

Checker B for the realization supervisor. Object: the note's search for an explicit 7-stage method of effective order
7 with one prescribed pair of equal nodes c_i = c_j (101,698 starts, no candidate), its (8, 7) positive controls, the
three [P] statements of its Section 1, and whether its conclusions are stated no more strongly than the data allow.
I did not read `../seff7_repeated_a/` (checker A).

Labels: [P] proved; [X] exact computation; [N] numerical; [H] heuristic or judgment; [Q] quoted (location given).

## 0. Verdicts in brief

1. Reproduction [N]: with my own driver, 18,100 real (7, 7) starts at pairs (2,3), (3,4), (4,5) (modes d1 and full),
   (4,7) and (2,7) (mode full): **no candidate** (res < 1e-10). **Agrees** with the note.
2. Positive controls [N]: my (8, 7) controls with c_2 = c_3 find genuine methods in 2.6% (d1) and 1.4% (full) of
   starts, against the note's 3.6% and 1.8%. **Agrees** within sampling error. New: at the other pairs the control
   rates are much lower: (3,4) 0.5-0.6%, (4,5) 0.08-0.17%, (4,8) 0.17%, (2,8) 0.33% (Section 3).
3. Near-misses [N]: same picture as the note. At (2,3) the best residuals are 1.6e-4 to 2.4e-4 away from the barrier
   (note: 1.2e-4 to 4.2e-4); at the other pairs the best end points sit at the gap barrier of another pair, mostly
   (c_1, c_2), then (c_6, c_7). At five of the eight runs my best residual equals the note's to three digits
   (same barrier-limited local minima, reached by two codes).
4. The three [P] statements of Section 1: **correct** [P] (Section 5).
5. Strength of conclusions: mostly appropriate (marked [N]/[H], "not a proof"). **One substantive correction**: the
   pooled power rows of Section 4 ("about 590" and "about 620" expected genuine methods) apply control rates dominated
   by the pair (2,3) to all pairs; my per-pair controls show rates 3 to 30 times lower at (3,4), (4,5) and at pairs
   with the last stage, so these rows overstate the power for most pairs, and for (4,5) the power of the note's runs
   alone is low (Section 6). Two minor factual corrections (Section 6).

## Notation

As in the note: (s, p) = s explicit stages, effective order p; alpha(t) = b^T Phi(t); e(t) = 1/gamma(t); beta =
conjugating character with beta(.) = 0; E(t) = (alpha.beta)(t) - (beta.e)(t) ("alpha first, then beta");
res = max over the 85 trees with |t| <= 7 of gamma(t)|E(t)|. c = A1. "pair (i, j)" = the prescribed constraint
c_i = c_j. con = |c_i - c_j| at an end point. gapo = smallest |c_k - c_l| over all other pairs (k, l), with "closest
other pair" the pair attaining it. rd = max_k |a_ik - a_jk|; sd = max over trees u with |u| <= 6 of
|(A Phi(u))_i - (A Phi(u))_j| (sd = 0 would allow merging stages i and j). Mode d1 = D(1) parametrization
(c_s = 1, b from b^T (A + C - I) = 0, sum b = 1); mode full = all a_kl, b_k free. delta = gap-hinge level, R =
size-hinge level (as in the note). Candidate = Float64 end point with res < 1e-10 and con < 1e-10. Genuine = 256-bit
refinement reaches res < 1e-60 at most 5 Gauss-Newton steps after first going below 1e-15 (criterion of
`../seff7_search_b/classify_b.py`); slow = below 1e-15 but not genuine; spurious = never below 1e-15.

## 1. Own code and how it differs from the note's

- `effb.jl`, `nlsolve_lm.jl`: **copied unchanged** from `../seff7_search_b/` (check B of seff7_search, written there
  from scratch: trees, composition, E(t), d1/full parametrizations, hand-coded Jacobian of the E part, hinge rows,
  NonlinearSolve `LevenbergMarquardt()` wrapper). Nothing from `../../effective_order/` is used by the search or the
  refinement.
- `rep.jl` (new): the constraint c_i = c_j enters as an **extra residual row** (c_i - c_j), not by substitution as in
  the note's `eo7r.jl`; the gap-hinge row of the pair (i, j) is dropped, all other hinge rows kept. Fast residual and
  Jacobian (`make_fast_rep`), starts (`make_start_rep`: EffB's uniform-node start with a_j1 reset so that c_j = c_i),
  diagnostics (`diag_rep`: res, con, gapo, rd, sd, D(1) defect, classical order), and a 256-bit damped Gauss-Newton
  refinement (`refine_rep`, mu = ||r||^2 as in EffB, residual [gamma E; c_i - c_j], full mode, keeps the best
  iterate; `REFMU=r1` uses mu = ||r||). Mode d1 with j = s is singular in this parametrization (b_i has the factor
  1/(1 - c_i)), so pairs (i, 7) were run in mode full only.
- `rsearch.jl` (driver), `rrefine.jl` (refinement and classification, writes genuine methods), `analyze.py` (per-run
  tables, closest-pair counts), `rrefsum.py` (refinement summaries), `power.py`, `test_rep.jl`, `q.sh`, `launch.sh`.
- Settings (the note's): uniform nodes on [-0.25, 1.25], other a_ij ~ N(0, 0.5^2), full-mode b_i ~ 1/s + N(0, 0.3^2),
  beta ~ N(0, 0.05^2), delta 1e-3, R 100, 2000 LM iterations, real starts only.

Tests (`logs/test_rep.log`) [N]:
- Fast Jacobian against ForwardDiff of the plain residual in five configurations (s = 7, 8; d1, full; pairs (2,3),
  (3,4), (4,7), (4,8)) with 15-18 hinge rows active: differences 1.7e-13 to 9.1e-13 at |J| = 4e3 to 1.4e4; residuals
  agree to 2e-13; the constraint row equals c_i - c_j; starts satisfy |c_i - c_j| <= 2.2e-16.
- The note's 10 stored (8, 7) methods (`../../effective_order/seff7_repeated/methods/`), with my own code: res 2e-65
  to 4e-75 (real and complex), |c_i - c_j| <= 9e-76, and rd, sd equal to the values in the files' headers (e.g.
  C23d1_line2: rd 0.29286, sd 0.13080; header 2.929e-01, 1.308e-01); D(1) defect <= 6e-75; classical order 3 or 4.
  Negative control a_32 + 1e-8: res 7e-8 to 3e-6. Float64 residual of my search function at the rounded methods:
  1e-15 to 3e-14 in modes full and d1.
- `refine_rep` from each real stored method perturbed by 1e-9: back below 1e-60 in 4-8 steps, at distance 5e-11 to
  1e-9 from the stored point. A first version that did not keep the best iterate drifted off again in 2 of 7 cases
  (once to res 1e-7 at distance 4e-3) after reaching 1e-60: near the positive-dimensional (8, 7) solution sets the
  step with mu = ||r||^2 can jump once ||r|| is tiny. All runs below use the corrected version.
- Cross-check of three of my genuine control methods with the note's independent Python checker (`check_rep.py`,
  150 digits, checker B's `eob.py` of seff7_b; tree names converted from parentheses to brackets): residuals, rd,
  sd, D(1) defect and classical order agree with mine (e.g. C45f_cand7: 7.61e-74, rd 1.163, sd 0.05236, D(1) 1.03e-74,
  order 4) [N].

## 2. Runs (workstation, one core per run, 2026-12-12)

(8, 7) controls 35 min each, then refinement of all their candidates, then (7, 7) runs 45 min each.

## 3. Positive controls at (8, 7) [N]

| run | pair, mode | starts | candidates | genuine / slow / spurious | genuine per start (95% CI) | min sd | classical order | note's matching control |
|---|---|---|---|---|---|---|---|---|
| C23d | (2,3), d1 | 1241 | 38 | 32 / 1 / 5 | 2.6% (1.8-3.6%) | 8.5e-4 | 3 (23), 4 (8), 5 (1) | C23d1 41/1153 = 3.6% |
| C23f | (2,3), full | 1218 | 30 | 17 / 1 / 12 | 1.4% (0.8-2.2%) | 7.7e-5 | 3 (10), 4 (7) | C23f 20/1134 = 1.8% |
| C34d | (3,4), d1 | 1243 | 9 | 6 / 1 / 2 | 0.48% (0.18-1.0%) | 2.6e-2 | 3, 4 | none |
| C34f | (3,4), full | 1212 | 10 | 7 / 3 / 0 | 0.58% (0.23-1.2%) | 1.2e-2 | 3, 4 | none |
| C45d | (4,5), d1 | 1212 | 17 | 2 / 1 / 14 | 0.17% (0.02-0.6%) | 0.21 | 4 | none |
| C45f | (4,5), full | 1206 | 15 | 1 / 1 / 13 | 0.08% (0.002-0.46%) | 5.2e-2 | 4 | none |
| C48f | (4,8), full | 1195 | 3 | 2 / 0 / 1 | 0.17% (0.02-0.6%) | 7.6e-2 | 3, 4 | (C38d1, d1: 0.5%) |
| C28f | (2,8), full | 1215 | 7 | 4 / 3 / 0 | 0.33% (0.09-0.84%) | 0.50 | 4 | (C38d1, d1: 0.5%) |

- All 71 genuine methods: res <= 8e-63, |c_i - c_j| <= 3e-67, other gaps >= 1e-3, **sd >= 7.7e-5** (none reducible
  to 7 stages), D(1) defect <= 2.3e-62 (also those found in mode full, as the note found), max|A, b| 1.2 to 100
  (`logs/summary.txt`, `logs/C*.sol.rref`) [N]. One C23d method has classical order 5 (confirmed by `check_rep.py`);
  the note reports orders 3 and 4 only, which is not a contradiction, only a wider range [N].
- The 58 non-genuine candidates were refined a second time with mu = ||r|| (`logs/r1_*ng.sol.rref`): none converged;
  all stall at their starting residual (1e-14 to 1e-10) [N]. So they sit where the Jacobian is nearly singular in the
  direction of the residual; 17 of the 29 at (4,5) have other gap below 1.5e-3 (at or near the barrier). They
  are counted as not genuine, so the rates are lower bounds (the safe direction for power, as in the note).
- The rates differ strongly by pair: (2,3) d1 2.6% against (4,5) full 0.08%, a factor of about 30 (CI ranges do not
  overlap between (2,3) d1 and (4,5) either mode) [N]. The note's own controls already show part of this (C23d1 3.6%
  against C38d1 0.5% and C67d1 0.6%).
- In mode full, pairs with the last stage do have working controls (C48f, C28f), unlike (7,8) in the note's C78f
  (no candidate in 1,097 starts); I did not rerun (7,8).

## 4. (7, 7) searches [N]

| run | pair, mode | starts | candidates | best res (con, other gap, closest other pair, max|A,b|) | note's same run: best res (gap, max|A,b|) [Q: `logs/progress_final.txt` there] |
|---|---|---|---|---|---|
| S23d | (2,3), d1 | 2,576 | 0 | 2.44e-4 (1.1e-3, 5.8e-2, (5,6), 100) | S23d 4.21e-4 (7.6e-3, 100) |
| S23f | (2,3), full | 2,053 | 0 | 1.62e-4 (5.2e-4, 3.7e-2, (1,3), 100) | S23f 2.28e-4 (9.7e-2, 100) |
| S34d | (3,4), d1 | 2,593 | 0 | 1.66e-7 (8e-12, 1.10e-3, (1,2), 100) | S34d 1.66e-7 (1.10e-3, 100) |
| S34f | (3,4), full | 2,064 | 0 | 9.26e-8 (4e-12, 1.18e-3, (1,2), 100) | S34f 9.26e-8 (1.18e-3, 100) |
| S45d | (4,5), d1 | 2,624 | 0 | 1.92e-6 (1.5e-10, 1.19e-3, (1,2), 96) | S45d 2.11e-6 (1.0e-3, 85) |
| S45f | (4,5), full | 2,069 | 0 | 2.68e-7 (3e-12, 1.0e-3, (1,2), 98) | S45f 2.68e-7 (1.0e-3, 97) |
| S47f | (4,7), full | 2,057 | 0 | 3.08e-6 (2.4e-10, 1.0e-3, (1,2), 46) | S47f 3.08e-6 (1.0e-3, 46) |
| S27f | (2,7), full | 2,064 | 0 | 1.89e-5 (5e-9, 1.15e-3, (1,2) or (1,7), 100) | S27f 1.89e-5 (1.15e-3, 100) |
| total | | **18,100** | **0** | | |

- No candidate, so nothing to refine and no (7, 7) method stored [N].
- At five runs (S34d, S34f, S45f, S47f, S27f) the best residual, gap and max|A, b| agree with the note's to three
  digits: both codes reach the same local minima on the gap barrier, many times each (e.g. S47f: 3.08e-6 at many
  starts) [N]. This is an independent confirmation of the note's per-run minima (different code, constraint as a
  row, different seeds).
- **Drift of near-misses** (end points with res < 1e-5; `logs/summary.txt`): closest other pair (1,2) in 211 of 238
  (S34d), 183 of 229 (S34f), 167 of 201 (S45d), 160 of 203 (S45f), 23 of 28 (S47f); next (6,7) (20, 37, 7, 18, 0);
  pairs sharing a stage with the prescribed pair (a triple node) 2, 9, 23, 19, 5 [N]. The best points coalesce in
  characteristic ways: S34d best c = (0, -0.001, 0.443, 0.443, 0.715, 0.998, 1): **two** barriers at once, c_2 -> c_1
  and c_6 -> c_7 = 1; S45d second best c_3 = c_4 = c_5 = 0.385 (triple node) with c_2 -> c_1; S27f best
  c = (0, 0.001, 0.480, 0.810, 0.815, 0.940, 0.001), i.e. c_2 and c_7 = c_2 both close to c_1 = 0 (triple
  coalescence c_1 ~ c_2 = c_7); S47f best c_2 -> c_1 with c_4 = c_7 = 0.563 [N]. This agrees with the note's
  statement that prescribing one repeated node does not remove the drift toward c_1 = c_2 or c_6 = c_7 [N].
- **(2,3)**: no end point below 1e-5. The best points have c_2 ~ c_3 ~ 0.04-0.07 (near c_1 = 0) with max|A, b| at
  the cap, and in my formulation they **do not satisfy the constraint well** (con 5e-4 to 1e-3): the row lets LM trade
  the constraint against E. Among end points with con < 1e-8 the best residuals are 1.3e-3 (S23d) and 5.0e-4 (S23f),
  both at the gap barrier. The note (constraint exact by substitution) has best 1.2e-4 to 4.2e-4 at (2,3), gap 0.008
  to 0.21. Both say: at (2,3), no (7, 7) end point comes within a factor 1e6 of a candidate [N].
- Power at my control rates (`power.py`; expected = starts x control rate; premise "as easy to find as (8, 7)" [H],
  optimistic as the note says):

| run | control | expected genuine | P(0 | expected) | excluded factor (CP lower end / q95) |
|---|---|---|---|---|
| S23d | C23d 32/1241 | 66 | 1e-29 | 15 |
| S23f | C23f 17/1218 | 29 | 4e-13 | 5.6 |
| S34d | C34d 6/1243 | 12.5 | 4e-6 | 1.5 |
| S34f | C34f 7/1212 | 11.9 | 7e-6 | 1.6 |
| S45d | C45d 2/1212 | 4.3 | 0.013 | 0.2 |
| S45f | C45f 1/1206 | 1.7 | 0.18 | 0.0 |
| S47f | C48f 2/1195 | 3.4 | 0.03 | 0.1 |
| S27f | C28f 4/1215 | 6.8 | 1e-3 | 0.6 |

  So my runs are a strong test at (2,3), a moderate one at (3,4), and a weak one at (4,5) and at pairs with stage 7
  (factor < 1: not even a rate equal to the control's lower confidence limit is excluded) [N, H].

## 5. The three [P] statements of the note's Section 1

1. **(1, 2) impossible** [P, correct]. With s = p = 7, effective order 7 implies b A^6 1 = 1/7!: on tall trees the
   composition reduces to multiplication of power series, which commutes, so alpha = e on tall trees through order p
   (equivalently R(z) = exp(z) + O(z^8)) [Q: FINDINGS 185; Butcher and Sanz-Serna 1996, eq. (21), cited in FINDINGS
   171]. For an explicit 7-stage method b A^6 1 = b_7 a_76 a_65 a_54 a_43 a_32 a_21, so a_21 = c_2 != 0 = c_1.
2. **Under D(1), (6, 7) and (1, 7) impossible** [P, correct]. All factors in item 1 are nonzero. Column 7 of
   b^T (A + C - I) = 0 is b_7 (c_7 - 1) = 0, so c_7 = 1; column 6 is b_7 a_76 + b_6 (c_6 - 1) = 0, and c_6 = 1 gives
   b_7 a_76 = 0, a contradiction; c_1 = 0 != 1 = c_7 excludes (1, 7). The last bullet of Section 1 (under D(1) with
   j = 7, column i reads sum_{k>i} b_k a_ki = 0 and b_i is free; 2 <= i <= 5) also follows directly.
3. **Never reducible** [P, correct]. If (A Phi(u))_i = (A Phi(u))_j for all |u| <= 6, then Phi_i(t) = Phi_j(t) for
   all |t| <= 7. Merging column j into column i (a_ki += a_kj, b_i += b_j) and deleting stage j keeps the method
   explicit (a_kj = 0 for k <= j, and i < j), and by induction on trees the new stage weights equal the old ones for
   all stages k != j and |t| <= 7, so alpha is unchanged through order 7 and the 6-stage method would have effective
   order 7, contradicting b A^6 1 = 1/7! (b A^6 1 = 0 with 6 stages). The order bound |u| <= p - 1 = 6 in the
   definition of sd is exactly what the argument needs. Identical rows i < j would give a_(j, j-1) = a_(i, j-1) = 0,
   contradicting item 1.

## 6. Corrections and suggestions for the note (numbered)

1. **Section 4, pooled power rows** ("all real d1 ... about 590", "all real full except (6,7) ... about 620"): the
   pooled rates (1.5% d1, 1.8% full) are dominated by c_2 = c_3 controls. My per-pair controls at (3,4), (4,5), (4,8),
   (2,8) give 0.08-0.6%, 3 to 30 times lower (Section 3). Applied to the note's own runs, the premise gives about
   8 + 9 expected genuine methods at (3,4) (S34d 1,707 x 0.48%, S34f 1,557 x 0.58%) and about 3 + 2 at (4,5)
   (S45d 2,074 x 0.17%, S45f 1,909 x 0.08%), not dozens. The rows are marked [H], but the text gives no hint of a
   factor this large. Suggest: replace the pooled rows by the per-pair rates where controls exist (this check's
   Section 3), and say that control rates vary by a factor of about 30 between pairs, so that for pairs without a
   matched control the power is unknown, and at (4,5) (and at pairs with stage 7 in mode full) it is low even after
   adding this check's starts.
2. Section 4, Observations, first bullet: "the best end points lie away from the barrier (gap 0.02-0.23) with
   max|A,b| at the cap R = 100". In the note's own table (`logs/progress_final.txt`) S23d has gap 7.6e-3, and the
   per-pair bests Y23f (1.24e-4) and Y13f (3.35e-5) have max|A, b| = 0.64 and 0.37, not 100 [X: read off the table].
   Suggest "gap 0.008-0.23; max|A, b| at the cap in the real runs, but 0.4-0.6 at the best complex full end points".
   Also "the best complex end points ... coincide with the best real ones" holds for the d1 runs (S13d/Y13d 1.579e-4)
   but not for full (Y13f 3.35e-5 against S13f 2.55e-4).
3. Section 3, C78f / Section 6 "Pairs (s-1, s): no working control": correct as stated for (s - 1, s); worth adding that
   other pairs with the last stage do have working full-mode controls ((4,8): 0.17%, (2,8): 0.33%), though weak.
4. Not a correction: my first refinement version drifted off again after reaching 1e-60 (Section 1); the note's
   `refrep.jl` stops at the first value below 1e-60 (line 81 there), so its classification is not affected.

Recounts [X, from the note's `logs/progress_final.txt` and `logs/check_controls.txt`]: per-pair start counts and
best residuals of the Section 4 table, the column totals (38,356 + 36,837 + 15,321 + 11,184 = 101,698), the 1,522 end
points with res < 1e-6, the 128 genuine controls and min sd 1.2e-4, the run count 76 = (20 + 18) x 2, and the
expected counts of the "expected counts" table (62, 27, 81, 48, 30, 47, 590, 620) all check. I did not recount the
closest-pair distribution (1,128 / 247 / 62 / 42), which needs the raw logs on the workstation.

## 7. Reproduce

Workstation folder `rk_checks/seff7_repeated_b` (code copied from here; `runs/` has all logs, `.sol` files, refinement
outputs and the genuine methods). Julia 1.10, environment `jlenv_ns`.
- Search: `q.sh CORE "search NAME s mode i j 1e-3 100 SEED SECONDS"` (rsearch.jl); refinement:
  `q.sh CORE "refine s i j NAME.sol"` (rrefine.jl; `REFMU=r1` for mu = ||r||); tests:
  `q.sh CORE "test METHODFILES"`; `launch.sh TAG CORE ITEM...` starts a queue detached.
- Seeds: controls 101-108, (7, 7) runs 201-208, in the order of the tables above (C23d, C23f, C34d, C34f, C45d, C45f,
  C48f, C28f; S23d, S23f, S34d, S34f, S45d, S45f, S47f, S27f).
- Tables: `python3 analyze.py logs/search/*.log.gz`, `python3 rrefsum.py logs/C*.sol.rref`, `python3 power.py`.

## 8. Files

- Code: `rep.jl`, `rsearch.jl`, `rrefine.jl`, `test_rep.jl`, `analyze.py`, `rrefsum.py`, `power.py`, `q.sh`,
  `launch.sh`; `effb.jl`, `nlsolve_lm.jl` copied unchanged from `../seff7_search_b/`.
- `logs/search/*.log.gz` (one line per start: start, res, con, gapo, closest other pair, max|A,b|, LM steps, seconds,
  final half squared residual | nodes), `logs/C*.sol.rref` (refinements), `logs/r1_*ng.sol.rref` (second
  refinement of the non-genuine control candidates), `logs/test_rep.log`, `logs/summary.txt`.
- `methods/s8_p7_eff_rep_<run>_cand<N>.txt`: one genuine (8, 7) control method with a prescribed repeated node per control run (8 of the 71; all 71 are in the workstation folder `rk_checks/seff7_repeated_b/runs/` as `<run>.sol.<N>.txt`)
  (256-bit, layout a i j / b i / beta TREE, tree names in parentheses). Controls, not records.
