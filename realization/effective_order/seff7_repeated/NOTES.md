# Effective order 7 with 7 explicit stages and a prescribed repeated node (2026-12-12)

Research agent for the realization supervisor, 2026-12-12. Workstation folder `rk_seff7_rep`.
Status: all runs finished (04:01-08:49, 2026-12-12). No 7-stage method of effective order 7 with a repeated node was
found, within: one prescribed pair c_i = c_j, all other node gaps >= 1e-3, max|A,b| <= 100 (2000 LM iterations per
start, uniform starts). Checked twice (../../checks/seff7_repeated_a, ../../checks/seff7_repeated_b); corrections
applied 2026-12-12.

Labels: [P] proved; [X] exact computation; [N] numerical; [H] heuristic or judgment; [Q] quoted (location given).

## Notation

As in `../seff7_search/NOTES.md`: (s, p) = s explicit stages, effective order p; alpha(t) = b^T Phi(t); e(t) =
1/gamma(t); beta = conjugating character with beta(.) = 0; E(t) = (alpha*beta)(t) - (beta*e)(t);
res = max over the 85 trees with |t| <= 7 of gamma(t)|E(t)|. c = A1, c_1 = 0. "rep (i, j)" = the constraint c_i = c_j
imposed by substitution. "gap" = the smallest |c_k - c_l| over all pairs other than (i, j). Mode d1 = D(1)
parametrization (c_s = 1, b from b^T (A + C - I) = 0, sum b = 1); mode full = all a_kl and b free.
rd = max_k |a_ik - a_jk| (row difference); sd = max over trees u with |u| <= p - 1 of |(A Phi)_i(u) - (A Phi)_j(u)|
(difference of the B-series of stages i and j). "Candidate" = Float64 end point with res < 1e-10. "Genuine" = refined
by `refrep.jl` (256 bits, c_i = c_j kept exactly) to res < 1e-60 with a quadratic step (check A's criterion of
`../../checks/seff7_search_a/CHECK.md`: some step with r_(k-1) < 1e-10 and log10 r_k <= 1.5 log10 r_(k-1)).

## 1. Facts that limit the pairs (i, j) at (7, 7)

- **(i, j) = (1, 2) is impossible [P].** Effective order 7 with 7 stages forces a_21 = c_2 != 0
  [Q: FINDINGS 185; `../lower7/NOTES.md` 1.1: the z^7 coefficient of R(z) is b_7 a_76 ... a_32 c_2 = 1/5040].
- **Under D(1), (6, 7) and (1, 7) are impossible [P].** b_7 != 0 forces c_7 = 1 under D(1) [Q: same place]. Column 6
  of b^T (A + C - I) = 0 reads b_7 a_76 = b_6 (1 - c_6); with c_6 = c_7 = 1 this gives b_7 a_76 = 0, but both factors
  are nonzero [Q: same place]. (1, 7) would need c_7 = 0. So the near-misses of the earlier search at (c_6, c_7) in
  mode d1 cannot approach a D(1) method with c_6 = c_7; (6, 7) was searched in mode full only.
- **A (7, 7) solution with c_i = c_j is never reducible [P].** If the stage B-series of stages i < j agreed through
  order 6 (sd = 0), replacing column j by column i (a_ki += a_kj, b_i += b_j, then deleting stage j) gives a 6-stage
  explicit method with the same alpha on all trees with |t| <= 7, hence effective order 7; but an explicit method with
  6 stages has b A^6 1 = 0, and b A^6 1 = 1/7! is necessary for effective order 7 [Q: FINDINGS 171, Butcher and
  Sanz-Serna 1996, eq. (21)]. Identical rows are also excluded directly, since they would need a_(j, j-1) = 0.
  For (8, 7) controls, in contrast, sd = 0 would yield a (7, 7) method, so sd is reported for every control.
- Under D(1) with j = 7 (so c_i = 1, 2 <= i <= 5), column i of D(1) reads sum_{k>i} b_k a_ki = 0 and b_i is free; the
  code solves this for a_7i (Section 2).

## 2. Code (this folder; copies on the workstation in `rk_seff7_rep`)

- `eo7r.jl`: `../seff7_search/eo7.jl` with the option `rep=i,j`. Mode full, or mode d1 with j < s:
  a_j1 = c_i - sum_{k>=2} a_jk. Mode d1 with j = s: a_i1 = 1 - sum_{k>=2} a_ik, w_j (b = w / sum w, w_s = 1) by
  back-substitution for j > i, a_si = -sum_{i<k<s} w_k a_ki, w_i a free unknown, back-substitution for j < i.
  The hinge (gap-barrier) row of the pair (i, j) is set to zero; the rows of all other pairs and the coefficient cap
  are as in eo7.jl. BigFloat path with exact 1/gamma (for refinement). Log fields `rgap`, `rd`, `sd`.
- `test_eo7r.jl` (workstation run, all pairs, modes full/d1, s = 7, 8, random points) [N]: |c_i - c_j| <= 7e-16;
  A strictly lower triangular; D(1) defect <= 5e-14, |sum b - 1| <= 6e-14, |c_s - 1| <= 7e-16 in mode d1;
  `zfromtab(tableau(z)) = z` to 2e-16; residual identical (difference 0) to `eo7.jl` mode full on the same tableau;
  hinge rows identical to eo7.jl except the rep pair, which is 0. At the (8, 7) control `K3.sol.line42.ref` of
  seff7_search (c_2 = c_3): rep=2,3 residual 4e-15 (Float64), 8e-76 (BigFloat) in modes full and d1; changing a_32 by
  1e-8 gives 2e-7 (negative control).
- `refrep.jl`: 256-bit damped Gauss-Newton (mu = ||r||^2, as `refine_b.jl`), 30 steps, mode full with c_i = c_j kept
  exactly (no D(1), no hinge), real or complex; writes `.rref` files (a/b/beta layout; complex: two numbers per entry).
- `check_rep.py`: independent 150-digit check in Python with checker B's `eob.py` (trees, gamma, composition):
  residual with the stored beta, |c_i - c_j|, other gaps, rd, sd, D(1) defect, classical order. Test: on K3.sol.line42
  1.0e-75, classical order 3; with a_32 changed by 1e-10, 3.5e-9 (negative control).
- `q.sh`, `launch.sh` (queues, 8 GB cap, `nohup setsid systemd-run`), `make_queues.py` (the 12 queue files in
  `queues/`), `progress.py` (per-run table), copies of `eo7.jl`, `eob.py`, `eobj.jl`, `refine_b.jl`, `ceref.jl`,
  `classify.py`, `summarize.py`, `export_tabs.py`, `verify.py`, checker B's `check_method.py` (as `check_method_b.py`).
  `tabs/` regenerated with `export_tabs.py` (identical bytes to the workstation copy of seff7_search).

Settings of all runs (those of seff7_search K12/K17/A1/X3): uniform nodes, isc 0.5, delta 1e-3 on the other pairs,
R 100, 2000 LM iterations (NonlinearSolve `LevenbergMarquardt()`), complex: isci 0.3. Controls 30 min per run;
(7, 7): 35 min (real) or 40 min (complex) per pair and mode.

## 3. Positive controls: (8, 7) with a prescribed repeated node [N]

| run | pair, mode | starts | candidates | refined | genuine | genuine per start (lower bound) | min sd | classical order |
|---|---|---|---|---|---|---|---|---|
| C23d1 | (2,3), d1, real | 1153 | 60 | 60 | 41 | 3.6% | 3.7e-3 | 3 (33), 4 (8) |
| C23f | (2,3), full, real | 1134 | 37 | 37 | 20 | 1.8% | 4.4e-3 | 3 (16), 4 (4) |
| C13d1 | (1,3) (c_3 = 0), d1, real | 1135 | 33 | 33 | 16 | 1.4% | 2.5e-4 | 3 (1), 4 (15) |
| C38d1 | (3,8) (c_3 = 1), d1, real | 1118 | 8 | 8 | 6 | 0.5% | 0.14 | 3 (3), 4 (3) |
| C67d1 | (6,7), d1, real | 1145 | 24 | 24 | 7 | 0.6% | 1.2e-4 | 4 (7) |
| C78f | (7,8), full, real | 1097 | 0 | - | 0 | 0 | - | - |
| X23d1 | (2,3), d1, complex | 529 | 388 | 30 | 22 | >= 4.2% (about 54% if the 30 are representative) | 2.8e-3 | 3, 4 |
| X23f | (2,3), full, complex | 359 | 123 | 30 | 16 | >= 4.5% (about 18%) | 1.5e-3 (A-C3) | 3, 4 |

- All 128 genuine points were checked with `check_rep.py` (150 digits, independent code): residuals 1e-61 to 1e-76,
  |c_i - c_j| <= 6.5e-76 (A-C3), other gaps >= 1e-3, rd >= 2.7e-3, **sd >= 1.2e-4 for every one**: all are genuine repeated-node
  methods, none reducible to a (7, 7) method [N]. All satisfy D(1) to <= 6e-60, also those found in mode full (C23f,
  X23f) [N]. A sample of 10 (one or two per run) is stored in `methods/s8_p7_eff_rep_<run>_line<N>.txt` (complex
  files: two numbers, re im, per entry); all 128 stay on the workstation (`rk_seff7_rep/runs/*.rref`). Check output
  for all 128: `logs/check_controls.txt`; refinement histories: `logs/*.rrefout`.
- C78f (c_7 = c_8, full mode) found nothing in 1097 starts (best 5.8e-10 at the gap barrier). This is the (8, 7)
  analog of (6, 7): under D(1) it is impossible by the argument of Section 1 when b_8 a_87 != 0, and every (8, 7)
  method found in this project in mode full satisfies D(1) [N]. So pair (s-1, s) has no working control [H]. Other
  pairs with the last stage do have working, weak, full-mode controls (B-3): check B found (4,8) in 0.17% and (2,8)
  in 0.33% of starts [Q: `../../checks/seff7_repeated_b/CHECK.md`, Section 3].
- Control rates vary strongly by pair (B-1): check B's (8, 7) controls give (2,3) 2.6% (d1) and 1.4% (full), close to
  the rates above, but (3,4) 0.48% (d1) and 0.58% (full), (4,5) 0.17% (d1) and 0.08% (full), a factor of about 30
  between (2,3) d1 and (4,5) full [Q: same place].
- Non-genuine candidates: mostly cycling refinements near 1e-11 to 1e-20 (as in seff7_search; counted as not
  confirmed, so the rates are lower bounds).

## 4. (7, 7) searches: final [N]

76 runs: the 20 pairs other than (1, 2) in mode full and the 18 pairs allowed under D(1) in mode d1 (Section 1), each
real (35 min) and complex (40 min). Per-run table: `logs/progress_final.txt` (`progress.py`; columns: starts,
candidates, CPU s, best res with its gap and max|A,b|, end points with res < 1e-6).

| | real d1 | real full | complex d1 | complex full | total |
|---|---|---|---|---|---|
| starts | 38,356 | 36,837 | 15,321 | 11,184 | 101,698 |
| candidates (res < 1e-10) | 0 | 0 | 0 | 0 | **0** |

No (7, 7) run produced a candidate, so nothing was refined and nothing is stored as a (7, 7) method.

Best residual per pair (minimum over the four runs of the pair; all four runs pooled for the start count):

| pair | best res | gap at best | starts | | pair | best res | gap at best | starts |
|---|---|---|---|---|---|---|---|---|
| (1,3) | 3.4e-5 | 0.23 | 7,686 | | (3,4) | 5.7e-8 | 1.1e-3 | 4,303 |
| (1,4) | 2.0e-7 | 1.0e-3 | 5,183 | | (3,5) | 1.7e-7 | 1.0e-3 | 5,250 |
| (1,5) | 3.4e-7 | 1.0e-3 | 5,106 | | (3,6) | 5.1e-7 | 1.0e-3 | 5,250 |
| (1,6) | 2.1e-6 | 1.4e-3 | 5,062 | | (3,7) | 8.4e-7 | 1.2e-3 | 5,091 |
| (1,7) | 7.1e-6 | 1.0e-3 | 2,307 | | (4,5) | 5.4e-8 | 1.2e-3 | 5,116 |
| (2,3) | 1.2e-4 | 0.21 | 6,300 | | (4,6) | 2.5e-7 | 1.0e-3 | 5,182 |
| (2,4) | 2.7e-7 | 1.0e-3 | 5,749 | | (4,7) | 1.2e-6 | 1.1e-3 | 5,194 |
| (2,5) | 4.4e-7 | 1.0e-3 | 5,592 | | (5,6) | 3.1e-7 | 1.0e-3 | 4,448 |
| (2,6) | 1.1e-6 | 1.7e-3 | 5,574 | | (5,7) | 6.3e-7 | 1.0e-3 | 5,130 |
| (2,7) | 7.1e-6 | 1.0e-3 | 5,982 | | (6,7) | 2.0e-6 | 1.0e-3 | 2,193 |

Observations [N]:
- At (2,3) and (1,3), the pairs where the (8, 7) controls find genuine methods in 1.4-3.6% of real starts, the best
  (7, 7) residuals are 3e-5 to 4e-4, and the best end points lie away from the barrier (gap 7.6e-3 to 0.23). In modes
  d1 and real full, max|A,b| is at the cap R = 100 there; the best of all, in complex full mode (Y13f 3.35e-5, Y23f
  1.24e-4), are complex points with max|A,b| 0.37 and 0.64 and imaginary parts 0.35 and 0.51 (A-C1, B-2). In the
  complex d1 runs, Y13d's best is real to 5e-8 and coincides with S13d's (both 1.579e-4, same gap and max|A,b|);
  Y23d's best (1.94e-4, gap 0.11) is real to 4e-7 but differs from S23d's (4.21e-4, gap 7.6e-3). Y13d and Y23d stall
  early (about 1.1-1.2 s per start, against 1.7-6.3 s for the other complex runs) (A-C2, B-2).
- At every other pair, the best end points sit at the gap barrier (1e-3) of another pair, as in seff7_search. Among
  the 1,522 end points with res < 1e-6, the closest other pair is (c_1, c_2) in 1,128 and (c_6, c_7) in 247, then (2,4) 62,
  (1,4) 42. So prescribing one repeated node does not remove the drift toward c_1 = c_2 (impossible, Section 1) or
  c_6 = c_7 (impossible under D(1)).
- The best residuals over all runs are 5.4e-8 (Y45f) and 5.7e-8 (Y34f), both at the barrier. Among the 29,858 end
  points with gap > 1.05e-3 and max|A,b| < 95, the best is 9.5e-8 (Y34f, gap 1.2e-3, closest pair (1,2)); with gap
  >= 3e-3 the best is 2.7e-7 (Y34f, gap 4.7e-3).

**Expected counts at the control rates [H]** (premise: a (7, 7) solution set with c_i = c_j would be as easy to hit as
the (8, 7) one with the same constraint; the (8, 7) solution sets are positive-dimensional, while (7, 7) solutions
would most likely be isolated, so the premise is optimistic; see check A of seff7_search, correction 5). Zero
successes in N starts bound the per-start rate by about 3/N (95%).

| (7, 7) run | starts | matched control (rate) | expected genuine | found |
|---|---|---|---|---|
| S23d | 1,756 | C23d1 (41/1153 = 3.6%) | 62 | 0 |
| S23f | 1,509 | C23f (20/1134 = 1.8%) | 27 | 0 |
| Y23d | 1,956 | X23d1 (>= 22/529 = 4.2%) | >= 81 | 0 |
| Y23f | 1,079 | X23f (>= 16/359 = 4.5%) | >= 48 | 0 |
| S13d | 2,158 | C13d1 (16/1135 = 1.4%) | 30 | 0 |
| S27d, S37d, S47d, S57d (c_i = c_7 = 1 under D(1)) | 8,846 | C38d1 (6/1118 = 0.54%) | 47 | 0 |
| S34d | 1,707 | check B's C34d (0.48%) | about 8 | 0 |
| S34f | 1,557 | check B's C34f (0.58%) | about 9 | 0 |
| S45d | 2,074 | check B's C45d (0.17%) | about 3 | 0 |
| S45f | 1,909 | check B's C45f (0.08%) | about 2 | 0 |

(B-1) Control rates vary by a factor of about 30 between pairs (Section 3), so these expected counts are given only
where a control at the same pair exists (for the c_i = c_7 runs, the analog C38d1). The power is strong at (2,3)
and (1,3), moderate at (3,4), and low at (4,5); for the other pairs it is unknown, and for pairs with stage 7 in mode
full it is low at check B's (4,8) and (2,8) rates (0.17%, 0.33%). The pair (6,7) (mode full only) has no working
control: the analog C78f found nothing in 1,097 starts.

**Independent confirmation** [Q: `../../checks/seff7_repeated_b/CHECK.md`, Section 4]: check B's own driver (the
constraint as an extra residual row, own trees and composition) found no candidate in 18,100 real (7, 7) starts at
(2,3), (3,4), (4,5) (modes d1 and full), (4,7) and (2,7) (mode full), and reached the same best residual, gap and
max|A,b| as this note to three digits in five runs (S34d, S34f, S45f, S47f, S27f).

## 5. Reproduction

On the workstation, in a folder with the files of this folder and `tabs/`: `python3 make_queues.py` writes
`queues/main_c*.q`; `bash launch.sh CORE queues/main_cCORE.q` runs one queue (eo7r.jl runs, then `REF` lines that refine
the control candidates with refrep.jl); `python3 progress.py runs/` gives the table. Independent check of a refined
method: `python3 check_rep.py FILE 7 i j`. Tests: `julia --project=<env> test_eo7r.jl tabs/ K3.sol.line42.ref`
(the control file is in `../seff7_search` runs on the workstation, `K3.sol.line42.ref`).

## 6. Open

- Pairs (s-1, s): no working (8, 7) control, so the (6,7) runs have no measured power. Other pairs with the last
  stage have weak full-mode controls ((4,8) 0.17%, (2,8) 0.33%, check B), so the (i,7) full runs have low power (B-3).
- Pairs other than (2,3), (1,3), (3,4), (4,5) and the c_i = c_7 d1 runs have no matched control (B-1).
- Not searched: triple nodes, two repeated pairs, coefficient caps above 100, structured starts.
- Whether the (7, 7) system has any solution (with or without repeated nodes) stays open; this is a search with
  measured power, not a proof.
