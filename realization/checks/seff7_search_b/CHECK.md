# Check B of `effective_order/seff7_search/NOTES.md`: independent smaller-scale reproduction (2026-12-12)

Checker B for the realization supervisor. Object: the note's search for a 7-stage explicit Runge-Kutta method of
effective order 7 (no method found in about 131,300 real and 24,700 complex starts; (8, 7) controls succeed at
0.6-7% of starts). This check uses its own code throughout (nothing imported from `../../effective_order/` or
`../seff7_b/`), a reproduction on a smaller scale, and no contact with checker A.

Labels: [P] proved; [X] exact computation; [N] numerical; [H] heuristic or judgment; [Q] quoted (location given).

## Notation

As in the note: alpha(t) = b^T Phi(t) (elementary weights), e(t) = 1/gamma(t), beta a character with beta(.) = 0,
and E(t) = (alpha.beta)(t) - (beta.e)(t), where (a.b) means "a first, then b":
(a.b)(t) = sum over root subtrees S of t (S empty allowed) of b(S) times the product of a over the trees of the
forest t \ S. Effective order 7 means E(t) = 0 for all 85 trees with |t| <= 7. beta(t) cancels in E(t) for |t| equal
to the order of t, so beta is needed on the 36 trees of order 2..6. "(s, p)" = s stages, effective order p.
c = A1 (c_1 = 0); gap = min_{i<j} |c_i - c_j|; "pair (ci, cj)" = the closest pair; max|A,b| = max(|a_ij|, |b_i|).
res = max_t gamma(t)|E(t)| at the end point of a start (Float64). candidate: res < 1e-10. genuine: the 256-bit
refinement (full system: A, b, beta, c_2 free; damped Gauss-Newton with mu = ||r||^2) gets below 1e-60 at most 5
steps after first getting below 1e-15 (`classify_b.py`); slow: below 1e-15 but not genuine; spurious: never below 1e-15.
Settings: d1 = D(1) reduction (c_s = 1, b from b^T(A + C - I) = 0 and sum b = 1; 20 tableau unknowns at s = 7);
full = all a_ij, b_i free; delta = node-gap hinge rows max(0, delta/|c_i - c_j| - 1) for all pairs (c_1 = 0
included), R = size hinge rows max(0, |x|/R - 1) on all a_ij, b_i (both zero on the feasible region, so a zero of the
augmented system is an exact zero of the original one, as in the note); unif = start nodes uniform on [-0.25, 1.25],
other a_ij ~ N(0, 0.5^2); normal = all a_ij ~ N(0, 0.5^2); beta ~ N(0, 0.05^2); complex imaginary parts ~ N(0, 0.3^2).

## 1. Own code and its tests

- `effb.jl`: trees by parent arrays and canonical strings; composition by enumerating root subtrees (subsets closed
  under the parent map); E(t); parametrizations full / d1 / complex; hinge rows; residual and Jacobian: the
  tableau part theta -> (alpha, hinge rows) by ForwardDiff, the E part differentiated by hand (chain rule), about
  3.5 times faster than ForwardDiff of the whole residual; own LM (not used for the runs, see below); start
  generator; BigFloat refinement.
- `nlsolve_lm.jl`: NonlinearSolve.jl `LevenbergMarquardt()` (project default solver) fed with the own residual and
  Jacobian, 2000 iterations, abstol = reltol = 1e-15. `search.jl` (driver), `refine.jl` (256-bit refinement),
  `classify_b.py`, `bins.py` (gap-bin tables), `q.sh`, `refq.sh`, `launch.sh` (workstation queues), `jtest.jl`,
  `soltest.jl`, `test_effb.jl` (tests).
- Tests (`logs/test_effb.log`, `jtest.jl` output quoted here) [N, X]:
  - tree counts 1, 1, 2, 4, 9, 20, 48 by order; gamma(tall_7) = 5040, gamma(bush_7) = 7 [X];
  - composition against concatenated random RK tableaux: |alpha_1.alpha_2 - alpha(concatenation)| = 1e-12 to 3e-11
    (values up to about 1e5), while the other order gives 6e3 to 4e4, so the "first, then" convention is right [N];
    e.e = 2^|t| e to 1e-100 [N]; classical RK4: alpha = e through order 4 (1e-16), not at order 5 [N];
  - fast Jacobian against ForwardDiff of the whole residual in five configurations (real/complex, d1/full, c_2
    fixed, hinge rows active): differences 2e-13 to 1e-12 at |J| about 5e3 [N].
- Solver choice (`logs/solver_comparison.txt`, `soltest.jl`, same 300 (8, 7) d1 starts, delta 1e-3, R 100, unif):
  own LM with Marquardt scaling 1 candidate, own LM with identity damping 1, NonlinearSolve `LevenbergMarquardt()`
  22 candidates, at about the same time per start (1.3-1.8 s) [N]. All runs below therefore use NonlinearSolve's LM
  with the own residual and Jacobian. A first batch of runs with the own LM (stopped after about 10 minutes, 0 candidates
  in about 150 (8, 7) starts) was discarded.

## 2. Order check of the note's (8, 7) methods with own code [N]

`test_effb.jl` evaluates E with the stored beta and, independently, solves for beta with A, b fixed (damped
Gauss-Newton in 512-bit arithmetic from beta = 0, 39 steps):

| method (note's file) | res, stored beta | res, own beta from 0 | classical order | gap | D(1) defect | max abs(A,b) |
|---|---|---|---|---|---|---|
| `effective_order/methods/s8_p7_eff_p7s8A_1` | 2.1e-142 | 2.5e-143 | 4 | 5.0e-3 | 1.2e-141 | 5.8 |
| `K12.sol.line30.ref` | 2.0e-76 | 1.2e-76 | 4 | 1.0e-3 | 3.1e-73 | 40.2 |
| `K3.sol.line26.ref` | 3.1e-76 | 1.1e-76 | 4 | 7.0e-2 | 2.0e-76 | 147.2 |
| `K14.sol.line12.ref` | 8.1e-65 | 7.4e-65 | 4 | 1.6e-2 | 1.6e-67 | 8.2 |
| `K13.sol.line10.ref` | 2.4e-70 | 4.8e-71 | 4 | 2.1e-2 | 5.9e-72 | 16.1 |
| `K13.sol.line12.ref` | 3.7e-73 | 3.7e-73 | 3 | 1.1e-2 | 2.7e-74 | 2.3 |
| `K14.sol.line10.ref` | 2.2e-76 | 3.9e-77 | 4 | 2.6e-2 | 4.4e-77 | 14.4 |
| negative control `s6_p6_eff_p6test_2` (an effective-order-6 method) at p = 7 | 3.81 | 2.19 | 3 | | | |

The six `K*.ref` files were drawn at random from the 183 refined control files in the note's workstation folder
(`logs/picked_note_methods.txt`). All six are (8, 7) methods of effective order 7 to the precision of the stored
digits, satisfy D(1), and have classical order 3 or 4, as the note states (Section 4) [N]. The negative control
gives 3.81, the same value as the note's `verify.py` [N].

## 3. Positive controls at (8, 7) with own code [N]

30-40 minutes per run, one core each; all candidates of the real runs refined.

| run | setting | starts | candidates | genuine / slow / spurious | genuine per start | genuine per CPU h | note, same setting |
|---|---|---|---|---|---|---|---|
| K87d1 | real, d1, delta 1e-3, R 100, unif | 1080 | 36 | 19 / 4 / 13 | 1.8% | 38 | K6 2.4%, K12 1.8% |
| K87full | real, full, delta 1e-3, R 100, unif, b_i ~ 1/8 + N(0, 0.3^2) | 1054 | 26 | 11 / 4 / 11 | 1.0% | 22 | K7 0.7%, K15 1.1% |
| K87fulln | real, full, delta 1e-3, R 100, normal | 577 | 9 | 6 / 1 / 2 | 1.0% | 24 | K2 1.2% |
| K87cd1 | complex, d1, delta 1e-3, R 100, normal | 542 | 152 | 13 / 4 / 19 of 36 refined | 2.4% found; about 6.8% estimated | about 19-55 | K10 7.4% |
| K87cfull | complex, full, delta 1e-3, R 100, normal | 304 | 3 | 1 / 0 / 2 | 0.3% | 2 | K11 (no barrier) 0.6% |

K87cd1: the candidates were refined in two strata (time limit): of the 59 candidates with gap >= 1.5e-3 at the end
point, 21 were refined and 13 are genuine; of the 93 at the barrier (gap < 1.5e-3), 15 were refined and none is
genuine. Extrapolating within strata gives about 59 x 13/21 = 37 genuine, i.e. about 6.8% of starts; the 13 found
give the lower bound 2.4% [N]. The genuine complex methods are non-real (max |Im A, b| between 1.0 and 15) [N].
Genuine (8, 7) candidates occur in every gap bin from the barrier up to 0.1 (`bins.py logs/K87*.log`), as in the
note's `summary/gapbins.txt` [N]. The genuine refinements get from at most 1e-10 to below 1e-60 in 3-6 Gauss-Newton steps (histories in
`logs/*.sol.ref`).

So my rates agree with the note's within the sampling error in every real setting (1.0-1.8% against 0.7-2.4%) and in
the complex d1 setting (about 7% against 7.4%) [N].

## 4. Main test: (7, 7) [N]

| run | setting | starts | candidates | best res (gap, pair, max abs(A,b)) |
|---|---|---|---|---|
| R77d1 | real, d1, delta 1e-3, R 100, unif | 9,038 | 0 | 1.4e-7 (1.0e-3, c6c7, 52) |
| R77full | real, full, delta 1e-3, R 100, unif, b as K87full | 5,906 | 0 | 6.5e-8 (1.0e-3, c1c2, 100) |
| R77d1g2 | real, d1, delta 1e-2, R 100, unif | 2,217 | 0 | 2.0e-6 (1.0e-2, c1c2, 45) |
| R77d1g4 | real, d1, delta 1e-4, R 100, unif | 2,917 | 0 | 1.25e-7 (8.6e-4, c1c2, 100) |
| R77d1g4R3 | real, d1, delta 1e-4, R 1000, unif | 2,225 | 0 | 3.9e-8 (1.0e-4, c6c7, 980) |
| C77d1 | complex, d1, delta 1e-3, R 100, normal | 2,309 | 0 | 5.5e-8 (1.0e-3, c6c7, 39) |
| C77full | complex, full, delta 1e-3, R 100, normal | 1,073 | 0 | 4.8e-8 (1.0e-3, c6c7, 85) |

Total: 22,303 real and 3,382 complex (7, 7) starts, no candidate, so nothing to refine.

Power: at the control rates of Section 3, the same number of (8, 7) starts would have given about 160 genuine
methods in the R77d1 setting (9,038 x 1.8%), 60 in R77full (5,906 x 1.0%), 160 in C77d1 (2,309 x 6.8%; at least 55
at the lower bound 2.4%) and about 3 in C77full (1,073 x 0.3%; this run has little power). [H] Read as in the note: a (7, 7) solution set whose
basin is like that of the (8, 7) solutions would have been found; one with a basin smaller by a factor of 100 or more
(compared with the d1 and complex d1 runs here) need not have been. This is not a proof of nonexistence.

**Near-misses by node gap** (best res per bin; my R77d1 against the note's pooled A1-A4, D1, M1, same setting d1,
delta 1e-3, R 100; and my R77full against the note's C1, M2):

| smallest node gap | R77d1: end points / best res | note d1: end points / best res | R77full: end points / best res | note full: best res |
|---|---|---|---|---|
| [1e-3, 1.5e-3) (barrier) | 3813 / 1.4e-7 | 36873 / 9.2e-8 | 3251 / 6.5e-8 | 3.2e-8 |
| [1.5e-3, 3e-3) | 860 / 8.6e-7 | 7242 / 4.6e-7 | 563 / 1.4e-7 | 1.4e-7 |
| [3e-3, 1e-2) | 1197 / 8.3e-7 | 10068 / 5.8e-7 | 795 / 1.1e-6 | 3.4e-7 |
| [1e-2, 3e-2) | 1001 / 7.5e-6 | 7998 / 4.9e-6 | 530 / 6.5e-6 | 4.1e-6 |
| [3e-2, 1e-1) | 519 / 6.4e-5 | 4407 / 1.4e-5 | 192 / 2.3e-5 | 1.4e-5 |
| >= 0.1 | 14 / 9.4e-4 | 107 / 1.6e-4 | 7 / 7.8e-4 | 5.6e-4 |

(note's values from `effective_order/seff7_search/summary/gapbins.txt` [Q]). Same pattern, with my best values
1-6 times higher, as expected from about 8 times fewer end points. Complex (C77d1): 5.5e-8 at the barrier, 2.2e-7
at [1.5e-3, 3e-3), 5.8e-7 at [3e-3, 1e-2), 4.4e-6 at [1e-2, 3e-2), 3.7e-6 at [3e-2, 0.1), 2.9e-5 above 0.1; note's
complex: 4e-8 at the barrier, 5e-7 at 3e-3 to 1e-2, 4e-6 at 1e-2 to 0.1, 1.3e-5 above 0.1 (Section 6) [Q]. The closest pair at near-misses
(res < 1e-5) is (c1, c2) in 76% (R77d1: 878 of 1159), 77% (R77full), 95% (C77d1) and 97% (C77full), then (c6, c7); the note
reports 76% real and about 95% complex [N, Q].

**Are solutions with nearly coincident nodes missed?** The size barrier R is active at the best near-misses, not
only the gap barrier:
- R77full: of the 70 end points with res < 3e-7, 24 have max|A, b| = 100 (at the size barrier, to 4 digits), and the rest 32-100.
- Lowering the gap barrier alone does not help: with delta 1e-4 and R 100 (R77d1g4, 2,917 starts) the best residual
  is 1.25e-7 at gap 8.6e-4 and max|A,b| = 100, and the bin [1e-4, 3e-4) reaches only 4.0e-7.
- Lowering both (delta 1e-4, R 1000; R77d1g4R3, 2,225 starts): best 3.9e-8, and all 87 end points with
  res < 3e-7 have gap 1.0e-4 to 9.0e-4 (65 of them below 1.2e-4) and max|A, b| between 1.2e2 and 1e3 (70 of them
  above 600), closest pair (c1, c2) in 82 of them.
So the residual goes down only when a pair of nodes (mostly c_2 -> c_1 = 0) closes up and the coefficients grow
together [N]. [H] This fits the confluent limits of FINDINGS 200 (solutions of a chart with c_2 = c_1) approached
along a path with growing coefficients, and not a solution at a small positive gap with moderate coefficients: such
a solution would have shown up in R77d1g4 as a candidate in the [1e-4, 1e-3) bins. The power of the delta = 1e-4 runs
was not measured with an (8, 7) control at delta = 1e-4 (not run, for time).

## 5. Verdicts

1. Code and definitions: the effective-order residual used by the note (from checker B of FINDINGS 200) agrees with
   an independently written one: the note's stored and refined (8, 7) methods satisfy my E(t) = 0 to 1e-65..1e-143,
   and my own beta solve from beta = 0 reproduces this [N]. **Agrees.**
2. Positive controls: my (8, 7) success rates in the note's settings (1.8% d1, 1.0% full, about 7% complex d1, 0.3%
   complex full with barrier) agree with the note's (Sections 2, 4, 6) [N]. **Agrees.**
3. Main result: 22,303 real and 3,382 complex (7, 7) starts with own code, with and without D(1), with
   barriers delta = 1e-4, 1e-3, 1e-2: no candidate (res < 1e-10), so no 7-stage method of effective order 7 [N].
   **Agrees** with the note's "no method found".
4. Gap-bin table: the best (7, 7) residual rises with the allowed gap in my runs as in the note's table
   (about 1e-7 at the barrier to about 1e-3 above gap 0.1), and the closest pair is (c1, c2) in most near-misses
   [N]. **Agrees**, with the qualification of correction 3.
5. Nothing found suggests a missed solution with distinct nodes and coefficients below 100 (real and complex) [N, H];
   solutions with gap below 1e-4 or coefficients above 1e3 are outside what either search covers.

## 6. Corrections and suggestions for the note (numbered)

1. Status line (top): it still says the complex (7, 7) search is running at hand-back and "Not checked by a second
   agent"; Section 6 reports it finished. Update the status line.
2. Section 6, complex full (runs X2_6, X2_7, 4,054 starts): its power is not established in the note (K16 refinement
   was unfinished at hand-back). My complex full control with the same barrier gives 1 genuine method in 304 starts
   (0.3%), so X2 corresponds to only about 10-25 expected methods, a much weaker test than the d1 runs. Report the
   K16 result, or state that the complex evidence rests on the d1 runs (X1, X3).
3. Sections 3-4 (near-misses by gap): the best near-misses also sit at the size barrier R = 100 (the note's own
   `gapbins.txt` shows this in its column "best(mAb<=20)": 8.6e-7 instead of 9.2e-8 in the barrier bin). The rise of
   the best residual with the allowed gap is therefore a statement about gap and coefficient size together. My runs
   with delta 1e-4 show that lowering the gap bound alone (R = 100) does not lower the best residual, and lowering both
   (R = 1000) does (3.9e-8 at gap 1e-4, max|A, b| about 1e3). Suggest one sentence saying so; it supports the
   confluent-limit reading of FINDINGS 200.
4. Section 1 (independence): the search residual `eobj.jl`, the refinement and `verify.py` all come from the earlier
   checker B (`checks/seff7_b/`), so the note's search does not have an independent residual of its own. This check
   now provides one (Section 1 here) that agrees; the note could cite it.
5. Minor: Section 4 table gives "best res 9.4e-8" for A1-A4 while the pooled `gapbins.txt` (A1-A4, D1, M1) gives
   9.15e-8 at the barrier; both are consistent (D1 reached 9.2e-8), no change needed. The arithmetic in Sections 5
   (expected 1,000-1,400, 140 and 90 genuine methods), 6 (about 1,200) and 7 (131,285 real, 24,676 complex starts)
   is correct [X].

## 7. Reproduce

Workstation folder `rk_seff7_check_b` (code copied from here; `runs/` has all logs). Julia 1.10 with the project
environment `jlenv_ns`. Searches: `q.sh CORE "NAME s mode cplx delta R kind seed tmax"` (calls `search.jl`; for the
full-mode real runs set `EFFB_BSTART=unit`); refinement: `refq.sh CORE s cplx maxcands FILE.sol`; classification
`python3 classify_b.py runs/*.ref`; tables `python3 bins.py runs/NAME.log`. Tests: `julia jtest.jl`,
`julia test_effb.jl FILES...`. Logs and refinement outputs copied to `logs/` (search logs one line per start:
start, res, gap, closest pair, max|A,b|, LM steps, seconds, final half squared residual).

## 8. Files

- Code: `effb.jl`, `nlsolve_lm.jl`, `search.jl`, `refine.jl`, `classify_b.py`, `bins.py`, `test_effb.jl`, `jtest.jl`,
  `soltest.jl`, `q.sh`, `refq.sh`, `launch.sh`.
- `logs/`: search logs (`R77*.log`, `C77*.log`, `K87*.log`), refinement outputs (`*.sol.ref`), `test_effb.log`,
  `solver_comparison.txt`, `picked_note_methods.txt`.
- `methods/`: 28 refined (8, 7) control methods (22 real, 6 complex) found by this check, the ones `refine.jl`
  classified as genuine under its stricter first criterion (`classify_b.py`'s count is larger); headers give source
  and residual; trees in the beta lines are written as nested parentheses, complex entries as "real imag". They are
  controls, not new results (8 stages for effective order 7 is known, FINDINGS 171).

## 9. Open

- An (8, 7) control at delta = 1e-4 (power of the small-gap runs) and runs with R above 1e3 were not done.
- Not all K87cd1 candidates were refined (36 of 152); the complex d1 rate is an estimate (2.4% lower bound).
- Compute used: four processes, about 3.3-4.0 core-hours each (workstation time 00:57-06:41). One refinement process
  (PID recorded in the workstation `pids.txt`, child of a stopped queue) did not exit on SIGTERM at 04:21 and stayed
  asleep until it was killed at 06:48; it used about 10 CPU minutes in all and wrote nothing
  after its sixth candidate.
