# Check B of `effective_order/seff7/NOTES.md` (S_eff(7): numerical findings), 2026-12-11

Checker B, independent code (`NOTES.md` in this folder: code, tests, how to reproduce). Workstation folder
`rk_chk_seff7_b`, cores 63 and 7, about 2.5 core-hours of searches. Logs copied to `runs/`.

Labels: [P] proved, [X] exact computation, [N] numerical, [H] heuristic, [Q] quoted. A failed search is not a proof.
Notation as in `NOTES.md` here: "(s, p)" = s stages, effective order p; c_2 = a_21; "res" = max over the trees of
the system of gamma(t) |(alpha*beta)(t) - (beta*e)(t)| at the end of a start (joint unknowns A, b, beta; Float64);
"candidate" = res < 1e-10; "genuine" = the BigFloat refinement (`refine_b.jl`, 256 bits) converges quadratically
to below 1e-60; "spurious" = it stalls or cycles near 1e-11. "max|A,b|" = largest |a_ij|, |b_i|.
The residual measure differs from the author's (variable projection in the Newton chart), so residual values can be
compared only in order of magnitude.

## Verdict: **holds with corrections** (the numerical statements are reproduced; three inferences are worded more strongly than the evidence allows, C1-C3, and the note on the bug misses two files, C4)

The summary's own statement, "no proof of S_eff(7) >= 8 and no 7-stage method", holds. Items (1)-(4) are
reproduced with my code, within the precision of a search, with the corrections and caveats below
(C1-C4).

## 0. Independence and controls

- Own formulation [X/N]: trees, admissible cuts (edge subsets of the concrete tree), product, joint unknowns
  (A, b, beta), Julia residual written from scratch; tested by e*e = e^2 exactly, by composition of two RK
  methods, and at the stored methods `s8_p7_eff_p7s8A_{1,9}` and `s6_p6_eff_p6test_{1,5}` with their stored beta
  (150 digits: 2e-142, 4e-129, 5e-96, 1e-143). Solver: NonlinearSolve LM (the project default), 3000 iterations.
  A first calibration with scipy's MINPACK LM in Python (`search.py`) was too weak: 0 candidates in 56 starts at
  (8, 7) (`runs/cal87*.log`), so all results below use the Julia code.
- Family counts [X] (`famcount_b.py`, own L_n): all trees 49 (1,1,1,2,5,11,28), leaves <= 3: 29 (1,1,1,2,4,7,13),
  height <= 3: 30 (1,1,1,2,4,7,14), leaves <= 4: 43 (1,1,1,2,5,10,23), caterpillars 33. All agree with the table of
  `seff7/NOTES.md` Section 1. The leaves <= 3 family has 59 trees, as stated.
- **Positive controls with c_2 fixed** (the decisive ones):

| system | c_2 fixed | starts | candidates | refined |
|---|---|---|---|---|
| (6, 6) | -0.5, 0.1, 0.25, 0.5, 1 | 100 each | 23, 18, 17, 26, 18 | 4 of 4 at c_2 = 0.25 genuine |
| (6, 6), partial chart | 0.25 | 100 | 24 | - |
| (7, 7), caterpillar trees only (linear problems, 33 conditions) | -0.5, 0.1, 0.25, 0.5, 1 | 60 each | 11, 16, 9, 8, 8 | 4 of 4 at c_2 = 0.25 genuine |
| (8, 7) | 0.25 | 150 + 150 (partial chart) | 2 + 3 | 1 genuine (`methods/s8_p7_eff_chkB_c2q_36.txt`), others not decided in 12 steps |
| (8, 7) | 0.5 | 150 | 3 | 1 genuine, 2 not decided |
| (8, 7) | 0.32130 (c_2 of stored `A_9`) | 150 + 150 (pc) | 4 + 1 | 2 of the 4 plain ones genuine, 1 spurious, 1 not decided |
| (8, 7) | 0.59096 (c_2 of stored `A_1`) | 150 + 150 (pc) | 4 + 0 | 4 converge only linearly (singular points?), not decided |

  So the search finds genuine 8-stage methods with c_2 fixed at 0.25 and 0.5 (rate about 1 per 150 starts), and
  7-stage solutions of the caterpillar subsystem at every c_2 tried (13-27%). The new (8, 7) method has c_2 = 1/4,
  nodes 0, 0.25, -0.640, 0.696, 0.832, 0.604, 0.771, 1, max|A,b| = 2.81; refined residual 2e-76, rechecked with
  `check_method.py` in 150-digit arithmetic with my Python code: 9.8e-77 [N].

## 1. Item (1): confluent limit and c_2 fixed

**(7, 7), c_2 fixed, real** (`runs/j77c*.log` plain chart, initscale 0.5; `runs/p77c*.log` partial chart, initscale 1):

| c_2 | starts (plain + pc) | candidates | best res (plain / pc) | author [Q, `seff7/NOTES.md` 3, 3.1] |
|---|---|---|---|---|
| -0.5 | 300 + 150 | 0 | 5.5e-5 (max|A,b| 3.7e3) / 1.1e-4 | not reached |
| 0.001 | 0 + 150 | 0 | - / 1.0e-7 (max|A,b| 2e4) | 1.0e-8 (60 starts) |
| 0.01 | 0 + 150 | 0 | - / 2.6e-6 | 3.0e-6 (25 starts) |
| 0.1 | 300 + 150 | 0 | 5.9e-5 / 7.4e-5 | not reached |
| 0.25 | 300 + 200 | 0 | 1.9e-4 / 1.9e-4 (both max|A,b| = 1.03, the same local minimum) | 5.5e-4 (91 starts) |
| 0.5 | 300 | 0 | 1.2e-4 | not reached |
| 1 | 300 + 150 | 0 | 2.2e-4 / 4.6e-4 | not reached |

[N] Reproduced: with c_2 fixed at -0.5, 0.1, 0.25, 0.5 or 1, no candidate in 2,150 starts, while the same code finds genuine (8, 7)
methods at c_2 = 0.25 and 0.5 and caterpillar (7, 7) solutions at all these c_2. The best residual falls as
c_2 -> 0 (1.0e-7 at 0.001, 2.6e-6 at 0.01, about 1e-4 for |c_2| >= 0.1), as in 3.1 of the notes.

**(7, 7), c_2 free** (`runs/j77free.log`, 300 starts): 0 candidates; the 8 best starts (res 2.8e-9 to 1.1e-8) all
have |c_2| between 1.3e-5 and 1.1e-4 and max|A,b| between 4e2 and 5e3 [N]. This reproduces the near-miss pattern
(c_2 -> 0, coefficients growing). I did not build the full Newton chart, so the statement "52 of 52 solutions in
that chart have c_2 = c_1 = 0" is not reproduced directly; the partial-chart runs at c_2 = 0.01 and 0.001 are
consistent with it.

**Corrections and caveats.**
- **C1 (scope of "this explains the near-misses").** The drift to c_2 -> 0 is not special to s = p = 7. My free
  (8, 7) searches show it too: of 6 candidates from 190 starts, the 3 refined ones have c_2 = -8.3e-4, 4.3e-6,
  2.4e-4 and are spurious (cycle near 1e-11 under refinement), and the median start ends at |c_2| = 9e-4 (initscale 1)
  and 2e-3 (initscale 0.5), against 3e-3 for the free (7, 7) run.
  Also with c_2 fixed at 0.1, the best (7, 7) near-misses have another pair of nodes within 3e-6 of each other
  (max|A,b| 5e3), and at c_2 = -0.5 they escape with max|A,b| up to 3.7e3. So confluent limits attract these
  searches generally, also where genuine methods exist; what distinguishes (7, 7) is that fixing c_2 removes all
  candidates while at (8, 7) it does not. The notes' [H] "the statement to prove is c_2 = 0 on the solution set of
  the Newton chart" stays a hypothesis; other confluences (c_i = c_j, i, j >= 2) are not excluded by these data.
- **C2.** "Consistent with a minimal residual of order c_2^2 near 0" [H]: my best values (1.0e-7 at 0.001,
  2.6e-6 at 0.01) fall by a factor of 26, between c_2 and c_2^2; the author's (1e-8, 3e-6) by 300. Best-of-search
  values are upper bounds on the minimum, so neither pair fixes the exponent. I would drop "of order c_2^2" or keep
  it as a guess.

## 2. Item (2): complex solutions

Complex joint LM (`ceobj.jl`; z = x + iy, LM on real and imaginary parts, bilinear b^T Phi):
- leaves <= 3 at s = 7 (`runs/cx77L3.log`, 80 starts): 14 candidates; 12 near-confluent (|c_2| 4e-5..5e-3, max|z|
  74..2300) and **2 clean**, refined (`ceref.jl`, 256 bits) to 1.2e-76 and 4.8e-76 with quadratic convergence:
  max|Im A,b| = 0.665 and 0.411, nodes distinct (e.g. 0, 0.343-0.128i, 0.304-0.208i, 0.802-0.048i, 0.872-0.183i,
  0.794-0.047i, 1.036-0.206i) [N]. This reproduces "the leaves <= 3 subsystem has complex solutions with distinct
  nodes" (my solutions differ from the author's, so the subsystem has several).
- full (7, 7) (`runs/cx77all.log`, 150 starts): no candidate; best 1.6e-9 at |c_2| = 2.9e-5, max|A,b| 1.4e3;
  the 10% quantile of the residual is 6.5e-9, all near-confluent: the same escape as in the real case [N].
  Reproduces the author's observation (396 starts, best 3e-9).
- **C3 (weak control).** For the full (8, 7) system, where real (hence complex) solutions exist, the same complex
  search gives 3 candidates in 80 starts (`runs/cx87all.log`, `runs/cx87all_b.log`), of which **1 is genuine**
  (refined to 1.1e-75; non-real, max|Im A,b| = 56, with a double real node c_2 = c_3 = 0.0036) and 1 is spurious
  (`runs/cref_87.out`); most starts end near-confluent (best of the other 40 starts: 1.0e-10 at |c_2| = 3.9e-6).
  So the complex search finds full-system solutions at s = 8 only at about 1 per 80 starts. `seff7/NOTES.md`
  Section 2 reports no full-system control at s = 8 for its complex search. "No complex solution of the full (7, 7)
  system in 396 starts" is reproduced (0 in 150 here), but the search has low power, and "a Groebner proof can work
  on the full system" should be worded as a hope [H] rather than as a consequence of the complex search.

## 3. Item (3): families "leaves <= 3" and "height <= 3" at s = 7 (real)

| family | starts | candidates | refined | author [Q] |
|---|---|---|---|---|
| leaves <= 3 | 300 | 4 | 4 of 4 spurious (stall at 5e-12..9e-11); all have |c_2| 6e-5..5e-4, max|A,b| 350-1900 | 323 starts, 1 near-miss (max|A,b| 153) |
| height <= 3 | 300 | 20 | 2 of the first 6 genuine (c_2 = 0.358, 0.363; max|A,b| 11 and 282), 4 spurious | 375 starts, 51 ok |
| leaves <= 3 at s = 8 (control) | 100 | 93 | 3 of 3 genuine | - |

[N] Reproduced: leaves <= 3 (29 conditions) gives no 7-stage real solution in 300 starts, height <= 3
(30 conditions) does. With the control at s = 8 (93%), this is a fair search result; it is not a proof.

## 4. Item (4): the bug in `eosearch2.jl`

**Confirmed by reading** [P]. `eosearch2.jl` line 109: `al[t] = dot(b, view(Phi, :, t))`. Julia's
`LinearAlgebra.dot(x, y)` is sum(conj(x_i) y_i) (checked: `dot([1+2im, 3-1im], [2, 1im])` = 1 - 1im, while
sum(b .* v) = 3 + 7im). For real arguments (Float64 and real ForwardDiff duals) conj is the identity, so the
real searches are unaffected. Remarks:
- The author's statement that for the full (non-D(1)) mode the old complex runs solved the system at (A, conj(b))
  is correct: there b_1 = 1 - sum(b_2..b_s), which conj preserves, and the projection matrices are real, so the
  computed residual at (A, b) equals the true residual at (A, conj(b)). In D(1) mode b is computed from A, and conj(b)
  is not the D(1) vector of A, so discarding those runs was right.
- The same `dot(b, ...)` is in `eosearch.jl` line 65 (`resid!`) and in `seff7/eosearch2r.jl` line 110. `cvp_lib.jl`
  overrides only `alpha_of` for complex T; `cvp.jl` and `cref.jl` do not call `eosearch.jl`'s `resid!` (`cref.jl`
  has its own `cresid!`), so the complex results are not affected, but **C4**: the notes should say that
  `eosearch.jl` (`resid!`) and `eosearch2r.jl` carry the same conjugation, so that nobody uses them with complex
  input later.

## 5. What the evidence supports, and what it does not

Supports [N]: (a) at (7, 7) the LM searches (author's and mine, different formulations, charts and code) end
near configurations with a stage close to a derivative stage (c_2 -> 0, coefficients ~ 1/c_2); (b) with c_2
fixed at -0.5, 0.1, 0.25, 0.5 or 1, no candidate in 2,150 starts, while the same code solves (8, 7) at c_2 = 0.25,
0.5, 0.3213 and the caterpillar (7, 7) subsystem at every c_2; (c) the leaves <= 3 subsystem has no real 7-stage
solution in 300 more starts, but complex ones; height <= 3 is solvable.

Does not support: any lower bound. A search is not a proof that (7, 7) has no real solution, neither for the full
system nor for the family. The c_2 values tested are five points, and the success rate of the (8, 7) control is
only about 1 per 150 starts, so a rare (7, 7) solution at a given c_2 could be missed in 300-450 starts. The
complex search finds full-system (8, 7) solutions only at about 1 per 80 starts (C3). The hypothesis "c_2 = 0 on the solution set" is not
tested beyond these points (C1).

## 6. Files (this folder)

`eob.py`, `test_eob.py`, `famcount_b.py`, `export_tables.py`, `eobj.jl`, `ceobj.jl`, `refine_b.jl`, `ceref.jl`,
`tj.jl`, `make_z.py`, `check_method.py`, `summarize.py`, `nearmiss_b.py`, `search.py`, `run.sh`, `queue.sh`,
`qj.sh`, `qj2.sh`, `qc.sh`, `runs/` (logs, candidate files, refinement outputs, queue files, `pids.txt`),
`methods/`: four refined (8, 7) methods with c_2 fixed (`s8_p7_eff_chkB_c2q_36.txt` c_2 = 1/4, max|A,b| 2.81;
`..._c2half_s35.txt` c_2 = 1/2, 5.29; `..._c2A9_s53a.txt` and `..._s53b.txt` c_2 = 0.3213, 2.56 and 43.4), four (6, 6)
methods with c_2 = 1/4, each rechecked by `check_method.py` in 150 digits (residuals 5e-66 to 1e-76) [N];
`methods/subsystems/`: refined solutions of subsystems only (caterpillar (7, 7), height <= 3 at s = 7,
leaves <= 3 at s = 8), not effective-order methods (marked in line 1).
