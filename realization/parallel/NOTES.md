# Parallel explicit RK methods: processors and stages at the least depth

Date: 2026-12-09. Research agent for the realization supervisor. **Checked once in full (`../checks/parallel_a/CHECK.md`); the corrections of that check are applied (marked). The numerical methods were also tested by the supervisor (both project testers, depth recomputed), so they are checked twice. `PREFIX_LEMMA.md` and `DEPTH_OF_CONSTRUCTION.md` were checked three times (FINDINGS 184).**

**Current status (2026-12-12):** the searches described below as still running have ended (no PID recorded in `pids.txt` of the workstation folder `rk_parallel` was alive on 2026-12-11, and its newest output files were written on 2026-12-09 at about 13:00); their outcome is not recorded here. Later work (`NOTES2.md` and the subfolders, `README.md`): S_dep(8) = 11, with numerical 11-stage methods (FINDINGS 179); P(9) <= 3 (FINDINGS 179, 201), and P(9) >= 3 is not proved (FINDINGS 206).

**Labels.** [P] proved by hand here (complete proof in this folder); [X] exact computation (over Q or modulo a
prime, said which); [N] numerical (floating point or high-precision Newton, not a proof of existence);
[Q] quoted, with file or paper and location; [H] heuristic, interpretation or conjecture.

**Notation.** As in `README.md`: the *depth* of an explicit tableau is the number of levels of the dependency graph
of A (stage 1 on level 0) plus one, i.e. the number of sequential f-evaluations. A *schedule in p steps* assigns each
stage a step k in {0, ..., p-1} with a_ij != 0 only if step(j) < step(i); n_k = number of stages at step k; we write a
schedule as its *profile* (n_1, ..., n_{p-1}) (step 0 holds only stage 1). Every method of depth p has a schedule in p
steps (its levels), and a schedule with max n_k = P runs in p sequential steps on P processors. P(p) = least number of
processors over all explicit methods of classical order p and all schedules in p steps. S(p) = least number of stages
for classical order p (9 for p = 7, 11 for p = 8 [Q, `stage_bounds.md`]); S_dep(p) = least number of stages of an
explicit method of classical order p and depth p; S_2(p) = the same with a schedule on 2 processors. "Linear order p"
= the caterpillar conditions of order p (y' = M(t)y). Counting bound: (S(p)-1)/(p-1) <= P(p) [P, NOTES of
`../connections`, Section 5.1].

## 1. Results

| question | answer | label | where |
|---|---|---|---|
| P(7) | **2** | [N] | 9-, 10- and 13-stage methods of order 7, depth 7, on 2 processors (`methods/`) |
| P(8) | **2** | [N] | 15-stage methods of order 8, depth 8, on 2 processors (`methods/s15_p8_*`) |
| S_dep(7), S_2(7) | **9 = S(7)** | [N] | profile (1,1,2,1,2,1), three tableaux (`methods/s9_p7_*`) |
| S_2(8) | 11 <= S_2(8) <= 13 (11 = S(8) proved; 13 from `methods/s13_p8_d8_w1222221_k7.txt`, polished by the supervisor; 11 not found) | [N] | 14 stages: 4 of 4 profiles tried so far give float64 solutions (not polished yet); 11 stages, 2 processors: 0 of 7000 starts (34 profiles; 15/300 without depth constraint) |
| S_dep(8) | 11 to 13; open | [N] | wider 11-stage profiles and projections still running at hand-back |
| P(9) | open (2 or more, at most 5 by Euler extrapolation) | [N] | 2 processors, 17 stages: no polished solution; the float64 "successes" are coalescing-node border points (two same-step nodes within 1e-12, weights up to 170) and Newton does not converge from them |
| profiles excluded by the prefix lemma | e.g. at p = 7 with 9 stages: (1,1,1,1,1,3), (1,1,1,1,2,2), (1,1,1,1,3,1) | [P] | `PREFIX_LEMMA.md` |
| better lower bound on P(p) from the graded structure | **no**, with the count bounds | [P] | `PREFIX_LEMMA.md`, last section |

TBD sections are filled in below as the runs finish.

## 2. Method

**Search** (`psearch.jl`). Unknowns: the entries a_ij allowed by a profile (step(j) < step(i)) and all of b. Residuals:
the weighted order conditions gamma(t) b.Phi(t) - 1 of all rooted trees with <= p vertices (classical order), or of
the caterpillar trees only (linear order, tables with suffix `_lin`), evaluated with the project's fast kernel
(D. K. Zhang's instruction table from `search/rkfast.py`, exported by `make_tables.py`, and the triangular forward
kernel `search/reduced_ns/trijac_kernel.jl` for r and J; a residual-only loop for r). Jacobian checked against
central differences at a random point at every start of the program. Solver: NonlinearSolve.jl
`LevenbergMarquardt()` (geodesic acceleration), the project default. Random starts: "nodes" (c_i ~ U(0,1), row of A
spread evenly with N(0, 0.3^2) noise, b ~ 1/s + N(0, 0.3^2)) or "gauss" (all unknowns N(0, 0.5^2)). Success: max
weighted residual < 1e-10 and max |coefficient| < 1e4. Every profile is a mask, so a solution's depth is at most p;
it is exactly p because order p needs depth p [Q, Iserles-Norsett 1990, Theorem 1, as in `LITERATURE.md`].

**Polishing** (`polish.jl`). BigFloat (320 bits) Gauss-Newton on the same masked unknowns, with a column-pivoted QR
truncated at |R_kk| < tau |R_11| (tau = sqrt(residual), clamped to [1e-25, 1e-4]) and step halving; the
residual must fall below 10^(-0.8 * 96). Output: `a i j value` / `b i value` with 77 digits, header with stages,
order, depth, levels, schedule, residual, source. Quadratic convergence of Newton from the float64 point is the
evidence that a solution of the polynomial system lies within about 1e-90 of the stored point [N]; I did not prove
existence (no interval certificate).

**Testing** (`check_method.py`). Runs both testers of `../checks/tools/`: `series_test_own.py` (power series of the
numerical and exact solutions of three nonlinear 3x3 systems, 100 digits) and `forest_random.py` (random elements of
the forest spaces, all rooted trees, 100 digits), at order p+1; recomputes the levels from the nonzero entries of the
file. Pass = both testers below 1e-50 through order p, both above 1e-8 at order p+1 (so the order is exactly p), and
depth p.

**Controls** [N]. Depth-5 order-5 with 6 stages: profile (1,2,1,1) 40/60 gauss starts, (1,1,1,2) 7/60 nodes starts
(the two profiles of the Butcher and Kutta-family methods in `LITERATURE.md`). Depth-6 order-6 with 7 stages: profile
(1,1,1,2,1) 1/100 gauss and 4/100 nodes starts, (2,1,1,1,1) 6/100 nodes starts (checker b had classical solutions
only for (1,1,1,2,1), by continuation from linear ones; here (2,1,1,1,1) also gives classical order 6). Polished and
tested: `methods/s6_p5_d5_*`, `methods/s7_p6_d6_*` (all PASS). Calibration of the solver on full lower-triangular
tableaux (no depth constraint): (s,p) = (9,7) 18/300, (11,8) 14/300 nodes starts.

## 3. Detailed results

Search statistics: `summary_tables.md` (not written; the counts quoted here are from the logs on the workstation; generated by `summarize.py` from the logs; the logs and the raw float64
solutions stay on the workstation in `~/rk_parallel/`). "Successes" are float64 LM results with residual < 1e-10;
**only polished and tested tableaux count as found**. One float64 "success" (p = 9, below) did not polish at first and
one (p = 7, profile (2,1,1,1,2,1)) polished only after the polisher was fixed (Section 2), so the float64 criterion
alone is not reliable.

### 3.1 Order 7 [N]

- **Two processors suffice, already with 9 = S(7) stages.** Polished and tested (PASS): profile (1,1,2,1,2,1)
  (`methods/s9_p7_d7_w112121_k291.txt`, `_k359`, `_k457`) and profile (2,1,1,1,2,1) (`methods/s9_p7_d7_w211121_k68.txt`).
  So S_dep(7) = S_2(7) = S(7) = 9 and P(7) = 2 [N].
- The three (1,1,2,1,2,1) tableaux share c_3 = 2/7 (to 30 digits), c_6 = c_9 = 1, b_2 = 0, D(1) (b A = b(I - C)), and
  A c = c^2/2 at every stage except stage 2, with small c_2 (0.0009 to 0.0024) and max |a_ij| 36 to 132 (132 for k291; corrected after the check); the float64
  Jacobian at the polished points has its smallest nonzero singular value between 5e-10 and 6e-8 (ill-conditioned;
  4 zero singular values each, rank 39 of 43, per the check; the 13-stage order-8 and the 10-stage k292 tableaux are also ill-conditioned, 3.6e-9 and 5.1e-9). The
  (2,1,1,1,2,1) tableau is different: c = (0, 2.0014, 0.1655, 0, 0.2070, 1, 0.5761, 0.8912, 1), b_2 = b_3 = b_4 = b_6 = 0,
  a stage with c = 0 at step 2, max |a_ij| 25, better conditioned (smallest nonzero singular value 9e-6).
- How rare: in 17 545 random starts over all 21 nine-stage depth-7 profiles (500 nodes + 500 gauss starts each, 461 +
  221 for the last two queued), only (1,1,2,1,2,1) (4 of 500 nodes starts) and (2,1,1,1,2,1) (1 of 500) succeeded.
  For linear order 7 (caterpillar trees only, 400 nodes starts per profile), only (1,1,2,1,2,1) succeeded (19/400).
  For comparison, without a depth constraint 9 stages give order 7 in 18 of 300 starts. The three profiles excluded by
  the prefix lemma had no success, as they must not.
- 10 stages on 2 processors: 15 of the 20 profiles with three steps of width 2 gave solutions (from 1 to 47 of 300
  starts); polished and tested: five profiles, `methods/s10_p7_d7_*` (PASS).
- 13 stages, all steps of width 2: 338 of 658 starts; `methods/s13_p7_d7_w222222_k110.txt` (PASS, max |a_ij| 0.66).

## 4. Lower bounds (goal 2)

See `PREFIX_LEMMA.md` [P]: the stages at steps 0..m of a depth-p method form a *weighted* generalized tableau of
order m+1 (weight (1-t)^(p-1-m)/(p-1-m)!), and the count of `writeup/proof/short_proofs.tex` (Theorem 3 there)
holds for such weighted tableaux. Consequences: s_m >= 4, 6, 7, 9 stages at steps <= m for m = 3, 4, 5, 6 (any p > m);
this excludes some profiles (Section 3). It gives **no** better lower bound on P(p) than (S(p)-1)/(p-1), because
(L(q)-1)/(q-1) < 3/2 for the count bounds L, so it never gives more than P >= 2 (correction after the check `../checks/parallel_a/CHECK.md`: the earlier reason "(L(q)-1)/(q-1) increases with q" is false, e.g. 5/4 at q = 5 and 6/5 at q = 6; the correct reason is that (L(q)-1)/(q-1) < 3/2 for every q, so after rounding up the prefix bound gives at most P >= 2, which (S(p)-1)/(p-1) already gives for p >= 5).

## 5. Growth of P(p) (goal 3)

- Data [N]: P(p) = 2 for p = 5, 6, 7, 8. The counting bound allows P = 2 up to p = 17.
- `DEPTH_OF_CONSTRUCTION.md` [P, with an X check]: for linear problems, the O(p^{3/2})-stage construction of
  `../quadratic/lower/NOTES.md` runs in M^2+1 = 2p-1-M steps on 2M-1 (about 2 sqrt(2p)) processors, so at depth about
  2p the processor count for linear problems is Theta(p^{1/2}). Nothing is proved about depth exactly p.
- [H] In that construction family, depth exactly p forces Euler-type steps (width 29 at depth p = 30, i.e. about p processors, per the check; the earlier "about p/2" was wrong); `tradeoff_model.py`.

## 6. Files

`psearch.jl` (search), `polish.jl` (BigFloat polishing), `check_method.py` (both testers + levels), `make_tables.py`,
`summarize.py`, `launch.sh`, `queue.sh`, `chain.sh` (workstation launchers), `PREFIX_LEMMA.md`, `DEPTH_OF_CONSTRUCTION.md`,
`depth_of_construction.py`, `tradeoff_model.py`, `methods/` (16 tableaux, all PASS; the 13-stage order-8 one was added by the supervisor). Logs and raw solutions:
workstation `~/rk_parallel/` (not copied). Status at hand-back: sections 1 and 3 for p = 8, 9 are incomplete; searches
were still running (see the report to the supervisor).
