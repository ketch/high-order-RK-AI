# Check B of `realization/parallel/conjecture/NOTES.md` (the diagnosis and the controls)

Date: 2026-12-11. Checker B for the realization supervisor. Not checked by anyone else.

**Labels.** [P] proved; [X] exact computation over Q; [M] modulo a prime; [N] numerical; [H] heuristic or
interpretation; [Q] quoted (file and location).

**Notation** (as in the note). Explicit RK tableau (A, b), c = A 1, C = diag(c), s stages. *Linear order p*: the
2^(p-1) caterpillar conditions b^T w 1 = int_0^1 Q_w for words w in A, C of length <= p-1 whose last letter is A.
A *schedule* puts stage 1 at step 0 and the others at steps 1..d-1 with given widths; the unknowns z are the a_ij
with step(j) < step(i) plus all b_i. "rel" residuals (the note's scaling) are r_w = (b^T w 1)/target_w - 1; "abs"
residuals are b^T w 1 - target_w. J = Jacobian of r with respect to z; S_1 >= S_2 >= ... its singular values.
GBS(n_1,...,n_r) = Gragg-Bulirsch-Stoer extrapolation (explicit midpoint with n_j steps, no smoothing, extrapolated
in h^2) written as one tableau. LM = Levenberg-Marquardt. Float64x2 / Float64x4 = MultiFloats types with about 32 /
64 decimal digits. "A start at sigma" = the float64-rounded exact GBS(2,...,12) point plus sigma times independent
N(0,1) numbers in all 661 unknowns. E_w = (|b|^T |X_1|...|X_L| 1)/target_w (|C| = diag(|A| 1)): the factor by which
rounding errors in the evaluation of r_w can be amplified; u = 1.1e-16.

## Verdict: holds with corrections

The note's practical conclusion is supported by my own computations: float64 least squares is not able to decide
linear order 12 on 3 processors, so the null result at order 12 carries no information about the conjecture. Three
statements need correction or qualification:

1. **"No rank gap" is wrong at the exact point.** At the exact GBS(2,...,12) tableau the Jacobian has rank exactly 488
   (lower bound [M]/[X], upper bound [N]) with an 81-decade gap after S_488; the smallest nonzero singular value is
   S_488 = 1.3e-15 S_1. The continuous fall and the "10.1-decade gap after index 595 below 1e-40 S_1" in the note's
   table (Section 4.4) come from evaluating at the float64-rounded point. What is true, and what the diagnosis needs, is
   that the gap starts at about 1e-15 S_1, below what float64 resolves (in float64 the same matrix shows a gap of only
   1.8 decades). The note's own hypothesis about the cluster (Section 4.4: "values that vanish on the solution set and
   are lifted by the 1e-16 rounding") is confirmed. Likewise the Summary's phrase "singular values far below 1e-16 of
   the largest" is inaccurate: the nonzero singular values reach down to 1.3e-15 S_1 and the rest are exactly zero.
2. **"The failure is in float64 arithmetic" is only half supported.** The note infers it from Float64x4 Newton
   converging from 1e-8 perturbations while float64 LM fails from 1e-3 perturbations. With one algorithm in two
   precisions from the same starts (Section 2.1): from 1e-8, float64 stops at 1e-12 and Float64x2 converges to 2e-28,
   so precision decides there; from 1e-3, the float64 and Float64x2 trajectories agree to 4 digits for 180
   iterations, so precision plays no role in the slow descent that the 1e-3 controls show; from 1e-6 and 1e-5,
   Float64x2 also crawls (5e-14 and 1.2e-11 after 60 iterations). Extended precision is necessary but has not been
   shown to be sufficient; the note's list of what a working search needs (its Section 4.4: (a) extended precision,
   (b) a better-conditioned parametrization, (c) structured constructions) should not rank (a) alone as enough.
3. **Minor:** at the note's order-10 method k28 the rank gap starts at S_238 = 4.4e-11 S_1 (rel scaling), not "at
   about 1e-9 S_1"; the counts 221 / 238 above 1e-8 / 1e-12 S_1 agree exactly with the note's.

Confirmed [N] (independently): the note's float64 endpoints are not in the Newton basin of a solution, also with an
SVD-based Float64x2 polisher (Section 2.3); the note's residual definition (its endpoint has max 1.79e-11 and 2-norm
6.08e-11 in my code too); GBS starts work at linear order 10 on 3 processors (19 of 30 float64 successes with my
slower solver against the note's 27 of 30, all 30 runs below 2e-9; 9 of the 19 polish to 1e-28; Section 3); the
exact GBS constructor `gbs_exact.py` (Section 1.1).

## 1. Exact GBS(2,...,12) and the Jacobian spectrum

Code (my own, does not include the note's code): `cat.jl` (conditions by words, exact GBS tableau and its placement
on a schedule, Jacobian by prefix rows and suffix columns, arithmetic modulo a prime), `spec.jl` (driver),
`test_cat.jl` (unit checks: exact orders of GBS(2,4,6) and GBS(2,4,6,8), Jacobian against BigFloat central
differences to 4e-47 (entries of size up to 8), rank modulo p equal to the float64 numerical rank at order 6).

### 1.1 The tableau [X]

GBS(2,4,6,8,10,12): 37 stages, 91 nonzero a_ij, placed on widths 4,4,4,3,...,3 (depth 12; 36 slots, no extra stages)
by "longest chain first, steps with most remaining capacity, ties to the earlier step". Exact rational arithmetic:
all 2048 conditions of linear order <= 12 hold exactly, the order-13 conditions fail (largest defect 4.9e-7), so the
linear order is exactly 12 [X]. Cross-check of `../../parallel/conjecture/gbs_exact.py`: its GBS(2,...,12) tableau
has the same multisets of nonzero a_ij (91 entries) and of b_i as mine [X], so the note's exact constructor is
correct up to the stage order (which differs: it uses a McNaughton schedule).

### 1.2 Rank [M -> X lower bound]

J at the exact point, computed modulo p = 2^61 - 1 and p = 2^31 - 1: rank 488 for both. Since every entry of J is a
rational number whose denominator is not divisible by these primes (checked: the reduction raises an error
otherwise), rank over Q >= 488 [X]. The BigFloat spectrum below gives rank <= 488 [N]. Unknowns 661, conditions
2048, so the solution set through this point has local dimension 661 - 488 = 173 if the point is regular [H]; the
rank at a nearby solution (Section 2.2) is again 488 [N], consistent with regularity.

The rank depends on the embedding of the chains in the schedule (same widths, different assignment of chain stages
to steps): 489 (ties to the later step), 481 and 480 (two random tie-breaks) [M]. The note's point came from a random
placement (`gbs.jl`), so its counts need not equal mine; the qualitative picture below should not depend on this
[H] (I computed the full spectrum only for my placement).

### 1.3 Singular values at the exact point [N] (320-bit BigFloat SVD; J from exactly rounded A, b)

| point | mode | n | S_1 | # S > 1e-8 / 1e-12 / 1e-14 / 1e-16 / 1e-40 S_1 | smallest nonzero | next | float64 view of the same J |
|---|---|---|---|---|---|---|---|
| GBS(2,...,12), 4,4,4,3^8 | rel | 661 | 1.3e4 | 371 / 472 / 485 / 488 / 488 | S_488 = 1.3e-15 S_1 | S_489 = 4e-97 S_1 (zero) | gap 1.8 decades at 488 |
| same | abs | 661 | 2.1e2 | 221 / 453 / 484 / 488 / 488 | S_488 = 4e-16 S_1 | zero (1e-98) | gap 0.9 decades at 488 |
| GBS(2,...,10), 3^7,2,2 (depth 10) | rel | 328 | 3.0e3 | 209 / 234 / 234 / 234 / 234 | S_234 = 5e-12 S_1 | zero (1e-98) | gap 4.9 decades at 234 |
| same | abs | 328 | 8.1e1 | 172 / 234 / 234 / 234 / 234 | S_234 = 2.5e-12 S_1 | zero | gap 4.7 decades at 234 |
| k28 (note's order-10 method, 61 stored digits) | rel | 379 | 2.0e3 | 221 / 238 / 238 / 238 / 238 | S_238 = 4e-11 S_1 | 1e-64 (stored-digit floor) | gap 5.6 decades at 238 |
| same | abs | 379 | 7.9e1 | 173 / 238 / 238 / 238 / 238 | S_238 = 7e-12 S_1 | 1e-65 (stored-digit floor) | gap 5.0 decades at 238 |

So the comparison the note draws holds in substance: at order 10 the last nonzero singular value is 1e-11 to 1e-10 of
S_1 and float64 sees a gap of about 5 decades; at order 12 it is about 1e-15 S_1 and float64 sees 1-2 decades, in
both residual scalings. "No rank gap" is wrong for the exact point; "no gap that float64 can resolve" is right.

## 2. Controls at order 12 with my own solver

Solver (`lm.jl`, my own): LM on the SVD of the column-scaled Jacobian (scaling = running maximum of column norms,
as in MINPACK), damping lambda = mu S_1^2 (decrease by 3, or by MUDEC, on acceptance; increase by 2 on rejection),
geodesic acceleration (alpha = 0.75, finite-difference step 0.1, as NonlinearSolve's default). The same code runs in
Float64, Float64x2 and Float64x4. Rel residuals throughout (the note's objective). Starts: my exact placement of
GBS(2,...,12) on 4,4,4,3^8 (the note's control 4), rounded to float64, plus sigma N(0,1) (seed 1000 + k; for k = 0
the same N(0,1) vector is used for every sigma, so the starts for k = 0 lie on one ray through GBS). "Polishing
settings" = initial mu 1e-30 or 1e-16, mu divided by 10 on acceptance; "default settings" = initial mu 1e-3, divided by 3.
Float64x2 iterations cost about 25 s at this size, float64 about 0.45 s.

### 2.1 Same algorithm, same start, two precisions [N]

| start (k = 0) | settings | float64 | Float64x2 |
|---|---|---|---|
| sigma = 1e-8 (max residual 4.7e-6) | mu0 1e-30, /10 | 3.4e-10, 2.3e-12 in 2 iterations, then no further progress (1.4e-12 after 60) | converges: 7e-9, 4e-10, ..., 8e-16, 1.7e-19, 1.0e-25, 1.9e-28 in 15 iterations (ends 0.105 from GBS in max norm) |
| sigma = 1e-7 | mu0 1e-16, /10 | stops at 1.4e-12 (no decrease possible), 188 iterations | not run |
| sigma = 1e-6 | mu0 1e-16, /10 | stops at 3.3e-12, 163 iterations | 5.7e-14 after 22 iterations, then crawls: 4.65e-14 after 60 |
| sigma = 1e-5 | mu0 1e-16, /10 | stops at 1.4e-11, 61 iterations | 1.2e-11 after 60 iterations (crawling since iteration 40) |
| sigma = 1e-4 | mu0 1e-16, /10 | stops at 7.0e-11, 257 iterations | not run |
| sigma = 1e-3 (max residual 0.50) | mu0 1e-3, /3 | 7.4e-6 (30 it), 7.8e-7 (100), 3.2e-7 (180), 5.4e-8 (1000), 8.3e-9 (2500, still decreasing slowly; ends 1.57 from GBS) | **identical to float64 to 4 digits at every logged iteration up to 180** (stopped after 185 iterations, 3.1e-7) |

Readings:

- Within about 1e-8 of a solution, precision is the binding limit: float64 cannot go below about 1e-12, while the same
  algorithm in Float64x2 converges quadratically. Float64 endpoints at every distance tried lie at 1.4e-12 to 7e-11,
  the same range as the note's order-12 endpoints (6e-12 to 1e-10, `NOTES.md` Section 4.1). This agrees with the
  spectrum: the smallest nonzero singular value is about 1e-15 S_1 (Section 1.3 and 2.2), at the level of float64
  rounding of J itself.
- From the 1e-3 starts of the note's control, the first 180 iterations do not depend on the precision at all: the
  slow descent from 1e-6 to 3e-7 is the behavior of LM on this landscape, not rounding. Extended precision is also
  not enough from 1e-6 or 1e-5 away within 50-60 iterations (Float64x2 crawls at 5e-14 and 1.2e-11). So the controls
  at sigma = 1e-3, 1e-2, 3e-2 test the global behavior of LM as much as float64 arithmetic.
- The note's sentence "Extended-precision Newton (about 64 digits) does converge from 1e-8 perturbations of
  GBS(2,...,12), so the failure is in float64 arithmetic at this order, not in the polisher" (Summary item 1) compares
  a 64-digit run at 1e-8 with float64 runs at 1e-3 or more. My runs separate the two: at 1e-8 the precision decides;
  at 1e-3 the precision makes no difference for at least 180 iterations. What the evidence supports is: float64
  cannot finish a solve at order 12 (so extended precision is necessary), and extended precision alone has not been
  shown to be sufficient from starts that are not very close to a solution.

### 2.2 The spectrum at a nearby solution [N]

At the Float64x2 limit point of the sigma = 1e-8 run (max residual 1.9e-28, 0.105 from GBS), Float64x4 SVD: 488
singular values above 1e-16 S_1, S_488 = 1.6e-15 S_1, then a gap of 11.4 decades (the rest at 1e-26 to 1e-46 S_1,
the residual floor), E_w at most 26 (so evaluating r in float64 costs only about 3e-15). The rank is the same as at
GBS and the last nonzero singular value is about the same, so the small singular value is not special to the GBS
point; the solution set near GBS appears to be smooth of dimension 173 with this conditioning throughout [H]. At the
start point (3e-8 from GBS, residual 4.7e-6) the same SVD shows no gap at all (583 values above 1e-14 S_1, falling
continuously to 1e-27): this is the note's observation about float64 endpoints, and it is what any point off the
solution set looks like when the zero singular values are lifted by the residual.

### 2.3 Polishing float64 endpoints [N]

- The note's own endpoint of its 1e-3 control (`~/rk_par_conj/ctlp/sol_..._q0.001_seed1_k0.txt`, read in the note's
  x layout into my parametrization; the stage order of `gbs.jl` is by step, so the free set is the same): my residual
  code gives max 1.79e-11 and 2-norm 6.08e-11 there, the values in the note's log and Section 4.2 (an independent
  check of the note's residual definition). Float64x2 LM (mu0 1e-16, /10), 40 iterations: max residual 1.79e-11 ->
  1.65e-11, 2-norm 6.08e-11 -> 5.70e-11, steady slow descent with mu about 1e-23. Not Newton convergence: this confirms
  the note's Section 4.2 ("stationary points of the residual norm (or points of extremely slow descent)") with a
  different polisher (SVD-based, no normal equations).
- Float64x2 spectra at these endpoints (`xspec.jl`, `ws_logs/logs/chain29e.out`): no gap anywhere (e.g. the note's
  endpoint: 482 / 492 / 520 values above 1e-12 / 1e-14 / 1e-16 S_1), as the note reports for its float64 Jacobians.
- Remark on rounding: the worst-case amplification bound max_w E_w is 26 at GBS and at the nearby solution, but 3.5e7
  at my float64 endpoint of the 1e-3 start (coefficients up to 3.4) and 5e18 at the note's endpoint (coefficients up
  to 11). The bound is very pessimistic there (float64 and Float64x2 give the same 1.79e-11 at the note's endpoint),
  but it shows that the LM drifts to tableaux with large cancellation in the long words, where a float64 residual of
  1e-11 is not reliable in general. I did not pursue this further.
- My float64 endpoint of the 1e-3 start (8.3e-9 after 2500 iterations): Float64x2 LM with mu0 1e-30 cannot decrease
  the residual at all (damping up to 1e-12 tried); with mu0 1e-16 it runs 40 iterations at 8.37e-9 while the
  coefficients grow from 3.4 to 730. Not in the Newton basin of a solution, as the note says of its endpoints.

## 3. Calibration: linear order 10 on 3 processors from GBS(4,6,8,10) starts

The note's number [Q] (`NOTES.md`, Section 2; log `ws_logs/calB/log_p10lin_w333333333_gbs4-6-8-10_e0.1_q0.01_seed1_k0-30.txt`,
which I read): 27 of 30 float64 successes (max relative residual < 1e-10, coefficients < 1e4) with NonlinearSolve LM,
widths 3^9, GBS(4,6,8,10) placed at random with 3 extra stages (rows 0.1 N(0,1), weight 0), all unknowns perturbed by
0.01 N(0,1), at most 3000 iterations.

My rerun (`lm.jl cal 0 30 3000`): the same start distribution generated by my own code (random tie-breaks in my
placement, seeds 2000 + k), my LM (Section 2), at most 3000 iterations, the same success test.
Result [N]: **19 of 30** successes (final residuals 1.4e-12 to 8.1e-11); the other 11 end at 1.2e-10 to 1.6e-9 (8 at the
iteration limit, 3 with no further decrease), i.e. all 30 runs get below 2e-9. So the qualitative calibration
statement holds (GBS starts at linear order 10 on 3 processors lead float64 LM close to solutions in almost every
run), while the success rate depends on the solver: mine is slower than NonlinearSolve's (typically 700-2600
iterations against 250-450 in the note's log). I did not rerun the random-start comparison (round 2, 4 of 30).

Regularity (`lm.jl calpol`: Float64x2 LM, mu0 1e-24, at most 40 iterations, from each float64 success) [N]: 9 of the 19
converge to 4e-29 to 3e-28 (k = 0, 4, 7, 8, 13, 17, 20, 26, 27; 4 to 35 iterations); the other 10 stay at 8e-12 to
8e-11. So about half of the float64 successes at order 10 are within reach of a solution in extended precision, which
is what a usable float64 search needs; at order 12 none of the float64 endpoints I polished (mine or the note's) is.
The note polished two of its order-10 successes and one converged (`NOTES.md`, Section 2), consistent with this.

## 4. What the evidence supports

- [X]/[M] + [N]: near GBS(2,...,12) laid out on 4,4,4,3,...,3, the Jacobian of the 2048 caterpillar conditions in the
  661 schedule unknowns has rank 488 and smallest nonzero singular value about 1e-15 S_1 (1.3e-15 at GBS, 1.6e-15 at a
  solution 0.1 away; 4e-16 in the unscaled residuals). At order 10 the corresponding value is 5e-12 (exact
  GBS(2,...,10)) to 4e-11 (k28). The ill-conditioning grows by three to four decades from order 10 to order 12 and at
  order 12 reaches the float64 rounding level of J itself.
- [N]: consequently a float64 Gauss-Newton or LM solve at order 12 near such solutions ends at max relative residual
  about 1e-12 to 1e-10 whether or not a solution is close: I saw this from every distance between 3e-8 and 1e-4, and
  the note's target runs and controls end in the same range. A float64 "success" (< 1e-10) at order 12 is therefore
  not evidence of a nearby solution, and a float64 failure is not evidence against one. This is the part of the note's
  conclusion that matters for the conjecture, and it holds.
- [N]: extended precision removes the 1e-12 floor near solutions (Float64x2 converges from 3e-8), but from 1e-6 or
  farther my Float64x2 LM did not converge within 60 iterations, and from 1e-3 it behaves exactly like float64. So an
  order-12 search needs extended precision and, very likely, something more: a better-conditioned formulation or a
  structured construction that reduces the system [H].
- For the conjecture P(p) = ceil(p/4): the order-12 test (P_lin(12) <= 3?) is undecided; neither "<= 3" nor ">= 4" has
  numerical support from the note's runs or mine. I agree with the note's Section 5 on this.
- Not checked by me: the note's order-10 results other than the calibration number and the k28 spectrum (the stored
  methods, P(10) <= 3), the deletion continuation, the depth-13 control, and the remark on P(10) >= 3.

## 5. Files and reproduction

All in this folder (`realization/checks/parallel_conj_b/`); `NOTES.md` lists the commands. Code: `cat.jl`,
`test_cat.jl`, `spec.jl`, `evalcond.jl`, `lm.jl`, `xspec.jl`. Workstation outputs copied to `ws_logs/`: spectra
(`out/gbs12.log`, `gbs10.log`, `k28.log` and the singular values `out/*_sv.txt`), LM trajectories (`out/f64*`,
`out/x2*`, one line per iteration or per 10: iteration, max |r|, ||r||, mu, max |z|, seconds), the calibration
(`logs/chain29.out`, `out/cal/traj_cal_k*.txt`, `xpol_cal_k*`, polish results in `logs/chain29b.out`), endpoint
spectra (`logs/chain29e.out`, `logs/xspec_a.out`), job scripts and `pids.txt` (including the runs I stopped and why).
Point files (z layout, 32-64 digits) stay on the workstation in `~/rk_chk_pconj_b/out` (start, end and polished
points; about 3 MB).

Compute: workstation cores 28 and 29, about 3 hours each; resident memory about 1 GB for the BigFloat spectrum job
(the only one I measured; cap 16 GB for every job). One
run was replaced because my first LM (no geodesic acceleration) was too slow (`out/cal_plainlm_aborted`), and the
Float64x2 run from the 1e-3 start was stopped after 185 iterations once it had matched float64 for 180.
