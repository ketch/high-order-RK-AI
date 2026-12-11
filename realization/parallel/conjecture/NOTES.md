# Test of the conjecture P(p) = ceil(p/4) (NOTES2.md, Section 6)

Date: 2026-12-11. Research agent for the realization supervisor.

**Checked twice (`../../checks/parallel_conj_a/CHECK.md`, `../../checks/parallel_conj_b/CHECK.md`); corrections
applied** (marked "correction after the checks"). Check A covered the stored methods, the P(10) <= 3 citation and the
remark on P(10) and P(9) (and found the truncated-GBS methods, FINDINGS 201); check B covered the order-12 diagnosis
(exact rank and spectrum at GBS(2,...,12), the controls, the polishers, the order-10 calibration). See Section 8.

**Labels.** [P] proved; [X] exact computation over Q; [N] numerical; [Q] quoted (file and location); [H] heuristic,
interpretation or conjecture.

**Notation** (as in `../NOTES.md`, `../NOTES2.md`). An explicit RK tableau (A, b), c = A1, C = diag(c); s stages.
A *schedule in d steps* puts stage 1 alone at step 0 and the other stages at steps 1..d-1 with a_ij != 0 only if
step(j) < step(i); its *widths* w_1..w_{d-1} are the numbers of stages per step; it runs on max w_k processors.
P(p) = least number of processors of a method of classical order p with a schedule in p steps (depth p); P_lin(p) the
same for *linear order* p, i.e. the 2^(p-1) caterpillar conditions b w 1 = int_0^1 Q_w (w a word in A, C of length
<= p-1; order p for y' = M(t) y). "3^11" = widths (3, ..., 3), 11 steps after step 0 (34 stages, depth 12).
GBS(n_1, ..., n_r) = the Gragg-Bulirsch-Stoer tableau: explicit midpoint rule with n_j (even) steps, no smoothing step,
extrapolated in h^2. It has classical order 2r and one chain of n_j - 1 stages per sequence; the chains depend only on
stage 1 ([Q] `../../checks/literature_a/CHECK.md`, Section 3). A chain fits any n_j - 1 increasing steps, so it costs
n_j - 1 "slots"; GBS(2, 4, ..., 2r) needs r^2 slots.

## 0. Summary

1. **Order 12 on 3 processors (the main test): undecided.** No method of linear order 12 with a schedule 3^11 was
   found, but the result is **not evidence against the conjecture**: the same float64 search also fails in three
   positive controls where methods are known to exist (depth 12 with widths 4,4,4,3,...,3; depth 13 with widths 3^12;
   and starts within 1e-3 of the exact GBS(2,...,12) tableau). In every order-12 run, classical and controls alike,
   float64 Levenberg-Marquardt (LM) ends at relative residuals 1e-11 to 1e-9, at points that are not in the Newton basin
   of any solution (Section 4). Extended-precision Newton (about 64 digits) does converge from 1e-8 perturbations of
   GBS(2,...,12) [N]. (Correction after the checks.) This shows that extended precision is **necessary**, not that it
   is sufficient: check B ran one algorithm in two precisions from the same starts; from 1e-8 float64 stops at 1e-12
   while Float64x2 converges, but from 1e-6 and 1e-5 Float64x2 also stalls, and from 1e-3 the float64 and Float64x2
   trajectories agree to 4 digits for 180 iterations. Section 4.4 gives the cause: at the exact GBS(2,...,12) the
   Jacobian has rank exactly 488 of 661 (check B: >= 488 [M] at two primes, = 488 [N] by a 320-bit SVD) with smallest
   nonzero singular value 1.3e-15 S1 and then an 81-decade gap; float64 cannot resolve a gap that starts at 1e-15 S1.
   **Conclusion: float64 least squares cannot decide linear order 12 on 3 processors; P_lin(12) <= 3 is undecided.**
2. **Order 10 on 3 processors: settled, P(10) <= 3 and P_lin(10) <= 3.** This is not new: GBS(2,4,6,8,10) has
   classical order 10, depth 10, and a schedule in 10 steps on 3 processors ([Q] `../../checks/literature_a/CHECK.md`,
   Section 3: P(p) <= floor(p/4) + 1 for even p, with proof of the schedule). I wrote it as an exact rational tableau
   with its schedule and tested it: `methods/s26_p10_d10_gbs246810_exact.txt` [X: rational entries; testers PASS,
   defects through order 10 below 3e-98, order 11 fails]. Also a new numerical 28-stage method of linear order 10 with
   widths 3^9 (`methods/s28_p10lin_d10_w333333333_gbs46810_k28.txt`, quadratic convergence to 4e-76, independent
   tester PASS) [N]; (correction after the checks) its a_21 = 2.9e-74, so it is numerically reducible to 27 stages
   (stage 2 merges into stage 1), with depth 10 and 3 processors unchanged, and its classical order is 4 (check A).
   **P(10) = 3 does not follow from P(9) >= 3** [H]: a depth-10 method of order 10 *need not* contain a depth-9 method
   of order 9 (the prefix lemma gives only a *weighted* tableau), so P(10) >= 3 needs its own argument. (Correction
   after the checks: the first version said "does not contain", which is false: the 25 stages on levels <= 8 of
   GBS(2,4,6,8,10) do carry exact weights of classical order 9, check A, Section 3-4.)
3. **Order 13 on 3 processors: not run.** Since the float64 search cannot find order-12 methods where they exist, a
   failure at order 13 (4096 conditions, 37 stages) would carry no information; I did not spend the compute.
4. **Calibration of the tools.** Structured GBS starts are much better than random starts where float64 works:
   linear order 8 on 2 processors (15 stages), regular solutions in 60 starts: 36 from GBS(2,4,6) starts, 19 from
   random starts; linear order 10 on 3 processors: 27/30 and 23/30 float64 successes from GBS starts (round 2 had 4/30
   from random starts, none regular). Deletion continuation from GBS(2,4,6,8) to 2 processors at order 8: 27/40
   float64 successes [N].

## 1. Tools (this folder)

| file | what |
|---|---|
| `lincond.jl` | caterpillar conditions by words: residual (b w 1)(|w|+1)/kappa_w - 1 and its exact Jacobian by prefix rows and suffix columns; generic in the number type. Checked: residuals of the stored methods `../methods/s11_p8lin_*`, `s11_p8_*`, `s7_p6_*` are below 1e-75 at their order and O(1) at the next; Jacobian against BigFloat central differences (relative 9e-45). 0.06 s for r and J at 34 stages, order 12 (2048 x 562). |
| `gbs.jl` | GBS(n_1..n_r) as a tableau laid out on given widths (random McNaughton-like placement of the chains), extra stages in the free slots (random rows, weight 0). Checked: linear order exactly 2r at the start. |
| `gbs_exact.py` | the exact rational GBS tableau with a McNaughton schedule, schedule checked by assertions. |
| `lsearch.jl` | search for linear order p on a schedule: random ("nodes") or GBS starts; LM = NonlinearSolve `LevenbergMarquardt()` (project default), `ALG=mylm` (own LM, normal equations) or `ALG=hybrid` (100 steps of mylm, then NonlinearSolve). Float64 Newton screen of successes. |
| `hsearch.jl` | deletion continuation (float64): GBS on widths with one extra slot at some steps, penalty mu ||outgoing coefficients of the stages D to delete|| increased in 7 phases, then D deleted and LM on the target widths. |
| `xhsearch.jl` | the same continuation with hard constraints o(z) = (1-t) o0 in Float64x4 (MultiFloats); tested at order 8 only (Section 4.5). |
| `lpolish.jl` | BigFloat polish (256 bits): Gauss-Newton with the rank from a gap >= 2 decades in the float64 singular values, refined in BigFloat; LM steps otherwise. Positive control: a 1e-6 perturbation of `../methods/s11_p8lin_d8_w2112121_k42.txt` converges 7e-4, 4e-8, 2e-13, 8e-25, 6e-48, 1e-75. |
| `mpolish.jl` | LM on the normal equations entirely in Float64x4 (~64 digits), then BigFloat steps. Positive control: the same perturbed order-8 method converges to 2e-63, then 8e-76 in BigFloat. |
| `spectrum.jl`, `xspectrum.jl` | singular values of J in float64 / Float64x4. |
| `run.sh`, `*.sh` | workstation launchers (pinned, MemoryMax, detached; PIDs in `pids.txt`). |
| `ws_logs/` | copies of the workstation logs (search logs, polish logs, `pids.txt`). |

Workstation folder `~/rk_par_conj` (Julia environment `~/rk_julia/jlenv_ns`; my own environment `jlenv_mf` with
MultiFloats and GenericLinearAlgebra). Cores 26-31, one process per core, 4-12 GB caps (peak resident memory of the
order-12 searches about 0.9 GB).

## 2. Calibration where float64 works [N]

Linear order 8, depth 8, 2 processors, widths 2^7 (15 stages, 113 unknowns, 128 conditions); 60 starts per row;
"regular" = `lpolish.jl` converges quadratically to below 1e-61 (`ws_logs/polA/`).

| starts | float64 successes (< 1e-10) | regular |
|---|---|---|
| random "nodes" | 26 | 19 of 26 |
| GBS(2,4,6) + 5 extra stages, perturbation 0.01 | 45 | 36 of 45 |
| GBS(2,4,6), perturbation 0.1 | 41 | not polished |
| GBS(2,4,8) + 3 extra, 0.01 / 0.1 | 50 / 42 | not polished |
| GBS(2,6,8) + 1 extra, 0.01 | 47 | 12 of 47 |
| GBS(2,6,8), 0.1 | 35 | not polished |
| deletion continuation from GBS(2,4,6,8) (16 slots) to 2^7 (14 slots), 40 starts | 27 | 4 of the first 10 polished |

Linear order 10, depth 10, 3 processors, widths 3^9 (28 stages, 379 unknowns, 512 conditions); 30 starts each:
GBS(4,6,8,10) + 3 extra stages: 27 float64 successes (2 to 7 s each); GBS(2,4,6,8) + 11 extra: 23. Two polished: k28 of
the first set converges quadratically (7.5e-13, 1.0e-13, 2.6e-24, 6.9e-43, 4.1e-76; Jacobian rank 238 of 379 with a
gap of 4.3-5 decades) and is stored; k23 of the second does not (a rank gap of 5 decades, but the Gauss-Newton step
is rejected; slow decrease). For comparison, round 2 had 4 float64 successes in 30 random starts, none regular
(`~/rk_parallel2/lin10w3`, read only). The stored method:

`methods/s28_p10lin_d10_w333333333_gbs46810_k28.txt`: 28 stages, linear order 10 (512 conditions to 4e-76), depth 10,
level sizes 1,3,...,3, max |a_ij| 1.62, max |b_i| 1.5. Independent test `../../checks/tools/linear_series.py` (seeds 1,
2): errors through order 10 below 5e-60 (61 stored digits), order 11 about 3e-4. It adds nothing to P(10) <= 3 (GBS
already gives it); it validates the pipeline at depth 10. (Correction after the checks, check A Section 2.) a_21 =
2.86e-74 while every other |a_ij| >= 8.9e-6, so stage 2 equals stage 1 to about 1e-74; read as zero, the method is
reducible to 27 stages with levels 1,2,3,...,3 (depth 10, 3 processors unchanged). Check A also confirmed the linear
order exactly from the stored rationals (max relative defect 7.1e-60 through order 10), found quadratic convergence of
its own 640-bit Gauss-Newton (rank 238 of 379), and found classical order exactly 4.

## 3. Classical order 10 on 3 processors [Q, X]

`gbs_exact.py OUT 3 2 4 6 8 10` writes GBS(2,4,6,8,10) with exact rational entries (26 stages) and a McNaughton
schedule with step widths 1,3,3,3,3,3,3,3,2,2 (checked by assertions: every dependency at an earlier step).
`../check_method.py`: classical order exactly 10 (defects through order 10 below 2.8e-98 at 100 digits, order 11
8e-5 / 2e-2), depth 10. The longest-chain levels have sizes 1,5,4,4,3,3,2,2,1,1, so the 3-processor statement is about
the schedule (stages computed later than their level), which is how P(p) is defined in `../NOTES.md`. So P(10) <= 3
[X for this tableau; the general statement is [Q], proved in `../../checks/literature_a/CHECK.md`, Section 3].
This was already known when the task was set (FINDINGS 168, correction; `../README.md`), so I did not run a classical
order-10 search.

## 4. Linear order 12 on 3 processors [N]: no method found, and the search is shown to be unable to decide

### 4.1 Runs

All with widths 3^11 (34 stages, 562 unknowns, 2048 conditions) unless stated; "best" = smallest final max relative
residual. Counts are starts actually completed (jobs stopped at hand-back are counted up to their last finished start).

| run | starts | float64 < 1e-10 | best | regular (polished) |
|---|---|---|---|---|
| GBS(2,4,6,8,10) + 8 extra, NonlinearSolve LM | 7 | 0 | 1.6e-10 | - |
| GBS(2,4,6,10,12) + 4 extra | 8 | 1 | 8.0e-11 | 0 of 1 (lpolish: stationary) |
| GBS(2,6,8,10,12) + 0 extra | 10 | 1 | 4.0e-11 | 0 |
| GBS(2,6,8,10,12), hybrid LM | 13 | 0 | 1.2e-10 | - |
| deletion continuation from GBS(2,...,12) (36 slots), 2 seeds | 10 | 2 | 6.9e-11 | 0 of 1 (lpolish: stationary) |
| **control** depth 12, widths 4,4,4,3,...,3 (37 stages; GBS(2..12) fits), GBS(2,4,6,8,10) starts, hybrid | 3 | 0 | 2.1e-10 | 0 of 1 (mpolish, Float64x4: stationary) |
| **control** depth 13, widths 3^12 (37 stages; GBS(2..12) fits), GBS(2,4,6,8,10) starts, hybrid | 8 | 1 | 9.5e-11 | - |
| same, NonlinearSolve LM | 2 | 0 | 6.7 (no progress from the start) | - |
| **control** GBS(2,...,12) on 4,4,4,3,...,3, all unknowns perturbed by 1e-3 / 1e-2 / 3e-2, hybrid | 4 / 6 / 2 | 4 / 5 / 2 | 6e-12 | 0 of 1 (mpolish: stationary) |

Typical final points have small coefficients (max |a_ij|, |b_i| from 2 to 50), nodes increasing with the step, and
residuals spread over all word lengths >= 4 (1e-11 to 1e-10). A few have a coalescing pair (row distance 5e-9,
weights +-9). Float64 Jacobians there have no rank gap: singular values fall continuously from 1e4 to 1e-13.

### 4.2 Polishing the order-12 points

`lpolish.jl` (float64 SVD steps, BigFloat residuals) and `mpolish.jl` (everything in Float64x4, damping down to
1e-34) make no progress from any order-12 float64 endpoint tried (check B confirmed this for the 1e-3 control
endpoint with its own SVD-based Float64x2 polisher, and reproduced its residuals 1.79e-11 / 6.08e-11), target or control: e.g. the deletion point
7.16e-11 -> 7.16e-11 after 32 BigFloat iterations; the depth-12 4-wide control 4.04e-10 -> 4.04e-10 after 11 Float64x4
iterations; the 1e-3-perturbed GBS(2..12) control 1.79e-11 -> 1.79e-11 (2-norm 6.09e-11 -> 6.08e-11) with damping
down to 1e-19. So these are stationary points of the residual norm (or points of extremely slow descent), not points
near a regular solution, **including in the controls where solutions exist**.

### 4.3 The extended-precision solver works near solutions

From GBS(2,...,12) on widths 4,4,4,3,...,3 perturbed by 1e-8 (all 661 unknowns), `mpolish.jl` (Float64x4, damping
1e-28 divided by 100 per success): max relative residual 2.5e-5, 2.7e-6, 1.3e-6, 3.0e-7, 6.5e-9, 3.1e-10, 4.3e-15,
3.5e-24, 6.8e-28, then stalls at 6.8e-28 (the floor of normal equations in ~64 digits for this conditioning). A
coefficient perturbation of 1e-8 already gives a residual of 2.5e-5. [N]

(Correction after the checks, check B Section 2.1.) With one LM algorithm run in float64 and in Float64x2 from the same
starts: from 1e-8 float64 stops near 1e-12 while Float64x2 converges to 2e-28; from 1e-6 and 1e-5 Float64x2 crawls
(5e-14 and 1.2e-11 after 60 iterations); from 1e-3 the two precisions give trajectories identical to 4 digits for 180
iterations. So precision is the binding limit within about 1e-8 of a solution, but the failure of the 1e-3 controls
is also a property of LM on this landscape, not of float64 alone.

### 4.4 Why float64 fails at order 12

`xspectrum.jl` (singular values in Float64x4, `ws_logs/logs/xspec.out`) [N]. (Correction after the checks: the first
row is at the *float64-rounded* point, not at the exact tableau; see the paragraph after the table.)

| point | unknowns | S1 | # singular values above 1e-8 / 1e-12 / 1e-16 / 1e-20 S1 | largest gap |
|---|---|---|---|---|
| GBS(2,...,12) on 4,4,4,3,...,3 (float64-rounded, max residual 1.1e-14) | 661 | 1.1e4 | 380 / 471 / 484 / 492 | 10.1 decades after index 595 (below 1e-40 S1) |
| order-10 control k28 (float64 point, residual 7e-13) | 379 | 2.0e3 | 221 / 238 / 255 / 333 | 4.3 decades after index 238 (last nonzero value 4.4e-11 S1, check B) |

At order 10 the Jacobian has a clean rank gap well inside the float64 range: 238 singular values above 1e-12 S1
(the last nonzero one at 4.4e-11 S1, check B), then a drop of several decades, which is why float64 LM and the
float64-SVD polisher work there. (Correction after the checks, check B Section 1.) **At the exact GBS(2,...,12)
tableau there is a gap**: the Jacobian has rank exactly 488 (>= 488 [M] modulo 2^61-1 and 2^31-1, hence over Q;
<= 488 [N] from a 320-bit SVD), S_488 = 1.3e-15 S1, then an 81-decade gap; the rank 488 is the same at a nearby
solution 0.1 away (S_488 = 1.6e-15 S1). The continuous fall over 14 decades and the "10.1-decade gap after index 595"
in the table come from the float64 rounding of the point, which lifts the zero singular values into the cluster
between 1e-16 and 1e-36 S1 (as guessed in the first version; confirmed by check B). What matters for the diagnosis:
the gap starts at about 1e-15 S1, below what float64 resolves (check B: in float64 the same matrix shows a gap of only
1.8 decades), against about 1e-11 S1 at order 10. A float64 Newton or LM step near such a solution is therefore not
determined by the data, and float64 runs end at max relative residuals of 1e-12 to 1e-10 whether or not a solution
is near (check B saw this from every distance between 3e-8 and 1e-4).

[H] Interpretation: at order 12 the order conditions are so ill-conditioned near the solution set (the GBS family
in particular) that float64 LM cannot follow it: rounding errors in r and J of about 1e-16 relative to their largest
terms are amplified past the 1e-10 level, and the descent directions that would lead to a solution lie in the part of
the spectrum that float64 cannot resolve. A search that could decide P_lin(12) <= 3 would need (a) extended precision
in the LM itself (necessary, but not shown sufficient: Section 4.3; so (a) very likely has to be combined with (b) or
(c)) (Float64x2/x4 or double-double; one Float64x4 LM iteration costs about 45 s at this size, against
0.1 s in float64), or (b) a better-conditioned parametrization (e.g. stage values in a Lagrange or Legendre basis
instead of monomial words; or eliminating the weights b by linear least squares, which removes 34 of the worst-scaled
unknowns), or (c) a structured construction that reduces the system (extrapolation-like chains with fewer free
coefficients). I did not try (b) or (c).

### 4.5 Extended-precision deletion continuation (not completed)

`xhsearch.jl` follows o(z) = (1-t) o0 (outgoing coefficients of the deleted stages) with r(z) = 0 in Float64x4. At
order 8 with steps of 0.05 and 8 iterations per step it loses the path (final residual 1e-3 to 4e-4 after deletion);
with steps of 0.01 and 15 iterations it tracks the path at residuals 1e-47 to 1e-51 (checked to t = 0.18), at about
4 s per step. At order 12 one Float64x4 iteration costs about 45 s, so 100 steps of about 10 iterations would take
about 12 hours per path; not run.

## 5. What this means for the conjecture

- Current bounds (correction after the checks, updated from FINDINGS 201 and 204, which appeared while this note was
  checked): P(5), P(6) = 2; P(7) = 2 exact (FINDINGS 204); P(8) = 2 [N]; P(9) <= 3 [X] (truncated GBS, FINDINGS 201;
  the lower bound P(9) >= 3 is still only [N], NOTES2); P(10) <= 3 (GBS, [Q]/[X] here); P(11) <= 3 [X] (odd-step GBS,
  FINDINGS 204). For every odd p, odd-step GBS gives P(p) <= ceil(p/4) [P, FINDINGS 204]; for even p, GBS gives
  floor(p/4) + 1, which equals ceil(p/4) for p = 2 mod 4. So the conjectured value ceil(p/4) is now attained as an upper
  bound except at p = 0 mod 4: p = 4 (RK4: 1) and p = 8 (2 [N]) beat extrapolation, and **p = 12 (3 against the GBS
  value 4) is the first open case** - exactly the test that this note could not decide. [H]
- [H] The order-12 test needs extended-precision search (Section 4.4). Until then, neither "P_lin(12) <= 3" nor
  "P_lin(12) >= 4" has numerical support from this work. The order-13 test has the same problem, at twice the size.
- (Remark; correction after the checks: label [H], not [P].) [P] The prefix lemma (`../PREFIX_LEMMA.md`) turns levels
  0..8 of a depth-10 method into a weighted tableau of order 9, not into a method; a depth-10 method of order 10 *need
  not* contain a depth-9 method of order 9 (check A: RK4's first 3 levels carry no order-3 weights [X]; the 28-stage
  method above has no linear-order-9 weights on levels <= 8 [N]), although some do (GBS(2,4,6,8,10), check A).
  [H] No other argument deriving P(10) >= 3 from P(9) >= 3 is known to me. P(9) >= 3 is itself only [N].

## 6. Reproduce

Workstation (`run.sh NAME CORE MEM CMD`): `calA.sh` (Section 2, order 8), `calB.sh 4,6,8,10 0.01 30` (order 10),
`t12.sh NS SIGPERT K0 K1` (order 12 target; `ALG=hybrid` in the environment for the hybrid solver), `ctl4.sh`,
`ctl13.sh`, `ctlp.sh SIGPERT K0 K1` (controls), `homA.sh 12 3,...,3 2,4,6,8,10,12 K0 K1 hom12 SEED` (deletion),
`pol.sh` / `polbatch.sh` (lpolish), `mpol.sh` (mpolish; `LAM0=1e-28 LAMDIV=100` for Section 4.3, with the start
written by `DUMPDIR=gbs12starts GBS_NS=2,4,6,8,10,12 SIG_PERT=1e-8 julia lsearch.jl 12 4,4,4,3,3,3,3,3,3,3,3 gbs 0 2 10 xx`).
Laptop: `python3 gbs_exact.py methods/s26_p10_d10_gbs246810_exact.txt 3 2 4 6 8 10` and `python3 ../check_method.py`
on it (1 s).

## 7. Methods stored (`methods/`)

| file | stages | order | depth | schedule | evidence |
|---|---|---|---|---|---|
| `s26_p10_d10_gbs246810_exact.txt` | 26 | classical 10 | 10 | 3 processors (McNaughton schedule in the header; levels up to 5 wide) | exact rationals [X]; `check_method.py` PASS |
| `s28_p10lin_d10_w333333333_gbs46810_k28.txt` | 28 (numerically 27: a_21 = 2.9e-74) | linear 10; classical 4 (check A) | 10 | 3 processors (levels 1,3,...,3) | BigFloat quadratic convergence to 4e-76 [N]; `linear_series.py` PASS; check A: 640-bit Gauss-Newton converges quadratically |

## 8. Checks

- **Check A** (`../../checks/parallel_conj_a/CHECK.md`): own exact code. Confirmed the exact GBS(2,4,6,8,10) file
  (classical order exactly 10 on all 1205 trees, all 1842 of order 11 fail; levels; schedule; citation) and the
  28-stage method (linear order exactly 10 from the stored rationals; quadratic convergence of its own Gauss-Newton).
  Corrections applied: the 28-stage method is reducible to 27 stages (a_21 = 2.9e-74) and has classical order 4;
  "does not contain" -> "need not contain"; the remark on P(10) and P(9) is [H], not [P]. Found the truncated-GBS
  methods (P(9) <= 3, P(11) <= 4, exact; FINDINGS 201), since improved for odd p by FINDINGS 204; Section 5 updated.
- **Check B** (`../../checks/parallel_conj_b/CHECK.md`): own word-based code, exact and modular rank, 320-bit SVD, own
  LM in float64 / Float64x2 / Float64x4. Confirmed the main conclusion (float64 least squares cannot decide linear
  order 12 on 3 processors), the control endpoint values, the stationarity of the float64 endpoints, the
  `gbs_exact.py` GBS(2,...,12) entries, and GBS starts at linear order 10 (19/30 with a slower solver; 9 of them
  polish). Corrections applied: rank exactly 488 with an 81-decade gap after 1.3e-15 S1 at the exact GBS(2,...,12)
  (the "no gap" picture was the rounded point); k28's last nonzero singular value 4.4e-11 S1; extended precision is
  necessary but not shown sufficient (Sections 0, 4.3, 4.4).
