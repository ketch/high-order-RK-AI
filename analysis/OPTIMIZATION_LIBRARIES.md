> **Manager's checks (2026-12-03).** Written by a subagent. I re-ran its summary (`optlib_code/table.py`
> on the logs in `optlib_code/out/`): the success counts match the report. Fisher exact tests (two-sided):
> NonlinearSolve LM 13/150 vs `lm.py` 2/150, p = 0.0061; vs MINPACK 1/150, p = 0.0015; at (s,p)=(11,8)
> 3/120 vs 0/120, p = 0.25 (not significant). Every saved (9,7) solution I rechecked with `search/rkjit.py`
> satisfies all order-7 conditions (weighted residuals 6e-14 to 7e-11). Scripts, logs and the Julia
> environment (Project/Manifest) are in `analysis/optlib_code/`; paths inside the scripts still point
> to the agent's scratch folder. Transtrum–Sethna (arXiv:1201.5885) and Transtrum–Machta–Sethna
> (arXiv:1010.1449) are freely available on arXiv.

# Would an optimization or nonlinear-solver library help the RK searches? (2026-12-03)

Notation: a case is written **(p, s) = (order, stages)**, as in `search/ZHANG_IDEAS.md`, so (7,9) means order 7 with 9 stages. The JuMP cost table is the one exception and is labeled (s, p). Scratch file names use `s{s}_p{p}`. "Success" means max |γ(t) b·Φ(t) − 1| < 1e-10, the test used in `search/RESULTS.md`. "LM" is Levenberg–Marquardt.

All experiments ran on the laptop, one thread per process, at most 2 processes at once. Other jobs were running (load average 4–9 on 14 cores), so wall times carry roughly ±30% noise. Scripts, logs and saved solutions are in
`/private/tmp/claude-503/-Users-user--claude-spares-spare-KgXpub/d70825b8-55af-4722-ae29-24c74b103486/scratchpad/optlib_eval/`
(`out/*.txt` has one line per start; `table.py` makes the summary).

## Short answer

- **One library result clearly helped.** NonlinearSolve.jl's `LevenbergMarquardt()` with its default geodesic acceleration succeeded on 13 of 150 shared random starts at order 7 with 9 stages. Our LM variants on the same starts got 1/150 (scipy MINPACK), 2/150 (`search/lm.py` + `rkjit`), and 1/150 (my port of geodesic acceleration into `lm.py`).
  - Fisher exact p = 0.006 against `lm.py` and p = 0.0015 against MINPACK.
  - With geodesic acceleration turned off, the same NonlinearSolve solver got 0/150.
  - At order 6 with 7 stages the differences are within noise. At order 8 with 11 stages the counts are too small to say anything (3/120 against 0/120, p = 0.25).
- **Ipopt (through JuMP or CasADi) is not useful for the random search as posed.**
  - Ipopt refuses the order conditions as equality constraints: it stops with `Not_Enough_Degrees_Of_Freedom`, because there are more equations than unknowns.
  - As bounded least squares it did no better than LM at order 6, and it was slower per start.
  - With the low-order trees as equality constraints (a crude version of Zhang's incremental idea), it got 0/60.
  - It is double precision only.
- **Bound constraints did not help** in these tests (scipy TRF, LeastSquaresOptim, Ipopt).
- **Homotopy continuation is not a practical search tool for these overdetermined systems.** It might help with narrow questions about the known 5-dimensional (13-stage, order-9) family. I did not test this; it is judgment.

## Options considered (judgment unless marked measured)

(a) **Constrained feasibility with Ipopt.** Minimize a regularizer subject to r(x) = 0.
- Measured: Ipopt (3.14.19 in CasADi; 3.14.20 via Ipopt_jll) returns `Not_Enough_Degrees_Of_Freedom` at once on (p,s) = (6,7): 37 equations, 28 unknowns. Every case in this project is overdetermined, so this formulation cannot be used directly.
- Even if a square subset were imposed, the constraint Jacobian is rank-deficient at solutions. That violates the constraint qualification (LICQ) that Ipopt's theory assumes.
- Workable variants are least squares with bounds, or a slack formulation r(x) = u with ½‖u‖² as objective. The slack version has the same solutions as plain least squares.

(b) **Incremental KKT (Zhang) vs. a general NLP solver.**
- Read: `ConstrainedRKOCOptimizer` (RungeKuttaToolKit.jl v3.3.0, lines 1236–1420) is not Ipopt. Each step solves the full KKT system by a symmetric eigendecomposition, skipping eigen-directions that do not reduce the KKT residual, which is what handles rank deficiency. Steps are accepted by a Pareto filter on (constraint residual, objective residual).
- RKTKConstrainedSearch's message says "IPOPT iterations", but the code calls this optimizer, not Ipopt.
- Measured: my crude Ipopt analogue (orders < p as equalities, order p in the objective) got 0/60 at (6,7). The median final max residual was 0.14.
- Judgment: if the incremental idea is tried, port Zhang's 120-line optimizer rather than wrapping Ipopt.

(c) **Trust-region and geodesic LM variants.** This is where the measurable gain was; see below.
- LeastSquaresOptim.jl (LM and dogleg), NonlinearSolve.jl (LM, LM without geodesic acceleration, TrustRegion) and scipy TRF were tested.
- Ceres was not tested. It also offers LM and dogleg with bounds, but it is C++ and would need custom bindings. Judgment: nothing in these results suggests it would beat NonlinearSolve's geodesic LM.

(d) **Bound constraints.**
- Measured at (6,7) with |x| ≤ 20: TRF 3/60; LeastSquaresOptim LM 10/60 bounded vs 11/60 unbounded; Ipopt 4/60 bounded vs 8/60 with bound 10⁶.
- Bounds stop the coefficients from growing, but they did not turn drifting starts into successes.

(e) **Manifold continuation and projection** (for example, making a stage vanish on the 5-dimensional (9,13) family).
- No general library does "minimize φ on {r = 0}" in high precision with a rank-deficient, overdetermined r. Manopt.jl needs a manifold given by a retraction, which is exactly what `projected.py` builds by hand.
- The useful library contribution is generic number types. Measured: NonlinearSolve's `GaussNewton()` and `LevenbergMarquardt()` run in BigFloat with ForwardDiff Jacobians.
  - Starting from a Float64 (7,9) solution (max residual 5.9e-14), GaussNewton reached max residual 1.4e-72 in 8 steps at 256 bits (3.9 s including compilation).
  - LM reached 3.6e-71 in 42 steps (2.1 s on the second call).
- So a high-precision retraction or polish can come from a library. The tangent-space step and the rank decisions still need project code. `rkfast.Evaluator` with mpmath already gives exact Jacobians.

(f) **Homotopy continuation** (HomotopyContinuation.jl, Bertini). Not installed or tested; judgment.
- These tools need square systems. An overdetermined system is first replaced by random linear combinations, a "randomized" system, and the solutions are then filtered.
- For (9,12), 78 random combinations of conditions of total degree up to 9 have a Bézout bound of up to 9⁷⁸ ≈ 10⁷⁴ paths (my arithmetic). A total-degree or polyhedral solve is out of the question.
- Positive-dimensional sets also need witness sets: one extra random linear equation per dimension.
- The one plausible use is local. Start from a known point of the 5-dimensional (9,13) family and use monodromy (Duff et al., arXiv:1609.08722) to collect witness points on its irreducible component. Then a parameter homotopy that moves one slice to {b₁₃ = 0} sends every witness point to a point of the component with b₁₃ = 0, or to infinity.
- If the witness set were complete (checked by a trace test), every path going to infinity would be strong evidence that b₁₃ → 0 forces unbounded coefficients. This works only if the component's degree is modest, which is unknown.
- Bertini's adaptive multiprecision would fit the ill-conditioning better than HomotopyContinuation.jl's double-precision tracking.
- HomotopyContinuation.jl paper: arXiv:1711.10911.

## Experiments

**Setup.**
- Random starts are `search.py`'s `random_start(..., "nodes")`, generated once per case and shared by every arm: seeds 101/102/103 for (6,7)/(7,9)/(8,11).
- Weighted residuals throughout, at most 4000 iterations or function evaluations, tolerances 1e-15 where the API allows.
- My Julia residual uses the `rkfast` instruction table exported to JSON. At random points it agrees with `rkfast` to relative error ≤ 1.7e-14.
- Every saved Julia success was rechecked in Python with both `rkfast` and the JAX `rkorder`. They agree.

**Arms.**
- `scipy-LM`: `search.py` settings (MINPACK + JAX Jacobian).
- `lm.py`: the project's Cholesky LM + `rkjit.TriJac`, as the coordinator asked. A Cholesky failure (`LinAlgError`) is counted as a failure: 15 of 200 starts at (6,7).
- `lm.py+geo`: my prototype that adds NonlinearSolve's geodesic step (h = 0.1, α = 0.75) to `lm.py`.
- `LSO`: LeastSquaresOptim LM / dogleg with a ForwardDiff Jacobian.
- `NS-LM`: NonlinearSolve `LevenbergMarquardt()` defaults (geodesic acceleration on, uphill steps with b = 1, Jacobian reuse on for n ≥ 16).
  - `NS-LM fast` is the same solver given the hand-written triangular Jacobian kernel copied from the Julia-vs-Python agent's `trijac.jl`. This makes evaluation cost comparable to `lm.py`+`rkjit`.
  - Ablations: `nogeo` (geodesic off), `noreuse`, `nouphill` (b = 0).
- `Ipopt`: min ½‖r‖², |x| ≤ B, exact Hessian. Run through CasADi (symbolic expression graph) or JuMP (nonlinear expressions), with tol 1e-16 and max_iter 3000.

**Results** (Wilson 95% intervals on the success rate):

| (p, s) | arm | starts | successes | rate [95% CI] | wall s / success |
|---|---|---|---|---|---|
| (6,7) | scipy-LM | 200 | 22 | 11% [7, 16] | ~5 |
| (6,7) | lm.py + rkjit | 200 | 30 | 15% [11, 21] | 1.2 |
| (6,7) | lm.py + geo (prototype) | 200 | 21 | 10.5% [7, 16] | 2.0 |
| (6,7) | NS-LM fast | 200 | 34 | 17% [12, 23] | 0.9 |
| (6,7) | NS-LM (ForwardDiff) | 60 | 12 | 20% [12, 32] | 1.1 |
| (6,7) | NS-LM nogeo | 60 | 3 | 5% [2, 14] | 2.3 |
| (6,7) | NS TrustRegion | 60 | 5 | 8% [4, 18] | 5.0 |
| (6,7) | LSO LM / LSO LM, \|x\|≤20 / LSO dogleg | 60 each | 11 / 10 / 2 | 18% / 17% / 3% | 1.1 / 0.8 / 5.7 |
| (6,7) | scipy TRF, \|x\|≤20 | 60 | 3 | 5% [2, 14] | 24 |
| (6,7) | Ipopt (CasADi), B = 20 / B = 10⁶ | 60 each | 4 / 8 | 7% / 13% | 11.5 / 5.3 |
| (6,7) | Ipopt (JuMP), B = 20 | 60 | 6 | 10% [5, 20] | 14 |
| (6,7) | Ipopt, orders < 6 as equalities | 60 | 0 | 0% [0, 6] | — |
| (7,9) | scipy-LM | 150 | 1 | 0.7% [0.1, 3.7] | 174 |
| (7,9) | lm.py + rkjit | 150 | 2 | 1.3% [0.4, 4.7] | 20 |
| (7,9) | lm.py + geo (prototype) | 150 | 1 | 0.7% [0.1, 3.7] | 48 |
| (7,9) | **NS-LM fast** | 150 | **13** | **8.7% [5.1, 14.3]** | **5.3** |
| (7,9) | NS-LM (ForwardDiff) / noreuse / nouphill | 150 each | 13 / 14 / 14 | 9% | 10–11 |
| (7,9) | NS-LM nogeo | 150 | 0 | 0% [0, 2.5] | — |
| (8,11) | scipy-LM | 60 | 0 | 0% [0, 6] | — |
| (8,11) | lm.py + rkjit | 60 | 0 | 0% [0, 6] | — |
| (8,11) | NS-LM (ForwardDiff) / NS-LM fast | 60 each | 2 / 1 | 3% / 2% | 106 / 86 |

**Checks on the NS-LM successes at (7,9).**
- The 14 `noreuse` solutions have distinct node vectors.
- After at most 300 extra MINPACK evaluations, 11 of 14 polish to max residual ≤ 1e-14.
- Three (starts 5, 93, 123) stay at 3e-12 to 8e-11 and have c₂ ≈ 1–5 × 10⁻⁴. They may be near-degenerate. Even without them, NS-LM has 10–11 successes against 1–2.
- At (8,11), start 18 also has c₂ ≈ 2e-4 and does not polish below 4e-11. Start 37 polishes to 1.5e-14.

**Modeling cost in JuMP** (measured; JuMP 1.32.1, MathOptInterface 1.56.0, objective ½‖r‖² built with JuMP ≥ 1.15 nonlinear expressions from the instruction table):

| (s, p) | build | expanded objective tree (nodes) | first `optimize!` setup | ms per Ipopt iteration |
|---|---|---|---|---|
| (7,6) | 0.6 s | 5.8e3 | 0.3 s | 0.4 |
| (11,8) | 0.6 s | 3.2e5 | 0.5 s | 6.4 |
| (12,9) | 0.6 s | 1.6e6 | 1.1 s | 21 |
| (16,10) | 0.8 s | 2.7e7 | 13.3 s | 198 |

- JuMP does not share common subexpressions across the nonlinear tree. The Φ recursion is expanded, so the cost per iteration grows quickly.
- An LM step with a full Jacobian at (13,9) costs a few ms (`ZHANG_IDEAS.md`).
- A lifted formulation (Φ entries as auxiliary variables with quadratic constraints) would avoid the expansion. I did not build it.
- CasADi's SX graph keeps shared nodes. At (6,7) it ran about 0.25 ms per Ipopt iteration.

## Analysis

1. **What helps is NonlinearSolve's geodesic-accelerated LM.** Swapping one standard LM for another (MINPACK, LeastSquaresOptim / `lm.py`, NonlinearSolve without geodesic acceleration) changes which starts succeed. Starts in common are few: at (6,7), `scipy-LM`, `LSO` and `Ipopt` succeeded on nearly disjoint sets of starts. But it does not clearly change the rate.
   - Geodesic acceleration (Transtrum & Sethna, arXiv:1201.5885, Sec. 3) adds a second-order correction along the LM direction and rejects steps where that correction is large. In the Transtrum–Sethna framework it is aimed at the slow canyon-following that precedes parameter drift, which matches our failure mode.
   - The ablation shows the gain needs geodesic acceleration: 0/150 without it. Uphill steps and Jacobian reuse are not needed: 14/150 with each turned off.
   - But my port of the geodesic step into `lm.py` did not reproduce the gain (1/150). So it depends on how the step interacts with NonlinearSolve's damping, which follows Transtrum–Sethna: D = largest diag(JᵀJ) seen so far, λ × 2 on rejection and ÷ 3 on acceptance, λ₀ = 1. I did not isolate which part matters.
2. **The gain at (7,9) is about 4× per wall-second over `lm.py` at equal evaluation cost.** That is 5.3 against 20 s per success, from 13 and 2 successes, so the ratio is uncertain by at least a factor of 2.
   - Whether it carries over to (8,11) and (9,13) is not established: 3/120 against 0/120 at (8,11).
   - The calibration rates in `ZHANG_IDEAS.md` (0.9% at (8,11)) imply about 300 starts per arm to see a factor-of-4 difference there. That is roughly 10 minutes per arm with the fast kernel, beyond this session's limits.
3. **Ipopt's strengths do not fit this problem.** Ipopt is built for sparse problems with inequality constraints and feasible square or underdetermined equality sets. Here the order conditions are overdetermined, the Jacobian is dense and rank-deficient, and success means zero residual, which favors Gauss–Newton/LM. Ipopt's exact Hessian of ½‖r‖² adds Σ rᵢ∇²rᵢ terms, which may be why it needed thousands of iterations: its (6,7) successes reached 1e-12 only near max_iter (judgment).
4. **High precision.** Ipopt, CasADi's Ipopt and Ceres are Float64 only. NonlinearSolve worked in BigFloat (measured above). LeastSquaresOptim was not tested in BigFloat.

## Recommendation

- **Random and structured search (Float64).** Use NonlinearSolve.jl `LevenbergMarquardt()` with default geodesic acceleration and the triangular Jacobian kernel. This is a small Julia driver; `run_ns_fast.jl` in the scratch directory is about 40 lines.
  - Judgment: it should drop into `reduced_search.py`- and `structured.py`-style parametrizations, since those only change the residual function. Calibrate first.
  - If Julia is unwanted, the alternative is to reproduce NonlinearSolve's damping plus geodesic step exactly in Python. My partial port did not reproduce the gain, so this is not a quick win.
- **High-precision refinement and retraction.** NonlinearSolve `GaussNewton()` in BigFloat is a ready alternative to hand-written Newton. The project's `rkfast`/mpmath code already does this, so the gain there is small.
- **Do not adopt** JuMP/Ipopt, CasADi, scipy TRF, or bound constraints for the search. Do not pursue global homotopy continuation.
- **Licensing.** All tested tools are free:
  - JuMP: MPL-2.0. NonlinearSolve and LeastSquaresOptim: MIT. CasADi: LGPL-3.0.
  - Ipopt: EPL-2.0 (printed in its banner). MUMPS: CeCILL-C.
  - KNITRO is commercial and not considered. To my knowledge HSL's MA27/MA57 solvers for Ipopt are free for academic use, but I did not check.
- **Workstation installation** (not done there):
  - juliaup → Julia 1.10 or later, then `Pkg.add(["NonlinearSolve", "JSON"])` in a project environment.
  - On the laptop, precompiling NonlinearSolve and its 89 dependencies took 187 s with 1 task. JuMP + Ipopt took 35 s. Ipopt_jll ships binaries.
  - Note: package sources went into the default depot `~/.julia/packages` on the laptop. The environments themselves are in the scratch directory. To avoid touching `~/.julia` at all, set `JULIA_DEPOT_PATH`.

## Next experiment

1. **Calibrate NS-LM fast at (8,11)**: 300 starts, 2 cores, about 10 minutes. Run `lm.py` + rkjit on the same 300 starts. If the success-rate ratio is ≥ 3 with p < 0.01, go on to the next step.
2. **(9,13)**: 300–600 starts with both arms, the cheapest case where the plain search has never succeeded (0/664 in `RESULTS.md`).
3. **In parallel, try the reduced (Khashin) parametrization with NS-LM**, since `reduced_search.py` already gives 12.6% at (8,11).
4. **Only after that, (9,12).**

## Measured vs. judged

**Measured** (this session, laptop):
- all success counts and wall times in the tables;
- the Ipopt degrees-of-freedom refusal;
- the JuMP build, setup and per-iteration costs;
- the BigFloat refinement;
- the polishing checks;
- package versions: Julia 1.10.10, NonlinearSolve 4.32.0 (NonlinearSolveFirstOrder 2.10.0), LeastSquaresOptim 0.8.10, ForwardDiff 1.5.0, JuMP 1.32.1, Ipopt.jl 1.17.0, Ipopt_jll 3.14.20, CasADi 3.8.2 (Ipopt 3.14.19, MUMPS 5.8.2), scipy 1.16.2, JAX 0.5.3, numba 0.62.1.

**Read:**
- Zhang's `ConstrainedRKOCOptimizer` source;
- the NonlinearSolve source: LM defaults, the geodesic step, uphill acceptance.

**Judged:**
- why geodesic LM helps;
- why Ipopt underperforms;
- that a lifted JuMP formulation would avoid expression blow-up;
- all homotopy-continuation statements, including the use of monodromy on the (9,13) family;
- Ceres and HSL statements;
- whether the gain transfers to (8,11) and beyond (not established).

**Not accessible / would help:**
- Transtrum, Machta & Sethna, *Geometry of nonlinear least squares with applications to sloppy models and optimization*, Phys. Rev. E 83, 036701 (2011), on parameter "evaporation" (drift to infinity). I did not read it in this session.

## Follow-up (2026-12-03): does geodesic acceleration really help? 11 stages, order 8

In this section cases are written **(s, p) = (stages, order)**, as in the file names. Code, logs, saved solutions and summaries are in `analysis/optlib_code/followup/`:
- `ns_driver.jl`: NonlinearSolve LM with the triangular Jacobian kernel. `geo` is `LevenbergMarquardt()` with default settings (geodesic acceleration on); `nogeo` is the same with `disable_geodesic = Val(true)`.
- `lmpy_driver.py`: `search/lm.py` (Cholesky) + `search/rkjit.TriJac`.
- `summarize.py`: tables, Fisher tests, and rechecks of the saved solutions.
- `run_ws.sh`: workstation runner, one pinned single-threaded process per CPU.
- `out/s11_p8/`: the logs for this run.

**Setup.**
- 300 shared starts: `search.py` `random_start(..., "nodes")`, seed 103, from `gen_starts.py`. The first 60 are the starts used in the first comparison above, so the counts below include, not add to, the earlier 60.
- At most 4000 iterations, weighted residuals, success = max residual < 1e-10.
- Laptop, one thread per process, 2 processes at a time. The machine was heavily loaded by other jobs (load average 19–24 on 14 cores), so wall times are inflated and noisy.
- Process CPU time comes from `/usr/bin/time -p` and includes Julia compilation (about 10 s) or numba JIT.

| arm | starts | successes | rate [95% CI] | wall s / success | process CPU s / success |
|---|---|---|---|---|---|
| NonlinearSolve LM, geodesic on | 300 | 7 | 2.3% [1.1, 4.7] | 94 | 64 |
| NonlinearSolve LM, geodesic off | 300 | 0 | 0% [0, 1.3] | — (324 s total) | — (223 s total) |
| `lm.py` + rkjit | 300 | 0 | 0% [0, 1.3] | — (202 s total) | — (146 s total) |

**Statistics.**
- Fisher exact (two-sided), geodesic on vs. each other arm: p = 0.015.
- Neither other arm succeeded, so the ratio has no finite point estimate. With 0/300, the upper 95% limit for either rate is 1.3%.
- **The coordinator's threshold for moving to (13,9) (≥ 3× and p < 0.01) is not met: p = 0.015.**
- Calibration rates from `ZHANG_IDEAS.md` (MINPACK 9/1000 at this case) predict about 2.7 successes per 300 starts. So 0/300 for `lm.py` is low but not out of line (judgment).
- Stop reasons:
  - Geodesic on: 284 hit the iteration limit, 16 stopped as stalled.
  - Geodesic off: 87 hit the limit, 213 stalled. Without geodesic acceleration the solver gives up early.
  - `lm.py`: 5 Cholesky failures.

**Rechecks of the 7 solutions** with `rkjit`, then at most 300 MINPACK evaluations:

| start k | max residual (rkjit) | max \|coef\| | c₂ | after polish |
|---|---|---|---|---|
| 37 | 2.5e-12 | 4.3 | 3.2e-3 | 2.4e-14 |
| 87 | 2.1e-13 | 12.9 | 3.0e-3 | 2.7e-15 |
| 127 | 6.3e-13 | 7.8 | 3.0e-4 | 4.6e-15 |
| 132 | 1.7e-12 | 3.9 | 2.5e-3 | 4.4e-15 |
| 183 | 5.2e-13 | 6.9 | 1.8e-3 | 2.4e-15 |
| 237 | 1.4e-12 | 12.5 | 1.2e-3 | 1.1e-14 |
| 287 | 2.1e-12 | 7.5 | 3.0e-2 | 1.4e-14 |

- 4 of 7 polish below 1e-14. The other 3 reach 1.1e-14 to 2.4e-14, which is about the double-precision floor for residuals weighted by γ(t). None stalls far above it, unlike three of the 9-stage order-7 solutions in the first comparison.
- Every solution has small c₂: 3e-4 to 3e-2. That small c₂ is common to the solutions this solver finds is an observation; whether it means anything is not known.

### Reduced (Khashin) parametrization, 11 stages, order 8

`ns_reduced_driver.jl` ports `search/reduced.py`'s `build` to Julia and uses the same residual vector: order conditions, D(1), and the bound penalty max(0, |x| − 50).
- At the first start it agrees with the JAX `make_reduced_residual` to relative error < 1e-12, in both the residual and the Jacobian; the driver checks this when it starts.
- Jacobian: the triangular kernel times dx/dz from ForwardDiff for the order rows, and ForwardDiff for the other rows.
- At most 3000 iterations.
- Comparison arm: `search/reduced_search_fast.py --solver=minpack --maxfev=3000`, the project's MINPACK search with `rkjit`, on the same starts (seed 7, `reduced_search.start`).
- Success as in `reduced_search.py`: max order residual and max |D(1)| both < 1e-10.
- 150 starts per arm. Logs are in `out/reduced_s11_p8/`.

| arm | starts | successes | rate [95% CI] | wall s / success | process CPU s / success |
|---|---|---|---|---|---|
| NonlinearSolve LM, geodesic on | 150 | 29 | 19.3% [13.8, 26.4] | 10.2 | 7.4 |
| MINPACK (`reduced_search_fast.py`) | 150 | 21 | 14.0% [9.3, 20.5] | 26.3 | 22.4 |
| NonlinearSolve LM, geodesic off | 150 | 0 | 0% [0, 2.5] | — | — |

- Fisher exact test, geodesic on vs. MINPACK: p = 0.28. The success rates are not distinguishable.
- 13 starts were solved by both, 16 only with geodesic on, 8 only by MINPACK.
- The CPU time per success is about 3× lower with geodesic on. But the two arms compute dx/dz differently (ForwardDiff vs. JAX), and the MINPACK process spent 82 s in system time. So this time ratio is not a clean comparison of solvers (judgment).
- All 29 saved solutions pass the recheck with `rkjit` and D(1): worst residual 4.8e-11. Max |coef| ranges from 1.4 to 50.0; several sit at the edge of the bound penalty.

### What the follow-up shows

1. **The ablation is consistent and strong, but it overstates the gain.** Inside NonlinearSolve, turning geodesic acceleration off gave 0 successes in every case tried (0/150, 0/300, 0/150). Without it, NonlinearSolve's LM stops early ("stalled") on most starts. So "geodesic on vs. off" mostly shows that NonlinearSolve's LM needs geodesic acceleration. It does not show that geodesic acceleration beats other LM codes.
2. **Against the project's own LM codes**, NonlinearSolve with geodesic acceleration:
   - beat them clearly at 9 stages, order 7 (13/150 vs. 1–2/150, p ≤ 0.006);
   - beat them less clearly at 11 stages, order 8 (7/300 vs. 0/300, p = 0.015);
   - was indistinguishable from MINPACK in the reduced parametrization at 11 stages, order 8 (29/150 vs. 21/150, p = 0.28).
   
   In the reduced parametrization the structure is what pays: 14–19% against 2.3% in the full parametrization.
3. **The (13,9) step is not triggered by the agreed threshold** (p = 0.015 > 0.01). The scripts for it are ready:
   - `gen_starts.py` has already written 600 starts in `data/starts_s13_p9.txt` (seed 109).
   - Command: `JULIA=~/.juliaup/bin/julia JLENV=~/rk_julia/jlenv_ns RK_SEARCH=<project>/search ./run_ws.sh "<cpus>" 13 9 600 50 "geo lmpy" out/s13_p9`.
   - It was tested on the laptop with a stand-in for `taskset`; outputs were identical to the direct runs.
   - Judgment: given points 1–2, the more informative (13,9) experiment is **geodesic LM vs. MINPACK in the reduced parametrization**. That is where both methods succeed at useful rates, and the reduced search had found (13,9) methods (2/670 in `ZHANG_IDEAS.md`). For that, `ns_reduced_driver.jl` would need a `run_ws.sh` variant; this is not written yet.

## Follow-up (2026-12-03): (s, p) = (13, 9), reduced (Khashin) parametrization, geodesic NonlinearSolve LM vs. MINPACK

**Purpose.** This run checks the manager's choice of NonlinearSolve's geodesic-accelerated LM as the default solver; it is not a pass/fail gate. It also estimates the cost per success at (13,9).

**Setup.**
- Workstation CPUs 19, 22, 24, 28, 29, 30, 31: one CPU per pair of single-threaded workers, pinned with `taskset`, nice 10. Run 2026-12-03, 06:59–08:59.
- 3000 shared reduced starts: `gen_reduced_starts.py 13 9 3000 913`, i.e. `reduced_search.start` with `default_rng(913)`.
- Code: `followup/reduced_ws/`.
  - `ns_reduced_worker.jl` and `minpack_reduced_worker.py` are long-lived workers that take start indices from a FIFO.
  - `run_ws_reduced.sh` gives start k to CPU k mod 7. On each CPU the two solvers alternate start by start: geodesic first for even k, MINPACK first for odd k. So changes in machine load (load average 50–75) hit both arms equally.
- Both workers check their residual and Jacobian against `reduced.make_reduced_residual` (JAX) at the first start before running.
- Residual vector, same in both arms: order-9 conditions of x(z) (486 trees), D(1), and the bound penalty max(0, |x| − 50).

| | NonlinearSolve arm ("geo") | MINPACK arm |
|---|---|---|
| Solver | `LevenbergMarquardt()` defaults (geodesic acceleration on) | scipy `least_squares(method="lm")` |
| Budget | at most 3000 iterations | at most 3000 function evaluations, tolerances 1e-15 |
| Order-condition Jacobian | Julia triangular kernel J_x(x(z)) | `rkjit` (numba) J_x(x(z)) |
| dx/dz, D(1) and bound rows | ForwardDiff | JAX `jacfwd` |

- The MINPACK arm is the same code as `search/reduced_search_fast.py`. Both arms form the same matrix product J_x · dx/dz with forward-mode derivatives.
- Measured cost per Jacobian: about 6.4 s over about 1150 Jacobian evaluations for geo, against about 10 s over about 2700 Jacobians plus 3000 residuals for MINPACK. So the arms are comparable in cost per evaluation.
- CPU times are per-start process CPU (Julia `clock()`, Python `time.process_time()`). They exclude worker start-up.
- Peak resident memory per worker, read from `ps` mid-run: about 0.8 GB (Julia) and 0.64 GB (Python). Workers got a 4 GiB address-space cap with `prlimit` during the run; `run_ws_reduced.sh` now sets `ulimit -v` at launch.

**Results** (`out/s13_p9_reduced/summary.md`; all 3000 starts finished in both arms):

| arm | successes / starts | rate [Wilson 95% CI] | CPU s / start | CPU s / success |
|---|---|---|---|---|
| NonlinearSolve LM, geodesic on | 5 / 3000 | 0.17% [0.07, 0.39] | 6.4 | 3850 |
| MINPACK (rkjit reduced search) | 2 / 3000 | 0.07% [0.02, 0.24] | 9.9 | 14900 |

- With independent flat Beta(1,1) priors, the posterior probability that the geodesic arm has the higher success rate is **0.86**.
- The two arms solved disjoint sets of starts. Geodesic: 859, 905, 1634, 2100, 2715. MINPACK: 2433, 2504.
- Median final max order residual over all starts: 1.9e-4 (geodesic) vs. 1.1e-3 (MINPACK).
- 84% of the geodesic runs ended with a coefficient at the bound-penalty edge (|x| ≥ 49.9), against 31% for MINPACK. The geodesic arm pushes against the bound much more often.
- Stop reasons:
  - Geodesic: 2981 hit the iteration limit, 19 stalled.
  - MINPACK: 2983 hit the evaluation limit, 17 stopped on a tolerance.
- The CPU-per-success ratio, about 3.9×, rests on 5 and 2 successes, so it is very uncertain.

**Rechecks of the 7 solutions** on the workstation. Each was checked with `rkjit` on the full order-9 residual, plus D(1), then given at most 300 MINPACK evaluations of polishing.

| solution (start k) | max order res | max D(1) | max \|coef\| | after polish | node structure |
|---|---|---|---|---|---|
| geo 859 | 4.0e-11 | 7.6e-13 | 50.0 | 2.9e-13 | c₄ = c₅ = 2c₃ (0.7361) |
| geo 905 | 1.4e-11 | 4.9e-13 | 49.8 | 2.2e-13 | c₄ = c₅ = 2c₃ (0.7000); c₁₀ = 1.0042 |
| geo 1634 | 5.9e-12 | 4.9e-13 | 16.8 | 6.4e-14 | c₄ = c₅ = 2c₃ (0.7628) |
| geo 2100 | 6.1e-11 | 1.2e-11 | 18.8 | 1.9e-12 | c₉ = c₁₀ (0.4328) |
| geo 2715 | 1.0e-11 | 1.2e-12 | 50.0 | 3.9e-14 | c₉ = c₁₀ (0.4036), c₇ = c₁₂ (0.9198); b₆ = 0 |
| MINPACK 2433 | 1.8e-14 | 3.2e-16 | 4.2 | 1.8e-14 | c₉ = c₁₀ (0.4211); b₃ = b₄ = 0 |
| MINPACK 2504 | 2.1e-14 | 6.4e-16 | 2.2 | 1.7e-14 | c₄ = c₅ = 2c₃ (0.7623) |

- All 7 have b₂ = 0, c₂ = 1 and c₁₃ = 1.
  - b₂ = 0 and c₂ = 1 are imposed by the parametrization.
  - c₁₃ = 1 is not imposed, but it holds to the residual level in every solution.
- In the c₄ = c₅ = 2c₃ group, |c₄ − 2c₃| is below 1e-11 in all four solutions.
- The MINPACK solutions reach residuals near 1e-14 with small coefficients (2.2 and 4.2).
- Four of the five geodesic solutions end at 1e-11 to 6e-11 and polish further. Solution 2100 polishes only to 1.9e-12, and three geodesic solutions have coefficients at the bound edge of about 50.
- I have not checked whether any of these lie on the known Khashin or Moenius families. That is left to the manager's family check.

**Solution files.** On the workstation, in rkjit layout (strictly lower part of A row by row, then b; 91 numbers, one per line):
- `~/rk_optlib/followup/out/s13_p9/rsol_geo_s13_p9_k{859,905,1634,2100,2715}.txt`
- `~/rk_optlib/followup/out/s13_p9/rsol_minpack_s13_p9_k{2433,2504}.txt`

Copies are in `analysis/optlib_code/followup/out/s13_p9_reduced/`, with all logs.

**Reading** (judgment):
- At (13,9) in the reduced parametrization the evidence leans toward the geodesic solver: higher success rate with posterior probability 0.86, and about 35% less CPU per start. That is consistent with keeping it as the default.
- It is not strong evidence, because there are 5 and 2 successes.
- The two solvers found disjoint solutions, with different node patterns in part. That supports the manager's note to keep MINPACK as an occasional second arm.
- Cost per success at (13,9) in this parametrization is about 1.1 CPU-hours with the geodesic solver.

**Incidents.**
- The workers were launched with `nohup` but without `setsid`, from an ssh command that I later stopped. They survived both the ssh session ending and the laptop's power-off at about 07:34.
- After the run, the controller shell printed `unexpected EOF` at line 53 after its final message. I had overwritten the running script in place at about 07:47, then restored its original bytes. Because bash reads scripts incrementally, this most likely confused its final read. All 3000 starts per arm completed and the worker stderr files contain no errors.
