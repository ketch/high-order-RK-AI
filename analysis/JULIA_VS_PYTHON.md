# Should the numerical searches move from Python to Julia? (2026-12-03)

Notation: **(s, p)** means s stages and order p, so (11, 8) is the 11-stage order-8 case.
`ZHANG_IDEAS.md` and `RESULTS.md` write their cases the other way round, as (p, s).
In this report, "J" is the Jacobian of the order-condition residuals r. "LM" is
Levenberg–Marquardt. An "iteration" is one evaluation of r, plus one evaluation of J if the step is
accepted.

**Short answer.** Do not switch to Julia. The searches can be made 7–12× faster, but that comes from
changing two things, and neither needs Julia. When I implemented both in Python with numba, it matched
Julia, and in fact ran slightly faster:
1. replace MINPACK's LM with an LM step solved by Cholesky on the normal equations;
2. compute J with a compiled kernel that skips the structural zeros.

For high precision, Julia's MultiFloats is far faster than mpmath. But the project's fixed-point
Python-integer code plus python-flint is close to Julia per operation, and faster for the linear
algebra.

## Setup (measured)

- Hardware: laptop, Apple M3 Max. Each benchmark used 1 core, with other jobs running (load average
  about 4), so timings vary by about 10–30%.
- Python side: Python 3.13.9, JAX 0.5.3, numpy 2.3.4 (Accelerate BLAS), scipy 1.16.2, mpmath 1.3.0,
  numba 0.62.1. In a scratch venv only: gmpy2 2.3.2 and python-flint 0.9.0.
- Julia side: Julia 1.10.10 with OpenBLAS, `-t 1`, `BLAS.set_num_threads(1)`. Packages:
  RungeKuttaToolKit 3.3.0 (commit 5e779e3), MultiFloats 2.3.0, LeastSquaresOptim 0.8.10,
  GenericLinearAlgebra 0.4.2, BenchmarkTools 1.8.0. All went into a scratch project environment. The
  global environment is untouched, but the packages were downloaded into the shared `~/.julia` depot.
- Python runs set `OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1`, `VECLIB_MAXIMUM_THREADS=1`, and
  disabled XLA's multithreaded Eigen.
- Timing methods:
  - Julia: `@belapsed`, the minimum over runs.
  - Python kernels: `timeit`, the minimum of 7 repeats.
  - LM runs: wall clock per start.
- Starting points: the same random starts for every code, from `search.random_start(..., "nodes")`
  with seed 1.
- Correctness: every evaluator agrees with `rkorder.py` (JAX) to a relative error of at most
  2.5e-15 in both r and J. For Zhang's code I matched trees by sorting residual values. The Julia
  port of the Ceres-style LM and its Python port reach the same final residuals on all 6 starts.

Scripts and logs are in the scratch directory
`/private/tmp/claude-503/-Users-user--claude-spares-spare-KgXpub/d70825b8-55af-4722-ae29-24c74b103486/scratchpad/julia_eval/`:
- `prof_lm.py`, `cprof.py`, `prof_reduced.py`: profiles of the current searches;
- `bench_py.py`, `bench_f64.jl`: Float64 evaluator benchmarks;
- `trijac.py`, `trijac.jl`: the triangular Jacobian kernel, in numba and in Julia;
- `lm_py.py`, `lm_julia.jl`: the LM comparisons;
- `hp_py.py`, `hp_jl.jl`: the high-precision benchmarks;
- `cal_small.py`: the small success-rate comparison.

## 1. Where the time goes now (measured)

`search.py` settings: weighted residuals, scipy `least_squares(method="lm")`, `max_nfev=4000`. Three
starts each. Every start used all 4000 evaluations without succeeding.

| case | s per start | residual | Jacobian | rest (MINPACK + scipy) | rest per iteration |
|---|---|---|---|---|---|
| (11, 8) | 3.27 | 10% | 33% | 57% | 0.50 ms |
| (13, 9) | 13.9 | 5% | 28% | 67% | 2.49 ms |
| (12, 9), 2 starts | 10.0 | 6% | 29% | 64% | 1.87 ms |
| reduced (13, 9), 2 starts, 3000 evaluations | 7.8 | 7% | 36% | 51% MINPACK, 7% other | – |
| reduced (11, 8), 2 starts | 2.0 | 13% | 37% | 44% MINPACK, 7% other | – |

The breakdown of the "rest" column comes from cProfile on one (13, 9) start:
- `_minpack._lmder` used 60% of the wall time by itself, excluding callbacks. That is MINPACK's
  unblocked Fortran QR and its `lmpar` loop.
- The scipy and Python wrapper code used about 4%.

For comparison, a LAPACK QR of a 486×91 matrix takes 0.94 ms, and forming JᵀJ + D and solving by
Cholesky takes 0.057 ms.

**The largest cost is MINPACK's linear algebra, not the evaluator and not Python overhead.**

The number of iterations is fixed by the cap: failing starts, which are about 99% of starts, all run
to 4000 evaluations.

A correction to `ZHANG_IDEAS.md`: it says most of the JAX residual time is dispatch overhead. That is
not so here. A trivial jitted call plus `np.asarray` costs 0.005 ms, which is about 5% of the
0.097 ms JAX residual at (13, 9).

## 2. Benchmarks

### Float64 evaluators (ms per call; RKTK = Zhang's RungeKuttaToolKit.jl)

| (s, p) | JAX r | rkfast r | RKTK r | RKTK J | JAX J | rkfast J | triangular r+J, numba | triangular r+J, Julia | RKTK adjoint gradient |
|---|---|---|---|---|---|---|---|---|---|
| (11, 8) | 0.050 | 0.042 | 0.0043 | 0.241 | 0.258 | 0.486 | **0.043** | 0.049 | 0.013 |
| (13, 9) | 0.097 | 0.057 | 0.0116 | 0.908 | 0.947 | 1.91 | **0.158** | 0.181 | 0.038 |
| (12, 9) | 0.101 | 0.055 | 0.0097 | 0.634 | 0.740 | 1.46 | **0.128** | 0.145 | 0.032 |
| (16, 10) | 0.202 | 0.091 | 0.0373 | 4.33 | 3.83 | 9.77 | **0.786** | 0.942 | 0.121 |

Zhang's SIMD residual evaluator was 1.2–1.7× faster than his plain residual.

- **Residual:** RKTK is 5–10× faster than JAX.
- **Jacobian:** RKTK's Jacobian is no faster than JAX's `jacfwd`. It takes a forward pass for each
  entry of A, with dense s×s products, so it does essentially the same work.
- **Triangular kernel.** I wrote a kernel that uses the structure of the problem:
  - stage i depends only on rows ≤ i of A;
  - A is strictly lower triangular.

  It is 5–6× faster than both JAX and RKTK. Written in numba and in Julia, it runs at the same speed,
  and numba was 10–15% faster in these runs.

### One LM run, the same 3 starts, a budget of 4000 evaluations (s per start)

The Ceres-style LM is LeastSquaresOptim's `LevenbergMarquardt`, either in Julia or as a line-by-line
Python port.

| code | (11, 8) | (13, 9) |
|---|---|---|
| scipy MINPACK + JAX (current) | 3.27 | 13.9 |
| Ceres-style LM, Python, JAX J, QR | 4.27 | 12.9 |
| Ceres-style LM, Python, JAX J, Cholesky | 2.17 | 7.5 |
| LeastSquaresOptim (Julia), RKTK J, QR | 2.20 | 8.5 |
| LeastSquaresOptim (Julia), RKTK J, Cholesky | 1.23 | 4.8 |
| LeastSquaresOptim (Julia), triangular J, Cholesky | 0.47 | 1.60 |
| **Ceres-style LM, Python, numba triangular J, Cholesky** | **0.48** | **1.12** |

The Ceres-style LM reached max |r| between 1.7e-6 and 6e-5 at (13, 9). MINPACK reached between 5e-5
and 1e-3 on the same starts. Three starts are too few to say anything about success rates.

**Success-rate check at (7, 6)** (`cal_small.py`). I ran 200 identical starts through both codes:
- MINPACK: 22 successes in 90 s.
- Ceres-style LM with numba J and Cholesky: 26 successes in 32 s.
- Only 7 starts succeeded in both.
- 27 Ceres-style runs ended with a Cholesky failure or a non-finite residual. I counted those as
  failures.

So the two algorithms succeed on different starts. Before the new LM replaces the old one, its cost
per success must be recalibrated at (11, 8) and on the reduced (13, 9) search.

### High precision at (13, 9): one r+J, and the Gauss–Newton linear algebra

All rows are single wall-clock runs of each operation.

| code and precision | r+J | JᵀJ and Jᵀr | solve | singular values or eigenvalues |
|---|---|---|---|---|
| rkfast with mpmath (gmpy2 backend), 64 digits | 2.31 s | 3.05 s | 0.79 s (`lu_solve`) | `mp.svd_r(J)`: 13.0 s |
| rkfast with mpmath, pure-Python backend, 64 digits | 2.43 s | 3.13 s | 0.95 s | – |
| Python fixed-point integers, 212 bits | 0.16 s | 0.48 s | 0.05 s | – |
| Python fixed-point integers, 320 bits | 0.20 s | 0.66 s | 0.06 s | – |
| Python fixed-point integers, 1100 bits | 1.02 s | 5.7 s | 0.41 s | – |
| python-flint, 320 bits | – | **0.039 s** (`fmpz_mat`, exact) / 0.048 s (`arb_mat`) | 0.033 s (`arb_mat`) | `acb_mat.eig(JᵀJ)`: **0.31 s** |
| Julia Float64x2 (about 107 bits) | 1.8 ms triangular / 9.0 ms RKTK | 41 ms | 1.2 ms | `svdvals`: 51 ms |
| Julia Float64x4 (about 212 bits) | 11 ms / 47 ms | 90 ms | 3.0 ms | 185 ms |
| Julia Float64x6 (about 318 bits) | 32 ms / 124 ms | 227 ms | 7.5 ms | 556 ms |
| Julia BigFloat, 333 bits | 78 ms / 199 ms | 1.04 s | 14 ms | 1.98 s |
| Julia BigFloat, 1100 bits | 156 ms / 340 ms | 1.53 s | 35 ms | 11.5 s |

- Measured against mpmath, Julia's MultiFloats are 50–1000× faster for r+J.
- Against the project's fixed-point code at 320 bits, Julia Float64x6 is 6× faster for r+J and 3×
  faster for JᵀJ.
- python-flint does JᵀJ 6× faster than Julia Float64x6, and 25× faster than Julia BigFloat.
- gmpy2 barely speeds up rkfast with mpmath. Its cost is Python object handling, not arithmetic.
- Start-up: Julia took 0.33 s to load the packages and 1.3 s for the first compile. numba took 0.46 s
  to compile, and JAX took 3.9 s at (13, 9).

## 3. Does speed matter? (judgment, using the calibration numbers)

- **For random multistart, the success probability matters more than speed.**
  - The reduced parametrization gave about 40× more successes per CPU-second at (11, 8), more than any
    speedup measured here.
  - A 10× faster LM turns the reduced (13, 9) search from about 43 laptop-core-minutes per success
    into about 5, *if* the success rate per start does not change. That estimate uses my 7.8 s per
    start and the 0.3% rate in `ZHANG_IDEAS.md`.
  - For (12, 9), 10× more starts on the same budget sharpens the statement "no success in N starts".
    It cannot show that no method exists.
- **Speed matters more for high-precision continuation.** The projected search (`PROJECTED.md`,
  `hp_projected.py`) needs at every step:
  - one r+J;
  - a tangent space, from an SVD or eigen-decomposition;
  - about 10 Gauss–Newton retraction iterations.

  With fixed-point Python integers, one retraction iteration costs about 0.9 s at 320 bits
  (measured). With python-flint for the linear algebra, the measured pieces add up to about 0.3 s,
  dominated by r+J. That estimate is not measured end to end. A triangular kernel in Python integers
  would cut r+J further; I did not measure that.

  Rank decisions are where mpmath is slowest: `svd_r` took 13 s. flint's `eig` of JᵀJ took 0.31 s at
  320 bits.
- **Unexplained factor of about 5.** The workstation calibration logged 17.4 CPU-s per (11, 8) start.
  Here, one laptop core with single-thread settings took 3.3 s per start. `ZHANG_IDEAS.md` also lists
  6.0 s per reduced (11, 8) start on the laptop, where I measured 2.0 s. I could not find the cause.
  The candidates are slower cores, threads competing inside a pinned core, or how CPU time was
  counted. I tried to compare runs with and without the thread variables, but that run was blocked
  because it could overload the laptop. One `prof_lm.py 11 8 2 1` run on the workstation would
  settle it. It may be worth as much as the language question.

## 4. Costs (judgment)

**Porting to Julia.**
- The search scripts use JAX `jacfwd` through custom parametrizations: `reduced.py`, `typed.py` and
  the D(1) and bound penalties. In Julia, each of these needs ForwardDiff or hand-written chain rules.
- The project has about 20 search and analysis scripts.
- Two languages means two test suites, and the order-condition conventions must be kept in step.
  RKTK uses unweighted residuals and a different tree order; I had to match trees by value.
- The workstation has no Julia. Installing juliaup there (`curl -fsSL https://install.julialang.org | sh`
  in your home directory) needs your approval.
- The Python route also needs installs on the workstation: numba (and python-flint) in a user venv.
  I did not check what is installed there.

**What Julia offers that Python lacks.**
- Zhang's maintained, generic-type code, especially `ConstrainedRKOCOptimizer` (the KKT incremental
  search) and RKTKRefine.
- MultiFloats with generic linear algebra.

Parallel multistart is one independent process per core in either language, so it gives no reason
to choose.

## 5. Recommendation

**Keep Python, and compile the two hot paths.** Do not switch to Julia fully or partly for now.

1. **`search/rkjit.py`**: the numba triangular kernel, from `trijac.py` in scratch. It provides a
   residual-only function and r+J, tested against `rkorder.py`. Optionally add a numba adjoint
   gradient.
2. **`search/lm.py`**: a Ceres- or Moré-style LM with Cholesky on JᵀJ + D, fail-fast as you prefer:
   - log Cholesky failures and non-finite residuals as such, not as ordinary failures;
   - fall back to QR only if that is logged.
3. **Recalibrate on the workstation with the same seeds**, using the W arm already there:
   - (7, 6), (9, 7) and (11, 8);
   - the reduced (13, 9) search.

   Adopt the new LM only if it costs less per success.
4. **Reduced and typed parametrizations.** Use J_z = J_x(x(z)) · ∂x/∂z, with ∂x/∂z from JAX (it is
   small), and add the D(1) and penalty rows.
5. **High precision.** In `hp_projected.py`, `khashin_family.py` and `mp_type.py`:
   - do JᵀJ, Jᵀr, the solves and the rank decisions with python-flint (`fmpz_mat`, `arb_mat`,
     `acb_mat.eig`);
   - port the triangular kernel to Python integers.
6. **Revisit Julia only if** one of these happens:
   - you want to run Zhang's constrained KKT search (RKTKConstrainedSearch) as is;
   - high-precision r+J becomes the bottleneck after step 5.

   In that case, use RKTK as a standalone tool on tableaux exported as text. Do not port the project.

## Measured vs. judged

**Measured:** everything in the tables and in section 1; the cProfile split; the start-up times; the
(7, 6) success comparison; and that the Julia and Python LM runs give identical final residuals.

**Judged or estimated:**
- the per-success projections;
- the about 0.3 s high-precision retraction estimate, and the claim that a triangular integer kernel
  would help;
- the porting effort;
- the possible causes of the factor-of-5 gap.

The workstation behavior is not measured. The success rates of the new LM beyond (7, 6) are unknown.
