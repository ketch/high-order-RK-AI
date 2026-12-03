# Julia port of the structured2.py parametrization, for NonlinearSolve

This folder lets the structured (Stepanov-type) searches of `../structured2.py` use the project's
default solver: NonlinearSolve.jl `LevenbergMarquardt()` with geodesic acceleration.

## Parametrization

It matches `structured2.System` exactly.
- **Rows of A.** The stage-order equations of row $i$ (trees $|t|\le q_i$) are solved for the pivot
  entries, given the free entries $z$.
- **Pivot plan.** Python computes it once, at a point that satisfies all the structural constraints,
  and exports it.
- **Weights.** $b$ comes from the node-group splits.
- **Residuals,** in this order:
  - the weighted order conditions of $x(z)$;
  - the consistency rows $M_ia_i-r_i$;
  - $D(1)$.
- **Jacobian.** The order rows are $J_x(x(z))\,dx/dz$. $J_x$ comes from the triangular kernel
  (`../reduced_ns/trijac_kernel.jl`) and $dx/dz$ from ForwardDiff. The other rows use ForwardDiff
  directly. Residual-only calls use a separate kernel, so they don't compute a Jacobian.

## Files

- `export_design.py DESIGN nstarts [nref]` writes four files to `data/`:
  - `design_DESIGN.json`: nodes, stage orders, small trees, pivot plan, node groups and offsets;
  - `table_s{s}_p{p}.json`: the instruction table;
  - `starts_DESIGN.txt`: the shared starts, with start $k$ = `System.random_start(default_rng([1,k]))`,
    the same starts as `../calib_lm.py`;
  - `ref_DESIGN.json`: reference values at random $z$ from `default_rng(777)`. For each point it holds
    the residual and Jacobian from the all-JAX path (`res_jax`/`jac_jax`) and from the Python fast path.
- `structured_ns.jl`: `loaddesign`, `build`, `small_fn`, `Kernel`, `resonly!` and `make_fj`.
- `validate.jl DESIGN`: compares $r$ and $J$ with the references, then times `f!` and `j!`.
- `ns_structured_driver.jl DESIGN k0 k1 maxiters outdir [geo|nogeo]`: the calibration and search
  driver. At startup it asserts agreement with JAX to $10^{-12}$.
  - Success means max |residual| $<10^{-9}$, over all residuals.
  - CPU time is process CPU time, from `clock()`.
- `summarize_ns.py DESIGN outdir [scipy_log]` does three things:
  - prints the success rate with Clopper–Pearson intervals and the CPU time per success;
  - rechecks every solution with `rkjit`, including D(1) and the fixed nodes;
  - compares start by start with scipy's results on the same starts.

## Validation (2026-12-03, laptop)

Errors are relative to $\max(1,|\text{ref}|)$, at 5 random $z$ per design.

| design | residual | Jacobian | notes |
|---|---|---|---|
| `stepanov15_p10` | $\le1.2\cdot10^{-14}$ | $\le1.9\cdot10^{-14}$ | 4 points with $|r|\le1.4\cdot10^4$ |
| | $2.0\cdot10^{-12}$ | $2.3\cdot10^{-12}$ | 1 point with $|r|=3\cdot10^8$ |
| `lob13_o12333_q4_seq121434` | $\le7\cdot10^{-15}$ | $\le3.9\cdot10^{-14}$ | 3 points |
| | $8.9\cdot10^{-13}$ | $2.1\cdot10^{-12}$ | 1 point with $|r|=4.5\cdot10^5$ |
| | $1.2\cdot10^{-9}$ | $1.4\cdot10^{-7}$ | 1 point with $|r|=1.3\cdot10^7$, $\max|a_{ij}|=2.7\cdot10^4$ |

The last row is a conditioning effect, not a port error. Against a 256-bit BigFloat evaluation at
the same $z$, the Julia residual is off by $1.4\cdot10^{-9}$ and the JAX residual by $2.5\cdot10^{-9}$.

The pivot plans exported on the laptop and on the workstation are identical. The Lobatto nodes
differ by $10^{-16}$ and the weights by $10^{-14}$, because `numpy` roots and solves differ slightly
between the machines. So the workstation uses its own export, which reproduces the starts of the
earlier `calib_lm.py` run, also made there.

## Timing (laptop, one thread, per call)

| design | Julia `f!` | Julia `j!` | Python `res` | Python `jac` |
|---|---|---|---|---|
| (15,10) | 0.065 ms | 1.57 ms | 0.12 ms | 1.30 ms |
| (13,9) | 0.025 ms | 0.46 ms | 0.13 ms | 0.55 ms |

At (15,10), `j!` breaks down as ForwardDiff $dx/dz$ 0.34 ms, kernel $r+J$ 0.77 ms, and the product
$J_x\,dx/dz$ plus copies for the rest.

## Reproduce

```bash
cd search/structured_ns
python3 export_design.py stepanov15_p10 2400 5
julia -t 1 --project=../../analysis/optlib_code/jlenv_ns validate.jl stepanov15_p10
```

On the workstation (`~/rk_search/search/structured_ns`), with environment `~/rk_julia/jlenv_ns`,
`run_calib_ns.sh` runs geodesic NS on starts 0–1199 (CPU 32) and 1200–2399 (CPU 33), with
`maxiters = 3000`. Results go to `~/rk_search/calib_ns`. Then:

```bash
python3 summarize_ns.py stepanov15_p10 OUTDIR ../calib_lm_stepanov15.txt
```

## Calibration on Stepanov's (15,10) design (2026-12-03, workstation)

- **Starts:** 2400 shared starts, start $k$ from `default_rng([1, k])`. These are the same starts as
  `../calib_lm.py`.
- **Success:** max |residual| $<10^{-9}$ over all residuals.
- **CPU time:** process CPU time per start.
- **Intervals:** 95%, Clopper–Pearson.
- **Logs:** `logs/`. The solutions are stored in `../solutions/s15_p10_struct*_k{k}.txt`.

### All 2400 starts

Geodesic NS ran with `maxiters = 3000` on CPUs 32 and 33, 1200 starts each. Scipy's figures are from
the earlier `calib_lm.py` run.

| solver | successes | 95% interval | CPU-s per start | CPU-s per success |
|---|---|---|---|---|
| NonlinearSolve LM, geodesic | 36 / 2400 = 1.50% | 1.05–2.07% | 4.39 | 293 (95% range 212–417) |
| scipy MINPACK LM (earlier run) | 16 / 2400 = 0.67% | 0.38–1.08% | 9.75\* | 1462\* |

- **Overlap:** on the same starts, 1 start succeeded with both solvers, 35 with NS only and 15 with scipy
  only. Geodesic NS finds more solutions (exact McNemar test, $p = 0.0066$).
- **\*Scipy's CPU times are inflated.** The earlier run shared physical cores, so its times are too high.
  On the 200 starts below, the same scipy runs took 11.63 CPU-s per start in the earlier run and 6.62
  in the clean concurrent run, a factor of 1.76. Scaled by that factor, scipy's full-run figures are
  about 5.5 CPU-s per start and about 830 CPU-s per success. So geodesic NS costs about 2.8 times less
  CPU per success, a rough estimate.

### Clean timing: starts 0–199, run at the same time

NS ran on CPUs 32 and 33, and scipy (`scipy_arm.py`, `max_nfev = 2000`) on CPU 44.

| solver | successes | CPU-s per start | CPU-s per success | starts solved |
|---|---|---|---|---|
| NonlinearSolve LM, geodesic | 3 / 200 | 4.27 | 285 | 0, 122, 196 |
| scipy MINPACK LM | 3 / 200 | 6.62 | 441 | 27, 32, 100 |

Scipy's outcomes on these 200 starts are identical, start by start, to its earlier run. The time per
start is the clean comparison: geodesic NS is 1.55 times cheaper. Three successes each are too few to
compare success rates on this subset.

### Recheck

All 36 NS solutions and the 3 scipy solutions recheck with `rkjit` against every order condition up to
order 10, D(1) and the fixed nodes. The largest value over all 39 is $8.9\cdot10^{-10}$.

The NS solutions are less sharply converged than scipy's: order-10 residuals of
$1.6\cdot10^{-11}$–$8.9\cdot10^{-10}$, against $2\cdot10^{-13}$–$6\cdot10^{-12}$ for scipy. Most NS
successes ended with retcode `MaxIters`. A few Newton or LM polishing steps would reduce their residuals.
Their largest coefficients range from 2.7 to 151.

Peak memory was about 0.9 GB per process, for both the Julia and the Python workers.
