# Structured (quadstruct) search with NonlinearSolve.jl

A Julia port of the parametrization in `../quadstruct.py`, so that the structured search can use
NonlinearSolve.jl `LevenbergMarquardt()` with geodesic acceleration (see
`../../analysis/OPTIMIZATION_LIBRARIES.md`).

**What is ported.** Designs with `rows="pivot"` and `bfree=True`, which are the ones that worked in
calibration (`../QUADSTRUCT.md`). For such a design, x(z) is built as follows:
- each node is fixed, or a parameter shared by its tie group;
- in each row, the free entries are parameters, and the pivot entries solve the stage-order conditions
  $\sum_j a_{ij}c_j^{k-1}=c_i^k/k$, $k\le q_i$;
- $b_i$ is a parameter at the weighted stages and $0$ elsewhere.

The residual is `quadstruct.make_fast`'s: the weighted order conditions of x(z), then $w_D\cdot D(1)$,
then optional bound terms. The Jacobian of the order rows is $J_x(x(z))\,dx/dz$. $J_x$ comes from the
triangular kernel `../reduced_ns/trijac_kernel.jl`; $dx/dz$ and the other rows come from ForwardDiff.

## Files

- `export_design.py DESIGN nstarts seed`: writes to `data/`:
  - the design as JSON;
  - the random starts, the same ones `qs_search.py DESIGN ... seed` draws;
  - reference residuals and Jacobians from `quadstruct.make_fast` at the first 3 starts;
  - the instruction table.
- `qs_eval.jl`: the parametrization and the residual and Jacobian closures (`make_rj`).
- `qs_ns_driver.jl ALG DESIGN SEED k0 k1 outdir [maxiters]`: runs starts $k_0,\dots,k_1-1$.
  - `ALG = geo` is the default LM; `nogeo` turns geodesic acceleration off.
  - At startup it asserts agreement with the Python reference to $10^{-12}$ relative.
  - Its log has the same columns as `qs_search.py` (iterations in place of function evaluations),
    plus the return code.

## Validation (laptop, 2026-12-03)

- **Agreement.** Design `moenius13_fix34_bfreeTrue`, at 3 random starts. The largest relative
  difference from `quadstruct.make_fast` (rkjit + JAX) is $5.5\times10^{-16}$ for the residual and
  $4.0\times10^{-16}$ for the Jacobian.
- **Timing, one laptop core.**

  | | Julia | Python fast path |
  |---|---|---|
  | residual | 0.24 ms | 0.10 ms |
  | Jacobian | 0.53 ms | 0.47 ms |

  The Julia residual also computes $J_x$, because the kernel computes both together, and it allocates
  in `build`. Neither has been optimized.

## Calibration: geodesic LM against MINPACK (workstation, 2026-12-03, 07:52–09:14)

**Setup.**
- Design `moenius13_fix34_bfreeTrue`, starts 0–3999 of seed 1001.
- 8 single-threaded workers on CPUs 17–27, at nice 10 and MemoryMax 3G each.
- Each worker alternates chunks of 25 starts between the Julia driver (NS geo LM, maxiters 8000) and
  `qs_search.py --range` (MINPACK, maxfev 8000) on the same starts. Both arms therefore saw the same
  machine load.
- The run was stopped early, at the manager's request, to free the cores for the 12-stage runs.
- Summary script: `ns_compare.py` (and `ns_summary.py` for the residual distribution).

**Successes on the 1199 starts both arms finished:**

| solver | successes | rate [Wilson 95%] | CPU s per start | CPU s per success |
|---|---|---|---|---|
| NS geo LM | 3 (starts 402, 720, 1115) | 0.25% [0.09, 0.73] | 8.5 | 3.4e3 |
| MINPACK | 1 (start 1101) | 0.08% [0.01, 0.47] | 23.2 | 2.8e4 |

- No start was solved by both. Fisher's exact test (two-sided) gives p = 0.63, so the success rates
  are not distinguishable.
- What is clear is cost: geodesic LM is 2.7 times cheaper per start. On the balance of evidence it
  is the solver for the 12-stage runs.
- All four methods are stored in `../solutions/`: `s13_p9_quadstruct_nsgeo_seed1001_{402,720,1115}.txt`
  and `s13_p9_quadstruct_minpack_seed1001_1101.txt`.

**Final max order residual, NS geo arm** (1232 starts; this is the 13-stage baseline for the 12-stage
runs):

| starts | successes | $<10^{-8}$ | $<10^{-6}$ | $<10^{-4}$ | $<10^{-3}$ | best non-success (max\|coef\|) |
|---|---|---|---|---|---|---|
| 1232 | 3 | 0.2% | 1.0% | 7.6% | 22.2% | $1.6\times10^{-7}$ (306) |

## Reproduce

```bash
cd search/quadstruct_ns
python3 export_design.py moenius13_fix34_bfreeTrue 4000 1001
julia -t 1 --project=ENV qs_ns_driver.jl geo moenius13_fix34_bfreeTrue 1001 0 500 out
python3 ../qs_search.py moenius13_fix34_bfreeTrue 4000 1001 out --range=0,500 --maxfev=8000   # MINPACK, same starts
```

`ENV` is `~/rk_julia/jlenv_ns` on the workstation or `../../analysis/optlib_code/jlenv_ns` on the laptop:
Julia 1.10, NonlinearSolve, ForwardDiff, JSON.

## Workstation scripts

`workstation/` holds the exact scripts used on the workstation. They lived in `~/rk_qs`, next to
copies of `../quadstruct.py`, `../qs_search.py`, `../rkorder.py`, `../rkfast.py` and `../rkjit.py`.
- `alt_worker.sh` and `launch_ns.sh`: the geodesic-LM-vs-MINPACK calibration.
- `stop_ns.sh`: stops that calibration.
- `ns12_worker.sh` and `launch_ns12.sh`: the 12-stage runs.
