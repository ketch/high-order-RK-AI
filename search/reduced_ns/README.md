# (9,12) reduced search with NonlinearSolve.jl LM (geodesic acceleration)

This folder holds the exact code of the (9,12) search started on 2026-12-03 on the workstation (in
`~/rk_reduced/ns` there).

**Parametrization.** The same as `../reduced.py`:
- $b_2=0$;
- $C(2)$ at stages $\ge3$;
- Khashin's level-3 formula for $a_{k3}$;
- $c_2=1$.

**Residuals.** The weighted order conditions of $x(z)$, $D(1)$, and $\max(0,|x|-50)$.

**Solver.** NonlinearSolve.jl `LevenbergMarquardt()` with geodesic acceleration, which is the project
default. It runs with `maxiters = 3000` and tolerances $10^{-15}$. The order-condition Jacobian is
$J_x(x(z))\,dx/dz$, using the triangular kernel and ForwardDiff.

**Success.** Max order residual $<10^{-10}$ and max $D(1)$ residual $<10^{-10}$.

## Files

- `ns_reduced_driver.jl`, `rkeval.jl`, `trijac_kernel.jl`: identical to
  `analysis/optlib_code/followup/` as of commit 1b7d0a5, checked with `cmp`. At its first start the
  driver asserts that it agrees with the JAX implementation in `../reduced.py` to $10^{-12}$.
- `gen_starts.py`: writes `data/table_s{s}_p{p}.json`, the instruction table the driver needs. Its
  `starts_*` output is not used here.
- `gen_reduced_starts.py`: writes `data/rstarts_s{s}_p{p}.txt`, the random starts of
  `../reduced_search.start` drawn with `default_rng(seed)`, plus reference residual and Jacobian files.
- `summarize_reduced.py`: success table. It also rechecks the saved solutions with `rkjit` and $D(1)$.
- `run912ns.sh`: launch script. It runs 12 workers pinned to cores 68–79 at nice 15; worker $w$ takes
  starts $[2000w,\,2000(w+1))$.

Two scripts were edited after copying. `gen_starts.py` and `gen_reduced_starts.py` now look for
`search/` at `..` instead of `../../../search`. This only changes where they import from, not what
they compute.

## Reproduce

```bash
cd search/reduced_ns
python3 gen_starts.py 12 9 2 1              # data/table_s12_p9.json
python3 gen_reduced_starts.py 12 9 24000 401 # data/rstarts_s12_p9.txt (24000 x 57), rres0/rjac0 checks
```

Checksums of the files used in the run (md5): `rstarts_s12_p9.txt` 070811caf5791358e1d81d6b8ae7d9b4,
`table_s12_p9.json` 3836c20995f06d26a0712e28ff806ef5. Both were regenerated from this folder and match.

Then, on the workstation, with Julia `~/.juliaup/bin/julia` and environment `~/rk_julia/jlenv_ns`:

```bash
./run912ns.sh        # writes out912/log_rgeo_s12_p9_k{k0}-{k1}.txt and out912/rsol_* on success
```

One worker by hand:

```bash
julia -t 1 --project=$HOME/rk_julia/jlenv_ns ns_reduced_driver.jl geo 12 9 K0 K1 out912
```

## Calibration on the same code, (8,11) reduced

| solver | starts | successes |
|---|---|---|
| NonlinearSolve geo | 0–99 | 25 |
| MINPACK (`../reduced_search_fast.py`) | 0–99 | 14 |

Both used `gen_reduced_starts.py 11 8 100 1`, the same starts as `reduced_search_fast.py` with seed 1.
In the first 66 starts, only 4 were solved by both solvers. All 25 NonlinearSolve solutions recheck to
$\le 3.6\cdot10^{-11}$.

## Results

To be filled in when the run finishes. Before this run, MINPACK runs (`reduced_search.py`,
`reduced_search_fast.py`) made 7258 starts at (9,12) with 0 successes; the best max order residual was
$3.9\cdot10^{-5}$.
