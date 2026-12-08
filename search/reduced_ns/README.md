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
  `analysis/optlib_code/followup/` as of commit 0d46640, checked with `cmp`. At its first start the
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

The run finished on 2026-12-03: **24,000 starts, 0 successes.** Each start ran for 3000 iterations.
23,842 ended at `MaxIters` and 158 at `StalledSuccess`. The total wall-clock time was about 126,500
s, roughly 35 core-hours on 12 cores.

| max order residual below | starts | of which max\|coef\| = 50 (the bound) |
|---|---|---|
| $10^{-3}$ | 5213 | 4456 (85%) |
| $10^{-4}$ | 1270 | 971 (76%) |
| $10^{-5}$ | 281 | 210 (75%) |
| $10^{-6}$ | 3 | 1 |

The best final max order residuals were:
- $5.6\cdot10^{-7}$ (start 7444, at the bound, `StalledSuccess`);
- $5.6\cdot10^{-7}$ (start 15156, max\|coef\| 37.7);
- $9.9\cdot10^{-7}$ (start 17403, max\|coef\| 44.8).

The follow-up below shows that near-misses of this kind do not converge to solutions.

Before this run, MINPACK runs (`reduced_search.py`, `reduced_search_fast.py`) made 7258 starts at
(9,12) with 0 successes; their best max order residual was $3.9\cdot10^{-5}$. In total the reduced
parametrization has had 31,258 starts at (9,12) with no success.

**How much this says.** In the same parametrization, MINPACK found (9,13) solutions in 2 of 670 starts
(0.3%). NonlinearSolve has not been calibrated at (9,13); at (8,11) it found about 1.8 times as many
solutions as MINPACK on the same starts. A (9,12) method as easy to find as the (9,13) ones would
therefore have given dozens of successes. That argument assumes comparable basins of attraction,
which nothing guarantees, so this is evidence against (9,12) methods in this parametrization
($b_2=0$, $C(2)$ at stages $\ge3$, $D(1)$, $r_3=1$, $c_2=1$), not a proof. It says nothing about
(9,12) methods outside the parametrization.

The NonlinearSolve driver has since been calibrated at (9,13), in the same parametrization and with
the same settings (`ns_reduced_worker.jl`, maxiters 3000, bound 50): it found 5 of 3000 = 0.17% (95%
CI 0.07–0.39%) on the starts of `gen_reduced_starts.py 13 9 3000 913`. See
`analysis/OPTIMIZATION_LIBRARIES.md`, the (13,9) section. At that rate the 24,000 (9,12) starts would
have given about 40 successes, and at least about 17 at the lower end of the interval, if (9,12)
solutions had basins of attraction like those of the (9,13) solutions. The run found none.

## Follow-up of near-misses with larger coefficient bounds (2026-12-03)

The manager approved this follow-up and assigned CPUs 48–49 for it.

- `ns_reduced_followup.jl`: the same model and solver as `ns_reduced_driver.jl`. It takes the bound
  as an argument and runs in 500-iteration chunks, each a new `solve()` from the previous end point. It
  logs residuals and max|coef| after every chunk and saves each end point `z`.
- `stationary.py`: gradient, Jacobian singular values, and the effect of a full Gauss–Newton step at
  an end point, in float64.
- `lm_mp.py`: Levenberg–Marquardt in mpmath (60 digits) on the order conditions in full coordinates,
  with the exact Jacobian from `rkfast`.

**Inputs.** The 52 near-misses with max order residual $<10^{-5}$ among the first 4934 starts of the
main run, each run for up to 20,000 iterations with bound 200 and with bound 1000.

**Results.** No start converged. With bound 1000, 43 starts stalled at finite coefficients, 6 ended at
the bound, and 3 stopped with retcode `StalledSuccess` at residuals $9\cdot10^{-6}$–$8\cdot10^{-5}$.
With bound 200 the counts were 31 stalled, 18 at the bound and 3 `StalledSuccess`.

The best final max order residuals:

| start | bound 200 | bound 1000 |
|---|---|---|
| 12212 | $1.6\cdot10^{-6}$ (at bound) | $4.0\cdot10^{-7}$, max\|coef\| 780 |
| 12220 | $1.1\cdot10^{-6}$, max\|coef\| 147 | $7.7\cdot10^{-7}$, max\|coef\| 214 |

A larger bound lets some starts go a little lower, with larger coefficients.

**The stalls are numerical, not minima.** After about 3000 iterations, residual and max|coef| stay
identical to 4 significant digits for the remaining 17,000 iterations, even though every chunk
restarts the solver. At the end points of 12212 and 12220 (bound 1000):
- $\|J^Tr\|/(\|J\|\|r\|) = 1.9\cdot10^{-2}$ and $2.3\cdot10^{-3}$, so they are not stationary;
- $\mathrm{cond}(J)\approx10^{16}$, at the limit of double precision;
- a full Gauss–Newton step does not reduce $\|r\|$.

So the float64 solver stops for lack of precision.

**Continued in 60 digits (`lm_mp.py`, about 400 LM iterations).** The residual keeps decreasing, but
slowly:
- 12212: $4.57\cdot10^{-7}\to4.02\cdot10^{-7}$;
- 12220: $7.13\cdot10^{-7}\to6.86\cdot10^{-7}$, slowing, with the last 25 iterations changing only the
  fourth digit.

max|coef| is unchanged to 4 digits in both. This is not the quadratic convergence seen near the known
13-stage solutions. It fits a nonzero local minimum of the residual, or a very flat valley.
Conclusion: these near-misses give no sign of a nearby (9,12) solution.
