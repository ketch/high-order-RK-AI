# lm.py (Cholesky) against scipy MINPACK LM on a structured design

Run 2026-12-03 on the workstation. Script: `calib_lm.py`. Per-start log: `calib_lm_stepanov15.txt`.

## Setup

- **Problem:** `structured2.py` with design `stepanov15_p10`. This is the structure of Stepanov's
  15-stage order-10 method, with 44 parameters and 1307 residuals: 1205 order conditions, plus the
  consistency and D(1) equations.
- **Starts:** 2400, with start $k$ drawn from `default_rng([1, k])`. Both solvers get the same starts.
- **Order:** both solvers run on each start, back to back, alternating which goes first.
- **Cap:** 2000 iterations (lm.py) or function evaluations (scipy).
- **Success:** every residual below $10^{-9}$.
- **Intervals:** 95%, Clopper–Pearson.

## Results

| solver | successes | 95% interval | CPU-s per start (mean / median) | CPU-s per success (95% range) |
|---|---|---|---|---|
| scipy MINPACK LM | 16 / 2400 = 0.67% | 0.38–1.08% | 9.75 / 11.75 | 1462 (902–2555) |
| lm.py, Cholesky | 11 / 2400 = 0.46% | 0.23–0.82% | 4.77 / 2.00 | 1041 (583–2083) |

- One lm.py start ended in a Cholesky failure.
- **No start succeeded with both solvers.** 16 succeeded with scipy only and 11 with Cholesky
  only. The difference in success rate is not significant (exact McNemar test on the 27
  discordant starts, $p = 0.44$).
- The largest residual among the successes was $5.5\times10^{-11}$ for scipy and
  $2.8\times10^{-11}$ for Cholesky.

## Conclusion

Cholesky LM is about 2 times cheaper per start. Its success rate is slightly lower but
statistically indistinguishable, so it costs about 30% less CPU time per success; the
intervals overlap. Because the two solvers find disjoint sets of solutions, running both on
every start would give more solutions per start than either alone.

## Caveats

- **CPU times are inflated.** The workers shared physical cores (logical CPUs $n$ and $n+64$),
  and 12 of the 16 were moved to other CPUs while running (06:11–06:17 overlapped another job).
  The alternating order makes this affect both solvers alike, but the absolute times are high.
- **One design only.** The result is for this design and this cap, with 2000 as the limit for
  both solvers, though one lm.py iteration and one scipy function evaluation are not the same
  amount of work.
- **The project default has changed.** NonlinearSolve's LM with geodesic acceleration is now
  the default (CLAUDE.md), and it was not part of this comparison.
