# Structured search modeled on Moenius's method: build and 13-stage calibration (2026-12-03)

Code: `quadstruct.py` (designs and parametrization), `qs_search.py` (multi-start LM driver),
`check_quadstruct.py` (consistency check), `qs_summary.py` (log summary), and `quadstruct_ns/` (Julia
port for NonlinearSolve). "Success" means max $|\gamma(t)\,b\cdot\Phi(t)-1|<10^{-10}$ over the 486
trees with $|t|\le 9$, the test used in `RESULTS.md`. "C(q) at stage $i$" means
$\sum_j a_{ij}c_j^{k-1}=c_i^k/k$ for $k=1,\dots,q$.

## Summary

1. The structured search finds 13-stage order-9 methods in a design that contains Moenius's method.
   - With a cap of 3000 evaluations it found 1 in 850 starts, and with 8000 it found 1 in 1061.
   - Giving the 12 best 3000-cap near-misses a larger budget found 2 more.
   Its success rate per start, and per CPU-second, is about the same as the reduced (Khashin)
   parametrization's, and too low for a negative result at 12 stages to mean much.
2. **It found four new 13-stage order-9 methods** (`solutions/s13_p9_quadstruct_*.txt`).
   - All four polish quadratically to $\le10^{-46}$ at 60 digits, and all have type
     1,1,2,2,2,2,1,1.
   - They are far better scaled than Moenius's method. The largest $|a_{ij}|$ is 2.9, 17, 19 and
     7.0, where Moenius's is 40 at embedding 10.
   - Two of them have **local dimension 8**, not 5. That is, the order-9 Jacobian has 8 null
     directions, with a gap of about 54 orders of magnitude.
3. **How the chart is built matters a lot.** Charts that divide by expressions in the free nodes
   converge far worse than polynomial ones. In particular, that rules out building in the quadrature
   weights or solving each row's conditions with the last columns.

## The structure (from Moenius's method, `analysis/moenius_structure.txt`)

- $b_2=b_3=b_4=b_9=0$. Weighted stages: 1, 5–8, 10–13.
- C(2) at stages 3, 4 and 9, and C(3) at the weighted stages 5–8 and 10–13.
- $a_{i2}=0$ at the C(3) stages.
- $c_4=c_9=c_{10}$ (the "tie"). D(1) and $c_{13}=1$.
- Built in exactly:
  - the stage-order conditions, row by row;
  - $b_i=0$;
  - the zeros, the tie, $c_1=0$, $c_{13}=1$;
  - $c_2=1$ (Khashin 2009, Prop. 3.11).
- Left as residuals: the 486 order conditions and D(1).
- Check (`check_quadstruct.py`): four real embeddings of Moenius's method rebuild exactly in this
  chart (with his $c_2=5/4$). The tableau difference is at most $7\times10^{-13}$, and the order
  residuals are at most $2\times10^{-11}$.

## How the chart was chosen (laptop comparisons, 45–108 starts per arm, MINPACK LM, 3000 evaluations)

The columns give the number of starts ending with max residual below each threshold. The plain
search (`search.py`) and the reduced search (`reduced.py`) are given for comparison.

| chart | starts | succ. | $<10^{-4}$ | $<10^{-3}$ |
|---|---|---|---|---|
| plain `search.py` (13 stages, 664 starts, `RESULTS.md`) | 664 | 0 | 447 | 642 |
| reduced (Khashin) | 62 | 1 | 4 | 27 |
| Moenius design, rows by projection, interpolatory $b$ (4 variants, workstation) | 328 | 0 | 0 | 20 |
| Moenius design, pivots in last columns, interpolatory $b$ | 108 | 0 | 0 | 0 |
| Khashin-like design (C(2), $b_2=0$), pivots in last columns, $b$ projected on quadrature | 63 | 0 | 0 | 1 |
| Khashin-like design, pivots in columns 1, 2 (polynomial), $b$ projected | 46 | 0 | 0 | 8 |
| Khashin-like design, pivots in columns 1, 2, **$b$ free** | 45 | 0 | 10 | 34 |
| Moenius design, pivots first, $c_3$, $c_4$ free, $b$ free | 68 | 0 | 0 | 8 |

What these comparisons show:
- **Projection rows are bad.** Each row was written as the orthogonal projection of a free vector
  onto its stage-order conditions. That adds $q_i$ directions per row that change nothing (25 in
  all), and it did badly.
- **Pivots in the last columns are bad.** Solving for the last allowed columns divides by
  differences of free nodes.
- **Built-in quadrature weights are bad.** The interpolatory or projected weights are rational in the
  nodes, with poles where nodes meet.
- **Fixed-node pivots plus free $b$ work.** C(2) rows solved through columns 1 and 2 use a constant
  matrix, because $c_1=0$ and $c_2=1$ are fixed. With free $b$ the chart is polynomial.
- **Moenius's C(3) rows need fixed nodes too.** They use pivot columns 1, 3 and 4, so they divide by
  $c_3c_4(c_4-c_3)$ unless $c_3$ and $c_4$ are fixed. Moenius himself fixed $c_4=6/25$. The design
  **`moenius13_fix34_bfreeTrue`** therefore fixes $c_3=0.87695938265476$ (his value at embedding 10)
  and $c_4=0.24$, and it contains his method exactly. It has 54 parameters.

A local test (`scratchpad/perturb*.py`, not kept) perturbed Moenius's method by 1% of each
coordinate. LM recovered it in 2 of 4 tries in the structured chart and 0 of 4 in the plain chart.
Even in the structured chart its basin is small.

## Calibration at 13 stages

MINPACK LM with the fast evaluator (rkjit, chained with the JAX Jacobian of the chart).

| design / chart | max evals | starts | successes | rate (95% CI) | CPU s per start |
|---|---|---|---|---|---|
| `moenius13_fix34_bfreeTrue` | 3000 | 850 | 1 | 0.12% (0.02–0.7) | 8 laptop, 8 ws |
| same, `--hold=3,4` ($c_3,c_4$ random per start, held) | 3000 / 8000 | 309 / 295 | 0 / 0 | — | 10 / 16 |
| `moenius13_notie_fix34_bfreeTrue` | 3000 | 163 | 0 | — | 8 |
| `khashin13_C2_bfreeTrue` (± bound 50) | 3000 / 8000 | 106 / 66 | 0 / 0 | — | 13 / 35 |
| reduced (Khashin), reference | 3000 | 416 (this session) | 0 | — | 12 |
| `moenius13_fix34_bfreeTrue` | 8000 | 967 ws + 94 laptop | 1 | 0.09% (0.02–0.5) | 24 ws, 24 laptop |
| reduced (Khashin), reference | 8000 | 558 ws | 1 | 0.18% (0.03–1.0) | 41 ws |

Earlier reference counts for the reduced parametrization at 3000 evaluations: 2 in 670 starts
(`ZHANG_IDEAS.md`) and 1 in 62 (laptop comparison above).

The confidence intervals are Wilson 95%. The workstation ("ws") runs used 6 workers per arm on
physical cores whose hyperthread siblings were mostly idle. Their per-start times are higher than
the laptop's.

**CPU cost per success, 8000-evaluation runs on the workstation:**
- structured: $967\times23.7\,\mathrm{s}\approx 2.3\times10^4$ s;
- reduced: $558\times41\,\mathrm{s}\approx 2.3\times10^4$ s.

They are the same within the large uncertainty of one success each. The structured chart is faster
per start, at 54 parameters against 68, but it does not succeed more often per start. The reduced
search's success in these runs (`out_cal4/red_8k/sol_s13_p9_seed211_71.npy` on the workstation) was
not examined further.

**The cap matters.**
- At 3000 evaluations almost every start stops at the cap.
- I reran the 12 best near-misses of the 3000-cap workstation run with 30000 evaluations
  (`--only`). Two converged, after 3179 and 4164 evaluations. The other 10 ended between
  $7\times10^{-6}$ and $10^{-4}$, with max $|$coef$|$ from 10 to 3400.

## The new methods

All three come from `moenius13_fix34_bfreeTrue`, with $c_2=1$, $c_3=0.87696$ and $c_4=c_9=c_{10}=0.24$.
"Polish" is `analysis/mp_type.py` at 60 digits.

| file | max residual (double) | max $\lvert a_{ij}\rvert$, max $\lvert b_i\rvert$ | polish history | type | local dim |
|---|---|---|---|---|---|
| `s13_p9_quadstruct_m13fix34_seed52_27.txt` | $1.0\times10^{-13}$ | 2.9, 0.36 | $10^{-13}\to10^{-18}\to10^{-38}\to5\times10^{-59}$ | 1,1,2,2,2,2,1,1 | 5 |
| `s13_p9_quadstruct_m13fix34_seed100_56.txt` | $1.8\times10^{-13}$ | 17, 0.38 | $\to2\times10^{-44}\to1.4\times10^{-58}$ | 1,1,2,2,2,2,1,1 | 8 |
| `s13_p9_quadstruct_m13fix34_seed101_32.txt` | $5.1\times10^{-14}$ | 19, 0.49 | $\to5\times10^{-23}\to9\times10^{-47}$ | 1,1,2,2,2,2,1,1 | 8 |
| `s13_p9_quadstruct_m13fix34_seed200_10.txt` | $2.0\times10^{-14}$ | 7.0, 0.56 | $9\times10^{-15}\to2\times10^{-23}\to5\times10^{-48}$ | 1,1,2,2,2,2,1,1 | 5 |

- **Two of the methods share an unexplained pattern.** These are the first (seed 52) and the fourth
  (seed 200), the two with local dimension 5.
  - Each has two weighted stages on one node. In the first, $c_5=c_{12}=0.74386$, with weights
    0.340 and $-0.212$; the nodes agree to $1.5\times10^{-13}$ in double precision. In the fourth,
    $c_7=c_{12}=0.73494$, agreeing to $1.1\times10^{-14}$.
  - Each has $c_{11}=0.62$: $0.620000000000192$ in the first and $0.6200000000000006$ in the
    fourth. The search never set this value. It is free in the design and started at a random value.
  - So, with $c_3$ and $c_4=c_9=c_{10}=0.24$ held fixed, these methods seem to lie on a part of the
    solution set where $c_{11}=0.62$ is forced. I have not explained this.
- **Local dimension.** This is $91-\operatorname{rank}J$ at the polished point. A value of 8 means
  either that the solution set near these two points has dimension 8, larger than the 5-dimensional
  families of Khashin's and Moenius's methods, or that the points are singular points of a smaller
  set. **This has not been checked.** A perturbation test like `KHASHIN_FAMILY.md`'s would settle
  it: hold 8 coordinates, perturb them, and re-solve.
- **Polishing moves the zero weights.** The polish is a minimum-norm Gauss–Newton step in all 91
  unknowns, so $b_9$ moves off 0 by about $10^{-13}$. That is why `mp_type.py` lists the zero weights
  of the last two as stages 2, 3 and 4 only.

## What this means for 12 stages

- **The 12-stage designs have now been run, with no success.** They are the nine distinct designs
  obtained by deleting one stage from `moenius13(_notie)_fix34_bfreeTrue`. Each got 10000 starts of
  NS geo LM, 90000 in all. The upper bound on each design's success rate is 0.03%, against 0.25% for
  the 13-stage design under the same solver. Details are in `quadstruct_ns/README.md`.
- **Fixing $c_3$ and $c_4$ is a real restriction at 12 stages.** It works at 13 stages because the
  family there is 5-dimensional. A 12-stage family, if one exists, may be smaller. `--hold=3,4` draws
  them at random instead, but in calibration it found nothing in 604 starts.
- **The calibrated success rate is 0.1–0.3% per start.** With rates like that, a few thousand
  starts finding nothing at 12 stages would be weak evidence of non-existence.
- **Two things could raise the rate:**
  - NonlinearSolve's geodesic LM (the `quadstruct_ns/` port; calibration in progress);
  - continuing near-misses instead of stopping at a fixed cap.

## Records

- Logs: workstation `~/rk_qs/out_cal*` and `~/rk_qs/out_cal4`. The laptop logs were in this
  session's scratchpad.
- The laptop was hard powered off at about 07:34 because it ran out of memory. My laptop runs had
  stopped before that, and their counts above were read before the crash.
