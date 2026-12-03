# Ideas from Zhang's code, and what they do for this project's search code (2026-12-03)

Sources read:
- [RungeKuttaToolKit.jl](https://github.com/dzhang314/RungeKuttaToolKit.jl), commit `5e779e3`, v3.3.0. This is
  the core library: the instruction table, residuals, and forward and reverse derivatives.
- [RKTK](https://github.com/dzhang314/RKTK), commit `0bcdf57`. These are the search scripts: L-BFGS search,
  refinement, local dimension, and constrained search.
- DZOptimization.jl, for the random initial point (`PCG.random_array`).

Both repositories are MIT-licensed. The clones are in the session scratchpad, not in this project.

## How this project's code works now

Every search script in `search/` goes through `rkorder.make_residual`:
- Residuals are computed by a recursive, memoized tree walk written in JAX. For a tree with $k$ children,
  it forms the product of $k$ vectors $A\Phi(u)$.
- The Jacobian comes from `jax.jacfwd`.
- The optimizer is scipy `least_squares` (MINPACK Levenberg–Marquardt) with that full Jacobian.

The high-precision scripts have their own code:
- `analysis/mp_type.py` gets its Jacobian from mpmath central differences, at a cost of $2n+1$ residual
  evaluations.
- `search/khashin_family.py` uses a hand-written forward mode in fixed-point integers.

## Zhang's ideas

1. **Butcher instruction table.** Each tree that is needed is computed from earlier ones by a single
   operation:
   - an extension, $\Phi([u]) = A\Phi(u)$; or
   - a rooted sum, $\Phi(u\#v) = \Phi(u)\ast\Phi(v)$.

   When a tree has $\ge 3$ legs, one split is chosen whose two factors are both in the table. Missing
   factors are added greedily: the factor that completes the most trees goes in first.

   For the full set of trees up to order $p$, no helper trees are needed, because the set is closed. So the
   table has one entry per tree. For $p=9$ that is 486 entries: 200 extensions and 285 rooted sums. For
   $p=10$ it is 1205 entries: 486 extensions and 718 rooted sums.
2. **Reverse-mode gradient** of $\tfrac12\|r\|^2$ through the same table (`pullback_dPhi!`,
   `pullback_dA!`). It costs about as much as two residual evaluations, and no Jacobian is formed.
3. **Forward-mode partial derivatives** with respect to one $a_{ij}$ at a time. Only one entry of $dA$ is
   nonzero, so that term reduces to a single scalar. This gives an exact Jacobian in any number type.
4. **Generic number types.** The same code runs in Float64, MultiFloats (Float64x2…x8) and BigFloat. The
   RKTK modes go from M1 (Float64) up to A9 (BigFloat at 131072 bits). Refinement continues the same
   optimization at the next precision.
5. **Search strategy (RKTKSearch).**
   - L-BFGS with a quadratic line search, using the adjoint gradient only.
   - **Unweighted** residuals $b\cdot\Phi(t)-1/\gamma(t)$. Our default multiplies each one by $\gamma(t)$.
   - The initial point is **uniform in $[0,1)$** for every entry of $A$ and $b$.
   - A run is **abandoned as soon as the largest coefficient exceeds 100**.
   - Zhang runs a very large number of seeds, in parallel and reproducibly.
6. **Constrained or incremental search** (`ConstrainedRKOCOptimizer`, RKTKConstrainedSearch). The
   satisfied trees are kept as equality constraints, and one new tree is added at a time. Each step solves
   a KKT system, and a step is accepted only if it improves a Pareto frontier of
   (constraint residual, objective residual).
7. **B-elimination** (an `RKOCEvaluatorAO` struct with Q and R workspaces). For fixed $A$ the conditions are
   linear in $b$, so $b$ can be eliminated by least squares. In v3.3 this exists only as a struct; I did not
   find a working implementation.

## What was implemented and measured

`search/rkfast.py` implements ideas 1–4 in numpy. The instructions are grouped by depth, so each depth
level takes one matrix product and one elementwise product. The module has the same conventions as
`rkorder.py`.

**Correctness.** On random points the residuals, Jacobian and gradient agree with `rkorder.py` (JAX) to
relative error $\le 1.3\times10^{-15}$. The tests covered $(s,p) = (7,6)$, $(13,9)$ and $(16,10)$, with 3
points each.

**Speed** on one laptop core (Apple M-series), in ms per call:

| (s, p) | JAX residual | rkfast residual | JAX Jacobian | rkfast Jacobian | rkfast cost + adjoint gradient |
|---|---|---|---|---|---|
| (7, 6) | 0.11 | 0.03 | 0.27 | 0.14 | 0.14 |
| (13, 9) | 0.34 | 0.07 | 1.75 | 3.07 | 0.38 |
| (16, 10) | 0.59 | 0.10 | 6.16 | 14.6 | 0.62 |

These timings vary by about ±30% from run to run.
- The residual is about 5× faster. Most of the JAX time is per-call dispatch overhead.
- The adjoint gradient is 5–10× cheaper than forming the JAX Jacobian, which is what an LM step needs.
- For larger cases, the numpy forward-mode Jacobian is slower than JAX's fused `jacfwd`. Keep JAX for
  float Jacobians.

**Arbitrary precision.** `Evaluator(s, p, dtype=object, one=mpmath.mpf(1))` runs the same table in mpmath.
For Stepanov's (15, 10) method at 60 digits:
- the table's forward-mode Jacobian took 16 s, and it is exact to working precision ($\max|r| = 1.7\times10^{-56}$);
- the central-difference Jacobian in `mp_type.py`, with $h=10^{-30}$, took 37 s and agrees with it only to
  $1.4\times10^{-29}$.

Central differences keep only about half of the working digits. That matters for the singular-value gaps
used to decide ranks. Exact rationals (`Fraction`) should also work, but that was not tested.

**L-BFGS alone does not help, at least with scipy's L-BFGS-B.** On (6, 7) I ran 20 starts with weighted
residuals and 20 with unweighted, using the same initial points as `search.py`. All 40 ran the full 20000
iterations, at about 3.4 s each, and stalled near max residual $10^{-3}$–$10^{-2}$. There were 0 successes. LM
succeeds on about 10% of (6, 7) starts. Zhang's own L-BFGS and line search differ from scipy's, and he
runs far more seeds per success, so this test does not reproduce his method. It does show that swapping
the optimizer is not a quick win. Script: `search/lbfgs_search.py`.

## Calibration of the cheap ideas inside the existing LM search

Workstation, 40 cores. Each arm used the same seeds, and so the same initial points. The success test is
max $|\gamma(t)\,b\cdot\Phi(t)-1| < 10^{-10}$, the test used in `RESULTS.md`.
- W: current default, weighted residuals.
- U: `--unweighted`, as Zhang does.
- Wc and Uc: the same, plus `--coefcap=100`. The start is abandoned when LM evaluates any point with a
  coefficient above 100. That includes trial steps LM would have rejected, so it is stricter than Zhang's
  check on accepted points.

Run 2026-12-03 in `~/rk_zhang_cal` on the workstation. There were 9600 starts in all, and no errors.
Summary script: `summarize_cal.py`.

| case (p, s) | arm | starts | successes | capped | CPU s | CPU s per success | successes not in W | W successes lost |
|---|---|---|---|---|---|---|---|---|
| (6, 7) | W | 400 | 55 | 0 | 983 | 18 | 0 | 0 |
| (6, 7) | U | 400 | 40 | 0 | 1034 | 26 | 26 | 41 |
| (6, 7) | Wc | 400 | 28 | 269 | 411 | 15 | 0 | 27 |
| (6, 7) | Uc | 400 | 20 | 243 | 580 | 29 | 12 | 47 |
| (7, 9) | W | 1000 | 15 | 0 | 6189 | 413 | 0 | 0 |
| (7, 9) | U | 1000 | 16 | 0 | 6319 | 395 | 14 | 13 |
| (7, 9) | Wc | 1000 | 5 | 621 | 3010 | 602 | 0 | 10 |
| (7, 9) | Uc | 1000 | 5 | 563 | 3450 | 690 | 5 | 15 |
| (8, 11) | W | 1000 | 9 | 0 | 17435 | 1937 | 0 | 0 |
| (8, 11) | U | 1000 | 4 | 0 | 19986 | 4996 | 4 | 9 |
| (8, 11) | Wc | 1000 | 5 | 605 | 9373 | 1875 | 0 | 4 |
| (8, 11) | Uc | 1000 | 1 | 616 | 7373 | 7373 | 1 | 9 |

**Conclusions.** The success counts are small, so a difference of less than about a factor of 2 is within
noise.
- **Unweighted residuals do not help LM.** They are about equal at (7, 9) and worse at (6, 7) and (8, 11).
  They also succeed on different starts than weighted residuals do, which matters only when the aim is
  to collect many different solutions. Keep the weighted default.
- **The coefficient cap halves CPU time, but loses about half the successes.** The cost per success is
  about the same at (6, 7) and (8, 11), and worse at (7, 9). Every capped success was also a success
  without the cap.
  - The cap here stops a start at the first *trial* point above 100, which is harsher than Zhang's
    check. A gentler version, such as checking only accepted points or using a larger cap, was not tested.
  - Either way it is not the large gain needed for (9, 13) or (9, 12).
- **Calibration rates.** The current LM search finds (8, 11) methods in about 0.9% of starts, at about 30
  CPU-minutes per success. The (9, 13) result of 0 in 664 starts in `RESULTS.md` is therefore not
  surprising.

## For comparison: building in Khashin's assumptions (reported by the "Khashin's approach" session)

`search/reduced.py` and `reduced_search.py` are by another session. They build in the following, and keep
D(1) and the order conditions as residuals:
- $b_2 = 0$;
- C(2) at stages $\ge 3$;
- Khashin's level-3 formula for $a_{k3}$;
- $c_2$ fixed (his Prop. 3.11).

I recounted from that session's logs, taking success as max residual (column 3) $< 10^{-10}$, and found:

| case | starts | successes | mean s per start | CPU s per success |
|---|---|---|---|---|
| (8, 11), reduced | 1848 | 233 (12.6%) | 6.0 | about 48 |
| (8, 11), plain `search.py` (table above) | 1000 | 9 (0.9%) | 17.4 | about 1940 |
| (9, 13), reduced | 670 | 2 (0.3%) | 16.5 | about 5500 |
| (9, 13), plain `search.py` (`RESULTS.md`) | 664 | 0 | — | — |
| (9, 12), reduced (workstation `~/rk_reduced/out912`) | 1384 | 0 | about 15–35 | — (best max residual $4.9\times10^{-6}$) |

The two (8,11) rows ran on different machines (laptop and workstation), so their times are only roughly
comparable. Even so, the structure makes (8, 11) about 40× cheaper per success, which is far more than
any of Zhang's settings achieved. That session reports that one of the (9, 13) successes has Khashin type
$[1,1,1,2,3,2,1,1]$, not the $1,1,2,\dots,2,1,1$ pattern of the earlier record methods. I have not checked
that type myself.

## Recommendations

1. **Use `rkfast.Evaluator` for high-precision work.**
   - Done for `analysis/mp_type.py` on 2026-12-03. Its `jacobian()` now uses
     `Evaluator(s, p, dtype=object, one=mp.mpf(1)).residual_jacobian`, where it used central
     differences before. Rerunning all five methods gives the same types and local dimensions as before:

     | method | type | local dim | dropped/kept, old → new |
     |---|---|---|---|
     | Khashin (13, 9), 60 digits | 1,1,2,2,2,2,1,1 | 5 | $4.3\times10^{-33}$ → $4.2\times10^{-62}$ |
     | Moenius (13, 9), 60 digits | 1,1,2,2,2,2,1,1 | 5 | $1.2\times10^{-33}$ → $5.1\times10^{-51}$ |
     | Stepanov (15, 10), 60 digits | 1,1,2,2,2,2,2,1,1 | 10 | $1.1\times10^{-33}$ → $3.1\times10^{-61}$ |
     | Zhang A1 (16, 10), 100 digits | 1,1,2,2,3,2,2,1,1 | 11 | $1.4\times10^{-48}$ → $9.8\times10^{-102}$ |
     | Zhang A2 (16, 10), 100 digits | 1,1,2,2,3,2,2,1,1 | 11 | $1.2\times10^{-48}$ → $5.4\times10^{-102}$ |

     The column is the smallest dropped singular value of the Jacobian, relative to the largest. That gap
     is now limited by working precision, not by the derivative formula, so the local-dimension decisions
     are much more secure. The Zhang tableaux also polish further, to $10^{-100}$ where they reached
     $3.6\times10^{-90}$ before. Outputs are in `analysis/mp_type_out/`.
   - The same applies to the Jacobian in `khashin_family.py`. Its fixed-point forward mode is already
     exact, so the gain there is speed and less code, not accuracy.
2. **Use `rkfast` for residual-only and gradient-only work**, which is about 5× and 5–10× faster
   respectively. Examples are screening many candidate points, line searches, and gradient-based
   continuation.
   - For LM, the per-step cost is the Jacobian plus MINPACK's QR, so swapping the evaluator does not help.
3. **The search strategy is the lever, not speed.** The reduced search above confirms this: structure
   built into the parametrization gave a 40× gain where search settings gave none. Zhang's L-BFGS, unweighted residuals and coefficient
   cap did not raise success per CPU-second in these tests. His other idea, the incremental KKT search
   that adds one tree at a time while keeping the satisfied trees as constraints, is the one not yet
   tried here. It is a homotopy in the set of conditions, and it would use the exact Jacobian rows that
   `rkfast` provides.
