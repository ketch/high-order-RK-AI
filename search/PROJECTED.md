# Projected search on the 5-dimensional order-9 families (2026-12-03)

Script: `projected.py`. Run on the workstation (<user>@<workstation>), with 65 runs each pinned to one
core. Logs and final points are in `projected_ws/`.

## Method

The aim is to make stage $j$ of a 13-stage order-9 method unused, that is $b_j = 0$ and $a_{ij} = 0$
for all $i > j$, while staying on the solution manifold $G = \{x : r(x) = 0\}$. Here $r(x)$ is the
vector of 486 order-9 residuals. Deleting stage $j$ would then leave a 12-stage method of order 9.

The method minimizes $\phi_j = b_j^2 + \sum_{i>j} a_{ij}^2$ over $G$. Each step:
1. computes the tangent space from the SVD of $J$, taking the null directions after the largest gap in
   the singular values;
2. takes a trust-region Levenberg–Marquardt step for $\phi_j$ in tangent coordinates;
3. retracts to $G$ by Gauss–Newton with minimum-norm steps;
4. accepts the step if $\phi_j$ decreased.

All of this is in double precision.

Starting points: Khashin's refined method, and Moenius's method at real embeddings 10, 3, 0 and 15.
Every stage $j = 1,\dots,13$ was tried from each, giving 65 runs of up to 3000 steps.

The first version had a bug. The Gauss–Newton step in tangent coordinates is ill-conditioned (about
$10^{12}$ long), so the trust region shrank the step multiplier below the absolute cutoff at once, and
most runs "stalled" at step 0. That was fixed by solving for a damped step of bounded length, which
is the version used for these results.

## Results

**No stage reached $\phi_j \to 0$.** No 12-stage method was found. The table lists the runs that got furthest.

| start | stage $j$ | $\phi_j$: start → end | max $\lvert$stage-$j$ entry$\rvert$ at end | max $\lvert$coef$\rvert$ at end | how it ended |
|---|---|---|---|---|---|
| Khashin | 13 (only $b_{13}$) | $7.9\times10^{-4}$ → $5.6\times10^{-6}$ | $2.4\times10^{-3}$ | growing (4.7 → 17 by step 60) | rank gap fell below $10^4$ |
| Moenius 10 | 13 | $3.5\times10^{-4}$ → $1.4\times10^{-5}$ | $3.7\times10^{-3}$ | 40 → 52 | rank gap fell below $10^4$ |
| Moenius 15 | 13 | $2.0\times10^{-4}$ → $1.9\times10^{-5}$ | $4.3\times10^{-3}$ | 41 → 48 | rank gap fell below $10^4$ |
| Khashin | 9 | → $1.9\times10^{-4}$ | $1.4\times10^{-2}$ | 24 | stalled; numerical rank read as 83 |
| Moenius 10 | 4 | → $1.9\times10^{-3}$ | $2.6\times10^{-2}$ | 48 | trust radius below $10^{-12}$ |
| Khashin | 2 | → $4.0\times10^{-3}$ | $6.0\times10^{-2}$ | 12 | trust radius below $10^{-12}$ |

The other runs ended with $\phi_j$ between $10^{-2}$ and $10^{4}$.
- All 26 runs from Moenius embeddings 0 and 3 failed at their first step. At those points the
  coefficients are as large as $10^2$, and the double-precision singular-value gap of $J$ is only
  $3\times10^2$ to $8\times10^3$, too small to separate the 5 tangent directions reliably.

## What this does and does not show

- **Double precision is the limit.** In most runs the progress stopped because the tangent space could
  no longer be identified in double precision. Either the singular-value gap fell below $10^4$, or it
  moved to the wrong place (Khashin stage 9: rank read as 83 instead of 86). Once that happens, the
  steps leave $G$ and the retractions fail. The runs say nothing about whether a 12-stage method exists.
- **Stage 13 is the clearest case.** For $j = 13$, the only condition is $b_{13} = 0$. That is a single
  equation on a 5-dimensional family, so one would expect a 4-dimensional set of solutions with
  $b_{13} = 0$, unless something prevents it. In all three runs, $b_{13}$ fell steadily while the
  largest coefficient grew, until the rank test failed. This is consistent with $b_{13} \to 0$ happening
  only as the coefficients become unbounded, but double precision cannot settle it.
- **The stage-13 runs head to a degenerate limit (found later).** I reran Khashin stage 13 in double
  precision and saved the last point before the rank test failed (`projected_out/failed_khashin_j13.npy`).
  There $b_{13}$ had fallen from 0.028 to 0.0020. Row 13 of $A$ had grown to $\max_j |a_{13,j}| = 75$.
  The products $b_{13}a_{13,j}$ stayed of size 0.01–0.15, as at the start. Row 13 enters the order
  conditions only through $b_{13}\Phi_{13}(t)$, so the contribution of stage 13 does not go to zero
  along this path. The objective $\phi_{13} = b_{13}^2$ was the wrong measure: it can approach 0 as
  row 13 grows like $1/b_{13}$, with no 12-stage method in the limit. The same applies to $\phi_j$ for
  any $j$, through row $j$. The high-precision rerun (`hp_projected.py`) therefore minimizes the
  residual of the 12-stage method left after deleting stage $j$, which this kind of growth cannot
  drive to zero.
- **Next step.** Rerun the projected method in high precision, with the fixed-point arithmetic of
  `khashin_family.py`. There the rank gap is about 150 orders of magnitude, so the tangent space is never
  in doubt. Start with stage 13 (making $b_{13} = 0$) on Khashin's family, and record how $b_{13}$ scales
  against the largest coefficient.
- **Tool for that.** `rkfast.py` (from the session that studied Zhang's code) provides
  `Evaluator(13, 9, dtype=object, one=mp.mpf(1)).residual_jacobian(x)`, an exact forward-mode Jacobian
  at any mpmath precision. In double precision it agrees with `rkorder.py` to about $3\times10^{-16}$
  relative, for both residual and Jacobian, at a random 13-stage point. At 60 digits a Jacobian takes
  a few seconds, according to that session.
