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

# High-precision projected search (2026-12-03)

Script: `hp_projected.py`, version 10fbb7b. The runs used that version. The null-dimension stop added in
9b9a371 came after they started. Logs and final points are in `hp_ws/`. The workstation runs used
CPUs 14–31 and 36–53, one process per physical core, with up to 5000 steps each, at 320 bits.

## Method

- **Objective.** Let $P_j x$ be $x$ with $b_j$ and $a_{ij}$ ($i > j$) set to 0. The run minimizes
  $F_j(x) = \|r(P_j x)\|^2$, the squared weighted order-9 residual of the 12-stage method left after
  deleting stage $j$. Here $F_j = 0$ exactly when that method has order 9. It is minimized over the
  family $G$ through the starting method (Khashin's, or Moenius's at embeddings 10, 15, 3 and 0).
- **Arithmetic.**
  - Residuals are computed in 320-bit fixed point. Each retraction drives $\max|r|$ below $2^{-260}$.
  - The step directions and tangent bases use double-precision Jacobians from `rkjit.py`. Each
    tangent basis comes from a chart with 5 held coordinates.
  - Every 100 steps and at the end, a high-precision check runs. It forms $J^TJ$ exactly and gets its
    eigenvalues from python-flint, giving the singular values of $J$. It also builds an exact tangent
    basis $N$ and checks that $JN$ vanishes to $2^{-260}$ or better. Finally it computes the projected
    gradient from exact Jacobians.
- **Speed.** On one laptop core this version took 0.28 s per step, against 12 s for the first
  fixed-point version. Its $F_j$ values matched that version's to 7 digits over 60 steps.

## Results

In the table, each entry is the final $F_j$, with the final $\max|x|$ in parentheses, followed by how
the run ended:
- **L**: stopped with exact projected gradient below $10^{-3}$, so a local minimum on $G$ (or a slow
  approach to one);
- **S**: stopped by the trust-region test, but the exact projected gradient is above $10^{-3}$;
- **M**: reached 5000 steps;
- **N8**: ended at a point where $J$ has 8 null directions, not 5. See below.

| stage | khashin | moenius10 | moenius15 | moenius3 | moenius0 |
|---|---|---|---|---|---|
| 1 | 95 (6.2e+02) N8 | 3.5e+02 (1.7e+04) M | 1.5e+04 (2.1e+02) M | 2.9e+04 (7.8e+02) M | 6.4e+09 (25) M |
| 2 | 1.4e+02 (3.1e+02) M | 2.3e+02 (8.8e+03) L | 5e+03 (1.6e+02) M | 6 (1e+04) L | 1.5e+02 (88) S |
| 3 | 7.7 (1.4e+02) N8 | 2e+04 (3e+02) M | 1.3e+05 (3.2e+02) M | 1.2e+14 (1.3e+02) S | 6.6e+12 (17) M |
| 4 | 6.1e+03 (6.1e+02) S | 3.9e+02 (37) N8 | 1.9e+06 (5.6e+02) M | 1.2e+14 (1.8e+02) M | 1.8e+02 (3.8e+02) N8 |
| 5 | 1.2e+05 (7.8e+02) S | 1.2e+05 (7.9) L | 2.9e+08 (77) M | 2.5e+03 (1.1e+03) M | 6.4e+02 (59) L |
| 6 | 2.6e+04 (5) L | 2.6e+04 (1.5e+04) M | 3.6e+05 (6.8e+02) M | 3e+02 (8.3e+02) L | 2e+04 (2.8e+02) S |
| 7 | 6e+02 (1.8e+03) L | 3.2e+02 (2.2e+02) N8 | 8.8e+05 (6.8e+02) M | 1.7e+04 (6e+02) M | 8.3e+03 (3.8e+02) S |
| 8 | 3.9e+03 (1.4e+04) M | 9e+03 (1.7e+04) M | 2.2e+02 (3.9e+03) L | 1.5e+04 (4.8e+02) M | 1.6e+03 (3.4e+02) M |
| 9 | 2e+03 (24) N8 | 1.9e+03 (3.8e+03) N8 | 2.9e+02 (1.2e+04) N8 | 61 (8.6e+02) N8 | 1.2e+03 (1.2e+02) S |
| 10 | 8.3e+04 (37) M | 8.3e+04 (37) M | 28 (2.7e+02) N8 | 3.9e+04 (75) L | 6.9e+02 (1.2e+02) L |
| 11 | 3.3e+02 (6.7e+02) L | 1.2e+03 (4.4) L | 2.6e+04 (25) L | 53 (8.2e+02) M | 8.3 (2.6e+03) N8 |
| 12 | 66 (2.4e+03) L | 4.6e+02 (1.1e+04) L | 9.9e+03 (9.8e+03) S | 1.5e+02 (4.4e+02) M | 2.3e+02 (1.2e+03) L |
| 13 | 2.4e+02 (7.2e+02) L | 2.5e+02 (1.7e+04) M | 8.1e+02 (2e+04) M | 91 (5.6e+02) L | 83 (2e+03) M |

Totals: 18 L, 8 S, 28 M, 11 N8.

- **No run reached $F_j = 0$.** The smallest final values are 6.0 (moenius3, stage 2, $\max|x| = 10^4$),
  7.7 (Khashin, stage 3, N8) and 8.3 (moenius0, stage 11, N8).
- **The step-limited runs.** 31 runs reached the 5000-step limit (the 28 M runs, plus 3 N8 runs).
  Between steps 4000 and 4980, $F_j$ fell by less than 5% in all but one of them (moenius0 stage 11:
  16.5 to 8.3). Over the same steps:
  - $\max|x|$ grew in 27 runs, so those were drifting toward infinity;
  - it stayed about the same in 3 (moenius0 stages 3 and 8, moenius10 stage 4);
  - it fell slightly in 1 (moenius10 stage 10).
- **Local minima with bounded coefficients.** Six L runs stopped with $\max|x| < 100$:
  - Khashin stage 6: $F_6 = 2.6\times10^4$, $\max|x| = 5$;
  - moenius10 stage 5: $F_5 = 1.2\times10^5$, $\max|x| = 7.9$;
  - moenius10 stage 11: $F_{11} = 1.2\times10^3$, $\max|x| = 4.4$, exact projected gradient
    $7\times10^{-6}$;
  - moenius15 stage 11: $F_{11} = 2.6\times10^4$, $\max|x| = 25$;
  - moenius3 stage 10: $F_{10} = 3.9\times10^4$, $\max|x| = 75$;
  - moenius0 stage 5: $F_5 = 6.4\times10^2$, $\max|x| = 59$, exact projected gradient $5\times10^{-7}$.

  These are local minima of $F_j$ on $G$ well away from zero. Deleting stage $j$ near these points does
  not give a 12-stage method. The other 12 L runs stopped with $\max|x|$ between $10^2$ and $10^4$.
- **N8 end points.** In 11 runs, $J$ has exactly 8 singular values between $10^{-93}$ and $10^{-79}$ at
  the end point, and the next one is between $2\times10^{-7}$ and $10^{-3}$.
  - These points lie in the closure of the 5-dimensional family and also on a set of local
    dimension 8.
  - At all 11 points, $b_2 = b_3 = b_4 = 0$ and $c_9 = c_{10}$, to $2^{-254}$ or better. None has
    $c_4 = c_9 = c_{10}$: $|c_4 - c_9| \ge 2^{-3}$.
  - $c_9 = c_{10}$ already holds along the whole family. What is new is $b_3 = b_4 = 0$: at Khashin's
    method, $b_3 = 6.7\times10^{-5}$ and $b_4 = -6.4\times10^{-3}$.
  - The 13-stage order-9 methods with local dimension 8 found by the "Initial (12,9) search" also have
    $b_2 = b_3 = b_4 = 0$, but they have $c_4 = c_9 = c_{10}$. These data cannot tell whether both lie
    on the same component.
  - At the N8 points the 5-coordinate chart is invalid, so the float stopping tests there mean nothing.
    For example, Khashin stage 9 stopped with float projected gradient $10^{-6}$, while the exact one
    is 8.8. Since 9b9a371, the script stops when the null dimension changes.
  - In most N8 points, stages 5 and 11 nearly coincide ($|c_5 - c_{11}|$ between $2^{-15}$ and $2^{-4}$)
    and have large weights of opposite sign. For example, moenius0 stage 4 has $b_5 = 164.5$ and
    $b_{11} = -164.2$. This looks like two stages merging, a limit at infinity.
- **One point with $c_4 = c_9 = c_{10}$.** The end point of moenius10 stage 11 has $c_4 = c_9 = c_{10}$
  and $b_2 = b_3 = b_4 = b_9 = 0$, all to $2^{-282}$ or better, and null dimension 5.
- **Stored points.** The 11 N8 end points and the moenius10 stage-11 point are in
  `solutions/s13_p9_hpproj_*.txt`, written by `export_hp_solutions.py`. The other end points are
  continuations of the stored starting methods along paths inside the solution set.
- **The old objective $b_{13}^2$, in high precision.** From Khashin's method, $b_{13}$ fell to
  $3.2\times10^{-5}$ while $\max|x|$ grew to $8.6\times10^3$, and the products $b_{13}a_{13,j}$ stayed of
  size 0.1. This confirms the degenerate limit described above.

## What this shows and what it does not

- No 12-stage order-9 method was found by removing a stage from these five starting methods along their
  5-dimensional families.
- This does not rule out such a method. Each run follows one descent path from one starting point.
  Most runs ended either drifting toward infinity or at N8 points, where the family meets a set of
  higher dimension. Only six of the 65 truncation runs ended at clearly bounded local minima.
- Two leads are worth following. One is to continue from the N8 points inside the 8-dimensional set.
  The other is to minimize $F_j$ there, with a chart of 8 coordinates.
