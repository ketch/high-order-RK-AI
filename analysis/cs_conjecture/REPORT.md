# Is c_s = 1 forced at the minimal stage count? (c_s analyzer, 2026-12-03)

Written by the manager from the c_s analyzer's final report (the agent could not write files of this
kind), with the manager's spot-checks added. Notation: (p,s) = (order, stages), c_i = sum_j a_ij.
d_j = sum_i b_i a_ij - b_j (1 - c_j) are the D(1) defects. "proj f" = |N^T grad f| / |grad f|, where
N spans the null space of J, the Jacobian of all order conditions up to order p, with all a_ij and b_i
as unknowns (no design constraints).

**Conjecture (user's):** for p >= 6, every explicit RK method of order p with the minimal number of
stages has c_s = 1. True at p = 6 (Butcher 1965, Lemma 12). False at p = 5 (Cash–Karp, Fehlberg 4(5)).

## 1. First-order rigidity at known methods (`cs_rigidity.py`, mpmath, 100 digits)

The rank is set at the largest gap in the singular values.

| methods | null dim | singular-value gap | max proj c_s |
|---|---|---|---|
| (9,13): 12 hpproj, reduced_mp150, typeA_mp1500, Khashin S1 | 5-8 | 1e38-1e44 | 8e-71 |
| (9,13): Moenius's 16 embeddings (given to 30 digits) | 5-8 | 1e20-1e23 | 3e-28 |
| (10,15): Stepanov (exact); structgeo k0, k1014, k1031, k1046 (Newton-refined to 1e-80..1e-98) | 9-10 | | 6e-84 |
| (10,16): Zhang A1, A2 | 11 | | about 1e-67 |
| (11,20), (11,21): the 130-digit methods | 32, 37 | 1e42 | about 5e-92 |

- At all 40 methods, b_2 and every d_j are also rigid to first order, and D(1) holds.
- **Controls** (`controls/`): Cash–Karp and Fehlberg 4(5) fifth-order methods. The agent typed the
  coefficients from memory and checked them by residual (5e-51). They have c_6 = 7/8 and 1/2, with proj
  c_s = 0.023 and 0.086. A step of 1e-8 along the null space, projected back to the solution set,
  changes c_s as the first-order prediction says (6 digits). So the test does detect a movable c_s.
- **Caveat:** a first-order test shows only that c_s is stationary on the solution set at these points,
  not that it is constant. The second-order "walk" check (step 1e-3 along a random null direction,
  project back, compare c_s) was still running when this was written: `~/rk_cs/out/*_walk.log`, WALK
  lines; done-files `jobs2.txt.done`, `jobs3.txt.done`.

## 2. Free searches, c_s and D(1) not imposed

NonlinearSolve LM with geodesic acceleration, full parametrization, random starts in which the nodes
are drawn first, no coefficient bound, success = max residual < 1e-10, fixed budgets
(`gen_free_starts.py`, `run_free.sh`, `summarize_free.py`).

| (p,s) | minimal? | starts | successes | c_s = 1 | c_s != 1 |
|---|---|---|---|---|---|
| (5,6) | yes (control) | 200 | 132 | 110 | 22, with c_6 in [0.20, 0.97] |
| (6,7) | yes (theorem) | 200 | 35 | 35 | 0 |
| (7,9) | yes | 600 | 23 | 23 | 0 |
| (8,11) | yes | 3000 | 92 | 92 | 0 |
| (6,8) | one extra stage | 300 | 216 | 210 | 3 with b_8 != 0; 3 more with b_8 = 0 |
| (7,10) | one extra stage | 600 | 143 | 139 | 4 with b_10 != 0 |

- At minimal s, 1 of 23 (7,9) and 3 of 92 (8,11) solutions have D(1) defects of 1e-6 to 2e-5. They
  look ill-conditioned (refinement stalled, then diverged). Whether D(1) really fails there is unchecked.
- Bias: c_s starts as the largest of s-1 uniform samples, so the starts favor large c_s.
- **Manager's spot-check** (independent plain tree recursion over all rooted trees): (7,10) starts 256
  and 485 satisfy all 85 conditions of order <= 7 to 3.6e-13 and fail order 8; c_10 = 0.93796 and
  0.77849, b_10 = 0.0564 and -0.3905. (8,11) start 1032: all 200 conditions to 1.9e-12, c_11 = 1 to
  1e-12.

## Assessment

Strong numerical support for the conjecture at the minimal stage counts for p = 7 and 8 (full methods),
and first-order rigidity of c_s at every known method of order 9-11. With one extra stage, c_s != 1
occurs at p = 6 and 7, so the property is specific to the minimal stage count. Not a proof.

Workstation data: `~/rk_cs/out/` (`free_summary.csv`, solutions in `free/`, logs). Peak memory 2.9 GB
(order-11 rigidity), 0.75 GB (searches). No methods of order >= 9 were produced.
