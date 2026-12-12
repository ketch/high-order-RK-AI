# Order-11 explicit RK methods with fewer than 25 stages (FUTURE_TASKS item 6), 2026-12-03

## Result

The search found numerical explicit RK methods of order 11 with **20 stages** (3 methods) and **21 stages**
(6 methods); it also found two with 23 stages. The previous upper bound was 25 (Feagin's order-12 method).
The methods are stored in `search/solutions/` (`s20_p11_*`, `s21_p11_*`, `s23_p11_*`).

Each stored method:
- satisfies all 3047 order conditions up to order 11, with max |γ(t) b·Φ(t) − 1| between 1.3e-14 and 4.5e-12,
  after Gauss–Newton refinement on the full tableau (`store_p11.py`), checked with rkjit (`verify_p11.py`);
- fails order 12, with max residual over the order-12 trees between 5 and 480;
- was rechecked by the manager with a plain tree recursion.

None is certified. Certification is the job of a separate agent (`analysis/certify_p11/`). The full
Jacobian at each method is rank-deficient but consistent: rank about 176–216 for 210–276 unknowns, so
the methods probably lie on families of positive dimension.

| stages | file | max residual, order ≤ 11 | max\|A\| | nodes |
|---|---|---|---|---|
| 20 | `s20_p11_nsgeo_rad20_k321.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) | 3.4e-13 | 6.07 | all in [0, 1] |
| 20 | `s20_p11_nsgeo_rad20s1_k121.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) | 4.5e-12 | 22.3 | all in [0, 1] |
| 20 | `s20_p11_nsgeo_rad20_k10.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) | 1.4e-12 | 39.5 | one node 1.31 |
| 21 | `s21_p11_nsgeo_rad21_k23`, `_k81`, `_k140` | 5.6e-13 to 1.7e-13 | 7.6–15.8 | all in [0, 1] |
| 21 | `s21_p11_nsgeo_lob21_k92`, `_k125` | 1.8e-14, 6.9e-14 | 7.8, 6.8 | all in [0, 1] |
| 23 | `s23_p11_nsgeo_lob23_k8`, `_k54` | 3.9e-14, 1.3e-14 | 3.0, 4.8 | all in [0, 1] |

## Method

This is Stepanov's construction (ETNA 63, 2025), extended to order 11.
- **Weights.** b sits on a quadrature rule of degree at least 10. The rule is either the 7-point
  Gauss–Lobatto rule ("lob") or the 6-point right-Radau rule ("rad", b₁ = 0). Weights at a node shared
  by several stages are split among those stages.
- **Opening stages.** These have b = 0, free nodes, and imposed stage orders, for example 1,2,3,3,3,4,4,4.
- **Interior stages.** These sit at the 5 interior quadrature nodes, in a given sequence, with stage
  order q = 5. The first visits of nodes 3, 4 and 5 are unweighted.
- **Last stage.** c = 1.
- **Parametrization** (`search/structured2.py`). Each row's stage-order equations are solved for pivot
  entries, so the stage-order conditions hold by construction. The pivot plan comes from one point that
  satisfies all the constraints.
- **Solver.** Julia, NonlinearSolve `LevenbergMarquardt()` with geodesic acceleration, and the per-tree
  reverse-mode Jacobian (`structured_ns/ns_structured_driver.jl ... geo rev`). A start succeeds when
  max|residual| < 1e-9.

Design names: `{lob|rad}{s}_p11_o{opening stage orders}_q{q}_seq{interior node labels}_u{unweighted
positions}`, defined in `search/designs_hi.py`.

### The builder was the bottleneck

At first only 2 of 12 designs could be built. The rest gave "no point satisfying the structural
constraints". Those failures were numerical, not structural:
- one global least-squares solve from a random start often fails;
- it can slide to the degenerate point where all nodes are 0.

`structured2.incremental_point` fixes this. It solves stages 1..K, then extends the solution to stage
K+1, holding the new node fixed while that stage is solved (designs opt in with `cp_fallback="incr"` or
`cp_method="incr"`). With it, every design built except the two that put stage order 5 directly after
an order-3 opening (`lob17_q5`, `rad17`). Those fail at the first or second q = 5 stage. That fits a
counting argument: such a stage must also cancel the order-4 stage-order errors of the order-3 stages.
This has not been proved.

## Success rates (geodesic LM, maxiters 3000)

| design | stages | starts | successes | best residual if 0 |
|---|---|---|---|---|
| lob17 q4 (Stepanov's pattern, stage order 4) | 17 | 4000 | 0 | |
| lob18 layered | 18 | 3834 | 0 | |
| lob17, layered variants (2) | 17 | 400 | 0 | 3e-3 |
| lob19 (old opening 1233344, q 4444455555) | 19 | 200 | 0 | 7.7e-6 |
| lob19 `o1233344_q5_seq3451122345` | 19 | 1000 | 0 | 8.8e-8 |
| rad19 `o12333444_q5_seq345112345` (node 2 not doubled) | 19 | 986 | 0 | 5.3e-8 |
| rad19 `o12333444_q5_seq345122345` (node 1 not doubled) | 19 | 200 | 0 | 6.2e-6 |
| rad19 `o1233344_q5_seq3451122345` | 19 | 200 | 0 | 1.6e-5 |
| **rad20 `o12333444_q5_seq3451122345`** | 20 | 1000 | **2** | |
| **rad20 `o123334444_q5_seq345122345`** | 20 | 200 | **1** | |
| **rad21 `o123334444_q5_seq3451122345`** | 21 | 200 | **3** | |
| **lob21 `o123334444_q5_seq3451122345`** | 21 | 200 | **2** | |
| lob21 `o123334444_q5_seq1122334455` | 21 | 200 | 0 | 7.4e-7 |
| **lob23** | 23 | 57 (stopped) | **2** | |
| lob24 | 24 | 47 (stopped) | 0 | 1.9e-9 |

Rerun of lob20, rad19 without doubled nodes, and rad20 with node 2 not doubled: see "Rerun" below.

Cost: 13–40 CPU-s per start, growing with the number of parameters (39–129).

## Scripts (in `search/hi/`)

- **Feasibility of the constraints:** `probe.py`, `prefix_diag.py`, `prefix_inspect.py`, `incr_test.py`.
- **Workstation launchers:** `run_batch2.sh`, `run_new.sh`, `run_new_retry.sh`, `run_small.sh`,
  `run_follow.sh`, `run_small2.sh` (output in `~/rk_search/p11/{batch2,new,small,follow,small2}/`).
- **Checking and storing methods:** `verify_p11.py` (rkjit at orders 11 and 12), `refine_p11.py` and
  `store_p11.py` (Gauss–Newton refinement and storage).
- **`hp_newton.py`:** 220-digit chord Newton on a square subsystem, handed over to the certifier. It
  picks the rank with a fixed relative threshold, which undercounts it, so the residuals outside the
  subsystem stalled at 1e-15. Choose the rank at the largest gap instead.

## Driver changes (`structured_ns/ns_structured_driver.jl`)

- **Reference check.** Agreement with the Python reference is now required at the best of the 3
  reference points, to 1e-10. The random reference points can be badly conditioned: max|J| up to 2e14
  gave mismatches up to 5e-10, while the Julia forward and reverse kernels agree to 1e-14.
- **Singular iterates.** An exactly singular pivot block at an iterate is now logged as outcome
  "singular" and the worker moves to the next start. Before, it ended the worker.

## Rerun (`run_small2.sh`, starts 0-199 each, no singular iterates)

| design | stages | starts | successes | best residual |
|---|---|---|---|---|
| lob20 `o12333444_q5_seq3451122345` | 20 | 200 | 0 | 2.7e-9 (just above the 1e-9 threshold) |
| rad20 `o123334444_q5_seq345112345` (node 2 not doubled) | 20 | 200 | 0 | 1.3e-8 |
| rad19 `o123334444_q5_seq34512345` (no doubled nodes) | 19 | 200 | 0 | 5.6e-5 |

Total for 19 stages: 0 successes in about 2600 starts over 5 designs (best 5.3e-8).

## Possible next steps (not started; agent work paused 2026-12-03)

- **More starts at 19 stages, or a different 19-stage structure.** The best 19-stage residuals (5e-8 to
  9e-8) are about 100 times larger than those of the 20-stage near-misses.
- **Order 12 with the same patterns.** `designs_hi` defines p=12 versions of the first designs. Rad20 and
  rad21 analogues at p = 12 would need a quadrature rule of degree at least 11; right Radau with 6 nodes
  has degree 10, so 7 nodes are needed.
- **Certification** belongs to the certifier agent (`analysis/certify_p11/`).
