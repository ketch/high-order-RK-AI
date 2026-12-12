# Notes of check B: ChatGPT's explicit method of order 41 with 187 stages (2026-12-12)

Checker B (independent numerical verification of the stored tableau; another checker works separately), reporting to
the realization supervisor. Verdict and numbered corrections: `CHECK.md`. Labels: [N] numerical, [I] ball arithmetic
(Arb), [X] exact rational arithmetic on the stored decimals, [Q] quoted, [H] heuristic.

## Notation

p = 41: claimed order; s = 187: number of stages; A, b: the tableau; c = A1. For a rooted tree t with children
u_1..u_m: Phi(t) = prod_i (A Phi(u_i)) (entrywise; Phi(single vertex) = 1), gamma(t) = |t| prod_i gamma(u_i).
Normalized defect d(t) = gamma(t) b.Phi(t) - 1; order p holds iff d(t) = 0 for all t with |t| <= p. Bush tree of
order n: d = n b.c^(n-1) - 1 (componentwise power). Tall tree of order n: d = n! b.A^(n-1) 1 - 1. Stated bound E: the
header and README bound |x_exact - x_printed| < E max(1, |x_printed|) with E = 2e-190. Stated bush ball: the
README's [-0.0256962931583249527321899114893 +/- 5.06e-33] for 42 b.c^41 - 1.

## File (description `cgpt/order41/README.md`, read only; no cgpt code was run or imported)

`search/solutions/s187_p41_exact_1.txt` (untracked; SHA-256 468d5e42c2321194e15c65643b07d94ffb8b362606315dc402c98bc8e755d0da),
short name s187. Positive control c180 = `search/solutions/s180_p40_exact_1.txt` (FINDINGS 225, checked twice).

## Programs (all in this folder)

- `own_trees.jl`: copied unchanged from `realization/checks/cgpt_orders39_40_b/` (written by a checker, independent of
  `cgpt/`). Nemo/Arb balls at `PREC=2000` bits (entries up to 3.3e68 with 275 significant digits; 2000 bits are about
  600 digits). Structure checks, all trees through order NEX (counts asserted against OEIS A000081), NSAMP uniformly
  random rooted trees per order (Nijenhuis-Wilf RANRUT) plus bush and tall tree at every order 1..p+1; optional RELERR
  = stated bound as ball radii (radius RELERR max(1, |x|) on every listed entry; every strictly lower-triangular
  entry is listed in this file).
- `bush_radius.jl`: copied from `realization/checks/cgpt_order36_147_b/`, changed to 2000 bits, 40-digit midpoints and
  an optional stated ball MID RAD with an Arb containment test of the bush enclosure.
- `realization/checks/tools/forest_random.py` (project tool, unchanged; new seed 4141, 500 digits).
- `series_test_args.py`: copied unchanged from `realization/checks/cgpt_orders39_40_b/` (a copy of
  `realization/checks/tools/series_test_own.py` that takes digits and system seeds as arguments); 350 digits on new
  systems 11, 12, 13 and 500 digits on new systems 14, 15, 16.
- `parse_check.py` (from `cgpt_order36_147_b/`): structure in exact rational arithmetic on the decimal strings.
- `bush_vs_readme.py`: b.1 - 1, 2 b.c - 1, 41 b.c^40 - 1 and the bush defect at order 42 of the stored decimals,
  exactly (Fractions), compared with the stated bush ball.
- `quick_struct.py`, `tiny_entries.py` (from `cgpt_orders39_40_b/`), `nodes_weights.py` (new): weights, largest
  entries, listed zeros, tiny entries, nodes.
- `stage_counts.py` (from `cgpt_orders39_40_b/`, orders changed to 40-42): lower bounds and construction counts from
  the project code (run from the project root).
- `make_perturbed.py` (negative control), `summarize.py` (tables from `logs/`, output `logs/summary.txt`), `launch.sh`,
  `runqueue.sh`, `queues/qall`, `queues/qd` (workstation job lists), `rk4.txt` (control).

## Results

### Structure [X on the decimal strings] (`logs/parse_check.log`, `tiny_entries.log`, `nodes_weights.log`)

- s = 187; 17,391 = 187 * 186 / 2 a entries listed, all strictly lower triangular (explicit), row 1 empty; b listed
  for all 187 stages. Every nonzero entry has 275 significant digits.
- Listed zeros: 2097 a entries and 34 b entries. Nonzero but tiny: 64 a entries (4.6e-1938 to 2.5e-1897) and 65 b
  entries (up to 1.5e-220); all lie within the stated bound of zero. The next smallest nonzero entries are
  2.9e-37 (a) and 1.8e-22 (b).
- Every stage's increment is used, also after the entries below 1e-100 are set to zero.
- max |a| = 3.2562e68 at a(105,70); max |b| = 3.1645e37 at b_161. The README's 3.26e68 and 3.16e37 are correct.
- c = A1 lies in [-0.4980 (stage 37), 3.1815 (stage 105)]; stage 105 is a scaled stage: b_105 = -1.77e-22, its row
  holds the five largest entries of A (up to 3.3e68). 103 rows (85..187) have entries above 1e20. Only b_177 = -12.1
  and b_178 = -0.871 lie in [1e-3, 1e3]; b_1 = -7.7e13, b_187 = 5.8e5. c_s - 1 = -9.5e-225, b.1 - 1 = 8.1e-239.

### Order conditions on the stored decimals [N; every number is an Arb enclosure for the stored decimals, I]

| file | p | all 141,083 trees through order 15: max abs d | random trees, orders 1..p: max abs d | order p+1: min abs d (202 trees) | bush d at p+1 | forest_random 1..p / p+1 | series 350 digits (sys 11-13) 1..p / p+1 min | series 500 digits (sys 14-16) 1..p / p+1 min |
|---|---|---|---|---|---|---|---|---|
| s187 | 41 | 8.5e-184 | 3.6e-125 | 7.3e-8 | -2.569629315832e-2 | 3.3e-207 / 9.4e-21 | 8.6e-134 / 5.4e51 | 4.6e-133 / 5.8e48 |

- 202 trees per order (bush, tall, 200 random; all distinct from order 14 on; seed 20261241). Every order-42 tree
  tested fails; the tall tree gives -3.5e64. Ball radii are below 1e-308 (printed as 0), so these are the defects of
  the stored decimals to all printed digits.
- The defects grow with the order: about 1e-189 through order 11 (the size of the stated rounding), at most 1.0e-179
  through order 22, then 2.9e-159 at 23, 8.9e-146 at 24 and about 1e-125 at orders 37-41 (`logs/own_s187.log`). The
  series tests show the same step between orders 22 and 23. The low-order defects of about 1e-189 suggest that the
  entries are accurate to about the stated 2e-190 (relative), not to all 275 printed digits [H]; such errors in
  entries of size up to 3e68, combined with weights up to 3e37, explain the size of the higher-order defects [H]; the step at order 23 probably reflects the correction
  part (dense predictor of order 20, Theorem E with 20 + 19 + 2) [H]. The margin to order 42 is about 117 orders of
  magnitude (own trees), 186 (forest) and 180 (series).
- `forest_random.py` scales each defect by its largest term; the series tests report relative errors of Taylor
  coefficients on random nonlinear 3-dimensional systems (the large values at order 42 reflect the large coefficients).
  350 and 500 digits on different systems give the same picture, so the series tests are not limited by precision.
- The README's own series audit (below 5e-121 through order 41, on other systems and with another scaling) [Q,
  `cgpt/order41/README.md`, "Coefficients and replay"] is of the same size or larger than ours.

### Bush defect and low-order sums of the decimals [X] (`bush_vs_readme.py`, `logs/bush_vs_readme.log`)

| b.1 - 1 | 2 b.c - 1 | 41 b.c^40 - 1 | 42 b.c^41 - 1 (decimals, exact) | README |
|---|---|---|---|---|
| 8.1e-239 | -2.5e-191 | 3.6e-199 | -2.5696293158324952732189911489305058791821e-2 | [-0.0256962931583249527321899114893 +/- 5.06e-33] |

The exact bush value of the decimals lies in the stated ball: its distance from the stated midpoint is 5.05879e-33,
below the radius 5.06e-33 by 1.2e-36. The radius is essentially the rounding of the 31-digit midpoint.

### Stated error bound as balls [I, given the bound Q]

Every listed entry x replaced by x +/- 2e-190 max(1, |x|); all trees through order 8 and 100 random trees (plus bush
and tall) per order 1..42, seed 4141, 2000 bits (`logs/claim_s187.log`); bush and tall tree separately
(`logs/bushrad_s187.log`).

| orders 1..41: enclosures excluding 0 / tested, largest radius | order 42: enclosures excluding 0 / tested, min abs d | bush enclosure at 42 |
|---|---|---|
| 0 / 4382, 9.3e-16 | 102 / 102, >= 7.7e-7 | midpoint -2.5696293158324952732189911489305058791820e-2, radius 1.1e-113 |

- The stated bound is consistent with order 41: every enclosure through order 41 contains 0.
- Given the bound, the exact tableau does not have order 42: every tested order-42 tree, the bush included, has an
  enclosure that excludes 0. The bush alone suffices (radius 1.1e-113 against |d| = 0.026).
- Given the bound, the exact bush defect lies in the README's stated ball: Arb confirms that the bush enclosure is
  contained in [-0.0256962931583249527321899114893 +/- 5.06e-33] (margin 1.2e-36, radius 1.1e-113).
- The largest radius (9.3e-16, at order 37) comes from the entries up to 3.3e68; the test of order 41 has little
  power at those orders, but the exclusion at order 42 does not need it.

### Negative control [N]

One entry changed by 1e-60 (`make_perturbed.py`, file `pert/s187_pert.txt` on the workstation): a(178,110) =
60.68, in the row of b_178 = -0.871.

| own: max abs d, random trees 1..41 | all trees through order 10 | forest 1..41 | series 350 digits 1..41 |
|---|---|---|---|
| 1.6e8 (unperturbed 3.6e-125) | 5.1e-57 (unperturbed 5.9e-189) | 2.4e-77 (3.3e-207) | 0.66 (8.6e-134) |

Every test detects the change.

### Positive controls [N]

- RK4: orders 1..4 hold (to the 188-digit rounding of `rk4.txt`), every order-5 tree fails.
- c180 (FINDINGS 225): all trees through order 15 max 1.5e-154 (the same value as in
  `realization/checks/cgpt_orders39_40_b/`); random trees with a new seed through order 40 at most 2.0e-87 (earlier
  1.2e-83), order 41 fails (min 3.3e-12), bush +2.784301504827e-8 (as before); forest_random (seed 4141, 500 digits)
  5.0e-136 / 7.6e-3 (earlier seed 4040: 2.9e-138 / 1.6e-3); series 300 digits on systems 4-6: output identical to the
  earlier check; 350 digits on systems 11-13: 1.4e-96 / 1.9e67.

### Stage counts [X, project code, `stage_counts.py`; Q where marked]

| p | lower bound (`figures/lower_bounds.txt`) | new | `a(p, False)` (`realization/checks/nonlinear/bounds.py`) | `construction(p)` (`figures/stage_bounds.py`) | modulo a prime (`realization/nonlinear/build/table.log`, `build_large.log`) [Q] | heuristic (`realization/recipe_enum/NOTES.md` 9.3) [Q] |
|---|---|---|---|---|---|---|
| 41 | 110 | 187 | 223 | 261 | 187 | 183 |

No earlier method of order 41 is in FINDINGS.md or `search/solutions/`. The README's block counts are consistent:
48 + 27 + 9 + 10 = 94 and 48 + 27 + 8 + 1 + 9 = 93, total 187; the layer table lists 4+3+2+1+2+3+3+4+3+2 = 27
degrees [X, arithmetic].

## Reproduce

Workstation folder `~/rk_chk_cgpt41_b` (code in `code/`, tableaux in `tab/`, perturbed file in `pert/`, logs in
`logs/`); Julia environment = copy of the `Project.toml`/`Manifest.toml` of `~/rk_certnum/env`, with
`JULIA_DEPOT_PATH=<own depot>:~/rk_certnum/depot`. `bash code/launch.sh CORE queues/qall` runs the queue (16 GB cap, one
core, single-threaded); `queues/qd` runs the two `bush_radius.jl` jobs. Run times and peak memory: own check 21 min
(6.9 GB), 15 min for c180 (6.6 GB); forest_random 24-27 min (at most 1.3 GB); series tests about 1 min (0.1 GB); ball
run with the stated bound 1.5 min (0.6 GB); negative control own check 1.7 min; `bush_radius.jl` a few seconds. All
jobs exited with status 0; none is running. Laptop (seconds each), from this folder with F =
`../../../search/solutions/s187_p41_exact_1.txt`: `python3 parse_check.py F 187`, `python3 tiny_entries.py F`,
`python3 quick_struct.py F`, `python3 nodes_weights.py F`, `python3 bush_vs_readme.py F 41
-0.0256962931583249527321899114893 5.06e-33` (15 s); from the project root
`python3 realization/checks/cgpt_order41_187_b/stage_counts.py`; here `python3 summarize.py`.

## Open

- The existence proof (an exact real algebraic tableau within 2e-190 max(1, |v|) of the decimals; the seed in both
  orientations, the layer construction, dense order 20, the six pencil roots and their interval Newton certificates,
  Theorem E) is not checked here; that is check A's part.
- Exhaustive tree checks stop at order 15; orders 16..42 are sampled (202 trees per order, 102 with the stated bound).
