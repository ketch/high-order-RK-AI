# Notes of check B: ChatGPT's explicit methods of orders 39 (172 stages) and 40 (180 stages) (2026-12-12)

Checker B (independent numerical verification of the stored tableaux; another checker works separately), reporting to
the realization supervisor. Verdicts and numbered corrections: `CHECK.md`. Labels: [N] numerical, [I] ball arithmetic
(Arb), [X] exact rational arithmetic on the stored decimals, [Q] quoted, [H] heuristic.

## Notation

p: claimed order; s: number of stages; A, b: the tableau; c = A1. For a rooted tree t with children u_1..u_m:
Phi(t) = prod_i (A Phi(u_i)) (entrywise; Phi(single vertex) = 1), gamma(t) = |t| prod_i gamma(u_i). Normalized defect
d(t) = gamma(t) b.Phi(t) - 1; order p holds iff d(t) = 0 for all t with |t| <= p. Bush tree of order p+1:
d = (p+1) b.c^p - 1 (componentwise power), the README's "approximate next bush". Tall tree of order n:
d = n! b.A^(n-1) 1 - 1. Stated bound E: the header and README bound |x_exact - x_printed| < E max(1, |x_printed|),
E = 1e-200.

## Files (in `search/solutions/`; description `cgpt/order39-40/README.md`, read only; no cgpt code run or imported)

`s172_p39_exact_1.txt` (p = 39), `s180_p40_exact_1.txt` (p = 40). Short names s172, s180. Positive control c166 =
`s166_p38_reduced_1.txt` (FINDINGS 221, checked twice).

## Programs (all in this folder)

- `own_trees.jl`: copied unchanged from `realization/checks/cgpt_reduced33_38_b/` (written by a checker, independent
  of `cgpt/`). Nemo/Arb balls, here at `PREC=2000` bits for s172 and s180 (entries up to 5.2e89 with 225 digits) and
  1500 bits for the controls. Structure checks, all trees through order NEX (counts asserted against OEIS A000081),
  NSAMP uniformly random rooted trees per order (Nijenhuis-Wilf RANRUT) plus bush and tall tree at every order 1..p+1;
  optional RELERR = stated bound as ball radii (radius RELERR max(1, |x|) on every listed entry, including listed
  zeros; in both files every strictly lower-triangular entry is listed).
- `realization/checks/tools/forest_random.py` (project tool, unchanged; new seed 4040, 400 digits).
- `series_test_args.py`: copy of `realization/checks/tools/series_test_own.py` with only digits and system seeds as
  arguments; 300 digits on systems 4, 5, 6 and 400 digits on systems 7, 8, 9.
- `bush_exact.py`: b.1 - 1, 2 b.c - 1, p b.c^(p-1) - 1 and the bush defect at p+1 of the stored decimals, exactly (Fractions).
- `quick_struct.py`, `tiny_entries.py`: weights, largest entries, listed zeros and tiny entries (exact decimals).
- `stage_counts.py`: lower bounds and construction counts from the project code (run from the project root).
- `make_perturbed.py` (negative control), `summarize.py` (tables from `logs/`, output `logs/summary.txt`), `launch.sh`,
  `runqueue.sh`, `queues/` (workstation job lists), `rk4.txt` (control).

## Results

### Structure [X on the decimal strings]

| file | s | listed a / b | listed zeros a, b | nonzero entries < 1e-100: a, b (largest) | max abs a | max abs b | c range |
|---|---|---|---|---|---|---|---|
| s172 | 172 | 14706 / 172 | 2063, 34 | 51 (<= 5e-1362), 58 (<= 1.8e-235) | 1.486e54 | 1.73e27 | [-0.498, 1.149] |
| s180 | 180 | 16110 / 180 | 2221, 34 | 89 (<= 4e-1191), 58 (<= 1.2e-235) | 5.200e89 | 2.46e24 | [-81.24, 1.149] |

Both: every strictly lower-triangular entry listed, none on or above the diagonal (explicit), row 1 empty, b listed for
every stage, c_s = 1 [I], every stage's increment used (also after setting the entries below 1e-100 to zero), at most
225 significant digits. The largest |a| agree with the README (1.49e54, 5.20e89). Apart from b_1 (39.2 and 50.9; row 1
is the zero stage) no weight lies in [1e-3, 1e3] except b_163 = 1.5e-3 (s172) and b_171 = -0.033 (s180); the
weights reach 1.7e27 and 2.5e24 and cancel. In s180, stage 97 has b_97 = 2.15e-86, row entries up to 5e89 and
c_97 = -81.24 (a scaled stage).

### Order conditions on the stored decimals [N; every number is an Arb enclosure for the stored decimals, I]

| file | p | all 141,083 trees through order 15: max abs d | random trees, orders 1..p: max abs d | order p+1: min abs d (202 trees) | bush d at p+1 | forest_random 1..p / p+1 | series 300 digits (sys 4-6) 1..p / p+1 min | series 400 digits (sys 7-9) 1..p / p+1 min |
|---|---|---|---|---|---|---|---|---|
| s172 | 39 | 2.5e-147 | 4.1e-93 | 1.6e-12 | -6.707310732475e-11 | 1.0e-166 / 5.6e-23 | 1.5e-101 / 5.7e37 | 7.2e-102 / 1.1e36 |
| s180 | 40 | 1.5e-154 | 1.2e-83 | 5.0e-12 | +2.784301504827e-8 | 2.9e-138 / 1.6e-3 | 2.5e-94 / 5.6e69 | 5.8e-96 / 3.5e66 |

- 202 trees per order (bush, tall, 200 random; all distinct from order 15 on); every order-(p+1) tree tested fails.
  Ball radii are below 1e-308 (printed as 0), so these are the defects of the stored decimals to all printed digits.
- The defects grow with the order on the random samples (s172: about 1e-153 through order 21, 8e-131 at 22, 4e-93 at
  39; s180: 7e-153 through 21, 1e-110 at 30, 1e-83 at 40), as expected from rounding of 225-digit entries of size up
  to 1e54 / 5e89 combined with weights up to 1e27 [H]. The margin to order p+1 is about 80 (s172) and 71 (s180)
  orders of magnitude.
- `forest_random.py` scales each defect by its largest term; the series tests report relative errors of Taylor
  coefficients on random nonlinear 3-dimensional systems (the large values at p+1 reflect the large coefficients).
  300 and 400 digits on different systems give the same picture, so the series tests are not limited by precision.
- The README's own series audit (9.24e-92 through order 39, 8.50e-84 through order 40, on other systems and with
  another scaling) [Q] is of the same size as ours.

### Bush defect and low-order sums of the decimals [X] (`bush_exact.py`)

| file | b.1 - 1 | 2 b.c - 1 | p b.c^(p-1) - 1 | (p+1) b.c^p - 1 | README |
|---|---|---|---|---|---|
| s172 | -7.2e-199 | -1.4e-154 | -2.6e-157 | -6.7073107324745e-11 | -6.7073107325e-11 |
| s180 | -2.1e-201 | 1.2e-162 | -3.5e-146 | +2.7843015048270e-8 | +2.7843015048e-8 |

### Stated error bound as balls [I, given the bound Q]

Every listed entry x replaced by x +/- 1e-200 max(1, |x|); all trees through order 8 and 100 random trees (plus bush
and tall) per order 1..p+1, 2000 bits (`logs/claim_*.log`).

| file | orders 1..p: enclosures excluding 0 / tested, largest radius | order p+1: enclosures excluding 0 / tested, min abs d | bush enclosure at p+1 |
|---|---|---|---|
| s172 | 0 / 4178, 4.8e-50 | 102 / 102, >= 7.6e-15 | -6.707310732475e-11, radius below 1e-50 |
| s180 | 0 / 4280, 2.7e-18 | 102 / 102, >= 3.2e-14 | +2.784301504827e-8, radius below 1e-50 |

So the stated bound is consistent with order p (every enclosure through order p contains 0), and, given the bound,
the exact tableaux do not have order p+1: every tested order-(p+1) tree, the bush included, has an enclosure that
excludes 0. Unlike the reduced files of orders 33-38 (`realization/checks/cgpt_reduced33_38_b/CHECK.md`, item 1),
the stated bound here is strong enough for the bush exclusion by itself. The radii at the highest orders of s180
(2.7e-18) are large because of entries up to 5e89; the test of order p has little power there, but the exclusion at
p+1 does not need it.

### Negative controls [N]

One entry changed by 1e-60 (`make_perturbed.py`, files in `pert/` on the workstation): a(163,132) = -40.25 of s172
(b_163 = 1.5e-3) and a(171,133) = 1.78 of s180 (b_171 = -0.033).

| file | own: max abs d, random trees 1..p | all trees through order 10 | forest 1..p | series 300 digits 1..p |
|---|---|---|---|---|
| s172 | 1.5e6 (unperturbed 4.1e-93) | 1.1e-59 (unperturbed 5.3e-153) | 3.7e-76 (1.0e-166) | 3.5e-11 (1.5e-101) |
| s180 | 5.4e10 (1.2e-83) | 2.7e-58 (8.4e-161) | 9.7e-60 (2.9e-138) | 3.1e8 (2.5e-94) |

Every test detects the change.

### Positive controls [N]

- RK4: orders 1..4 hold (to the 188-digit rounding of `rk4.txt`), every order-5 tree fails.
- c166 (FINDINGS 221): all trees through order 15 max 3.3e-147 (the same value as in
  `realization/checks/cgpt_reduced33_38_b/`), random trees with a new seed through order 38 at most 1.5e-76, order 39
  fails (min 6.1e-4), bush 5131.401942701 (as before); forest_random (new seed, 400 digits) 9.5e-142 / 3.9e-4 (earlier
  check: 1.6e-140 / 3.9e-4); series 300 digits systems 4-6: 2.7e-83 / 2.8e84 (identical to the earlier check).

### Stage counts [X, project code, `stage_counts.py`]

| p | lower bound (`figures/lower_bounds.txt`) | new | `a(p, False)` (`realization/checks/nonlinear/bounds.py`) | `construction(p)` (`figures/stage_bounds.py`) | heuristic (`realization/recipe_enum/NOTES.md` 9.3) [Q] |
|---|---|---|---|---|---|
| 39 | 103 | 172 | 210 | 246 | 166 |
| 40 | 106 | 180 | 216 | 253 | 174 |

The README's predictor + correction splits (87 + 85 and 86 + 94) agree with its block counts (predictor: seed and
endpoint 48, ordinary stages 1 + ... + 6 = 21, eight degree-18 rows, 10 or 9 evaluations; correction: 48, 21 or 28,
7 or 8 preparations, base row, chain of 8 or 9) [X, arithmetic].

## Reproduce

Workstation folder `~/rk_chk_cgpt3940_b` (code in `code/`, tableaux in `tab/`, perturbed files in `pert/`, logs in
`logs/`); Julia environment = copy of the `Project.toml`/`Manifest.toml` of `~/rk_certnum/env`, with
`JULIA_DEPOT_PATH=<own depot>:~/rk_certnum/depot`. `bash code/launch.sh CORE queues/qX` runs a queue (16 GB cap, one
core, single-threaded). Run times and peak memory: own check 15 min (s172, 6.6 GB) and 17 min (s180, 6.9 GB),
11 min for c166 (5.4 GB); forest_random 15-18 min (at most 1.1 GB); series tests under 1 min; ball runs with the
stated bound under 1.5 min (0.7 GB). All jobs exited with status 0; none running. Laptop (seconds each):
`python3 bush_exact.py FILE P`, `python3 tiny_entries.py FILE`, `python3 quick_struct.py FILE`; from the project root
`python3 realization/checks/cgpt_orders39_40_b/stage_counts.py`; here `python3 summarize.py`.

## Open

- The existence proofs (exact real algebraic tableaux within 1e-200 of the decimals, the reflected seed, dense order
  19, the pencil roots and their interval Newton certificates, Theorem E) are not checked here; that is check A's part.
- Exhaustive tree checks stop at order 15; orders 16..p+1 are sampled (202 trees per order, 102 with the stated bound).
