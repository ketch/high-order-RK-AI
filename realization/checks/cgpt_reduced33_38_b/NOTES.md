# Notes of check B: ChatGPT's explicit methods of orders 33-38 (reduced adjoints) and the 209-stage order-38 method (2026-12-12)

Checker B (independent numerical verification of the stored tableaux; another checker works separately), reporting to
the realization supervisor. Verdicts and numbered corrections: `CHECK.md`. Labels: [N] numerical, [I] ball arithmetic
(Arb), [X] exact rational arithmetic on the stored decimals, [Q] quoted, [H] heuristic.

## Notation

p: claimed order; s: number of stages; A, b: the tableau; c = A1. For a rooted tree t with children u_1..u_m:
Phi(t) = prod_i (A Phi(u_i)) (entrywise; Phi(single vertex) = 1), gamma(t) = |t| prod_i gamma(u_i). Normalized defect
d(t) = gamma(t) b.Phi(t) - 1; order p holds iff d(t) = 0 for all t with |t| <= p. Bush tree of order p+1:
d = (p+1) b.c^p - 1 (componentwise power), the quantity in the file headers. Tall tree of order n: d = n! b.A^(n-1) 1 - 1.
"Stated bound" E: the header's bound on |x_exact - x_printed| / max(1, |x|) (1e-148 for s209, 1e-65 for the six reduced files).

## Files (in `search/solutions/`, uncommitted at the time of the check; descriptions `cgpt/order38/README.md`, `cgpt/reduced33-38/README.md`, read only; no cgpt code run or imported)

`s209_p38_dense22_1.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) (p = 38), `s126_p33_reduced_1.txt`, `s134_p34_reduced_1.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md), `s140_p35_reduced_1.txt`,
`s148_p36_reduced_1.txt`, `s157_p37_reduced_1.txt`, `s166_p38_reduced_1.txt`. Short names below: s209, s126, ..., s166.

## Programs (all in this folder)

- `own_trees.jl`: the program of `realization/checks/cgpt_orders33_37_b/` (written by a checker, independent of `cgpt/`),
  extended only by (a) the count "excl0" of defect enclosures that exclude zero and (b) the option `SHOWEXCL=1`, which
  prints the order-(p+1) trees whose enclosure excludes zero. Nemo/Arb balls, here at `PREC=1500` bits. Structure checks,
  all trees through order NEX (counts asserted against OEIS A000081), NSAMP uniformly random rooted trees per order
  (Nijenhuis-Wilf RANRUT) plus bush and tall tree at every order 1..p+1; optional RELERR = stated bound as ball radii
  (radius RELERR max(1, |x|) on every listed entry, unlisted entries exactly zero).
- `realization/checks/tools/forest_random.py` (project tool, unchanged; seed 31337, 300 digits).
- `series_test_args.py`: copy of `realization/checks/tools/series_test_own.py` with only two changes (digits and system
  seeds from the command line); run at 300 digits on systems 4,5,6 and at 200 digits on systems 7,8,9.
- `bush_vs_header.py`: the bush defect of the stored decimals in exact rational arithmetic, compared with the header interval.
- `make_perturbed.py` (negative control, exact decimal arithmetic), `summarize.py` (tables from `logs/`, output in
  `logs/summary.txt`), `launch.sh`, `runqueue.sh`, `queues/` (workstation job lists), `rk4.txt` (control).

## Results

### Structure [X on the decimal strings]

| file | s | listed a / b entries | listed zeros a, b | nonzero entries < 1e-100 (a, b), largest | max abs a | max abs b | c range |
|---|---|---|---|---|---|---|---|
| s209 | 209 | 7852 / 209 | 122, 126 | 223, 17; <= 9.3e-179 | 2.53e22 | 4.84e26 | [-0.971, 1.457] |
| s126 | 126 | 7027 / 126 | 121, 19 | 193, 47; <= 9.3e-179 | 1.17e27 | 6.53e14 | [-0.971, 1.457] |
| s134 | 134 | 7956 / 134 | 160, 26 | 223, 47; <= 2.0e-167 | 5.49e42 | 5.94e13 | [-5.131, 1.578] |
| s140 | 140 | 8700 / 140 | 160, 26 | 246, 47; <= 5.0e-162 | 2.34e32 | 1.07e18 | [-0.971, 1.578] |
| s148 | 148 | 9745 / 148 | 160, 26 | 277, 47; <= 5.1e-158 | 1.30e41 | 1.40e27 | [-0.971, 1.578] |
| s157 | 157 | 11097 / 157 | 169, 26 | 336, 55; <= 1.5e-159 | 1.08e53 | 2.58e25 | [-0.971, 1.578] |
| s166 | 166 | 12430 / 166 | 169, 26 | 336, 55; <= 2.4e-154 | 3.98e50 | 1.82e38 | [-0.971, 1.578] |

In every file: no entry on or above the diagonal (explicit), row 1 empty, b listed for every stage, c_s = 1, every
stage's increment is used (also after setting the entries below 1e-100 to zero). Significant digits: 150 (s209, s126-s148),
225 (s157, s166), as the READMEs state. The largest |a| agree with the reduced README's table (1.17e27, 5.49e42, 2.34e32,
1.3e41, 1.08e53, 3.98e50) [X].

### Order conditions on the stored decimals [N; every number is an Arb enclosure for the stored decimals, I]

| file | p | all 141,083 trees through order 15: max abs d | random trees, orders 1..p: max abs d | order p+1: min abs d (202 trees) | bush d at p+1 | forest_random 1..p / p+1 | series 300 digits (sys 4-6) 1..p / p+1 min | series 200 digits (sys 7-9) 1..p / p+1 min |
|---|---|---|---|---|---|---|---|---|
| s209 | 38 | 2.7e-113 | 5.9e-71 | 4.5e-13 | -2.059785701598e-08 | 8.4e-115 / 6.6e-19 | 1.1e-70 / 3.3e21 | 1.4e-72 / 1.7e20 |
| s126 | 33 | 3.6e-110 | 2.2e-83 | 2.0e-16 | 6.198254194315e-13 | 4.7e-119 / 1.8e-16 | 1.3e-89 / 1.9e7 | 1.6e-90 / 1.1e6 |
| s134 | 34 | 7.3e-113 | 3.6e-85 | 1.3e-12 | 2.948061087340e-10 | 1.0e-110 / 2.8e-9 | 3.7e-91 / 6.3e8 | 5.9e-92 / 2.5e7 |
| s140 | 35 | 1.6e-108 | 2.7e-79 | 7.0e-15 | 3.245685028666e-09 | 4.4e-118 / 5.4e-15 | 1.3e-86 / 1.1e10 | 7.3e-87 / 1.3e9 |
| s148 | 36 | 2.0e-90 | 4.5e-54 | 5.0e-14 | 1.709060522243e-05 | 9.8e-106 / 2.7e-5 | 5.0e-60 / 1.3e48 | 2.1e-60 / 1.4e47 |
| s157 | 37 | 2.3e-157 | 6.3e-84 | 4.1e-12 | 8.679794997032e-07 | 8.1e-139 / 5.2e-14 | 1.1e-90 / 4.6e38 | 1.0e-91 / 3.0e36 |
| s166 | 38 | 3.3e-147 | 4.3e-77 | 6.3e-03 | 5.131401942701e+03 | 1.6e-140 / 3.9e-4 | 2.7e-83 / 2.8e84 | 5.0e-84 / 3.7e81 |

- The random samples have 202 trees per order (bush, tall, 200 random; all distinct from order 15 on, out of up to
  1.4e15 trees at order 38); every order-(p+1) tree tested fails in every file. Ball radii are below 1e-308 everywhere
  (printed as 0), so the values are the defects of the stored decimals to all printed digits.
- `forest_random.py` scales each defect by its largest term; the series tests report relative errors of Taylor
  coefficients on random nonlinear 3-dimensional systems (the large values at p+1 reflect the large coefficients).
- 200 and 300 digits give the same picture on different systems, so the series tests are not limited by working precision.
- s148 is the least accurate file: 4.5e-54 on the d scale and 5e-60 in the series test; the reduced README reports
  8.3e-57 for this file in its own series test, also its worst [Q]. Its low-order defects (4.5e-96 at order 2) are larger
  than in the other files (<= 7e-115); this is consistent with 150-digit rounding of entries up to 1.3e41 combined with
  weights up to 1.4e27 [H]. The margin to order p+1 is still about 40 orders of magnitude.

### Bush defect of the decimals versus the header interval [X]

`logs/bush_vs_header.log` (exact rationals): the bush defect of the stored decimals lies inside the open header interval
in all seven files: -2.05978570159762299e-8 (s209), 6.19825419431472e-13, 2.94806108734031809e-10, 3.24568502866585992e-9,
1.70906052224285446446e-5, 8.67979499703235817073e-7, 5131.4019427011964842914596280 (s126..s166). The header intervals
have relative widths 9.7e-15, 3.2e-12, 6.8e-15, 6.2e-16, 1.2e-19, 2.3e-18, 3.9e-28. This reproduces the "decimal
bush" check that the reduced README describes. The README tables' approximate values (6.19825e-13, 2.94806e-10,
3.24569e-9, 1.70906e-5, 8.67979e-7, 5131.4; order38 README: between -2.060e-8 and -2.059e-8) agree.

### Stated error bounds as balls [I, given the bounds Q]

Every listed entry x replaced by x +/- E max(1, |x|) (E = 1e-148 for s209, 1e-65 for the others); all trees through
order 8 and 100 random trees (plus bush and tall) per order 1..p+1 (`logs/claim_*.log`; extra samples in `claimx_*`, `claimy_*`).

| file | E | orders 1..p: enclosures excluding 0 / tested, largest radius | order p+1: enclosures excluding 0 / tested | bush enclosure at p+1 | trees certified nonzero at p+1 (examples) |
|---|---|---|---|---|---|
| s209 | 1e-148 | 0 / 4076, 8.4e-52 | 102 / 102 (min abs d >= 2.1e-13) | -2.059785701598e-8 (radius tiny) | all tested |
| s126 | 1e-65 | 0 / 3566, 2.9e8 | 34 / 102 | 6.198254194315e-13 (radius tiny) | bush and 33 others |
| s134 | 1e-65 | 0 / 3668, 3.6e24 | 21 / 102 | 2.948061087340e-10 | bush and 20 others |
| s140 | 1e-65 | 0 / 3770, 5.1e19 | 38 / 102 | 3.245685028666e-9 | bush and 37 others |
| s148 | 1e-65 | 0 / 3872, 1.5e46 | 3 / 102; 4 / 302 in a second sample | [1.709060521e-5, 1.709060523e-5] | bush, tall (-1.64e40), two others |
| s157 | 1e-65 | 0 / 3974, 9.5e68 | 1 / 102; 1 / 1002 in a second sample | [-6.9e-8, 1.8e-6]: **contains 0** | tall tree only (d = -2.19e50) |
| s166 | 1e-65 | 0 / 4076, 2.8e77 | 3 / 102; 3 / 302 in a second sample | [3412.5, 6850.3] | bush, tall (-8.26e60), one other |

Consequences:
- **Consistency with the stated bounds:** at orders 1..p every enclosure contains 0 in every file, as it must if the
  exact tableau has order p and lies within the stated bound of the decimals. For s209 this is a sharp test (radii
  <= 8.4e-52); for the reduced files the radii are so large (1e8 to 1e77) that the test has little power.
- **Order p+1 fails for the exact tableaux, given only the stated bounds** [I given Q]: in every file at least one tested
  order-(p+1) tree has an enclosure that excludes zero (the bush tree for s209 and s126-s148, s166; the tall tree for s157).
- With E = 1e-65, naive propagation does not exclude zero for most order-(p+1) trees of the reduced files, and for s157
  it does not exclude zero for the bush defect. So the header's bush interval for s157 (relative width 2.3e-18), and
  the narrow intervals for s148 and s166, cannot be derived from the stated decimal error bound; they come from
  ChatGPT's certificate on the enclosures of the algebraic tableau, which this check did not examine [Q].
- The observed defects (e.g. 4.3e-77 at order <= 38 for s166 with |a| up to 4e50) and the fact that the decimal bush
  lies inside header intervals of relative width down to 4e-28 indicate that the decimals are far more accurate than
  1e-65 [H]; the stated bound is a valid but loose upper bound as far as this check can tell.

### Negative controls [N]

One entry of order one changed by 1e-60 in each file (`make_perturbed.py`, files in `pert/` on the workstation):
a(71,24) of s209 (b_71 = 0), a(65,64) of s126-s148, a(72,71) of s157 and s166 (|b_i| > 1e-3 in these rows).

| file | own: max abs d, random trees 1..p | first order with abs d > 1e-40 | forest 1..p | series 300 digits 1..p |
|---|---|---|---|---|
| s209 | 6.7e-12 | 22 | 5.8e-49 | 7.1e-6 |
| s126 | 8.2e-18 | 20 | 1.3e-51 | 9.7e-22 |
| s134 | 6.0e-18 | 20 | 2.6e-40 | 3.1e-19 |
| s140 | 2.0e-11 | 18 | 8.0e-46 | 2.4e-14 |
| s148 | 2.5e5 | 2 | 5.6e-43 | 9.3e3 |
| s157 | 1.6e18 | 13 | 3.7e-35 | 3.9e14 |
| s166 | 6.5e25 | 2 | 6.7e-37 | 1.4e22 |

All far above the unperturbed values (table above): every test detects a 1e-60 change. The column "first order" uses
an arbitrary threshold 1e-40: in s126-s166 the change is already visible at low order (all trees through order 10:
3.3e-48, 7.8e-48, 1.9e-42, 1.0e-34, 2.4e-44, 5.4e-32 instead of <= 2e-90), of size about b_i 1e-60. In s209 the
perturbed stage has b_71 = 0, and through order 10 the defects stay at the unperturbed level (7.9e-114); the change
shows at higher order (6.7e-12 among the random trees, from order 22 above 1e-40).

### Positive controls [N]

- RK4: orders 1..4 hold (to the 188-digit rounding of `rk4.txt`), all 9 trees of order 5 fail.
- `search/solutions/s143_p34_dense18_1.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) (FINDINGS 218, checked twice): all trees through order 15 max 3.3e-120 (the
  same value as in `realization/checks/cgpt_orders33_37_b/`), random trees with the new seed through order 34 at most
  5.9e-79, order 35 fails (min 1.2e-17), bush 1.415607096277e-12 (as before); forest_random (new seed, 300 digits)
  1.2e-120 / 6.4e-17; series 300 digits systems 4-6: 5.9e-87 / 1.1e12 (identical to the earlier 200-digit run on the
  same systems).

### Stage counts

See `CHECK.md`. Previous construction counts at order 38 [X, computed with the project code]: `a(38, False)` of
`realization/checks/nonlinear/bounds.py` = 202; `construction(38)` of `figures/stage_bounds.py` = 237. Lower bound 99
(`figures/lower_bounds.txt`).

## Reproduce

Workstation folder `~/rk_chk_cgpt3338_b` (code in `code/`, tableaux in `tab/`, perturbed files in `pert/`, logs in
`logs/`); Julia environment = copy of the `Project.toml`/`Manifest.toml` of `~/rk_certnum/env`, with
`JULIA_DEPOT_PATH=<own depot>:~/rk_certnum/depot`. `bash code/launch.sh CORE queues/qNN` runs a queue (16 GB cap, one
core, single-threaded). Run times: own check 5-14 min per file (NEX = 15, NSAMP = 200, 1500 bits; peak 6.6 GB for s209);
forest_random 4.5-15 min (peak 1.3 GB); series tests under 1 min; ball runs with the stated bounds under 1 min.
Runs from 05:01 to 06:28 (workstation time) on 2026-12-12; all jobs exited with status 0; none running.
`python3 summarize.py` here rebuilds `logs/summary.txt`; `python3 bush_vs_header.py FILE P` the exact bush comparison
(a few seconds per file on the laptop).

## Open

- The existence proofs (exact real algebraic tableaux within the stated error of the decimals, Theorem E joins, the
  reflected order-18 seed, the pencil roots) are not checked here; that is check A's part.
- The nine intermediate tableaux `s136_p34`, `s142_p35`, `s158_p36`, `s173_p37`, `s189_p38`, `s149_p36`, `s165_p37`,
  `s180_p38`, `s158_p37` (`_reduced_1.txt`) listed in the reduced README were not checked.
- Exhaustive tree checks stop at order 15; orders 16..p+1 are sampled (202 trees per order).
