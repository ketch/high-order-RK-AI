# Notes of check B: ChatGPT's 147-stage explicit method of order 36 (2026-12-12)

Checker B: independent numerical verification of the stored tableau. Another checker (A) works separately on the
same claim. This checker reports to the realization supervisor. Verdict and corrections: `CHECK.md`.

Labels: [X] exact rational arithmetic on the stored decimals, [I] ball arithmetic (Arb), [N] numerical, [Q] quoted,
[H] heuristic.

## Notation

- p = 36 is the claimed order; s = 147 is the number of stages; A and b are the tableau; c = A1.
- For a rooted tree t with children u_1..u_m:
  - Phi(t) = prod_i (A Phi(u_i)), taken entrywise, with Phi(single vertex) = 1;
  - gamma(t) = |t| prod_i gamma(u_i).
- Normalized defect: d(t) = gamma(t) b.Phi(t) - 1. Order p holds iff d(t) = 0 for every t with |t| <= p.
- Bush tree of order 37: d = 37 b.c^36 - 1 (componentwise power). This is the quantity in the file header.
- Tall tree of order n: d = n! b.A^(n-1) 1 - 1.
- E is a stated bound on |x_exact - x_printed| / max(1, |x_exact|) for every coefficient. Two values are stated:
  - the README and `cgpt/order36-gap/replay.log` give E < 4e-100 ("Coefficient error bound 3.6987717291301096e-100") [Q];
  - the file header gives "Certified scaled decimal error < 1e-65" [Q].
- In the ball runs E is applied as the radius E' max(1, |x|) around the printed x.
  - E' = 4.01e-100 covers 4e-100 measured relative to max(1, |x_exact|): 4e-100/(1 - 4e-100) < 4.01e-100.
  - E' = 1e-65 is the header's bound used as written.

## File

- Tableau: `search/solutions/s147_p36_reduced_1.txt` (untracked at the time of the check; md5 509593063b06437c52e75f07d1ca8d99).
- Description: `cgpt/order36-gap/README.md`, read only.
- No cgpt code was run or imported.

## Programs (all in this folder)

- **`parse_check.py`** (new, Python, exact `Fraction` arithmetic on the decimal strings). It checks:
  - syntax and duplicates;
  - strict lower triangularity, an empty row 1, and b listed for every stage;
  - that every stage is used, with and without the entries below 1e-100;
  - significant digits, largest entries, tiny entries, listed and unlisted zeros, the range of c, and sum b - 1.
- **`own_trees.jl`** (Julia, Nemo/Arb at 1500 bits). Copy of the program of `realization/checks/cgpt_reduced33_38_b/`
  (written by an earlier checker, independent of `cgpt/`), with one addition: with RELERR given and `ALLBALL=1`, the
  1119 unlisted strictly-lower a_ij and any unlisted b_i also get radius RELERR, instead of staying exactly zero.
  - It tests all rooted trees through order NEX, with counts asserted against OEIS A000081.
  - It also tests NSAMP uniformly random trees per order (Nijenhuis-Wilf RANRUT), plus the bush and tall trees, at
    every order 1..p+1.
  - It prints enclosures of the defects; "excl0" counts the enclosures that exclude 0. `SHOWEXCL=1` lists the
    order-(p+1) trees whose enclosure excludes 0.
- **`bush_radius.jl`** (new, Julia/Arb at 1500 bits). It gives the midpoint and radius of the enclosures of the
  order-37 bush and tall defects, with the decimals exact (RELERR 0) or with E as balls.
- **`bush_vs_header.py`** (copy from the precedent). It computes the bush defect of the stored decimals in exact
  rational arithmetic and compares it with the header interval.
- **`series_test_args.py`** (copy from the precedent; this is `realization/checks/tools/series_test_own.py` with
  digits and system seeds as arguments). It compares Taylor coefficients of the numerical and exact solutions on
  random nonlinear systems in R^3, y' = exp(L y) + G y/(1 - M y), at high precision (mpmath).
  - Systems with new seeds 10, 11, 12 at 300 digits and 13, 14, 15 at 200 digits.
  - The precedent used seeds 4-9.
- **`realization/checks/tools/forest_random.py`** (project tool, unchanged; new seed 27182, 300 digits).
- **`make_perturbed.py`** (negative control). **`rk4.txt`** (positive control).
- **Infrastructure:** `launch.sh` and `runqueue.sh` (workstation queue runner: one core, 16 GB resident cap,
  single-threaded); `queues/q1..q3` (job lists); `summarize.py` (prints the tables from `logs/`).

## Results

### 1. Structure [X on the decimal strings] (`logs/parse_s147.log`; the same numbers from `own_trees.jl` in `logs/own_s147.log`)

- s = 147; 9612 a entries listed and 1119 strictly-lower entries not listed (exact zeros); no entry on or above the
  diagonal, so the tableau is explicit; row 1 is empty; b is listed for all 147 stages.
- Listed zeros: a 204, b 26.
- Every stage's increment is used: some a_{k,i} or b_i is nonzero. This also holds after setting the entries below
  1e-100 to zero.
- 237 a entries and 47 b entries are nonzero but at most 7.6e-165 in absolute value. Many of them read
  -8.947368421052631578947...e-181, i.e. about -(170/19) 1e-180; they are probably exact zeros printed from
  enclosures [H]. They are far inside both stated error bounds.
- Every nonzero entry has 150 significant digits.
- max|a| = 4.1924e33 at (132, 30); max|b| = 7.8348e23 at stage 87. These agree with the README's 4.19e33 and 7.84e23.
- The nodes c = A1 lie in [-0.971382, 1.577709]; c_147 - 1 = 1.1e-125; sum b - 1 = -5.9e-127.

### 2. Order conditions on the stored decimals [N; every value is an Arb enclosure for the decimals, I]

`own_trees.jl`, PREC = 1500, NEX = 15, NSAMP = 200, seed 20261215 (`logs/own_s147.log`; 15 min, peak 5.0 GB).
All ball radii print as 0, so the values are the defects of the printed decimals.

- **All 141,083 trees through order 15:** largest |d| per order (orders 1..15):
  5.9e-127, 1.2e-106, 2.6e-106, 5.0e-106, 9.1e-106, 1.5e-105, 2.2e-105, 3.0e-105, 3.9e-105, 5.1e-105, 3.2e-104,
  7.2e-104, 2.6e-102, 8.6e-102, 1.9e-101. Overall maximum 1.9e-101.
- **Random trees, orders 16..36** (202 trees per order: bush, tall and 200 random; all distinct from order 14 on):
  largest |d| per order (orders 16..36):
  3.3e-102, 4.9e-101, 1.2e-100, 6.2e-101, 2.7e-95, 5.9e-90, 2.5e-88, 3.2e-85, 6.5e-82, 6.7e-82, 1.5e-83, 1.1e-79,
  1.9e-79, 2.3e-78, 4.5e-79, 1.8e-78, 1.2e-76, 7.5e-77, 1.3e-75, 5.5e-73, 7.2e-75.
  Maximum over orders 1..36: 5.5e-73 (order 35).
- **Order 37:** all 202 tested trees fail. min |d| = 9.9e-15, max |d| = 6.2e30.
  - Bush: d = -7.310622715494e-7.
  - Tall: d = 6.172028364649e30.
- **`forest_random.py`** (seed 27182, 300 digits; `logs/forest_s147.log`; 12 min, 0.6 GB). This tests a spanning set
  of all forests, so all trees of each order. Largest relative defects (its own scaling):
  - orders 1..36 at most 1.2e-117;
  - order 37: 3.3e-10 (fails).
- **Series tests** (`logs/series300_s147.log`, `logs/series200_s147.log`): relative errors of the Taylor coefficients.

  | systems | digits | orders 1..19 | orders 20..36 | order 37 |
  |---|---|---|---|---|
  | 10, 11, 12 | 300 | <= 4.1e-105 | <= 1.2e-80 | 8.4e30 .. 1.2e32 |
  | 13, 14, 15 | 200 | <= 3.5e-105 | <= 5.9e-80 | 1.5e31 .. 1.0e33 |

  The two precisions agree, so these runs are not limited by working precision.
- The decimals satisfy every tested condition through order 36. The defects lie between 1e-127 and 5.5e-73 on the d
  scale; the larger values belong to trees whose terms involve the large coefficients, consistent with 150-digit
  rounding of entries up to 4e33 [H].
- This file is more accurate than the earlier 148-stage order-36 file, whose maxima were 2.0e-90 through order 15 and
  4.5e-54 through order 36 [Q, `realization/checks/cgpt_reduced33_38_b/NOTES.md`].
- Order 37 fails by at least 58 orders of magnitude above that level (9.9e-15 against 5.5e-73).

### 3. Bush defect of the decimals versus the header interval [X]

`logs/bush_vs_header.log`, exact rationals:

- 37 b.c^36 - 1 of the stored decimals = -7.31062271549426399159406634753934e-7.
- This lies inside the open header interval (-731062271549426401/10^24, -731062271549426399/10^24), whose relative
  width is 2.7e-18. It is 1.6e-25 from the upper end and 1.8e-24 from the lower end.
- The Arb value (`logs/bushrad_dec.log`: -7.310622715494263485e-7, Float64 print) and the README's "a separate
  rational evaluation on the printed decimals also lands inside this interval" [Q] agree.

### 4. Stated error bounds as balls: order 37 excluded for the exact tableau [I, given the quoted bound, Q]

**Bush and tall tree** (`bush_radius.jl`; `logs/bushrad_*.log`):

| E' | unlisted entries | largest radius of c | bush 37 b.c^36 - 1 | tall 37! b.A^36 1 - 1 |
|---|---|---|---|---|
| 4.01e-100 | exact zero | 4.5e-66 | -7.310622715494263e-7 +/- 7.2e-57 | 6.172e30 +/- 2.0e-14 |
| 4.01e-100 | balls | 4.5e-66 | -7.310622715494263e-7 +/- 7.2e-57 | 6.172e30 +/- 2.0e-14 |
| 1e-65 | exact zero | 1.1e-31 | -7.310622715494263e-7 +/- 1.8e-22 | 6.172e30 +/- 4.9e20 |
| 1e-65 | balls | 1.1e-31 | -7.310622715494263e-7 +/- 1.8e-22 | 6.172e30 +/- 4.9e20 |

- With either stated bound, the bush and tall enclosures exclude 0. Given either quoted bound, the exact tableau does
  not have order 37 [I given Q].
- With E' = 4.01e-100 the enclosure of the exact bush defect has radius 7.2e-57. Since the decimal value is 1.6e-25
  inside the header interval, the enclosure lies inside the header interval: the two are consistent [I given Q].
- With E' = 1e-65 the radius 1.8e-22 exceeds the width 2e-24 of the header interval. The header interval therefore
  cannot be derived from the header's own bound 1e-65, but it can be derived from the README's 4e-100.

**More trees** (`own_trees.jl` with RELERR; all trees through order 8 and 100 random trees plus bush and tall per
order 1..37, seed 4243; and 1000 more random order-37 trees, seed 99; `logs/claim*_s147.log`):

| run | E' | orders 1..36: enclosures excluding 0 / tested | largest radius, orders 1..36 | order 37: enclosures excluding 0 / tested |
|---|---|---|---|---|
| claimE100 | 4.01e-100 | 0 / 3872 | 1.5e-7 | 101 / 102 |
| claimE100all (unlisted as balls) | 4.01e-100 | 0 / 3872 | 1.5e-7 | 101 / 102 |
| claimyE100 | 4.01e-100 | - | - | 1001 / 1002 |
| claimE65 | 1e-65 | 0 / 3872 | 3.8e27 | 15 / 102 (bush, tall and 13 others) |

The count 3872 = 200 trees through order 8 + 102 x 36 random-sample entries (orders 1..36; at low orders some samples
repeat).

- **Consistency:** at orders 1..36 every enclosure contains 0, as it must if the exact tableau has order 36 and lies
  within the stated bound of the decimals. With 4.01e-100 the radii are at most 1.5e-7, so this is a test with some
  power; with 1e-65 the radii reach 3.8e27, and the test has almost none.
- **Order 37 fails for the exact tableau:** with 4.01e-100, 1102 of the 1104 tested order-37 trees have enclosures
  that exclude 0. In claimE100, the smallest guaranteed |d| among the excluded trees (the endpoint of the enclosure nearer
  to 0) is 2.5e-11. The two other trees have defect enclosures that contain 0; their decimal defects are probably small, like the
  smallest decimal defect 9.9e-15 seen in section 2 [H].

### 5. Negative controls [N]

Entry a(65, 64) = 0.8401... changed by 1e-60 (`make_perturbed.py`; b_65 = -1.4e16). Each test detects the change:

| test | unperturbed | perturbed |
|---|---|---|
| own, all trees through order 10 (seed 777), max abs d | 5.1e-105 | 3.9e-43 (order 2 alone: 2.9e-44) |
| own, random trees orders 1..36 (30 per order), max abs d | <= 5.5e-73 (200 per order) | 1.2e-10 |
| series, 300 digits, systems 10-12, orders 1..36 | <= 1.2e-80 | 2.9e-44 at order 2, up to 1.3e-14 |
| forest_random (seed 27182), orders 1..36 | <= 1.2e-117 | 5.2e-68 at order 2, up to 1.7e-60 |

### 6. Positive controls [N]

- **RK4** (`logs/own_rk4.log`): orders 1-4 hold to the 188-digit rounding of `rk4.txt`; all 9 trees of order 5 fail.
- **The 148-stage order-36 method** `search/solutions/s148_p36_reduced_1.txt` (FINDINGS 221, checked twice), own
  program with the new seed 20261215 (`logs/own_c148.log`; 8.5 min, 4.9 GB):
  - all trees through order 15: max 2.0e-90, the same value as in the earlier check;
  - random trees through order 36: max 3.6e-55 (earlier seed: 4.5e-54);
  - order 37 fails (min abs d 1.5e-13);
  - bush 1.709060522243e-5, as before.
  The program reproduces the known answer.

### 7. Stage counts

- At order 36 the lower bound is 92 (`figures/lower_bounds.txt`) [Q].
- The least exact count was 148 (`stage_bounds.md`, FINDINGS 221) [Q]; the claimed method has 147.
- This check does not touch the lower bound or the existence proof.

## What these checks show and what they do not

- **Shown, on the stored decimals:**
  - The decimals form a 147-stage explicit tableau that uses every stage [X].
  - They satisfy all tested order conditions through order 36 to between 1e-127 and 5.5e-73 [N, I for the decimals].
    The tests are:
    - all 141,083 trees through order 15;
    - 202 trees per order 16..36;
    - the forest test, which covers all trees of each order in a randomized spanning sense [N];
    - six nonlinear Taylor-series tests.
  - Order 37 fails by at least 9.9e-15 for every tested tree.
- **Shown, given only the quoted error bound E:**
  - Any tableau within E of the decimals, in particular the exact method if it exists, does not have order 37.
    With E < 4e-100 this holds for 1102 of 1104 tested trees, including bush and tall; with E < 1e-65 for the bush,
    the tall tree and 13 others [I given Q].
  - At orders 1..36 the enclosures contain 0, as they must.
- **Not shown:**
  - That an exact real algebraic tableau exists within E of the decimals, or that it has order 36. Floating-point
    or ball tests on decimals cannot show that a system of polynomial equations has an exact solution nearby; that
    needs the existence argument, i.e. the pencil roots, the Krawczyk boxes, the rank certificates and the Theorem E
    join (check A's part).
  - That the bound E itself is correct: it is quoted [Q], not rederived.
  - Trees of orders 16..36 were sampled, not exhausted. The forest test covers all trees at each order, but only
    numerically [N].
- The claim [P, I] therefore rests on check A for existence. This check confirms that the stored numbers behave
  exactly as an order-36, not order-37, method rounded to the stated accuracy should.

## Reproduce

- Workstation folder `~/rk_chk_o36_147_b`: code in `code/`, tableaux in `tab/`, perturbed file in `pert/`, logs in
  `logs/`.
- Julia environment: copy of `~/rk_certnum/env`, with `JULIA_DEPOT_PATH=<own depot>:~/rk_certnum/depot`.
- `bash code/launch.sh CORE queues/qN` runs a queue on one core, with a 16 GB cap, single-threaded.
- Queues: `queues/q1` (own and ball runs), `queues/q2` (series, forest, controls), `queues/q3` (`bush_radius.jl`).
- Run times:
  - own, through order 15 plus random trees: 15 min, peak 5.0 GB;
  - forest: 12 min, 0.6 GB;
  - series: under 1 min each;
  - ball runs: under 1 min each, about 0.7 GB.
- On the laptop, a few seconds each:
  - `python3 parse_check.py FILE 147`
  - `python3 bush_vs_header.py FILE 36`
  - `python3 summarize.py`, which prints the tables from `logs/`.

## Open

- Existence of the exact algebraic method within E (check A).
- The header's "1e-65" and the README's "4e-100" disagree. The README's bound is the one the replay log reports; the
  header could be updated. Order 37 is excluded with either.
