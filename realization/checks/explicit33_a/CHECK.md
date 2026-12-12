# Check A: explicit Runge-Kutta methods of order 33 with 122 stages (and 123)

Date: 2026-12-11. Checker A, reporting to the realization supervisor. I worked independently of checker B.

**Claim checked [N]** (`../../explicit33/NOTES.md` Sec. 1 and 1b): the tableaux `search/solutions/s122_p33_exactA33t_1.txt`,
`erk33_122_A33t_2d.txt` (removed 2026-12-12; kept copy `search/solutions/s122_p33_exactA33t_2.txt`; see realization/cleanup/METHODS.md) and `erk33_122_A33u_1d.txt` (removed 2026-12-12; kept copy `search/solutions/s122_p33_exactA33u_1.txt`; see realization/cleanup/METHODS.md) in `../../explicit33/methods/` (122 stages, 110 digits) are explicit
Runge-Kutta methods of classical order 33 and not 34, to the precision of the stored digits. The same holds for the
123-stage tableaux `erk33_123_A33a_35d.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) and `_70d.txt`. No method of order 33 was known before (Sec. 6).

**Verdict: holds [N].** Here is the evidence for the three 122-stage tableaux:

- All five tableaux are irreducible explicit tableaux with the stated number of stages.
- For `A33t_1d`, every rooted tree through order 17 was evaluated. That is 1,011,311 trees.
  - Orders 1-16 (376,464 trees) give the largest relative defect 1.8e-79. Order 17 (634,847 trees) gives 9.9e-79.
  - 3,005 uniformly sampled trees per order were also tested at orders 15-34.
  - Through order 33 the largest defect is 4.3e-50.
  - At order 34, every one of the 3,005 sampled trees fails. The smallest defect there is 5.9e-17 and the median is
    8.3e-11.
- For `A33t_2d` and `A33u_1d`, all 376,464 trees through order 16 were evaluated, plus 1,005 sampled trees per order for
  orders 15-34.
  - The largest defects through order 33 are 1.4e-51 and 1.7e-49.
  - Every sampled order-34 tree fails, with smallest defects 3.2e-15 and 4.4e-16.
- My own power-series test covers all trees of each order at once, on three random nonlinear systems per file.
  - It gives at most 2.4e-57 through order 33 for the 122-stage files.
  - At order 34 it gives 0.26 to 1.5e4.
- The 123-stage file `A33a_35d` was spot-checked, and `A33a_70d` was tested too. Both hold.
  - They are less accurate: through order 33 the largest defects are 2.3e-45 and 4.9e-42 (trees) and 1.2e-50 and 2.3e-47
    (series).
  - Order 34 fails clearly.

Corrections: none to the claim. One small correction to the author's Sec. 0, on the earlier bound: see Sec. 6. It is
not part of the claim.

Remarks:

- In A33t_1d, the largest defects of the control sample at orders 20-23 (2.4e-64 to 3.1e-61) are not explained by the
  110 stored digits (Sec. 4).
- The "tiny z" rows of the tight first part are stages 54, 57 and 59 of the tableaux. They cost no accuracy and do not
  make the method nearly reducible (Sec. 5).

Labels: [N] numerical evidence. The order conditions were evaluated exactly (rigorous balls) on the stored decimal
tableau, on a sample of trees for orders above 17 (16). [I] rigorous ball enclosure. [Q] quoted. [H] heuristic. Nothing
here proves that an exact method exists near the decimals.

## 1. Method of the check (independent code)

All programs were written for this check: `chk33.py`, `series33.py`, `rows33.py`, `cmp33.py` and `ranrut_test.py`.

- They use none of the author's or the project's tools. They do not use `forest_random.py`, `series_test_own.py`,
  `fbuild*.py` or the Julia programs, and they do not use `chk115.py` of the order-32 check.
- They read only the method files. I looked at the author's `diagz2.jl`/`fp6.jl` only to learn what "z" means, and at
  `forest_random.py` only to learn its normalization.

**Notation.**

- s = number of stages. A = (a_ij) and b are read from the file, and c = A1.
- For a rooted tree t: |t| = number of vertices, gamma(t) = density.
- Y(t) = stage vector. Y(leaf) = 1, and Y([t1..tk]) = (A Y(t1)) * ... * (A Y(tk)), where * is the componentwise product.
- Phi(t) = b . Y(t).
- Relative defect: **delta(t) = gamma(t) Phi(t) - 1**. This is the normalization of the order-32 check A.

The author's `forest_random.py` divides by the size of the largest term b_i v_i instead. So its numbers (e.g. 7.7e-70)
are smaller than delta and cannot be compared with it directly.

**Arithmetic.**

- Every stored decimal is converted exactly to a rational number (`fractions.Fraction`, then `fmpq`).
- The rational is then enclosed in an Arb ball at 1400 bits (421 digits), using python-flint 0.9.0.
- All products use Arb, so every printed defect is a rigorous enclosure of the exact defect of the stored decimals [I].
- The program stops if a ball radius exceeds 1e-90 and 1% of |delta|. That never happened. The radii were below 1e-300
  for every tree. In the series test they were 1e-337 or smaller relative to the coefficients.
- Cross-checks of the arithmetic:
  - An exact rational evaluation (`--exact`, flint `fmpq_mat`) was run on all 1,205 trees through order 10 plus 1,080
    sampled trees of orders 11-34 (`ex_t1d`).
  - A 2000-bit run (`prec2000_t1d`) was also made.
  - Both agree with the 1400-bit run in all 4 printed digits on every tree (`cmp33.py`; Sec. 3c).

**Trees.**

- *All trees through order N.* Trees are generated as multisets of smaller trees. The counts are asserted against OEIS
  A000081. A shortcut means that order N needs A Y(t) only up to order N-2: Phi([u]) = (b^T A) Y(u).
- *Sampled trees, orders 15-34.*
  - Uniform random unlabeled rooted trees come from my implementation of Nijenhuis and Wilf's RANRUT, with exact counts
    t_n.
  - Duplicates were removed.
  - Five fixed shapes were added: chain, bush, [leaf, chain], [bush], and the root with two chains.
  - `ranrut_test.py` confirms uniformity at orders 6, 8 and 10: chi-square z-scores -0.62, +0.29 and -0.05, and every
    tree is drawn (`logs/ranrut_test.log`).

**Series test** (`series33.py`).

- The system is y' = f(y), y in R^3, with f_k(y) = alpha_k + sum_{m=1..3} beta_km exp(w_m . y). The coefficients are
  random rationals in [-1, 1], with seeds 1, 2 and 3.
- One step of the method and the exact solution are both computed as power series in h truncated at degree 35, in Arb
  balls.
- The coefficient of h^n in y1 - y is sum over |t| = n of (gamma Phi - 1) F(t)/(sigma gamma). This is a combination of
  all order-n conditions with generic weights.
- Printed: e_n = max_k |[y1 - y]_n| / max_k |[y]_n|.

**Structure** (exact rationals).

- A strictly lower triangular, b indices 1..s.
- DJ-reducibility: stages with no path to a nonzero weight. It was tested with exact zeros, and with entries of modulus
  <= 1e-60, 1e-30 or 1e-12 counted as zero.
- Identical rows.
- S-reducibility: the coarsest partition with equal class row sums, at relative tolerances 1e-40, 1e-20 and 1e-10.
- Nearest pair of rows, node gaps, and coefficient sizes.

**Runs.**

- Workstation, one single-threaded process per core, memory cap 16 GB per job (systemd scope), detached.
- Largest run: `main_t1d`, 665 s and 8.3 GB resident. `full17_t1d`: 477 s and 5.0 GB.
- Series tests and `rows33.py` ran on the laptop, in under 1 s each.
- The method files on the workstation have the same md5 as the repository files.
- Commands are in `jobs*.txt` and are run by `corejob.sh`.

## 2. Structure [N, exact for the stored decimals]

| | A33t_1d | A33t_2d | A33u_1d | A33a_35d (123) | A33a_70d (123) |
|---|---|---|---|---|---|
| stages; entries on/above the diagonal | 122; none | 122; none | 122; none | 123; none | 123; none |
| nonzero a_ij stored (of s(s-1)/2) | 6334 of 7381 | 6333 | 6334 | 6449 of 7503 | 6450 |
| significant digits of entries | up to 110 | 110 | 110 | 110 | 110 |
| b_i = 0 exactly | stages 2-14 | 2-14 | 2-14 | 2-14 | 2-14 |
| nonzero b_i of modulus < 1e-60 | 46 (stages 15-61), <= 5e-86 | 46, <= 3e-86 | 46, <= 8e-86 | 47 (15-62), <= 1.4e-81 | 47, <= 4e-83 |
| nonzero a_ij of modulus < 1e-60 | 33 (<= 1e-91) | 32 | 33 | 29 | 30 |
| DJ-reducible stages (exact; tolerance 1e-60, 1e-30) | none | none | none | none | none |
| identical rows; S-reducibility classes > 1 stage (tol. 1e-40, 1e-20, 1e-10) | none; none | none; none | none; none | none; none | none; none |
| max \|a_ij\|, max \|b_i\| | 5.58e34, 2.71e11 | 5.47e34, 1.33e11 | 1.41e34, 1.79e8 | 1.52e36, 1.03e10 | 3.54e37, 4.43e8 |
| sum b - 1 | 2.4e-86 | -6.1e-86 | -6.7e-86 | 4.8e-82 | -6.7e-83 |
| c range | [-0.747, 2.427] | [-0.747, 2.426] | [-0.745, 2.458] | [-0.527, 1.853] | [-0.657, 1.969] |

- The coefficient sizes agree with the author's table, for all five files.
- Weights b_15..b_61 are of order 1e-86 to 1e-103. They are numerical zeros of the first part. These stages are used
  through later rows, so they are not unused.
- Ten pairs of stages have equal nodes to all digits, in each 122-stage file: (4,5), (6,7), (12,15), (35,36), (39,40),
  (61,62), and four pairs among 108-119. Their rows differ, and the S-reducibility test separates them.
- The closest pair of rows is (118,119), at relative max-norm distance 9e-7 (t1d), 1.4e-6 (t2d) or 9e-4 (u1d). It is
  1e-10 and 9e-9 in the 123-stage files.
- **Near-unused stage.** With tolerance 1e-12, stage 114 counts as unused in all three 122-stage files (stage 115 in
  `A33a_70d`).
  - Its row is large: ||a_114||_1 = 6.4e30 (t1d).
  - Its outgoing weights are tiny: b_114 = -1.2e-17, a_(116,114) = 1.5e-15, a_(117,114) = 9.0e-15, and the rest smaller.
  - It is not reducible. With b_114 and column 114 set to zero (`--dropout 114`, `logs/drop114_t1d.log`), the defects
    become 1e-17 to 2e-11 at orders 1-18 and 2e5 to 5e18 at orders 19-34. The stage is needed for order 33.

**Stage structure seen in the tableau** (`--stageorders`, A33t_1d) [N].

The full stage order of stage i is the largest q with gamma(t)(A Y(t))_i = c_i^|t| for all |t| <= q, to 1e-60. The
values are:

- 1-8 for stages 2-39 and 41-61;
- >= 15 (the largest order tested) for stages 1, 40 and 62-122.

This matches the author's structure [Q, `../../explicit33/NOTES.md` Sec. 1]: seed stages 1-39, seed endpoint 40, 21
top-level stages 41-61 (X1 = 61), 7 marks 62-68 (first part = 68 stages), then 9 + 45 = 54 stages.

## 3. Order conditions [N, I]

### 3a. Largest relative defect |delta(t)| per order

"all n" means all trees of that order. A number alone is the number of distinct sampled trees, uniform plus 5 fixed
shapes.

| order | A33t_1d | A33t_2d | A33u_1d | A33a_35d (123) | A33a_70d (123) |
|---|---|---|---|---|---|
| 1 | all 1: 2.4e-86 | 6.1e-86 | 6.7e-86 | 4.8e-82 | 6.8e-83 |
| 2 | all 1: 6.8e-83 | 2.0e-82 | 6.1e-83 | 4.6e-78 | 4.1e-78 |
| 5 | all 9: 6.7e-82 | 2.0e-81 | 6.2e-82 | 1.7e-76 | 3.2e-76 |
| 10 | all 719: 3.0e-81 | 8.9e-81 | 2.9e-81 | 1.4e-75 | 1.4e-74 |
| 12 | all 4766: 4.3e-81 | 1.3e-80 | 4.2e-81 | 2.3e-75 (all) | 1.1e-73 (all) |
| 14 | all 32973: 9.9e-81 | 2.6e-80 | 8.4e-81 | 7.6e-75 (305) | 2.1e-73 (305) |
| 15 | all 87811 + 3005: 4.7e-80 | all + 1005: 1.0e-79 | all + 1005: 4.6e-80 | 5.7e-75 | 2.6e-73 |
| 16 | all 235381 + 3005: 1.8e-79 | all + 1005: 1.6e-79 | all + 1005: 1.6e-79 | 2.6e-74 | 1.1e-72 |
| 17 | all 634847 + 3005: 9.9e-79 | 1005: 1.2e-79 | 1005: 1.6e-79 | 2.8e-74 | 1.7e-72 |
| 19 | 3005: 3.4e-78 | 3.0e-78 | 2.1e-78 | 8.6e-74 | 2.3e-72 |
| 20 | 3005: 2.4e-64 | 1.9e-64 | 2.4e-66 | 1.1e-58 | 2.6e-57 |
| 21 | 1.4e-59 | 4.4e-63 | 3.4e-63 | 4.7e-54 | 6.2e-53 |
| 22 | 1.3e-58 | 1.2e-60 | 1.5e-59 | 1.7e-51 | 9.1e-51 |
| 24 | 5.2e-58 | 4.2e-57 | 2.2e-58 | 4.8e-52 | 9.6e-52 |
| 26 | 1.1e-54 | 1.1e-55 | 7.4e-56 | 8.6e-50 | 1.3e-46 |
| 28 | 1.9e-54 | 1.0e-51 | 3.8e-55 | 8.2e-50 | 5.1e-46 |
| 29 | 4.4e-52 | 3.5e-53 | 2.7e-53 | 1.2e-45 | 1.4e-44 |
| 30 | 3.8e-52 | 1.3e-53 | 2.0e-52 | 1.1e-48 | 3.1e-45 |
| 31 | 1.4e-51 | 3.1e-53 | 1.4e-52 | 2.3e-45 | 2.2e-45 |
| 32 | 4.3e-50 | 7.7e-52 | 1.2e-50 | 3.6e-47 | 8.1e-43 |
| 33 | 3005: 5.8e-51 | 1005: 1.4e-51 | 1005: 1.7e-49 | 305: 1.6e-46 | 305: 4.9e-42 |
| **34: min / median / max** | **3005: 5.9e-17 / 8.3e-11 / 2.7e16** | **1005: 3.2e-15 / 1.0e-10 / 2.8e16** | **1005: 4.4e-16 / 4.5e-11 / 2.7e17** | **305: 1.4e-14 / 1.5e-11 / 1.4e21** | **305: 2.1e-14 / 1.4e-11 / 7.8e21** |

Notes on the table:

- Columns 2-3 cover all trees through order 16. Columns 4-5 cover all trees through order 12, then 305 trees per order
  for orders 13-34.
- The full per-order lists, with the worst tree of each order, are in `logs/main_*.log`, `logs/full16_*.log`,
  `logs/full17_t1d.log` and `logs/spot_a70d.log`.
- The per-tree values of all sampled trees are in `logs/*_trees.txt.gz`.
- Largest defect through order 33: **4.3e-50 (t1d), 1.4e-51 (t2d), 1.7e-49 (u1d), 2.3e-45 (a35d), 4.9e-42 (a70d)**.
- **Order 34**: every sampled tree of every file has delta > 1e-30. The smallest order-34 defect is at least 33 orders of
  magnitude above the largest defect through order 33 in each 122-stage file (31 for a35d, 28 for a70d). So the order is
  exactly 33 on this evidence.

### 3b. Series test, all trees per order [N, I]

e_n is the largest over three random systems (seeds 1-3). The logs are `logs/ser_*.log`.

| | max e_n, n <= 19 | max e_n, 20 <= n <= 33 | e_34 (three systems) |
|---|---|---|---|
| A33t_1d | 1.5e-81 | 1.2e-58 | 7.3, 1.7e3, 0.26 |
| A33t_2d | 4.5e-81 | 1.7e-58 | 7.2, 1.7e3, 0.30 |
| A33u_1d | 1.6e-81 | 2.4e-57 | 27, 1.5e4, 27 |
| A33a_35d | 2.3e-76 | 1.2e-50 | 4.2e4, 1.1e6, 9.5e3 |
| A33a_70d | 8.0e-76 | 2.3e-47 | 1.7e5, 1.4e7, 5.0e4 |

Ball radii were 1e-337 or smaller relative to |y_n|. This test is a random combination of every order condition of each
order. So it complements the samples of Sec. 3a for orders 18-33, where the number of trees (about 1e6 to 1e13) rules
out a full test.

### 3c. Controls [N]

- **Positive controls.**
  - Classical RK4, as exact rationals (`controls/rk4.txt`). Defects are 0 within 1e-120 through order 4. Order 5 fails
    with delta = 1.0. The series test gives the same (`logs/ctl_rk4.log`, `logs/ser_ctl_rk4.log`).
  - The 115-stage method of order 32 `search/solutions/s115_p32_exactZ32s_120.txt` (`logs/ctl115.log`,
    `logs/ser_ctl115_120d_s1.log`). My program reproduces the values of the order-32 check A: 1.3e-85 at order 1, 5.2e-78
    at order 2, 2.1e-62 at order 19, and an order-33 minimum of 7.31e-15. Order 33 fails: the series gives 5.9 at n = 33
    and <= 6e-61 for n <= 32.
- **Arithmetic.**
  - Exact `fmpq` evaluation versus 1400-bit balls, on all 1,205 trees through order 10 and 1,080 sampled trees of
    orders 11-34: identical in all printed digits.
  - 2000 bits versus 1400 bits: identical (`logs/ex_t1d.log`, `arb_t1d.log`, `prec2000_t1d.log`).
- **Perturbations are detected.** Runs used all trees through order 10, 105 trees per order for orders 11-34, seed 7, on
  A33t_1d (`logs/ctl_t1d_*.log`).

| run | max delta, orders 2-19 | orders 20-23 | orders 24-33 |
|---|---|---|---|
| unperturbed | 6.8e-83 .. 2.6e-79 | 2.4e-64 .. 3.1e-61 | <= 2.6e-53 |
| a_(100,50) (3.4e22) + 1e-40 | 1.5e-38 .. 2.6e-34 | 1.5e-23 .. 4.7e-20 | <= 4.1e-8 |
| a_(40,20) (0.049) + 1e-40 | 1.4e-33 .. 4.9e-24 | 1.0e-22 .. 2.2e-8 | up to 1.3e4 |
| b_100 (-77) + 1e-40 | 2.0e-40 .. 1.9e-25 | 4.1e-24 .. 2.5e-21 | <= 4.4e-18 |
| all coefficients rounded to 100 digits | 1.4e-72 .. 4.5e-68 | 1.9e-58 .. 8.0e-54 | <= 5.7e-42 |
| all coefficients rounded to 90 digits | 3.5e-63 .. 3.5e-59 | 2.2e-49 .. 6.2e-45 | <= 4.3e-33 |
| every coefficient times (1 + 1e-110 r), r uniform in [-1,1], seed 1 / seed 2 | 1.4e-82 .. 1.3e-78 / 7.7e-83 .. 7.2e-79 | 2.4e-64 .. 3.1e-61 (unchanged) | <= 1.7e-52 / 8.2e-53 |
| every coefficient times (1 + 1e-100 r) | 7.0e-73 .. 1.4e-68 | 5.2e-59 .. 2.5e-54 | <= 1.7e-42 |

The same rounding and random-perturbation runs on A33u_1d give the same picture (`logs/ctl_u1d_*.log`).

## 4. Defects relative to the stored precision

- **Cancellation.** The coefficients reach 5.6e34, while the stage values are O(1).
  - A worst-case bound that replaces A and b by |A| and |b| (kappa(t) = gamma(t) times Phi(t) computed with |A| and |b|, `logs/kappa_t1d.log`) grows
    from 1e29 at order 2 to 1e227 at order 8.
  - That bound would predict no correct digit at all from 110-digit data. The actual defects are 1e-81, so the bound is
    far too pessimistic and I do not use it.
  - Ball arithmetic loses 45 to 85 of the 421 working digits in the series test, which still leaves more than 300 digits.
- **Realistic sensitivity**, from the random perturbations at the 110th digit in Sec. 3c.
  - At orders 2-19 and 24-33, a random relative change of 1e-110 in every coefficient changes the maximal defects by
    factors of 1 to 6. Per tree the change is up to 30 times delta at order 11 and 160 times at order 33.
  - Changes of 1e-100 raise the defects by about 1e10.
  - So the defects at these orders are at the level that storage to 110 digits allows. The stored digits are as good as
    they can be, apart from the next point.
- **Orders 20-23** (A33t_1d). The largest defects there, 2.4e-64 at order 20 rising to 3.1e-61 at order 23, are
  unchanged by random changes at the 110th digit. Per tree the change is at most 1e-73.
  - Rounding to 100 digits raises them only by 1e6 (order 20: 2.4e-64 to 1.9e-58), against 1e10 at the other orders.
  - So these defects are in the stored data itself. They are presumably the accuracy of the author's high-precision
    solve or build for this zero.
  - The order-32 check A saw the same thing for 231d at orders 19-32.
  - The trees concerned include [leaf, chain of n-2].
  - This does not affect the claim. They are about 44 orders of magnitude below the order-34 defects.
- The 123-stage files are about 1e5 to 1e8 less accurate (coefficients up to 3.5e37) but still clear.

## 5. The "tiny z" stages

**What z is** [Q, `../../explicit33/NOTES.md` header and `fp6.jl` `rows`].

- In the author's construction, a new first-part stage is a row r = [-m; z] over earlier stage functionals, divided by
  z.
- "Relative z" = |z|/|r| is therefore about the reciprocal of the size of the new stage's row in that basis.
- The author reports relative z 8.6e-13, 9.4e-13 and 5.6e-11 for top-level stages 14, 17 and 19 of `k16T1`.

**Where they are in the stored tableau** [N, identification H].

- The top-level stages are tableau stages 41-61 (Sec. 2). So top-level stage k is tableau stage 40 + k, and stages 14,
  17 and 19 are tableau stages **54, 57 and 59**.
- In A33t_1d and A33t_2d (first part `k16T1`), these are exactly the three largest rows among stages 41-61:

| stage | c_i | ‖a_i‖_1 | max\|a_ij\| | log10(‖a_i‖_1/\|c_i\|) | stage conditions, orders <= 8 |
|---|---|---|---|---|---|
| 54 | 0.7666 | 2.2e10 | 6.6e9 | 10.5 | 5.5e-98 |
| 57 | -0.0166 | 6.1e9 | 2.2e9 | 11.6 | 1.8e-98 |
| 59 | -0.0365 | 2.0e8 | 5.6e7 | 9.7 | 4.6e-100 |
| other 18 top-level rows | | <= 5.5e5 | <= 1.2e5 | <= 6.0 | <= 1.2e-102 |

- The ratio of the row sizes of 54 and 59, about 100, matches the ratio of the author's relative z values, about 65 [H].
- In A33u_1d (first part `k16T2`) the effect is weaker. Stages 54, 57 and 59 have rows 1.4e9, 3.4e5 and 1.7e6, and the
  largest top-level row is stage 44 (1.2e10).
- The loose first part of the 123-stage files has top-level rows of at most 1.4e5.
- For comparison, the second part has rows up to 3.0e35 (stage 107) and cancellation up to 1e39 (`logs/rows_*.log`).

**Accuracy** [N].

- The stage conditions of stages 54, 57 and 59 hold to 5.5e-98 or better, against 1.2e-102 to 1e-112 for well-scaled
  rows. That is a loss of about 4-10 digits, consistent with rounding 110-digit entries of size 1e10.
- Multiplying the entries of rows 54, 57 and 59 by (1 + 1e-110 r) left every tested defect unchanged in 4 digits
  (`ctl_t1d_rpz_1`).
- With 1e-80 instead (`ctl_t1d_rpz_80`), the defects change by at most 3e-32. Doing the same to the well-scaled
  top-level rows 44, 55 and 58 changes them by 1e-30 (`ctl_t1d_rpz2_80`), and to second-part rows 106, 107 and 114 by
  3e-30 (`ctl_t1d_rp2nd_80`).
- So per relative change the tiny-z rows are no more sensitive than other rows. At the storage level (1e-110) their
  effect is at most about 1e-62, below the defects already present.
- **The small z cause no loss of accuracy in the tested order conditions.** The large coefficients of the method come
  from the second part, not from them.

**Near-reducibility** [N].

- Stages 54, 57 and 59 have distinct nodes. The nearest other nodes are 2.1e-3 (stage 120), 0.017 and 0.020 away.
- They are not near-duplicates of any row.
- No S-reducibility class merges, even at relative tolerance 1e-10.
- Their weights are numerical zeros (1e-95 to 1e-98, like all first-part stages), but they feed later stages. They are
  not DJ-reducible at any of the tolerances tested.
- I found no near-reducibility caused by small z. The only stage with a near-zero outgoing influence is stage 114 of the
  second part (Sec. 2), and it is essential.

## 6. What 122 improves on

Sources: `README.md`, `stage_bounds.md`, `FINDINGS.md`, figure code and build logs, all read 2026-12-11.

- The tables of `README.md` and `stage_bounds.md` end at order 32 (115 stages, numerical). FINDINGS lists no method of
  order 33. FINDINGS 170 (118 at order 32) reports that searches at order 33 had failed. So **no explicit method of
  order 33 with a stated stage count existed in the repository** [Q].
- Proved upper bounds for order 33:
  - The general formula (2/3)p^(3/2) + 4p of FINDINGS 55 gives about 258 [Q].
  - The exact stage count of that rational construction is **186**: `figures/stage_bounds.py`, `construction(33)` = 186,
    which I recomputed [X]. This is the "solid upper bound" of `figures/stage_bounds_large.svg` from order 32 on
    (README).
  - So the best previous proved upper bound on S(33) is **186** [Q, X].
  - The author's NOTES Sec. 0 says the value 186 could not be found. It is in the figure code, not in the text tables.
    This is the small correction mentioned above.
- Not proved: the sharper construction of `realization/nonlinear/build/` (FINDINGS 56) builds a method of order 33 with
  **130** stages modulo a prime. See `build/table.log`, row 33, and `build/build_large.log`, line for p = 33. It is not
  certified in characteristic 0 for p >= 15 [Q, M].
- So 122 (numerical [N]) improves on the proved 186 by 64 stages, and on the modular 130 by 8.
- It is the first numerical method of order 33, and 7 stages above the 115 of order 32. The 123-stage methods were
  found first.

## 7. Limits of this check

- Orders 18-33 (A33t_1d) and 17-33 (others) were tested on samples of 305-3005 uniform trees per order, plus the series
  test on 3 random systems. This is strong evidence but not a test of every condition.
- The test is exact for the stored decimals. Whether an exact method exists near them is not addressed, the same status
  as the methods of orders 28-32.
- I did not rerun or inspect the author's searches, the high-precision Newton refinement, or the claim that the first
  part is a regular zero (rank 11 of 41).
- The identification of the tiny-z stages with tableau stages 54, 57 and 59 rests on the stage layout and the row sizes,
  not on the author's data files [H].

## Files

- `chk33.py`: tree test (all trees through N; sampled trees; structure; stage orders; perturbation, rounding, exact and
  dropout options).
- `series33.py`: power-series test. `rows33.py`: row scalings and stage-condition table. `cmp33.py`: per-tree comparison
  of two runs. `ranrut_test.py`: uniformity of the sampler.
- `corejob.sh`, `jobs*.txt`: workstation runs. `controls/rk4.txt`: RK4 control tableau.
- `logs/`:
  - `main_*.log`, `full16_*.log`, `full17_t1d.log`, `spot_a70d.log`: main runs.
  - `*_trees.txt.gz`: per-tree defects of the sampled trees.
  - `ctl_*.log`, `ex_t1d.log`, `arb_t1d.log`, `prec2000_t1d.log`, `kappa_t1d.log`, `drop114_t1d.log`: controls.
  - `ser_*.log`: series tests. `rows_*.log`: row tables. `ranrut_test.log`.

Software: python-flint 0.9.0 in a venv on the workstation and the laptop.
