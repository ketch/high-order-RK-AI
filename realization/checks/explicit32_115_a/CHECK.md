# Check A: explicit Runge-Kutta methods of order 32 with 115 stages

Date: 2026-12-11. Checker A, reporting to the realization supervisor.

**Claim checked [N]** (`../../diag32/NOTES.md` Sec. 2): the tableaux `search/solutions/s115_p32_exactZ32s_231.txt` and
`erk32_115_Z32s_120d.txt` (removed 2026-12-12; kept copy `search/solutions/s115_p32_exactZ32s_120.txt`; see realization/cleanup/METHODS.md) (115 stages, about 110 digits) are explicit Runge-Kutta methods of classical order 32 (and not
33), to the precision of the stored digits. Previous record for order 32: 118 stages (FINDINGS 170).

**Verdict: holds [N].** Both files define irreducible explicit 115-stage tableaux. All 53,272 rooted trees through order
14 and 6,595 further trees of orders 15-33 (random and fixed shapes) were tested exactly. Through order 32 the largest
relative defect is 3.3e-56 (231d) and 1.9e-56 (120d). Every one of the 505 tested trees of order 33 fails, with relative
defects from 2.6e-15 to 2.2e18. Perturbing one coefficient by 1e-30 raises the largest defects to between 1e-30 (order 1) and 3e-2 (order 32), so the test
detects such a change. One remark, not a correction: in 231d the defects at orders 19-32 (about 1e-56) are about 1e4
larger than rounding the coefficients to the stored digits would explain (Sec. 4).

Labels: [N] numerical evidence (exact evaluation of the stored decimal tableau, on a sample of trees for orders above 14).
Nothing here proves that an exact method exists near the decimals.

## 1. Method of the check (independent code)

`chk115.py` was written for this check. It uses none of the author's tools (`forest_random.py`, `series_test_own.py`,
`hpr.jl`, `build12d.py` or the Julia tools). It reads only the two method files.

- **Exact arithmetic.** Every coefficient is read as an exact rational number (`fractions.Fraction` of the decimal string).
  The tableau is multiplied by the common denominator D (D has 220 decimal digits, because of entries written as
  "x.xxxe-NN") and stored as integers. For a rooted tree t, write |t| for its number of vertices, gamma(t) for its density
  and Phi(t) = b^T Y(t) for its elementary weight. Here Y(t) is the vector of the stages' elementary weights: Y(single
  vertex) = (1,...,1), and Y([t1,...,tk]) is the componentwise product of the vectors A Y(t_i). With integers, Y(t) carries
  the factor D^(|t|-1) and Phi(t) the factor D^|t|. So the relative defect
  **delta(t) = |gamma(t) Phi(t) - 1|** is an exact rational number, computed with python-flint 0.9.0 (`fmpz`, `fmpz_mat`)
  and printed to 3 digits. There is no rounding error in the test itself. The nodes are c = A 1 (the files give no c).
- **All trees through order 14.** They are generated as multisets of smaller trees. The counts per order equal OEIS
  A000081 (asserted in the code; the counts 1, 1, 2, 4, 9, 20, 48, 115, 286, 719, 1842, 4766, 12486, 32973 sum to 53,272).
- **Orders 15-33: a sample of distinct trees.** At each order the sample contains five fixed shapes: the chain (tall
  tree), the bush, [leaf, chain of n-2], [bush of n-1], and the root with two chains. The rest are random trees from
  my own generators:
  - 60% uniform random unlabeled rooted trees (Nijenhuis-Wilf RANRUT, with exact counts t_n);
  - 20% random recursive trees (vertex k attaches to a uniformly random earlier vertex);
  - 20% random "deep" trees (vertex k attaches to one of the 3 previous vertices).

  There are 205 trees per order for orders 15-24 and 505 per order for orders 25-33 (seed 231 for 231d, seed 120 for 120d).
- **Structure.** The code checks:
  - A is strictly lower triangular, and b has entries 1..s.
  - DJ-reducibility: stages that feed no stage with b_j != 0, directly or through other stages.
  - Identical rows of A.
  - S-reducibility: the coarsest partition of the stages such that, for any two classes I and J, the sum of a_ij over j
    in J is the same for every i in I. Equality is taken with relative tolerance 1e-40.
  - The c values, max |a_ij| and max |b_i|.

Runs: workstation, single thread pinned to one core each, `ulimit -v` 16 GB. Each main run took about
9.5 minutes, with resident memory about 3.4 GB during orders 14-15. Logs: `logs/main_231d.log`, `logs/main_120d.log`,
`logs/ctl_*.log`. The scripts and method files used on the workstation are identical to the repository files (same md5).

## 2. Structure [N]

| | 231d | 120d |
|---|---|---|
| stages; A strictly lower triangular | 115; yes (no entry with j >= i) | 115; yes |
| nonzero a_ij (of 6555 below the diagonal) | 5550 | 5548 |
| b_i = 0 exactly | 13 | 13 |
| DJ-reducible stages | none | none |
| identical rows of A; S-reducibility classes with > 1 stage | none; none (115 classes) | none; none (115 classes) |
| c range | [-0.5807, 1.5932] | [-0.4818, 1.2689] |
| max \|a_ij\|, max \|b_i\| | 6.40e27, 1.84e9 | 4.95e26, 2.62e8 |
| sum b - 1 | 3.2e-88 | 1.3e-85 |

In each method, 10 pairs of stages have nodes that agree to within 1e-111: (4,5), (6,7), (12,15), (35,36), (39,40),
(55,56), (101,104), (102,103), (109,110), (111,112). They are presumably equal by construction. Their rows of A differ
(by 0.026 up to 5.6e11 in some entry), and the S-reducibility test separates them, so they do not make the method
reducible. Max |a_ij| and max |b_i| agree with the author's table (line 231: 6.4e27, 1.8e9; line 120: 5.0e26, 2.6e8).

## 3. Order conditions [N]

Largest relative defect delta(t) per order (exact for the stored decimals). Orders 1-14: all trees. Orders 15-33: the
sample of Sec. 1. The column "median" is the median over the trees tested at that order.

| order | trees tested | 231d max | 231d median | 120d max | 120d median |
|---|---|---|---|---|---|
| 1 | 1 | 3.2e-88 | | 1.3e-85 | |
| 2 | 1 | 1.7e-82 | | 5.2e-78 | |
| 5 | 9 | 1.3e-81 | 4.6e-82 | 5.2e-77 | 1.3e-77 |
| 10 | 719 | 7.2e-81 | 9.7e-82 | 2.3e-76 | 5.0e-78 |
| 12 | 4766 | 3.9e-80 | 1.3e-81 | 3.4e-76 | 5.7e-78 |
| 13 | 12486 | 7.6e-80 | 1.4e-81 | 4.0e-76 | 6.2e-78 |
| 14 | 32973 | 1.4e-79 | 1.6e-81 | 4.7e-76 | 6.6e-78 |
| 15 | 205 | 2.7e-80 | 1.5e-81 | 5.4e-76 | 1.1e-77 |
| 18 | 205 | 1.3e-79 | 2.2e-81 | 7.9e-76 | 3.9e-77 |
| 19 | 205 | 6.8e-64 | 2.9e-81 | 2.1e-62 | 2.5e-77 |
| 22 | 205 | 2.1e-60 | 5.8e-80 | 3.4e-60 | 3.1e-71 |
| 24 | 205 | 1.7e-59 | 5.0e-69 | 3.8e-58 | 9.0e-68 |
| 25 | 505 | 1.3e-58 | 1.6e-67 | 1.6e-58 | 3.4e-67 |
| 28 | 505 | 5.0e-57 | 1.3e-65 | 1.6e-57 | 1.6e-65 |
| 29 | 505 | 3.3e-56 | 1.2e-65 | 7.1e-58 | 3.4e-65 |
| 30 | 505 | 1.4e-56 | 5.6e-65 | 5.0e-57 | 6.0e-65 |
| 31 | 505 | 1.6e-56 | 1.3e-64 | 9.1e-57 | 1.3e-64 |
| 32 | 505 | 1.3e-56 | 1.8e-64 | 1.9e-56 | 4.8e-64 |
| **33** | **505** | **2.2e18** (chain) | **1.0e-10** | **1.6e18** (chain) | **6.9e-11** |

The full per-order lists are in the logs. Max over orders 1-32: **3.3e-56** (231d, order 29) and **1.9e-56** (120d, order
32). Order 33: all 505 tested trees have delta > 1e-30 in both methods; the smallest is 2.6e-15 (231d) and 7.3e-15
(120d), and the bush gives 1.4e-14 and 1.6e-13. So **the order is exactly 32** on this evidence.

Up to order 18 the defects stay at 1e-82 to 1e-79 (231d) and 1e-78 to 8e-76 (120d). From order 19 on, some trees have
much larger defects, mostly [leaf, chain of n-2]: 7e-64 at order 19, rising to about 1e-56 at orders 29-32.

## 4. Controls [N]

For the controls, each method was run with all trees through order 12, 20 random trees per order for orders 13-24 and 40
per order for orders 25-33 (seed 7), plus the five fixed shapes. `controls.sh` runs them; the logs are `logs/ctl_*.log`.

| run | 231d: max delta, orders 1-18 / 19-32 / 33 | 120d: max delta, orders 1-18 / 19-32 / 33 |
|---|---|---|
| unperturbed | 1.8e-79 / 1.6e-56 / 2.2e18 | 7.9e-76 / 9.8e-57 / 1.6e18 |
| a_{80,40} + 1e-30 (a_{80,40} = -1.8e19 resp. -2.5e19, relative change 5e-50) | 1.8e-24 (order 2: 1.2e-26) / 1.8e-3 / 2.2e18 | 4.0e-21 (order 2: 2.3e-23) / 3.0e-2 / 1.6e18 |
| b_100 + 1e-30 | 9.4e-16 (order 1: 1.0e-30) / 1.5e-8 / 2.2e18 | 2.0e-11 (order 1: 1.0e-30) / 6.2e-5 / 1.6e18 |
| all coefficients rounded to 100 significant digits | 8.2e-70 / 1.8e-50 / 2.2e18 | 2.3e-66 / 2.8e-47 / 1.6e18 |
| all coefficients rounded to 90 significant digits | 1.6e-59 / 5.6e-41 / 2.2e18 | 4.0e-56 / 5.1e-37 / 1.6e18 |

- **Perturbations are detected.** A change of 1e-30 in a single coefficient is visible from order 1 or 2 on, 50 or more
  orders of magnitude above the unperturbed defects. This holds even for a_{80,40}, where 1e-30 is a relative change of
  5e-50.
- **The defects come from the stored digits.** Rounding to 100 and to 90 digits multiplies the defects by about 1e10 per
  10 digits removed. For 120d this holds at all orders from 2 to 32, so its defects are at the level that 110-digit
  storage explains. For 231d it holds at orders 2-18. At orders 19-32, however, rounding 231d to 100 digits raises the
  maximum only from 1.6e-56 to 1.8e-50, a factor of about 1e6, while going from 100 to 90 digits gives the expected 1e10.
  So about 1e-56 of the 231d defect at orders 19-32 does not come from rounding to the stored digits. It is probably the
  accuracy of the author's high-precision solve or build for that line. That accuracy is noted here but not
  investigated, since the author's logs are not part of this independent check. This does not affect the claim:
  1e-56 is more than 40 orders of magnitude below the order-33 defects.

## 5. Limits of this check

- Orders 15-32 are tested on a sample: 205 or 505 trees per order. The number of trees of order 32 is about 2.8e12. The
  sample includes uniform random trees and fixed extreme shapes, but it is not a proof that every condition holds. The
  author's series test (`series_test_own.py`, three random systems) covers all trees at once, but it is the author's
  tool. A check of all trees at order 32 would need a series test of my own.
- The test is exact for the stored decimals. Whether an exact method of order 32 exists near them is not addressed. That
  is the same status as the 118-stage methods.
- The relative defect gamma(t) |Phi(t) - 1/gamma(t)| is used throughout. The author's forest numbers (<= 4e-76) use
  another normalization, so the numbers are not directly comparable. Nothing here contradicts them.

## Files

- `chk115.py`: the check program. Usage is in its docstring. It needs python-flint and mpmath.
- `controls.sh`: the control runs of Sec. 4.
- `logs/main_231d.log`, `logs/main_120d.log`: main runs (all trees through order 14; 205/505 trees per order for orders
  15-33).
- `logs/ctl_{231d,120d}_{base,a80_40,b100,round100,round90}.log`: controls.
