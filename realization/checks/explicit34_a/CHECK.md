# Check A: explicit Runge-Kutta tableaux of order 34 with 131 stages

Date: 2026-12-12. Checker A, reporting to the realization supervisor. Independent of the author and of checker B
(no coordination). Reproduction, files and job details: `NOTES.md`.

**Claim checked [N]** (`../../explicit34/NOTES.md`, Summary item 1, and the file headers): the tableaux
`../../explicit34/methods/erk34_131_B34a_1d.txt` (removed 2026-12-12; kept copy `search/solutions/s131_p34_exactB34a_1.txt`; see realization/cleanup/METHODS.md) and `erk34_131_B34a_59d.txt` (removed 2026-12-12; kept copy `search/solutions/s131_p34_exactB34a_59.txt`; see realization/cleanup/METHODS.md) (110 significant digits; byte-identical
copies `search/solutions/s131_p34_exactB34a_1.txt`, `_59.txt`) are explicit RK methods with 131 stages that satisfy all order
conditions through order 34 "to about 1e-45..1e-49" and fail at order 35. Existence of an exact method nearby is not
claimed.

**Verdict: holds [N], with a correction to the size of the defects (Correction 1).** The order conditions through
order 34 hold to the accuracy the stored point allows, and order 35 fails clearly. The numbers 1e-45..1e-49 are on
the scale of `forest_random.py` (relative to the size of the terms). On the scale used in the checks of FINDINGS 193
and 203, d(t) = gamma(t) b.Phi(t) - 1, the largest defects found through order 34 are **2.5e-24** (file 1) and
**4.1e-20** (file 59). For the order-33 method of FINDINGS 203 they were 4.3e-50.

Notation. Here s = number of stages, c = A1, and t is a rooted tree with |t| vertices and density gamma(t).
Phi(t) is the stage vector (Phi(leaf) = 1; Phi([t1..tk]) = (A Phi(t1)) * ... * (A Phi(tk)), entrywise).
**d(t) = gamma(t) b.Phi(t) - 1** is the normalized defect. "File 1" and "file 59" are the two tableaux.

## 1. Structure [X on the stored decimals]

`code/structure.py` and `code/tiny_and_nodes.py` use exact decimal arithmetic. Logs: `logs/structure_laptop.log`,
`logs/tiny_and_nodes_laptop.log`.

| | file 1 | file 59 |
|---|---|---|
| stages s | 131 | 131 |
| explicit (all a entries strictly below the diagonal) | yes | yes |
| a entries listed (of 8515); the rest are zero | 8196 | 8191 |
| b entries listed | 131 | 131 |
| stages whose increment is never used (column of A and b zero) | none | none |
| stages not needed for the output (backward closure from b) | none | none |
| identical rows of A | none | none |
| zero rows of A other than row 1 | none | none |
| max\|a\| (at) | 2.2876e30 (a 116,57) | 8.9954e28 (a 123,57) |
| max\|b\| | 1.1437e7 | 2.0018e5 |
| c range; c_s | [-0.270, 1.707]; 1 | [-0.530, 1.378]; 1 |
| repeated nodes (to 1e-10) | 15 pairs | 15 pairs (same stage indices) |
| nonzero entries with \|x\| < 1e-60 (< 1e-100; smallest) | 1048 (163; 2.0e-317) | 1043 (157; 1.3e-316) |

- The entries are printed with 110 significant digits, with trailing zeros dropped. The digit counts are 110 (7470
  entries), 109 (760), 108 (84) and so on.
- The tiny entries are numerically zero [N]. If every entry below 1e-60 is set to zero (1048 entries in file 1),
  every stage is still used. The defect of each sampled tree changes by at most 2.8e-83, which is the rounding level
  (`logs/ws/cmp_dumps_e1.txt`, `_e59.txt`, column zero60).
- **The two files are different methods [I].** They have no entry and no row in common. Their sorted node lists
  differ by up to 0.33.
- The bush defect at order 35, 35 b.c^34 - 1, is 1.433856717177e-16 for file 1 and -9.138832616181e-16 for file 59
  (Arb balls). This defect is a B-series coefficient, so it does not change when stages are permuted or reduced.
  Two tableaux with different values therefore cannot be the same method.

## 2. Tree tests

Two programs were used, neither written by the author:

- `own_trees.jl` is the Arb ball-arithmetic program of checker B (`../cgpt_orders33_37_b/`). It ran at 1000 bits.
  It tests all 141,083 trees through order 15. At every order 1..35 it also tests 1000 uniform random trees
  (Nijenhuis-Wilf RANRUT), plus the bush and the tall tree. Seeds were 3401 and 3459. Every printed bound is
  rigorous for the stored decimals; the ball radii are below 1e-227.
- `code/lvl_trees.jl` was written for this check. It uses MPFR BigFloat at 1200 bits and represents trees as level
  sequences.
  - It generates trees exhaustively by the Beyer-Hedetniemi rule, giving all 53,272 trees through order 14.
  - It also has its own RANRUT, run with 300 trees per order (seeds 5101 and 5159).
  - It agrees with `own_trees.jl` on every common number, for example the bush defects and the exhaustive maxima.
  - A rerun at 2400 bits gave the same defects to all 7 printed digits.

| | file 1 | file 59 |
|---|---|---|
| all trees through order 15 (Arb) | max\|d\| <= 8.1e-80 | <= 4.1e-78 |
| sampled, orders 16 / 17-20 / 21-34 (Arb, 1000 per order) | 3.9e-80 / 4.0e-56 / **2.5e-24** (order 34) | 3.2e-78 / 5.4e-55 / **4.1e-20** (order 31) |
| sampled, orders 21-34 (BigFloat, 300 per order) | 2.4e-24 | 3.7e-20 (order 32) |
| bush at orders 33, 34 | 1.4e-55, 2.7e-55 | 5.7e-55, 9.8e-55 |
| order 35, smallest \|d\| over 1002 trees | **1.1e-17** | **3.7e-16** |
| order 35, median \|d\| (302 trees, BigFloat) | 4.8e-13 | 6.1e-13 |
| order 35, bush d | 1.433856717177e-16 | -9.138832616181e-16 |

The defects jump twice: from about 1e-80 at order 16 to about 1e-58 at order 17, and to about 1e-36 or more at
order 21. The largest defects occur on deep trees with long chains, which have huge gamma(t). Examples are listed in
`logs/ws/cmp_dumps_e1.txt`.

**Project testers**, both run with new parameters:

- `realization/checks/tools/forest_random.py` with seed 3434 at 200 digits:
  - file 1: orders 1..34 at most 1.6e-48; order 35 7.2e-13;
  - file 59: orders 1..34 at most 7.0e-46; order 35 6.8e-14;
  - these agree with the author's seeds 4711 and 23.
- `series_test_own.py`, in a copy that differs only in the digits and the systems (`code/series_test_dps_sys.py`),
  on systems 7, 8, 9 at 250 and at 400 digits. The two precisions gave identical output, so the test is not limited
  by working precision.
  - file 1: through order 34 at most 2.3e-38, 2.3e-40, 4.6e-36; at order 35 3.9, 0.8, 19;
  - file 59: through order 34 at most 9.3e-33, 5.0e-35, 1.2e-30; at order 35 55, 4.4, 150.

## 3. Are the defects consistent with the stored precision and the coefficient size?

1. **The 110 printed digits do not cause the defects at orders 17-34 [I].** I replaced every entry x by the ball
   x +/- 1e-109 max(1,|x|), which covers the rounding to 110 significant digits, and ran `own_trees.jl` (200 trees
   per order). The largest radius through order 34 is 1.6e-38 (file 1) and 9.2e-40 (file 59). The defects are
   1e-24 and 1e-20, so the defects belong to the stored point, not to its printing. With these balls the order-35
   failure persists: smallest |d| 1.1e-17 and 3.7e-16, and the bush ball excludes zero.
2. **Implied coefficient error [N].** I multiplied every entry by 1 + 1e-80 u, with u uniform in [-1, 1], and
   recomputed the same 300 trees per order. For each tree t, eps(t) = 1e-80 |d(t)| / |change of d(t)| is the relative
   coefficient error that would produce the observed defect, to first order (`logs/ws/implied_eps_e1.txt`, `_e59.txt`).

   | orders | median eps(t), file 1 / file 59 | largest eps(t), file 1 / file 59 |
   |---|---|---|
   | 2-16 | 8e-111 .. 1.7e-110 / 2e-111 .. 5e-111 | 1.7e-108 / 1.1e-107 |
   | 17-20 | 4e-90 .. 6e-88 / 2e-91 .. 2e-89 | 3.5e-84 / 1.1e-86 |
   | 21-34 | 3e-87 .. 3e-83 / 2e-88 .. 5e-83 | 4.8e-77 / 4.1e-76 (a 1e-40 rerun gives up to 1.6e-75) |

   - At orders 2-16 the defects are at the level of the 110-digit rounding.
   - Above order 16 they correspond to a coefficient error of about 1e-83 (median). A single random perturbation
     direction gives an upper estimate for a few trees, which is where the largest values come from.
   - A relative error of about 1e-80 does not come from the 110 digits. It fits the 80-digit seed `s20_47_a`, see
     item 3.
   - Order 35 is far outside this level. Its bush defect would need a relative coefficient error of about 6e-46
     (file 1) or 8e-47 (file 59) to vanish, since the bush defect changes by 2.3e-11 and 1.1e-9 under a 1e-40
     perturbation. The median over the order-35 trees is 7e-59 and 3e-62.
3. **The seed [I].** The seed `realization/moderate/explicit20b/methods/s20_47_a.txt` (removed 2026-12-12; kept copy `search/solutions/s47_p20_cgpt.txt`; see realization/cleanup/METHODS.md) (47 stages, 80 digits, max|a|
   4.7e11) was checked with `own_trees.jl`: all trees through order 14 and 300 per order up to 21. Its d(t) is 5.0e-77
   at order 1, at most 2.3e-63 through order 14 (exhaustive) and at most 8.8e-61 at orders 15-20. Order 21 fails
   (smallest 1.0e-9). So the seed is accurate only to about 1e-61..1e-77, far less than its 80 digits.
   - Coefficients of size 1e29-1e30 can turn this into defects of 1e-20..1e-24 at high order. The jumps at orders
     17 and 21 match the dense order 18 of the first part and the order 20 of the seed. This supports the author's
     explanation [H].
   - The coefficient size alone does not explain the defects. The 122-stage control has larger coefficients
     (max|a| 5.6e34) and still reaches 1e-51 with 110 digits.

## 4. Controls

- **Positive control** (the 122-stage order-33 method `search/solutions/s122_p33_exactA33t_1.txt`, FINDINGS 203):
  - `own_trees.jl`: all trees through order 13 and 300 per order. Through order 33 at most 1.35e-53; order 34
    fails (smallest 7.1e-15).
  - `lvl_trees.jl`: through order 33 at most 3.9e-51; order 34 smallest 3.3e-15.
  - forest test (seed 3434): through 33 at most 1.6e-71; order 34 4.4e-10.
  - series test (250 digits, systems 7-9): through 33 at most 4.8e-60; order 34 42, 6.6, 26.
  - RK4 in both own programs: order exactly 4.
- **Negative control.** One entry of order one was raised by 1e-60: a(76,55) = -0.609 in file 1 and a(84,77) = 7.22
  in file 59. Every test detects it at orders 2-20.

  | test | file 1, before → after | file 59, before → after |
  |---|---|---|
  | own trees, all trees through 12 | 4.2e-81 → 1.1e-52 | 1.9e-79 → 7.8e-57 |
  | forest, order 2 | 9.0e-91 → 1.6e-66 | 1.1e-87 → 1.3e-66 |
  | series, system 7, order 2 | 6.2e-84 → 1.1e-59 | 1.3e-82 → 1.6e-61 |

  At orders 21-34 the change is below the defects that are already present.
- **A perturbation that no test sees.** My first negative control raised a(2,1) by 1e-60. No test detected it:
  `own_trees.jl` through order 12, the forest test and the series test all gave unchanged output. The cause is that
  b_2 = 2e-317 is zero in effect, and stage 2 enters the B-series only through b^T A e_2 and similar weighted column
  sums. These vanish to high order when the column simplifying conditions hold [H].
  - So a perturbation of the first stages is a weak negative control for such methods. Checks should perturb an
    entry in a row with b_i of order one.

## 5. Corrections and remarks (numbered)

1. **Scale of the defects.** The phrase "all order conditions through order 34 hold to about 1e-45..1e-49" is true
   only on the scale of `forest_random.py`, which divides by the largest term.
   - On the normalized scale d(t) of FINDINGS 193/203, the largest defects found are 2.5e-24 (file 1, order 34) and
     4.1e-20 (file 59, order 31). The author's own series test gives similar values (3.6e-28 and 3.4e-24, system 3).
   - On this scale the gap to order 35 among sampled trees is about 7 orders of magnitude (file 1) and 4 (file 59),
     not 30 or more. The bush defects show a gap of 39 orders: 1e-55 at order 34 against 1e-16 at order 35.
   - The meaningful separation is the implied coefficient error (Section 3.2): about 1e-83 through order 34 against
     about 1e-46 for the order-35 bush.
   - A FINDINGS entry should name the scale. It should also say that these tableaux are about 30 orders of
     magnitude less accurate on the d(t) scale than the order-32 and order-33 methods (4e-76 and 4.3e-50). The
     second file, B34a_59, is the weaker of the two.
2. The NOTES quote the seed's own defects as 1e-68..1e-70 (forest scale). On the d(t) scale they reach 8.8e-61 at
   order 20 [I] (Section 3.3). This is a clarification; it supports the author's explanation.
3. "110 digits" means 110 significant digits. About 1045 entries per file are below 1e-60, down to 1e-316 (in file
   1, 67 of the b_i). They are numerically zero (Section 1); printing them as 0 would be cleaner. Harmless.
4. The order-35 failure is [I] for the stored decimals and for every tableau within relative 1e-109 of them. For
   the presumed exact method there is no error bound, so "order 35 fails" is [N] there. The same holds for "order 34
   holds".
5. The headers name the same first part (`k17T1`, seed `s20_47_a`) for both files. Yet no row of the two files
   coincides, and only 1 of the 47 seed nodes appears (to 1e-12) in either file. How the first part is embedded is
   not stated in the headers. This is not an error that I can see. A sentence in the header would help a reader.

What this check does not do: it does not prove the existence of an exact method near the decimals. It does not check
the recipe 131 = 69 + 17 + 45, the searches, or the negative results of Summary items 2-4.

**Recommendation:** commit `CHECK.md`, `NOTES.md`, `code/`, `queues/`, `tab/rk4.txt` and `logs/`. Everything is
small; there are no PDFs and no tableau copies.
