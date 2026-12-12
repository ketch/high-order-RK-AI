# Check B of `cgpt/certify-records-28-32/` (exact tableaux near the archived order-28/88, 31/107 and 32/115 methods), 2026-12-12

Checker B: independent numerics on the stored decimals. Another checker works separately. Labels: [X] exact computation on
the decimal strings, [N] numerical, [I] ball arithmetic, [Q] quoted, [H] heuristic. Numbers, programs, reproduction: `NOTES.md`.
No code in `cgpt/` was run or imported.

## Verdicts

| file (`cgpt/certify-records-28-32/tableaux/`) | stages, explicit | order 1..p on the decimals | order p+1 | vs archive (scaled max diff) | verdict |
|---|---|---|---|---|---|
| s88_p28_exactb28w_1.txt | 88, strictly lower triangular [X] | pass; max d 1.4e-127 (own), 3.4e-134 (forest), 3.8e-135 (series) | fails; bush -1.070456804152e-12 | 6.2e-68 < 1e-67 [X]; same stages, same support above 1e-40 | **order exactly 28 [N]; consistent with the README** |
| s107_p31_exactj31P_94.txt | 107, same | pass; 6.6e-89, 4.3e-107, 1.2e-94 | fails; 7.070773728717e-11 | 2.2e-67 < 1e-66 | **order exactly 31 [N]** |
| s115_p32_exactZ32s_120.txt | 115, same | pass; 6.0e-98, 3.9e-118, 2.8e-101 | fails; 1.607549868939e-13 | 2.0e-59 < 1e-58 | **order exactly 32 [N]** |
| s115_p32_exactZ32s_231.txt | 115, same | pass; 1.7e-95, 6.3e-113, 9.8e-104 | fails; -1.437467046467e-14 | 5.0e-46 < 1e-45 | **order exactly 32 [N]** |

"Pass" = (a) own program (`own_trees.jl`, Arb, 1000 bits; every defect enclosed for the decimals [I]): all trees through
order 15 (max 1.7e-119 .. 4.8e-117) and 200 random trees plus bush and tall tree at every order 1..p+1; (b)
`forest_random.py` (new seed 271828, 200 digits); (c) `series_test_own.py` at 200 digits on systems 4-6. At p+1 every tested
tree fails (own min abs d 3.0e-15 .. 1.3e-11), forest gives 8e-16 .. 2.3, series relative errors 0.2 .. 2e9.
The bush values agree with the README's "next bush" to all 12 printed digits [N].

- Stated error bound as balls [I, given the stated bounds Q]: with every listed entry x widened to x +/- E max(1,|x|),
  E = 1e-131 / 1e-88 / 1e-88 / 1e-88, all 202 tested order-(p+1) trees per file stay bounded away from zero
  (min abs d >= 4.8e-14, 1.2e-11, 6.0e-14, 2.6e-15). If the stated bounds hold, the exact tableaux do not have order p+1.
- Order-32 methods distinct [X]: a_21 = 0.082735520935 vs 0.089477530423; sorted node lists differ by up to 0.45, so they
  differ also up to a permutation of stages; the bush defects have opposite signs [N, I], as the README says.
- Same stage order as the archive [X]: nodes agree to 2.6e-65, 2.7e-68, 2.6e-63, 3.2e-50; entries with abs >= 1e-40 (and
  >= 1e-20) are at the same positions with the same signs (3487, 5159, 5584, 5584).
- New vs archived defects [N, I]: largest defect through order p (own) falls from 9e-58 / 7e-48 / 3e-57 / 6e-57 to
  1e-127 / 7e-89 / 6e-98 / 2e-95; bush defects of old and new agree to 12 digits.
- Negative control: one order-one entry (row with b_i between 1.8 and 8) + 1e-60 raises the largest defect through order p
  to 9e-45 .. 4e-31 (own, already at order 2), 1e-59 .. 4e-49 (forest), 1e-41 .. 1e-34 (series). Positive controls: RK4 and
  the archived tableaux.
- Span-closure tool `realization/checks/tools/spancheck/spancheck.py`: not run, because no exact form (rationals, number
  field, or algebra with relations) is available; the coefficients are given only as isolated roots plus decimal midpoints.

What this check does not cover: ChatGPT's existence proofs (inclusions, predictor/correction construction, Theorem E). It
shows that the stored 150-digit decimals satisfy all tested order conditions through order p to 1e-89 or better, fail
order p+1 by at least 3e-15, lie within the stated distance of the archived methods, and that the two order-32 files are
different methods.

## Corrections and remarks (numbered)

1. **Tiny nonzero entries in the exports.** Each new file prints nonzero entries that are probably exact zeros printed from
   enclosures [H]: a entries 12, 5, 99, 99 (abs <= 7.9e-159, 2.5e-243, 1.6e-146, 8.4e-142) and b entries 29 (order 28, stages 8-37 except 26;
   abs <= 2.3e-143), 35, 40, 38 (orders 31-32, among stages 9-48 resp. 15-55; abs <= 6.2e-101). They lie inside the stated
   error bound of zero and change nothing about the order; no stage becomes unused when they are set to zero. They are
   printed with 150 significant digits although, at orders 31-32, the header certifies only an absolute error of 1e-88
   there. The export should print them as 0, or the header should say that entries below the error bound may be zero.
2. **"150 significant digits" vs the certified accuracy.** For j31P_94 and both Z32s files the header certifies midpoint
   errors below 1e-88 max(1,|x|), so roughly the first 88 digits of order-one entries are certified, not 150. The README's
   wording ("give 150 significant digits of each midpoint") is correct but could be misread as 150 correct digits. For
   b28w_1 the bound is 1e-131.
3. **"Same zero pattern" holds only above a threshold.** The archive has 0, 14, 26, 27 nonzero entries (abs <= 1.1e-93) at
   positions that are exact zeros in the new exports, and the new exports have 12, 5, 99, 98 nonzero entries (abs <= 1.6e-146)
   at positions zero or unlisted in the archive. Above 1e-40 the supports and signs agree exactly.
4. The README's distance bounds are nearly attained by the decimals: 6.2e-68 (bound 1e-67), 2.2e-67 (1e-66), 2.0e-59 (1e-58),
   5.0e-46 (1e-45), at a(52,19), a(89,12), a(114,63), a(100,74). Consistent, with less than one digit of margin in each case.
5. For j31P_94 the order-(p+1) margin under the stated 1e-88 balls is small but sufficient: the smallest tested order-32
   defect is 1.3e-11 without radii and 1.2e-11 with them (entries reach 1.9e38). The bush itself (7.07e-11) has a tight
   enclosure. A tree outside the 202 sampled per order could in principle be less well separated; the order-(p+1) failure of
   the exact tableau rests on the bush, as the README states.
6. Z32s_231 is about 1e13 times farther from its archive (5e-46) than Z32s_120 (2e-59), although both archives have defects
   near 1e-57 [N]. This is consistent with the README's statement that the exact member is selected by rational gauges and
   need not be the nearest one; not an error.

No statement of the README that this check covers (stage counts, explicitness, stage order, distance to the archive, order
p, failure at p+1, the next-bush values, the order-32 methods being distinct up to permutation) was found to be wrong.
