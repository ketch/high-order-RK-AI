# Check B of ChatGPT's explicit methods of orders 39 (172 stages) and 40 (180 stages) (2026-12-12)

Checker B: independent numerical verification of the stored tableaux. Another checker works separately. Labels:
[N] numerical, [I] ball arithmetic (Arb), [X] exact rational arithmetic on the stored decimals, [Q] quoted,
[H] heuristic. Details, reproduction and all numbers: `NOTES.md`; tables: `logs/summary.txt`.

Files (in `search/solutions/`): `s172_p39_exact_1.txt` and `s180_p40_exact_1.txt`. Description:
`cgpt/order39-40/README.md` (read only; no cgpt code was run or imported).

Notation: c = A1. The normalized defect of a rooted tree t is d(t) = gamma(t) b.Phi(t) - 1. The bush defect at order
p+1 is (p+1) b.c^p - 1. The stated bound E is the header's |x_exact - x_printed| < 1e-200 max(1, |x_printed|).

## Verdicts

| file | stages, explicit | order conditions 1..p on the stored decimals | order p+1 | bush defect at p+1 vs README | stated bound E as balls | verdict |
|---|---|---|---|---|---|---|
| s172_p39 | 172, strictly lower triangular, every stage used | all checks pass; largest d 4.1e-93 | fails for every tested tree (min 1.6e-12) | -6.7073107324745e-11 [X]; README -6.7073107325e-11 | orders 1..39 consistent; order 40 excluded for all 102 tested trees, bush included [I] | **order exactly 39 [N]** |
| s180_p40 | 180, same | pass; 1.2e-83 | fails (min 5.0e-12) | +2.7843015048270e-8 [X]; README +2.7843015048e-8 | orders 1..40 consistent; order 41 excluded for all 102 tested trees, bush included [I] | **order exactly 40 [N]** |

"Pass" means the following for each file. The results are [N]; every own-program defect is an Arb enclosure for the
stored decimals [I].
- **Own program** (`own_trees.jl`, Arb at 2000 bits): all 141,083 rooted trees through order 15 (largest defect 2.5e-147
  and 1.5e-154), plus 200 uniformly random trees, the bush and the tall tree at every order 1..p+1.
- **`realization/checks/tools/forest_random.py`** (new seed 4040, 400 digits): orders 1..p at most 1.0e-166 and 2.9e-138
  (its own scaling). Order p+1 fails (5.6e-23 and 1.6e-3).
- **`series_test_own.py`** (a copy that takes digits and systems as arguments), at 300 digits on systems 4-6 and 400
  digits on systems 7-9: orders 1..p at most 1.5e-101 and 2.5e-94. Order p+1 is off by 1e36 to 1e69 (relative).

The bush defects of the decimals, computed in rational arithmetic, agree with the README's values to all 11 printed
digits [X].

Stated bound as balls [I, given the quoted bound Q]: at orders 1..p every enclosure contains 0, consistent with the
header. At order p+1 every tested tree's enclosure excludes 0. So, if the stated bound holds, the exact tableaux have
order at most p. With the decimals' order-p defects this gives exact order p, given check A's existence proof.

Negative controls: one entry changed by 1e-60 in each file. For s172 this is a(163,132), with b_163 = 1.5e-3; for s180
it is a(171,133), with b_171 = -0.033. Every test detects the change:
- own program: 1.5e6 and 5.4e10 instead of at most 1.2e-83, and through order 10 about 1e-59 instead of at most 5e-153;
- forest: 3.7e-76 and 9.7e-60 instead of at most 2.9e-138;
- series: 3.5e-11 and 3.1e8 instead of at most 2.5e-94.

Positive controls:
- RK4: order exactly 4.
- `s166_p38_reduced_1.txt` (FINDINGS 221): all trees through order 15 give 3.3e-147, the same as the earlier check
  B; order 39 fails; the bush is 5131.4019427 as before; the series test is identical to the earlier check.

What this check does not do: it does not check ChatGPT's existence proof. That includes the reflected seed, dense order
19, the pencil roots and Theorem E, and whether the decimals approximate exact real algebraic tableaux within 1e-200.
The check shows that the stored decimals satisfy every tested order condition through order p, to the precision their
size allows. It also shows that order p+1 fails by about 70-80 orders of magnitude above that level, and fails for the
stated balls.

## Stage counts against the project's bounds

| order | lower bound (`figures/lower_bounds.txt`) | new | plain construction `a(p, False)` (`realization/checks/nonlinear/bounds.py`) / `construction(p)` (`figures/stage_bounds.py`) | heuristic enumeration (`realization/recipe_enum/NOTES.md` 9.3) [Q] | earlier methods at this order |
|---|---|---|---|---|---|
| 39 | 103 | 172 | 210 / 246 | 166 | none found in FINDINGS |
| 40 | 106 | 180 | 216 / 253 | 174 | none found in FINDINGS |

[X, project code] If check A confirms the existence proof, these are the first exact methods at orders 39 and 40.
They lie 38 and 37 stages below the plain construction. The README table and figures currently stop at order 38.

## Corrections and remarks (numbered)

1. **No statement of the README that this check covers is wrong.** That covers stage counts, explicitness,
   predictor + correction splits, up to 225 digits, largest stage coefficients 1.49e54 and 5.20e89, order p, failure at
   p+1, and the bush values.
2. **The order-40 coefficients are much larger than the order-39 ones.** The largest is 5.2e89 for s180, against
   1.5e54 for s172. Checks of s180 at 1500 bits or 300 digits would still have enough precision for the decimals
   (2000 bits were used here), but ball radii under the stated bound reach 2.7e-18 at order 40. The README states
   both magnitudes correctly.
3. **51 and 89 a entries and 58 b entries per file are nonzero but tiny.** The a entries are at most 5e-1362 and
   4e-1191; the b entries are at most 1.8e-235. All lie within the stated error bound of zero, and are probably exact
   zeros printed from enclosures [H]. No stage becomes unused when they are set to zero. As in earlier checks, the
   export could print them as 0.
4. **The weights are large and cancel.** The largest |b| is 1.7e27 and 2.5e24. Besides b_1 (row 1 is the zero stage),
   only b_163 = 1.5e-3 (s172) and b_171 = -0.033 (s180) lie in [1e-3, 1e3]. In s180, stage 97 is scaled: b_97 =
   2.15e-86, its row entries reach 5e89, and c_97 = -81.24. The nodes lie in [-0.498, 1.149] for s172 and in
   [-81.24, 1.149] for s180, with c_s = 1. The README makes no claim about the nodes.
5. **The stated bound 1e-200 is strong enough to exclude order p+1 through the bush tree itself.** The enclosure
   radius is below 1e-50. In the reduced files of orders 33-38 it was not
   (`realization/checks/cgpt_reduced33_38_b/CHECK.md`, item 1). This agrees with the README's description of its
   integer interval calculation from the printed coefficients and the export bound [Q].
