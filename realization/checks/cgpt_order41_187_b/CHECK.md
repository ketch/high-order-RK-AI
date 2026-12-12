# Check B of ChatGPT's explicit method of order 41 with 187 stages (2026-12-12)

Checker B: independent numerical verification of the stored tableau. Another checker works separately. Labels:
[N] numerical, [I] ball arithmetic (Arb), [X] exact rational arithmetic on the stored decimals, [Q] quoted,
[H] heuristic. Details, reproduction and all numbers: `NOTES.md`; tables: `logs/summary.txt`.

File: `search/solutions/s187_p41_exact_1.txt` (untracked). Description: `cgpt/order41/README.md` (read only; no cgpt
code was run or imported).

Notation: c = A1. The normalized defect of a rooted tree t is d(t) = gamma(t) b.Phi(t) - 1. The bush defect at order
42 is 42 b.c^41 - 1. The stated bound E is the header's |x_exact - x_printed| < 2e-190 max(1, |x_printed|).

## Verdict

| file | stages, explicit | order conditions 1..41 on the stored decimals | order 42 | bush defect at 42 vs README | stated bound E as balls | verdict |
|---|---|---|---|---|---|---|
| s187_p41 | 187, strictly lower triangular, every stage used | all checks pass; largest d 3.6e-125 | fails for every tested tree (min 7.3e-8) | -2.5696293158324952732189911489305e-2 [X]; inside the README's ball [-0.0256962931583249527321899114893 +/- 5.06e-33] | orders 1..41 consistent; order 42 excluded for all 102 tested trees, bush included; exact bush inside the README's ball [I] | **order exactly 41 [N]** |

"Pass" means the following. The results are [N]; every own-program defect is an Arb enclosure for the stored
decimals [I].
- **Own program** (`own_trees.jl`, Arb at 2000 bits): all 141,083 rooted trees through order 15 (largest defect
  8.5e-184), plus 200 uniformly random trees, the bush and the tall tree at every order 1..42.
- **`realization/checks/tools/forest_random.py`** (new seed 4141, 500 digits): orders 1..41 at most 3.3e-207 (its own
  scaling). Order 42 fails (9.4e-21).
- **`series_test_args.py`** (copy of `series_test_own.py` that takes digits and systems as arguments), at 350 digits
  on new systems 11-13 and 500 digits on new systems 14-16: orders 1..41 at most 8.6e-134 and 4.6e-133. Order 42 is
  off by 5e48 to 5e51 (relative).

The bush defect of the decimals, computed in rational arithmetic, lies in the README's ball [X]; its distance from
the stated midpoint is 5.05879e-33 against the radius 5.06e-33.

Stated bound as balls [I, given the quoted bound Q]: at orders 1..41 every enclosure contains 0 (4382 trees),
consistent with the header. At order 42 every tested tree's enclosure excludes 0; the bush enclosure has radius
1.1e-113. So, if the stated bound holds, the exact tableau has order at most 41, and its bush defect lies in the
README's ball (Arb containment test). With the decimals' order-41 defects this gives exact order 41, given check A's
existence proof.

Negative control: a(178,110) = 60.68 (b_178 = -0.871) changed by 1e-60. Every test detects the change: own program
1.6e8 instead of at most 3.6e-125, and through order 10 5.1e-57 instead of 5.9e-189; forest 2.4e-77 instead of
3.3e-207; series 0.66 instead of 8.6e-134.

Positive controls:
- RK4: order exactly 4.
- `s180_p40_exact_1.txt` (FINDINGS 225): all trees through order 15 give 1.5e-154, the same as the earlier check B;
  new random trees through order 40 at most 2.0e-87, order 41 fails; the bush is +2.784301504827e-8 as before; the
  series test on the earlier systems gives output identical to the earlier check.

What this check does not do: it does not check ChatGPT's existence proof. That includes the seed in both orientations,
the layer construction, dense order 20, the six pencil roots and their certificates, Theorem E, and whether the
decimals approximate an exact real algebraic tableau within 2e-190 max(1, |v|). The check shows that the stored
decimals satisfy every tested order condition through order 41, to the level their stated accuracy and size allow. It
also shows that order 42 fails by about 117 orders of magnitude above that level (own trees), and fails for the
stated balls.

## Stage counts against the project's bounds

| order | lower bound (`figures/lower_bounds.txt`) | new | plain construction `a(p, False)` (`realization/checks/nonlinear/bounds.py`) / `construction(p)` (`figures/stage_bounds.py`) | modulo a prime (`realization/nonlinear/build/table.log`) [Q] | heuristic enumeration (`realization/recipe_enum/NOTES.md` 9.3) [Q] | earlier methods at this order |
|---|---|---|---|---|---|---|
| 41 | 110 | 187 | 223 / 261 | 187 | 183 | none found in FINDINGS or `search/solutions/` |

[X, project code] If check A confirms the existence proof, this is the first exact method at order 41. It lies 36
stages below the plain construction `a(41, False)` and equals the earlier count modulo a prime.

## Corrections and remarks (numbered)

1. **No statement of the README that this check covers is wrong.** That covers 187 stages, explicitness, the 94 + 93
   split and its block counts, the 27 layer degrees, the largest coefficients 3.26e68 (A) and 3.16e37 (b), order 41,
   failure at order 42, and the bush interval.
2. **The source of "an earlier construction attained 187 in prime fields" is not in the linked file.** The README
   links `realization/nonlinear/build/NOTES.md`, whose table has no row for p = 41 (it goes from 32 to 40). The count
   187 at p = 41 is in `realization/nonlinear/build/table.log` (line 41) and `build_large.log` (line 39), computed
   modulo a prime [Q]. A link to `table.log` would be more precise.
3. **The stated bush ball is tight.** The decimals' bush value lies 1.2e-36 inside the radius 5.06e-33, which is
   essentially the rounding of the 31-digit midpoint. With the stated bound the enclosure radius is 1.1e-113, so the
   containment holds with a wide margin [I, given Q].
4. **64 a entries and 65 b entries are nonzero but tiny** (a: 4.6e-1938 to 2.5e-1897; b: at most 1.5e-220). All lie
   within the stated bound of zero, and are probably exact zeros printed from enclosures [H]. No stage becomes unused
   when they are set to zero. As in earlier checks, the export could print them as 0.
5. **The weights are large and cancel; one stage is scaled.** The largest |b| is 3.2e37; only b_177 = -12.1 and
   b_178 = -0.871 lie in [1e-3, 1e3] (b_1 = -7.7e13). Stage 105 has b_105 = -1.77e-22, row entries up to 3.3e68 (the
   largest of A) and node c_105 = 3.18. The nodes lie in [-0.498, 3.18], with c_s = 1. The README makes no claim about
   the nodes.
6. **The entries carry 275 digits, but the low-order defects are about 1e-189.** This agrees with the stated accuracy
   2e-190, not with 275 correct digits [H]. The README claims only the 2e-190 bound, so this is not an error.
