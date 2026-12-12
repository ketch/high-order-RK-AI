# Check B of ChatGPT's explicit methods of orders 33-38 (reduced adjoints) and of the 209-stage order-38 method (2026-12-12)

Checker B (independent numerical verification of the stored tableaux; another checker works separately). Labels:
[N] numerical, [I] ball arithmetic (Arb), [X] exact rational arithmetic on the stored decimals, [Q] quoted,
[H] heuristic. Details, reproduction and all numbers: `NOTES.md`; tables: `logs/summary.txt`.

Files (in `search/solutions/`, uncommitted at the time of the check): `s209_p38_dense22_1.txt`, `s126_p33_reduced_1.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md),
`s134_p34_reduced_1.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md), `s140_p35_reduced_1.txt`, `s148_p36_reduced_1.txt`, `s157_p37_reduced_1.txt`,
`s166_p38_reduced_1.txt`. Descriptions: `cgpt/order38/README.md`, `cgpt/reduced33-38/README.md` (read only; no cgpt
code was run or imported).

## Verdicts

| file | stages, explicit | order conditions 1..p on the stored decimals | order p+1 | bush defect (p+1) b.c^p - 1 vs header | stated bound E; order p+1 excluded with E as balls | verdict |
|---|---|---|---|---|---|---|
| s209_p38 | 209, strictly lower triangular, every stage used | all checks pass; largest d 5.9e-71 | fails for every tested tree (min 4.5e-13) | -2.0597857016e-8, inside [X] | 1e-148; all 102 tested trees [I] | **order exactly 38 [N]** |
| s126_p33 | 126, same | pass; 2.2e-83 | fails (min 2.0e-16) | 6.1982541943e-13, inside | 1e-65; bush + 33 of 102 | **order exactly 33 [N]** |
| s134_p34 | 134, same | pass; 3.6e-85 | fails (min 1.3e-12) | 2.9480610873e-10, inside | 1e-65; bush + 20 of 102 | **order exactly 34 [N]** |
| s140_p35 | 140, same | pass; 2.7e-79 | fails (min 7.0e-15) | 3.2456850287e-9, inside | 1e-65; bush + 37 of 102 | **order exactly 35 [N]** |
| s148_p36 | 148, same | pass; 4.5e-54 (weakest file) | fails (min 5.0e-14) | 1.7090605222e-5, inside | 1e-65; bush, tall + 2 | **order exactly 36 [N]** |
| s157_p37 | 157, same | pass; 6.3e-84 | fails (min 4.1e-12) | 8.6797949970e-7, inside | 1e-65; tall tree only (bush enclosure contains 0) | **order exactly 37 [N]** |
| s166_p38 | 166, same | pass; 4.3e-77 | fails (min 6.3e-3) | 5131.4019427, inside | 1e-65; bush, tall + 1 | **order exactly 38 [N]** |

"Pass" means, for each file [N, every own-program defect enclosed in Arb balls for the stored decimals, I]:
- own program (`own_trees.jl`, Arb at 1500 bits): all 141,083 rooted trees through order 15 (largest defect 2.7e-113,
  3.6e-110, 7.3e-113, 1.6e-108, 2.0e-90, 2.3e-157, 3.3e-147 in the order of the table), and 200 uniformly random trees
  plus the bush and the tall tree at every order 1..p+1;
- `realization/checks/tools/forest_random.py` (new seed 31337, 300 digits): orders 1..p at most 1.6e-140 .. 9.8e-106
  (its own scaling); order p+1 fails (6.6e-19 .. 3.9e-4);
- `series_test_own.py` (copy with digits and systems as arguments): 300 digits on systems 4-6 and 200 digits on systems
  7-9, orders 1..p at most 1.1e-70 (s209), 1.3e-89, 3.7e-91, 1.3e-86, 5.0e-60, 1.1e-90, 2.7e-83; order p+1 off by
  1e6 to 1e84 (relative). The two precisions agree, so these runs are not precision limited.

Exact check [X]: the bush defect of the stored decimals, computed in rational arithmetic, lies inside the header
interval in all seven files (`logs/bush_vs_header.log`); the README tables' approximate bush values and largest stage
coefficients agree with the files.

Stated error bounds as balls [I, given the quoted bounds Q]: at orders 1..p every enclosure contains 0 (consistent
with the headers); at order p+1 at least one tested tree per file has an enclosure excluding 0, so, if the stated bounds
hold, the exact tableaux do not have order p+1.

Negative controls: one entry of order one changed by 1e-60 in each file; every test detects it (own: max defect through
order p rises to 6e-18 .. 7e25; forest: to 1e-51 .. 6e-37 from <= 1e-105; series: to 1e-21 .. 1e22 from <= 5e-60).
Positive controls: RK4 (order exactly 4) and the checked 143-stage order-34 method of FINDINGS 218 (same exhaustive
maximum 3.3e-120 as the earlier check, order 35 fails).

What this check does not do: it does not check ChatGPT's existence proofs (the reflected seeds, the pencil roots,
Theorem E joins, and that the decimals approximate exact real algebraic tableaux to the stated accuracy). It shows that
the stored decimals satisfy all tested order conditions through order p to the precision their size allows, and that
order p+1 fails by at least 40 orders of magnitude above that floor.

## Stage counts against the project's bounds

| order | lower bound (`figures/lower_bounds.txt`) | new | exact before: FINDINGS 218 / FINDINGS 219 | plain construction (`bounds.py`, `a(p, False)`) / figure (`construction(p)`) | best numerical | new least exact count? |
|---|---|---|---|---|---|---|
| 33 | 82 | 126 | 127 / **122** | 156 / 186 | 122 (FINDINGS 203) | no: 122 (FINDINGS 219) is smaller |
| 34 | 85 | 134 | 143 / **131** | 167 / 198 | 131 (FINDINGS 219, `realization/explicit34/`) | no: 131 (FINDINGS 219) is smaller |
| 35 | 89 | 140 | 158 / - | 183 / 215 | none | yes: 140 |
| 36 | 92 | 148 | 174 / - | 189 / 222 | none | yes: 148 |
| 37 | 96 | 157 | 191 / - | 196 / 230 | none | yes: 157 |
| 38 | 99 | 166 (also 209) | none | 202 / 237 | none | yes: 166; the 209-stage method is superseded by it |

All "yes" entries depend on ChatGPT's existence proofs, which this check does not cover. FINDINGS 219 (exact 122 at
order 33, 131 at order 34) is quoted [Q], not checked here.

## Corrections and remarks (numbered)

1. **The headers' decimal error bound (1e-65) of the reduced files is too weak to derive their bush intervals.** With
   every entry given radius 1e-65 max(1, |x|), the bush enclosure of `s157_p37` is [-6.9e-8, 1.8e-6], which contains
   0, and that of `s166_p38` is [3412, 6850], while the headers give intervals of relative width 2.3e-18 and 3.9e-28.
   The header intervals refer to the exact tableau and come from ChatGPT's enclosures of the algebraic coefficients,
   not from the printed decimals plus the stated bound. Not an error, but the header should say so. For s157 the
   failure of order 38 does follow from the stated bound alone, through the tall tree (d = -2.19e50, enclosure excludes 0) [I].
2. **At orders 33 and 34 the new tableaux are not the least exact counts.** FINDINGS 219 already gives exact methods
   with 122 stages at order 33 and 131 at order 34; the reduced README mentions this in its first paragraph, but its
   "Previous" and "Saved" columns (127/1 and 143/9) compare only with FINDINGS 218. The new least exact counts are at
   orders 35-38: 140, 148, 157, 166.
3. **The 209-stage order-38 method is superseded** by the 166-stage reduced one (both new). Both have exact order 38 on
   the stored decimals.
4. **`s148_p36` has the weakest stored accuracy:** largest defect through order 36 is 4.5e-54 (others <= 6e-71), with
   low-order defects 4.5e-96 (others <= 7e-115). This is consistent with the README's own series result for this file
   (8.3e-57, its worst value) [Q] and with 150-digit rounding of entries up to 1.3e41 combined with weights up to 1.4e27 [H].
   The order is not affected (order 37 fails by >= 5e-14).
5. **193-336 listed a entries and 17-55 b entries per file are nonzero but tiny** (all <= 2.4e-154), within the stated
   error bound of zero; probably exact zeros printed from enclosures [H]. No stage becomes unused when they are set to
   zero. The export could print them as 0, as noted for orders 33-37 in `realization/checks/cgpt_orders33_37_b/CHECK.md`, item 2.
6. The nodes c = A1 are not in [0, 1]: they lie in [-0.971, 1.578], and in [-5.131, 1.578] for `s134_p34`; c_s = 1 in
   all files. The READMEs make no claim otherwise.
7. Not checked here: the nine intermediate tableaux the reduced README lists (`s136_p34`, `s142_p35`, `s158_p36`,
   `s173_p37`, `s189_p38`, `s149_p36`, `s165_p37`, `s180_p38`, `s158_p37`, all `_reduced_1.txt`).

This check found no statement in the two READMEs that it covers to be wrong: stage counts, explicitness, digit counts,
largest coefficients, order p, failure at p+1, and bush-defect values and intervals.
