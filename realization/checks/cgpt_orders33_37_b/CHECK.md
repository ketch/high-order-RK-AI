# Check B of ChatGPT's explicit methods of orders 33 to 37 (2026-12-12)

Checker B (independent numerical verification of the stored tableaux; another checker works separately). Labels:
[N] numerical, [I] interval (ball) arithmetic, [Q] quoted, [H] heuristic. Details, reproduction and all numbers: `NOTES.md`.

Files checked (in `search/solutions/`, 150-digit decimals, uncommitted at the time of the check):
`s127_p33_dense17_1.txt`, `s128_p33_dense17_1.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) (control), `s143_p34_dense18_1.txt`, `s158_p35_dense19_1.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md),
`s174_p36_dense20_1.txt`, `s191_p37_dense21_1.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md). Descriptions: `cgpt/order33/README.md` .. `cgpt/order37/README.md`
(read only; no cgpt code was run or imported).

## Verdicts

| file | stages, explicit | order conditions 1..p on the stored decimals | order p+1 | bush defect (p+1) b.c^p - 1 vs README | verdict |
|---|---|---|---|---|---|
| s127_p33 | 127, strictly lower triangular, every stage used | all checks pass; largest normalized defect 1.0e-74 | fails for every sampled tree (min 1.5e-15) | -1.778326051468e-11, inside (-1.79, -1.77)e-11 | **order exactly 33 [N]** |
| s128_p33 | 128, same | pass; largest 4.4e-67 | fails (min 2.0e-16) | 4.254085306161e-12, inside (4.24, 4.26)e-12 | **order exactly 33 [N]** |
| s143_p34 | 143, same | pass; largest 1.5e-81 | fails (min 9.8e-16) | 1.415607096277e-12, inside (1.4156070961, 1.4156070963)e-12 | **order exactly 34 [N]** |
| s158_p35 | 158, same | pass; largest 2.4e-75 | fails (min 2.8e-14) | 6.693522983232e-12, inside (6.6935229831, 6.6935229833)e-12 | **order exactly 35 [N]** |
| s174_p36 | 174, same | pass; largest 5.6e-71 | fails (min 1.2e-15) | -1.002323895888e-08, inside (-1.003, -1.002)e-8 and the header's rational interval | **order exactly 36 [N]** |
| s191_p37 | 191, same | pass; largest 1.9e-75 | fails (min 4.0e-15) | 6.031901679642e-10, inside (6.031901679641, 6.031901679643)e-10 | **order exactly 37 [N]** |

"Pass" means, for each file [N, with every defect enclosed in Arb balls for the stored decimals, I]:
- own program (`own_trees.jl`, Nemo/Arb, 1000 bits): all 141,083 rooted trees through order 15 (largest defect
  1.8e-102, 4.5e-98, 3.3e-120, 3.0e-122, 5.6e-118, 5.0e-117 for the six files in the order above), and 200 uniformly random
  trees (Nijenhuis-Wilf) plus the bush and the tall tree at every order 1..p+1;
- `realization/checks/tools/forest_random.py` (seed 12121, 200 digits): orders 1..p at most 9.9e-120 .. 1.9e-111
  (its own scaling), order p+1 fails (1.3e-20 .. 1.2e-15);
- `realization/checks/tools/series_test_own.py` (systems 1-3, its fixed 100 digits) and a copy at 200 digits
  (systems 4-6): at 200 digits orders 1..p agree to 3.7e-79, 1.6e-71, 5.9e-87, 1.0e-77, 9.9e-76, 4.9e-78; order p+1
  is off by 1e12 to 4e20 (relative).

Order p+1 for the exact methods [I, given the quoted error bounds Q]: with every entry replaced by the ball
x +/- E max(1,|x|) (E = 1e-103, 1e-101, 1e-136, 1e-149, 1e-149, 1e-149, the bounds stated in the file headers and
READMEs), the bush defect and all 102 tested trees of order p+1 stay bounded away from zero. So if the stated error
bounds hold, the exact methods fail order p+1 (the bush defect intervals agree with the READMEs to 12 digits).

Negative control: one entry of order one in each file changed by 1e-60. Every check detects it: largest defect over
orders 1..p rises from <= 4e-67 to 5e-13 .. 1.5e-3 (own), from <= 2e-111 to 1e-52 .. 2e-45 (forest), from <= 2e-71 to
2e-20 .. 4e-6 (series, 200 digits), and from <= 8e-19 to 2e-16 .. 0.4 (series, 100 digits). Positive controls: RK4
(order exactly 4) and the 122-stage order-33 method of FINDINGS 203 (orders 1..33 at most 1.1e-53, order 34 fails).

What this check does not do: it does not check ChatGPT's existence proofs (that the decimals approximate an exact
real algebraic tableau to the stated accuracy). It shows that the stored decimals satisfy all tested order conditions
through order p to the precision their size allows, and that order p+1 fails by a margin of at least 50 orders of
magnitude above that floor.

## Stage counts against the project's bounds

| order | lower bound (`figures/lower_bounds.txt`) | new method | best numerical before | exact before (proved) | new exact upper bound? |
|---|---|---|---|---|---|
| 33 | 82 | 127 (128 control) | 122 (FINDINGS 203) | 155 or 156 (plain construction of `realization/nonlinear/build/` Thm 3; `stage_bounds.md` quotes 155); 186 in `figures/stage_bounds.py` | yes: 127 |
| 34 | 85 | 143 | 131 (`realization/explicit34/NOTES.md`, in progress, not in FINDINGS) [Q] | 167 (plain); 198 (figure) | yes: 143 |
| 35 | 89 | 158 | none | 183 (plain); 215 (figure) | yes: 158, and the least known count |
| 36 | 92 | 174 | none | 189 (plain); 222 (figure) | yes: 174, and the least known count |
| 37 | 96 | 191 | none | 196 (plain); 230 (figure) | yes: 191, and the least known count |

"Plain" = `a(p, extra=False)` of `realization/checks/nonlinear/bounds.py` (existence over Q stated as proved in
`realization/nonlinear/build/NOTES.md`, Sec. 6) [Q]; "figure" = `construction(p)` of `figures/stage_bounds.py`
(FINDINGS 55). Counts computed modulo a prime only (130 at order 33, column "here" of the build notes) are smaller but
not proved. All "yes" entries are conditional on ChatGPT's existence proofs, which this check does not cover.

## Corrections and remarks (numbered)

1. **`series_test_own.py` at its built-in 100 digits is limited by working precision on these tableaux**, not by the
   tableaux: at orders 20..33 it reports relative defects up to 6e-33 (127), 8e-19 (128), 8e-35 (143), 3e-26 (158),
   2e-22 (174), 5e-24 (191), while the same code at 200 digits gives <= 4e-79 .. 2e-71. The cause is cancellation
   with coefficients up to 6e33 in A and 1e24 in b. Use at least 200 digits for such files (the READMEs' own series
   tests used 185). Order p+1 is still clearly separated at 100 digits.
2. **About 240-275 listed entries per file are nonzero but tiny** (1e-755 <~ |x| <= 9.3e-179, e.g. a(27,26) of the 127-stage file
   = -(17/19) 1e-180 to the printed digits). They are within the stated error bound of zero and are probably exact zeros
   printed from enclosures [H]. Harmless for the order, but the export should print them as 0 or the header should
   say that entries below the error bound may be zero. No stage becomes unused when they are set to zero.
3. The 128-stage control has the weakest stored accuracy (stated 1e-101; largest observed defect 4.4e-67, largest
   |a| = 6.1e33), consistent with its header; it is not needed for any bound since the 127-stage method has order 33.
4. The nodes c = A1 lie in [-0.971, 1.457] in all six files (not in [0,1]); the READMEs make no claim otherwise.
5. The 174-stage file states its bush-defect interval with rational endpoints, the others with decimals (cosmetic).
6. The order-34 README cites a 131-stage numerical method in `realization/explicit34/NOTES.md`; that work is
   uncommitted and not in FINDINGS, so at order 34 the 143-stage method is the least committed count.
No statement of the READMEs that this check covers (stage counts, explicitness, coefficient magnitudes, order p,
failure at p+1, bush-defect intervals) was found to be wrong.
