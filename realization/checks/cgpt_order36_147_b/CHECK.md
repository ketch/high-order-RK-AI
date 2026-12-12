# Check B of ChatGPT's 147-stage explicit method of order 36 (2026-12-12)

Checker B: independent numerical verification of the stored tableau. Another checker (A) works separately.

- **Labels:** [X] exact rational arithmetic on the stored decimals, [I] ball arithmetic (Arb), [N] numerical,
  [Q] quoted, [H] heuristic.
- **Details, notation, all numbers and how to reproduce:** `NOTES.md`. Scripts and logs are in this folder.
- **File:** `search/solutions/s147_p36_reduced_1.txt` (untracked at the time of the check).
- **Description:** `cgpt/order36-gap/README.md` (read only).
- **Independence:** no cgpt code was run or imported.

**Claim checked** [Q, README]: "There is a real algebraic explicit Runge-Kutta method of classical order exactly 36
with 147 stages". This is labeled [P, I]; the stored decimals approximate it with error below 4e-100 relative to
max(1, |x|). The previous least exact count was 148 (FINDINGS 221); the lower bound is 92.

## Verdict

| item | result | label |
|---|---|---|
| Stages, explicitness | 147 stages; strictly lower triangular; row 1 empty; every stage used (also after zeroing the entries below 1e-100) | [X] |
| Digits, size | 150 significant digits; max abs a = 4.19e33, max abs b = 7.83e23 (as the README states); c in [-0.971, 1.578] | [X] |
| Order conditions 1..36 on the decimals: all 141,083 trees through order 15 | max abs d = 1.9e-101 | [N, I for the decimals] |
| same, 202 trees per order 16..36 (bush, tall, 200 random) | max abs d = 5.5e-73 | [N, I for the decimals] |
| `forest_random.py`, new seed 27182, 300 digits | orders 1..36 <= 1.2e-117 (its scaling); order 37: 3.3e-10 | [N] |
| Taylor-series tests, 6 new nonlinear systems, 300 and 200 digits | orders 1..36 <= 5.9e-80 (relative); order 37: 8.4e30 .. 1.0e33 | [N] |
| Order 37 on the decimals | fails for all 202 tested trees (min abs d 9.9e-15); bush d = -7.310622715494e-7, tall d = 6.17e30 | [N, I] |
| Bush defect of the decimals vs header interval | -7.31062271549426399159e-7, inside (-7.31062271549426401e-7, -7.31062271549426399e-7) | [X] |
| Order 37 excluded for the exact tableau, given E < 4e-100 | bush enclosure -7.310622715494263e-7 +/- 7.2e-57; tall 6.17e30 +/- 2e-14; 1102 of 1104 tested order-37 trees exclude 0; also with the unlisted entries as balls | [I given Q] |
| same, given the header's E < 1e-65 | bush enclosure -7.31e-7 +/- 1.8e-22 still excludes 0; tall and 13 other trees too | [I given Q] |
| Consistency at orders 1..36 with E as balls | every enclosure contains 0 (3872 trees each for 4.01e-100 and 1e-65) | [I given Q] |
| Bush enclosure (E < 4e-100) vs header interval | radius 7.2e-57, and the decimal value lies 1.6e-25 inside: the enclosure lies inside the header interval | [I given Q] |
| Negative control (a(65,64) changed by 1e-60) | detected by every test: own 3.9e-43 at order <= 10; forest 1.7e-60; series 1.3e-14 | [N] |
| Positive controls | RK4: orders 1-4 hold, order 5 fails; 148-stage order-36 method (FINDINGS 221): through order 15 max 2.0e-90 (as in the earlier check), through 36 max 3.6e-55, order 37 fails, bush 1.709060522243e-5 as before | [N] |

**Verdict: the stored decimals have order exactly 36 [N].** All tested conditions through order 36 hold to the
accuracy the decimals allow, and order 37 fails. Given the quoted coefficient error bound, any tableau within that
bound of the decimals fails order 37 [I given Q]; this holds with either stated bound, 4e-100 or 1e-65.

The existence of the exact real algebraic tableau within the bound, and therefore the claim of order 36 for it, is
not checked here. It rests on ChatGPT's existence argument: the pencil roots, the Krawczyk boxes, the rank
certificates and the Theorem E join. That is check A's part. A numerical check of decimals cannot show that an exact
solution exists nearby. If check A confirms existence, 147 becomes the least exact count at order 36 (before: 148,
FINDINGS 221).

## Corrections and remarks (numbered)

1. **Two different error bounds are stated.**
   - The file header says "Certified scaled decimal error < 1e-65".
   - The README ("below 4e-100") and `replay.log` ("Coefficient error bound 3.6987717291301096e-100") give 4e-100.
   - The header interval for the bush (width 2e-24) cannot be derived from 1e-65: that bound only gives radius 1.8e-22
     for the bush. It can be derived from 4e-100, which gives radius 7.2e-57.
   - The header line should state the bound the README states. This changes no conclusion: order 37 is excluded under
     either bound.
2. **237 a entries and 47 b entries are nonzero but tiny**, at most 7.6e-165. Many read -8.947368...e-181, i.e. about
   -(170/19) 1e-180. They are probably exact zeros printed from enclosures [H]; no stage becomes unused when they are
   set to zero. The same remark was made for the earlier reduced files
   (`realization/checks/cgpt_reduced33_38_b/CHECK.md`, item 5).
3. The nodes c = A1 lie in [-0.971, 1.578], not in [0, 1]; c_147 = 1. The README makes no claim otherwise.
4. The decimals are more accurate than those of the 148-stage file:
   - 1.9e-101 against 2.0e-90 through order 15;
   - 5.5e-73 against 4.5e-54 through order 36 [Q for the 148-stage numbers, from the earlier check].

No statement of `cgpt/order36-gap/README.md` that this check covers was found to be wrong. That covers stage count,
explicitness, largest coefficients, the bush interval, the decimal bush inside it, and failure at order 37. The
exception is the inconsistency between the header and README bounds (item 1).
