# Check B of `realization/constants_diag/NOTES.md`: independent recomputation

Date: 2026-12-12. Independent checker B (one AI agent). Not peer reviewed. I did not read or import the author's `count_big.py`,
`count_big.cpp`, `bounds_big.py`, `test_*.py` or `control.py` (only the scenario definitions in lines 19-31 of `bounds_big.py` and the
cap rule in lines 67-68 of `count_big.py`, to know which caps each scenario name means). I did not coordinate with check A.

Labels: [P] proved; [X] exact integer computation; [M] exact computation modulo P = 2147483579; [N] numerical (floating-point fits);
[H] hypothesis; [Q] quoted (place given).

**Notation** (as in the author's NOTES): d_k = dim F_k; g_k = d_(k+1) - d_k; N(g,h) = largest k allowed by the event model of
`../../growth13/` Section 2 when (g_k, g_(k+1)) = (g, h); kappa = b - 1; x = number of new stages still to come at a state; "exhausted"
= no alpha and no beta left; S_lb(p) = the stage lower bound computed from a table of N; "Thm 1" = Theorem 1 of
`../../superlinear/PROOF.md` (k + 1 <= (g+h)^2 + 3(g+h) + 1). Scenario names as in the author's Section 1.2: stored (0), thm11 (a), H1 (b),
capk (c), cap0, capkF, cap0F, none, stored12, thm1only, blkhalf. In Diagnostic 2: N_dir, N_pre, N_best, N_pipe, N1 as in the author's 2.1.

## Verdicts

1. **The count (Diagnostic 1 tables): confirmed [X].** My own implementation of the event model agrees with `growth13/count13.py`
   and with every table N(g,h) the author stored in `res1/` (all 3003 pairs g, h >= 2, g + h <= 80, in all 9 scenarios, blkhalf included).
2. **The stage bounds: confirmed [X].** `figures/lower_bounds.txt` at orders 20..100, the Thm 1 row of `superlinear/PROOF.md`
   (139, 199, 267, 699, 2669, 7487), and every entry of the author's table in 1.3 at p = 100, 200, 300, 500, 1000, 2000, 5000 in all
   11 scenarios are reproduced exactly; in particular 3182 and 8527 (scenario (0)) and 3198 and 8585 (Theorem 11 for every kappa) at
   p = 500 and 1000. Conditional, as the author says, on the rules of `growth13/NOTES.md` Section 2 holding for every pair (g,h).
   New here: at every order 20 <= p <= 5000 the table g + h <= 80 gives exactly the bound that any larger table would give (Section 2).
3. **The formula N(g,h) = 2g^2 + 2gh + (linear): confirmed [X]** on every pair 10 <= g, h, g + h <= 80 (not only a sample), in all scenarios,
   with exactly the linear parts listed in the author's 1.4; blkhalf gives g^2 + gh + h - 1 exactly.
4. **The leading constant: confirmed [N].** My fits S_lb(p) = a p^(3/2) + b p + c give a between 0.2350 and 0.2374 in every scenario on
   [500,2000], [1000,2000], [1000,5000], [2000,5000] (1/(3 sqrt 2) = 0.23570), and the author's fitted a and b at the stated ranges
   are reproduced to the printed digits. The argument of 1.4 for "a = 1/(3 sqrt 2) in every scenario" is correct as a sketch [P, sketch].
5. **Diagnostic 2 systems: confirmed [M].** All 16 systems in `res2/` and all 42 systems in `game_search2/res/w*.json` pass my own
   verifier (A strictly lower triangular, A eta = C eta, dim E_k = number of stages, admissible at k, and the stored d-sequence equal to the
   recomputed one). The table of 2.2 (N_dir, N_pre, N_best, N_pipe, N_pipe - N_best, k = 8..40) is reproduced entry by entry from the
   recomputed d-sequences. N_pipe agrees with `layers_opt.opt(k, 5)` at the 8 values of k tested and with my own N1 formula for k = 4..45.
6. **Corrections:** six, none of which changes a conclusion (Section 6).

## 1. Own implementation of the count

- `ref_count.py` [X]: written from the rule list of `growth13/NOTES.md` Section 2 and `superlinear/step_two/NOTES.md` Sections 3-4 (rules
  (a), (b), (c), L1-L4, and the flags last, m2 (with Lemma 6'), m3, l45, fxi, abr), full unreduced state, memoized recursion; terminal caps
  as a function cap(kappa, no beta left) applied at states with no alpha left (scenario dictionary `SCEN`). I read `count13.py` only to
  settle the exact form of each rule (which state a constraint is applied to); the code is my own.
  **Control:** equal to `count13.make` at every pair g, h >= 1 with g + h <= 12 in seven settings (no flags; ALL; last only;
  last+m2+l45+fxi; last+m2+m3+l45; ALL with the caps {2: 6, 3: 12} of FINDINGS 205; ALL with caps at states where betas remain)
  (`logs/ref_count_vs_count13.log`). With the caps of FINDINGS 205: N(3,2), N(3,3), N(4,2) = 20, 27, 34 [Q: FINDINGS 205] reproduced.
- `own_count.cpp` [X]: the same model in C++ with exact state reductions of my own: when X = 1 the alpha/row counters are dropped, betas used
  is capped at 1 and run0 at 2; when X = 0, kappa = alphas used, run0 is never tested (a non-alpha event needs kappa >= 1), betas used is
  capped at 4 and rows - alphas used at 10 (the tests are == 1, > 2, > 4, > 5, > 9). Memo in a hash map shared by all (g,h).
  **Control:** equal to `ref_count.py` at all g + h <= 14 in all 8 cap scenarios (`logs/cmp_cpp_ref_S14.log`; a run at g + h <= 16 was not
  collected, see Section 7). Cost at g + h <= 80: 36.7 million states, 21 s, 2.0 GB per scenario
  (`logs/T_*_80.log`).
- **Comparison with the author's tables** (`cmp_author_tables.py`, `logs/cmp_author_tables.log`, `logs/blkhalf_table.log`): my tables
  `tables/T_SCEN_80.txt` equal the arrays T stored in `constants_diag/res1/SCEN_S80_K2500.json` at all 3003 pairs (g, h >= 2,
  g + h <= 80) in all 9 scenarios [X]. So the author's state reduction in `count_big` is confirmed by an independent program.

## 2. Stage bounds

`own_bounds.py` re-implements the combination of `growth13/bounds13.py` (read from that file and `growth10/count10.py`): increments >= 2;
a pair (g,h) at k needs k <= N(g,h) and Thm 1; not (2,2) for k >= 8, not (2,3) for k >= 13; floors d_9 >= 14, d_10 >= 17; d_5 = 5 (and 7 for
the odd-order row term); S_lb(2q) = q+1 + D5(q) + D5(q-1), S_lb(2q+1) = q+1 + D5(q) + min(1 + D5(q), D7(q)). Since the pairs used have
k <= q - 2, min(k, p-k) = k and one pass gives all orders. The minimization is exact (all values of d kept up to degree 10, then the least d
per last increment); GMAX = 220.

Results [X] (`logs/run_bounds.log`, `logs/fits_own.log`, `logs/misc_claims.log`; S_lb for stored12, (0), (a) at all p = 20..5000 in
`results/S_lb_scenarios.txt`):

| check | result |
|---|---|
| `figures/lower_bounds.txt`, orders 20..100 (stored caps, table g + h <= 12, as in `bounds13.py`) | equal at all 81 orders |
| Thm 1 alone (no table, no floors), p = 60, 80, 100, 200, 500, 1000 | 139, 199, 267, 699, 2669, 7487 (as in `superlinear/PROOF.md`) |
| (0) stored, table g + h <= 80, p = 500, 1000, 2000, 5000 | 3182, 8527, 23199, 88524 |
| (a) thm11, p = 500, 1000, 2000, 5000 | 3198, 8585, 23336, 88965 |
| all other scenarios of the author's 1.3 table at p = 100, 200, 300, 500, 1000, 2000, 5000 | every entry equal |
| stored vs stored12 | equal up to p = 265, larger at 4735 of the orders 266..5000, gains 4, 180, 707 at 300, 500, 1000 (as stated) |
| stored12 - thm1only | 333 at p = 1000, 2000, 5000 (the "Thm 1 plus a constant" remark) |
| H1 at p = 100 | 357 (as stated); capk 362 |
| least path to d_2500 | thm1only and stored12 alternate (29,2), (2,29) at k = 1000 and (46,2), (2,46) at 2400; stored has (16,16) and (25,25); capkF (17,17), (26,26) |

**Range of the table (new, strengthens the author's 1.1 item 2) [X + P].** The author checked that the least path to d_2500 uses no pair
with g + h > 80. I computed the bounds a second time with every pair outside the table *forbidden* (`own_bounds.py ... - strict`). Allowing
outside pairs (only Thm 1) gives a lower bound for the value with any larger table, forbidding them gives an upper bound, and the two are
equal at every order 20 <= p <= 5000 in all 9 scenarios (`logs/strict_cmp.log`). GMAX does not matter [P]: for k <= 6000 an increment
G >= 80 can be replaced by 79, since every pair containing it then has sum >= 81 and is outside the table, and Thm 1 holds for sums >= 81;
the floors and the special pairs are not affected. So the S = 80 values are exactly the bounds of the infinite table at these orders.
With the table cut at g + h <= 40 or 60 the bound changes from p = 2118 or 4326 on (`fit_own.py --cmp`), which is why the large table is
needed.

## 3. The shape of N(g,h)

`cmp_author_tables.py` fits N = A g^2 + B gh + C h^2 + D g + E h + F with integer coefficients and checks every pair [X]:

| scenario | on all 10 <= g, h, g + h <= 40 (231 pairs) and g + h <= 80 (1891 pairs), no exception |
|---|---|
| none | 2g^2 + 2gh - 2g + h - 5 |
| stored (0) | 2g^2 + 2gh - 2g + h - 7 |
| thm11 (a) | 2g^2 + 2gh - 3g + h - 3 |
| H1 (b) | 2g^2 + 2gh - 4g + h - 3 |
| capk, cap0 | 2g^2 + 2gh - 4g + h - 4 |
| capkF / cap0F | 2g^2 + 2gh - 8g - h + 4 / + 3 |
| blkhalf (not proved) | g^2 + gh + h - 1 |

All as in the author's 1.4 table. Also N(2,h) = 5h - 2 for (0), thm11 and none, h = 2..78 [X].

## 4. The leading constant

Fits S_lb(p) = a p^(3/2) + b p + c over all orders in the range (`fit_own.py`, `logs/fits_own.log`) [N on X data]:

| scenario | a [500,2000] | a [1000,2000] | a [1000,5000] | b [1000,5000] | a with p^(1/2) term [1000,5000] |
|---|---|---|---|---|---|
| thm1only | 0.2356 | 0.2354 | 0.2357 | 0.004 | 0.2357 |
| stored12 | 0.2356 | 0.2354 | 0.2357 | 0.004 | 0.2357 |
| none | 0.2354 | 0.2366 | 0.2355 | 1.033 | 0.2355 |
| stored (0) | 0.2350 | 0.2363 | 0.2353 | 1.060 | 0.2355 |
| thm11 (a) | 0.2357 | 0.2365 | 0.2357 | 1.132 | 0.2352 |
| H1 (b) | 0.2356 | 0.2359 | 0.2356 | 1.261 | 0.2351 |
| capk = cap0 | 0.2354 | 0.2357 | 0.2355 | 1.275 | 0.2351 |
| capkF | 0.2363 | 0.2374 | 0.2359 | 1.976 | 0.2356 |
| cap0F | 0.2360 | 0.2372 | 0.2358 | 1.990 | 0.2356 |
| blkhalf (not proved) | 0.3338 | 0.3341 | 0.3336 | 0.592 | 0.3333 |

On the requested range [1000, 2000], a = 0.2354 to 0.2374 (within 0.0017 of 1/(3 sqrt 2) = 0.23570). Four-parameter fits (with a p^(1/2)
term) on [1000, 2000] alone are unstable (a from 0.212 to 0.248), so the short range alone should not be used with four parameters; the
author does not. The fits of d_K = al K^(3/2) + ... on [500, 2500] give al/sqrt 2 = 0.2353 (0), 0.2356 (a), 0.3335 (blkhalf), as stated.

**The argument of 1.4 [P, sketch], checked.** Upper side: if N(g,g), N(g,g+1) >= (A+B) g^2 - O(g) for all g, constant (or slowly rising)
increments g_k = sqrt(k/(A+B)) + O(1) satisfy the count and Thm 1, so D(K) <= (2/3) K^(3/2)/sqrt(A+B) + O(K) and
S_lb(p) <= 2 D(p/2) + O(p) = p^(3/2) (1/(3 sqrt 2)) (2/sqrt(A+B)) + O(p). Lower side: every scenario contains Thm 1 and growth >= 2,
so S_lb >= the Thm 1 bound = p^(3/2)/(3 sqrt 2) - O(p) (Corollary 2 of `superlinear/PROOF.md` [Q]). With A + B = 4 both sides agree. The
step that is only a sketch is N(g,g) >= 4g^2 - cg for all g; it is verified exactly for g <= 40 (Section 3), and beyond by the author's
inspection of the rules. The prediction 0.2357 * 2/sqrt(A+B) for A + B = 2 (blkhalf) is 0.3333, matching the fits.

## 5. Diagnostic 2

- `verify_sys.py` [M]: my own verifier, written from the definition in `growth_measure/NOTES.md` Section 1 (not from `env.verify`): the
  stacked space of pairs (w(A,C) eta, w(J,t) 1), |w| <= j, built degree by degree modulo P in echelon form with the column coordinates
  first; admissibility fails exactly when a basis vector has its pivot among the polynomial coordinates (column 0, polynomial != 0).
  **Controls:** collocation with 7 distinct nodes (exact rational A reduced modulo P) is admissible at k = 6 with dim E = 7, d = 0, and
  not admissible at k = 7 (first failure at degree 7), as it must be; changing one node of `wm22`, `wm30`, `wm40` makes A eta = C eta and
  admissibility fail (at degrees 15, 20, 27) (`logs/verify_control.log`).
- **All 16 systems of `res2/`** (k = 22..40 and the three sensitivity runs) pass: A strictly lower triangular, A eta = C eta, dim E_k = n,
  admissible at every j <= k, recomputed d-sequence = stored one; n = 100, 106, 123, 129, 135, 146, 162, 170, 185, 196, 212, 234, 255 at
  k = 22, 23, 25, 26, 27, 28, 30, 31, 33, 34, 36, 38, 40, and 128, 130, 162 for wv26_B60, wv26_M8, wv30_M8 (`logs/verify_res2.log`). All
  42 systems `game_search2/res/w*.json` pass too (`logs/verify_gs2.log`).
- **Table 2.2** (`table2_own.py`, `logs/table2_own.log`): from the recomputed d-sequences of the verified systems only, N_dir, N_pre,
  N_best, N_pipe and N_pipe - N_best equal the author's table at every k = 8..40.
- **Pipeline counts** (`pipe_check.py`): my own N1(k) = 1 + r_1 + ... + r_k + T(r_k - 1) from Theorem 1 of `quadratic/construct/NOTES.md`
  equals the N1 column of `pipe_counts.json` at every k = 4..45 [X] (`logs/pipe_n1.log`). `layers_opt.opt(k, 5)` (the stored setting)
  gives N_pipe = 113, 137, 161, 187, 223, 251, 291, 321 at k = 22, 25, 28, 31, 35, 38, 42, 45, equal to `pipe_counts.json`. The complete
  shortest-path search of `layers_opt` (no tail restriction) gives the same counts at every k whose output I saw, k = 19..23 and 25..35 (the line for k = 24 was not displayed)
  (`logs/pipe_check.log`, `logs/pipe_check_full2.log`; see Section 7). These are counts under generic independence of the functionals, as
  the author says.
- **Fits of 2.2** (`fits2_own.py`, `logs/fits2_own.log`) [N]: reproduced for N_best on all six ranges (1.20, 1.25, 1.42, 1.70, 1.06, 1.18)
  and for N_pipe; for N_dir reproduced on the four ranges ending at 40 but not on [10,36] and [22,36] (correction 1).
- Not checked: the per-order counts c_j and their fits (`moves.py`), the structure statements of 2.3 item 3, the timing statements.

## 6. Corrections

1. **2.2, fits table, column N_dir, rows [10,36] and [22,36]:** the stated a = 1.00 and 0.83 are not reproduced from the stored runs
   (1.02 and 0.93 here, with N_dir(26) = 128). The [22,36] value moves between 0.75 and 1.61 if N_dir(26) = 129 is used or one of the runs
   at k = 33, 34, 36 is left out, so the stated values probably come from an earlier set of runs. Suggest: replace by 1.02 and 0.93, or
   say which runs were used. This supports, and does not change, the conclusion that these fits are not evidence.
2. **2.1 and 2.2, "N_pipe(k) = best layer sequence":** `opt(k, 5)` optimizes only the last 5 orders after a plain pipeline, which in
   general is only an upper bound for the best layer sequence (docstring of `layers_opt.py`; `quadratic/construct/NOTES.md` Section 3
   states that the complete search agrees for k <= 16). Suggest: "best layer sequence with the last 5 orders optimized (the complete
   search gives the same count for k <= 16 [Q] and, check B, k = 19..23, 25..35)". No number changes.
3. **1.1 item 2, "I checked that the optimal path to d_2500 uses no such pair":** correct but weaker than what holds: with pairs outside
   g + h <= 80 forbidden the bounds are identical at every order 20..5000 in every scenario, and GMAX >= 79 is enough [P] (Section 2). Suggest
   adding this; it removes the need to check paths.
4. **1.4, "N(2,h) = 5h - 2 for (0), and 5 or 6 for cap0F/capkF":** N(2,h) = 6 for capkF (h = 2..78) and 5 for cap0F (h = 3..78), but
   N(2,2) = 4 for cap0F. Minor.
5. **2.2:** the fits table has its header separator row twice. Cosmetic.
6. **Summary, "Fits ... over p in [500, 5000] give a = 0.2350 to 0.2363 in all scenarios":** correct for the three ranges of the 1.3 table,
   and the extra p^(1/2) column gives 0.2351 to 0.2357; on [1000, 2000] alone the range is 0.2354 to 0.2374. Suggest stating the ranges
   used. No conclusion changes.

## 7. Files, reproduction, and state of the runs

Laptop (quick): `python3 -B ref_count.py` (70 s; most of it `count13`), `python3 -B verify_sys.py --control` and
`python3 -B verify_sys.py ../../constants_diag/res2/*.json` (2 s), `python3 -B table2_own.py`, `fits2_own.py`, `pipe_check.py n1`,
`cmp_author_tables.py`, `fit_own.py results/B_*.json`, `misc_claims.py` (seconds each).
Workstation (one core each, 16 GB caps; folder `~/rk_cdiag_b`): `g++ -O2 -std=c++17 -o own_count own_count.cpp`;
`./run_tables.sh CORE 80 SCEN...` (21 s, 2.0 GB per scenario); `./run_bounds.sh CORE 2500 220` (about 1 min per scenario);
`./run_strict.sh CORE SCEN...` (2 s per scenario); `python3 -B cmp_cpp_ref.py ./own_count 14`; `python3 -B pipe_check.py tail|full K...`.
`results/B_*.json` (2 MB) are regenerated by `run_bounds.sh` and `run_strict.sh` in a few minutes; `results/S_lb_scenarios.txt` keeps the
bounds for p = 20..5000.

A comparison of `own_count` with `ref_count.py` at g + h <= 18 was stopped by me after about 13 min at 8.5 GB (too slow in Python) and
replaced by g + h <= 16, split over three cores (logs `~/rk_cdiag_b/logs/cmp_cpp_ref_S16_c16.log`, `_c17`, `_c18` on the workstation). At the
end of this check the workstation stopped accepting ssh connections (port 22 timed out while the host answered ping), so the results of
that comparison and of the complete pipeline search for k = 36..40 (`~/rk_cdiag_b/logs/pipe_check_full2.log`; k = 29..35 done, all equal
to `pipe_counts.json`) were not collected. Neither is needed for a verdict: the reductions of `own_count` are confirmed at g + h <= 14
against `ref_count.py` and at g + h <= 80 by the agreement with the author's independently written tables.
