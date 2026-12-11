# Check A of `realization/recipe_enum` (NOTES Sections 1-9, `recipes.py`, `recipes2.py`, `seedprof.py`), line by line

Date: 2026-12-11. Independent checker A. All computation on the workstation (core 38, folder `~/rk_chk_rec_a`, 8 GB cap per
job); the files there are copies of the files in `realization/recipe_enum` (same md5) and of the project programs named below.
Labels: [P] proved, [X] exact, [M] modulo a prime, [N] numerical, [H] hypothesis or heuristic count.

**Verdict: holds with corrections.** The programs implement the rules of NOTES Section 1 and of the cited programs and notes;
the reruns reproduce every stored log line; the claimed numbers (README totals at orders 20-32 in the "both built" column,
least counts 119, 127, 135, 142, 149, 157, 166, 174 at orders 33-40, seed profiles of the orders-18-20 seeds, the tree test
of `k15_s39_1`) follow. The corrections (Section 7) concern wording and one unreliable part of the seed-profile table; none
changes a count. All counts remain [H], as the NOTES say.

## 1. Proved constraints and exclusions: citations and implementation

| constraint (NOTES Sec. 1) | source, as stated there | implemented in `recipes.py` | result |
|---|---|---|---|
| w1 <= (K-2)/2 | E3 (`explicit3/NOTES.md` l. 78, "double zeros, EXPLICIT Section 4"); `explicit/NOTES.md` Sec. 4 [P] (double zeros); restated and used in the proof of E5 Sec. 4 | l. 75 `2*w <= K-2`, filter l. 180 | correct |
| w1 <= K - q/2 | E5 Sec. 4, Proposition [P] (real first part, seed of order q >= K+1) | l. 75 `2*w <= 2*K-q` | correct |
| e <= K+1 | Theorem E (`nonlinear/build/NOTES.md` l. 66: system admissible at e <= n, n = dense order = K+1); also E17 l. 21, E20b l. 56, E32 l. 8 | l. 177 | correct (a hypothesis of the construction, not an impossibility result; the NOTES use it that way) |
| w2 <= I-1 | E6 Sec. 3, Proposition (w = I impossible if the node 1 - d x_I is not a mark and g = K+2-I <= I) | l. 190 `w > I-1` | correct; g <= I is equivalent to w1 <= (K-2)/2, so it always holds here |
| w2 <= (K+1)/2 | E13 Sec. 3, Proposition (e <= K+1, distinct marks and chain nodes) | l. 190 `2*w > K+1` | correct |

- The source labels are "[P, short; not checked by anyone else]" (E6 Sec. 3) and "[P, short]" (E13 Sec. 3); NOTES Sec. 1
  quotes both as [P] without the qualifier. I found no independent check of either in `realization/checks`. I read the E13
  argument: the dimension count (2w - max(0, w-n), n = K+2-w, equal to K+2 when 2w >= K+2) and the Legendre step are
  consistent. Both propositions exclude only the generic case (coinciding nodes, or a chain node equal to a mark, are
  outside them, as E13 says), so the recipes count only the generic construction.
- Given w1 <= (K-2)/2 (so I >= (K+2)/2), w2 <= (K+1)/2 implies w2 <= I-1. The E6 bound is therefore redundant in the
  enumeration (harmless).
- All `BUILT1` entries (added with `bounds_ok=True`, l. 185) satisfy both first-part bounds (checked by hand for K = 7..15).
- Exclusions: prefix 8, 9, 9, 10, 10 after open15 (E8 Sec. 3 [N], "excluded, also for larger e"; l. 124) and prefixes
  7, 8, 8, 8 and 7, 8, 8, 9 after I alpha (E20 = `explicit20to22/NOTES.md` Sec. 2 [P]+[X], "no sequence 7, 8, 8, 8, ... or
  7, 8, 8, 9, ... exists after I alpha"; l. 125) are cited correctly and applied to the first five (four) stages of the
  second part. The state `pre` is reset to `(0,)` after five stages and then grows again; this only splits DP states and
  does not change any maximum (confirmed by the exhaustive tests of Section 3).
- First stage after open15 has order 8 (`starts = (8,)`), as E20 Sec. 4 requires. No triples after reflected seeds
  (`seedrule`), as E8 Sec. 7 / E11 Sec. 2.

**Rules of the cited programs.** `first_sequences` is `count5.sequences` with one added switch (`pencil=False` forbids
parameterless stages); start state, parameter count u_H - 2u_(H-1) + u_(H-2), the pencil rule (u_(H-1) >= 4, u_(H-2) = 0;
E5 Sec. 4), quadratic conditions (a(a+1)/2 at 2v, + ab at 2v+1, rows above 2v+1 forbidden) and the first surplus
s - (w(w+1)/2 - w - l(l+1)/2) are those of `count5.py`. The seed table agrees with `count5.SEED` for q = 10, 12-16; the
other entries are labeled in the code (s13_p9 from `prof.py`, s32/s35/s36 from count14, s11_p8 and s17_p11 assumed).
`second_parts` for open15 is `count13.run` (no skipped level, p >= 0, p = 0 at a new level only for u_(H-2) <= 1 or
u_(H-2) = 2 with 12 <= H < e; triple counted when a new level starts with u_(H-2) = 1; end u_(e-2) = 0, l <= 1, w >= 1;
S = params + 2 + I - (w + w(w+1)/2 - l(l+1)/2), visible = S - triples - 1).
Two differences from the cited programs, neither of which changes any output (Section 3):
- I alpha: `u0` has u_5 = 1, as `explicit20to22/count20.py` (not `explicit17to21/count2.py`, which has u_5 = 0 and adds the
  extra parameter of the first order-7 stage by hand: the two give the same parameter counts), plus one parameter D
  (`par0 = 1`). I alpha is used only for e <= 11 (l. 142); this restriction is not stated in NOTES.
- Reflected seeds: u_j = j for j > q (count5 uses 2j-1-q, which exceeds j for j > q+1; the capped value is the consistent one).

## 2. Rerun of `recipes.py 17 36 2` [H]

`logs/enum_r3_rerun.log` (25.7 s, core 38) is identical to `recipe_enum/logs/enum_r3.log` line by line, except the systemd
line and the timings. Summary column "both parts built" = README (`README.md` l. 21) at every order 20-32: 47, 52, 56, 60,
65, 71, 76, 83, 88, 94, 100, 107, 118 [H]; 40, 44 at orders 18, 19 (records 39, 43 come from the both-ends structure, as
NOTES Sec. 2 says). An independent recomputation of this column (`check_dp.py`, part 3, which uses all recipes and not only
those kept in the log) gives the same totals with these ingredients (K, e, I, first part, second part):
20: 8, 9, 5, Stepanov/Moenius (19), t R0 20, visible -1, joint only; 21: 9, 9, 6, Zhang (23), R0 20; 22: 9, 10, 6, R0 24;
23: 10, 10, 6, k10 (26), R0 24; 24: 10, 11, 6, R0 29; 25: 11, 11, 7, k11_C1 (31), R0 29; 26: 11, 12, 7, Tt 34;
27: 12, 12, 7, k12_A1/B1 (37), Tt 34; 28: 12, 13, 7, TEp 39; 29: 13, 13, 8, k13_A1 (42), TEt 39; 30: 13, 14, 8, TEPt 45;
31: 14, 14, 8, k14_E1 (48), TEPt 45; 32: 15, 14, 9, k15_S1 (58), TEPt 45.
*What this test shows:* `BUILT1`/`BUILT2` are entered by hand from the notes, so the agreement mainly shows that the count
filters admit every construction actually used (no false exclusion) and that no combination of built parts is cheaper than
a record. Note that the `BUILT2` key (opening, e, R0, w2, l2) does not include the chain length I.

Section 3's table: every row I looked up in the full list (`recipes_17_36.json`) is there with the stated numbers (order 32:
113 = s35_p17 54 pencil + TEPt l2 = 1 R0 44, visible 9; 114 = s35_p17 54 + TEPt 45, visible 23; 114 = s32_p16 55 (surplus 15,
33 conditions) + R0 44; 115 = s32_p16 55 + TEPt 45; 115 = s36_p17 55 (23, 0, pencil) + TEPt 45; ...). The log prints only the
first 30 recipes per order, so rows 114-117 of the table are in the json, not in `enum_r3.log` as Sec. 3 implies.

## 3. Independent tests of the dynamic programs (`check_dp.py`, `check_dp2.py`, `check_dp3.py`) [X for the combinatorics]

Exhaustive recursions written from the rules (not from the DP code), compared with the DP results key by key
((n, u_e, u_(e-1)) or (n, u_K, u_(K-1)) -> best value):
- second parts, open15, e = 8-17, up to 3e-6 stages after the opening; I alpha e = 8-11; reflected seeds of orders 12, 14,
  16, e = 8-17: **0 disagreements** (`logs/check_dp.log`, `logs/check_dp2.log`);
- first parts, all 12 seeds of `SEEDS`, K = q-6 .. q-1, up to 14-15 free stages, and for q >= 15, K = 14..q-1 up to 24 free
  stages (this covers X1 = 47 at K = 14, X1 = 54-57 at K = 15 and X1 = 61 at K = 16), with and without pencil stages:
  **0 disagreements**;
- second parts after open15 at e = 16, 17, 18, 19 up to R0 = 62, 68, 76, 84 (the levels of the order-34-40 recipes;
  `logs/check_dp3.log`, 300 s for e = 19): **0 disagreements**; least R0 with a closed front 57, 64, 72, 80.
Variants: I alpha allowed for all e (`logs/var1.log`): summary unchanged (I alpha only adds ties, e.g. 113 at order 32 with
R0 = 52); count5's start formula for reflected seeds (`logs/var2.log`): output identical.

## 4. `recipes2.py` (Section 9.2-9.3) [H]

- Changes against `recipes.py` (diff read line by line): seeds from `seeds.json`; `conds(H, v, prof)`; seeds restricted to
  q <= K + 5 (`QMAXD`); K <= 20, e <= 21; more free stages for K >= 15 (`NEXTRA` = 48). `conds` reproduces count5 at H = 2v
  (a(a+1)/2) and 2v+1 (a(a+1)/2 + ab), counts pairs of profiles with degree sum <= H and triples from H = 3v (products with
  powers of c not counted), and forbids H > (last computed profile degree) + v. This is the rule stated in 9.2; it is an
  assumption, as stated.
- Rerun (`logs/enum2_all_rerun.log`, 141 s; `logs/enum2_upto17_rerun.log` with `SEEDS=seeds_upto17.json`): all recipe lines
  and summaries identical to the stored logs. The "structures" counts of the stored runs differ (stored `enum2_all.log`:
  more first-part structures at K = 16-20; stored `enum2_upto17.log`: run with K <= 17 and e <= 20). The stored runs used
  settings other than the file defaults (probably `NEXTRA`, `KMAX`, `EMAX`), which are not recorded; this has no effect on
  any recipe or summary line.
- **Least counts at orders 33-40: 119, 127, 135, 142, 149, 157, 166, 174 reproduced** (fixed marks, no pencil: 120, 127, 135,
  142, 150, 158, 167, 175; also 183, 192 at 41, 42). The cheapest recipes are those listed in the 9.3 table.
- **Agreement with `recipes.py` through order 34:** the printed recipe lines of orders 18-34 are identical (after removing
  the BEYOND flag); in the full json lists, `recipes2` has 3 additional recipes (order 32 with 117 and order 34 with 129, all
  K = 16 from s35_p17, allowed only by the assumed rule 9.2), none at a minimum. At orders 35 and 36 the least counts are
  the same (135, 142); only the "fixed marks, no pencil" column is one lower (138, 145 against 139, 146). NOTES 9.3 says "at
  35, 36 it is one stage lower", which is true only of that column.
- **The minima do not depend on the assumed rule 9.2:** with `conds` replaced by count5's rule (rows above 2v+1 forbidden;
  `logs/var3.log`) the summary at orders 18-42 is identical to the stored one.
- **The restriction q <= K+5 does not change any minimum:** with `QMAXD=16` (every stored seed of order >= K+1 allowed;
  `logs/var4.log`, 169 s) the summary at orders 18-42 is identical.
- The minima at 33-40 use first parts from s35_p17/s36_p17 (q = 17), s39_p18, s43_p19, s47_p20 with K <= 2v (s43_p19 at
  K = 18 = 2v: one condition per row, 8 in all), so they depend on v and the number a of profiles at h^v of these seeds,
  not on the later profile numbers. The second parts at e = 15-19 extrapolate count13's rules (in particular three special
  nodes at any level 12 <= H < e) beyond the levels where they were tested; their visible surpluses are large (13-78), so
  R0 is set by the level rules (closing u_(e-2), w and l bounds), not by the surplus.

## 5. `seedprof.py` and the seed profiles (Section 9.1) [N]

*Method.* For each k, a pool of random elements of the span of the forest vectors with k-1 vertices (each sample is a sum
over j of a random tree element with j vertices times a random forest element with k-1-j vertices, with random weights),
then T_k = A (pool) with kappa/k, errors u - kappa c^k on the live stages, rank of E_k, and new profiles modulo
sum_{j<k, i<=k-j} c^i E_j. This is `prof.py`'s quantity (h^(v+1) modulo t, ct) continued to higher degrees. Sampling random
elements instead of all trees is sound if each pool spans the forest space. It can miss profiles if a pool is too small;
it can invent them only if noise passes the zero test (stage errors set to 0 below 1e-45 times the stage values at 90
digits; rank tolerance 1e-30), which the clear gaps in the logs (0 up to order v-1, then 1e0-1e24) exclude for these seeds.

*Recomputation with the project's `explicit4/prof.py`* (all trees; only the loop bound changed by the variable `KTOP`; 80
digits; `logs/prof_s39.log`, `prof_s43.log`, `prof_s47.log`):

| seed | live | prof.py: v, profiles at h^v, new at h^(v+1) | NOTES 9.1 / seedprof |
|---|---|---|---|
| s39_p18 (`explicit18two/methods/s39_p18_first.txt`) | 26 | 9, 4, 0 (ranks 4, 8 at orders 9, 10) | 9, 4, 0 — agrees |
| s43_p19 (`explicit19two/methods/s43_p19_first.txt`) | 28 | 9, 1, 3 (ranks 1, 5) | 9, 1, 3 — agrees |
| s47_p20 (`explicit20b/methods/s20_47_a.txt`) | 30 | 10, 5, 0 (ranks 5, 9) | 10, 5, 0 — agrees |

With the four seeds of the validation (s13_p9, s32_p16, s35_p17, s36_p17), seedprof now agrees with the exhaustive program
on seven seeds, including the three that set the least counts at orders 33-40.

**Problem: the forest pools of the largest seeds are truncated.** `Basis.add` accepts a vector only if its residual is
above tol times the *largest norm seen so far* (`ny*nx < s.tol*s.scale`), not times its own norm. When the stage values span
more than about 30 orders of magnitude, independent forest vectors are rejected. The pool sizes in
`recipe_enum/logs/prof_val_and_seeds.log` grow regularly for every seed up to s94_p29, but not for
- erk30_100_a (max|a| 1.5e28): 39, 40, 47, 50 at orders 15-18 (other seeds: 39-42, 46-49, 54-56, 59-60);
- erk31_107_a (max|a| 1.9e38): 40, 46, **9, 11** at orders 15-18;
- erk32_118_a (max|a| 1.4e35): 49, 56, **47** at orders 16-18.
So the entries "6, 1, 1, 0" (s100_p30), "4, 2, 2" (s107_p31) and "7, 3" (s118_p32) of the 9.1 table are unreliable beyond
h^v (probably too small); v itself was found with pools of normal size and is probably right. This does not affect any
count: with q <= K+5 and K <= 20, `recipes2.py` uses only seeds with q <= 25, and none of these three. The NOTES statement that
the lists "end where the run stopped" is consistent with the code: `NT` has 19 entries, so k = 19 (m = 18) raises an
IndexError for the seeds with v >= 15.

## 6. The K = 15 first part from the order-18 seed (`k15_s39_1`, Section 9.4) [N]

- The log `~/rk_recipes/w/logs/k15_s39_1.tree.log` shows: U dimensions after the seed {10: 1, 11: 3, 12: 5, ...} (= 2j-19,
  the start state that `recipes2.py` assumes for q = 18), 15 free stages of orders 11, 12 (2), 13 (3), 14 (4), 15 (5), front
  K = 15 complete, 61 stages, max|a| 3.18e8, marks 1, 0.6263, 0.5895, 0.2797, 0.6908, 0.8511, 0.0880 (distinct), and
  "376464 trees through order 16; dense output defect 5.15e-86, defect at the marks 6.02e-97". 376,464 is the number of
  rooted trees with at most 16 vertices. NOTES 9.4 and the Log quote these numbers correctly.
- *The test* (`parts.test_first`, identical in `explicit4` and on the workstation): for every tree with k <= K+1 = 16
  vertices it checks B_d . X(t) = k/gamma(t) if d = k-1, else 0, for the K+1 dense-output rows B_d of order K (dense order
  K+1), and the stage values at the endpoint and at the six marks against x^k/gamma(t) (stage order >= K+1, i.e. errors
  O(h^(K+2))). These are the two properties of a first part that Theorem E uses (dense order n = K+1; nodes with v >= n+1).
  Tolerance 1e-55 at 110 digits; the defects are 30-40 orders below it.
- **Rerun** with the project's `explicit4/fbuild.py` (same md5 as the workstation copy), my copy of `k15_s39_1.json` and the
  project's seed file (core 38, about 30 min, peak resident memory above 5 GB): **the same output line for line**
  (376,464 trees through order 16, dense-output defect 5.15e-86, defect at the marks 6.02e-97, 61 stages, the same
  valuations; `logs/k15_s39_1.tree_chk.log`). So the first part `k15_s39_1` has dense order 16 and six marks (plus the
  endpoint) with stage errors O(h^17), to 85 digits [N].
- Remarks. (a) The last top stage T_1 has the node of the first mark (0.6263; also in `k15_s39_14`); this is by design of
  `fp6.jl` (l. 34: "T_1 = I_x1 ... so y_1 = x_1") and is not a defect of the first part. (b) The "rank 1 of 1" that NOTES 9.4
  and Sec. 7 quote for the accepted points of `fpt.jl` without quadratic conditions is a placeholder: `fpt.jl` l. 32 sets
  `sv = [1.0]` when there are no quadratic rows, so it says nothing about regularity. The evidence for regularity is the
  quadratic convergence of `fp6hp.jl` (residual 8.9e-117 after 21 iterations, `logs/k15_s39_1.hp.log` there), which reports
  rank 9 for the 29 linear equations in 30 unknowns (singular values 2.6 .. 2e-2, next 6.7e-8): the equations are far from
  independent, so the program's count (29) overstates the number of conditions. The comparison in Sec. 7 ("k15a ... rank 1
  of 1 and converged; ... the varying rank and the stagnation are [the sign]") should not rely on the "rank 1 of 1".

## 7. Corrections to `recipe_enum/NOTES.md`

1. Sec. 1: the E6 Sec. 3 and E13 Sec. 3 bounds are "[P, short]" in their sources (E6: "not checked by anyone else"); say so.
   The E6 bound is implied by the E13 bound and w1 <= (K-2)/2.
2. Sec. 1: state that I alpha is used only for e <= 11 (`recipes.py` l. 142); allowing it for all e changes no minimum.
3. Sec. 3: rows of the table with totals above the 30 printed per order are in `recipes_17_36.json`, not in `enum_r3.log`.
   Word names: `recipes.py` calls the R0 = 51 word at e = 15 "TEPEp" (the last letter is p when u_(e-2) = 2 at the start of
   level e); E32 and the NOTES call it TEPEt. Cosmetic.
4. Sec. 9.1 table: the profile numbers after h^v of s100_p30, s107_p31, s118_p32 are unreliable (truncated pools, Section 5);
   unused by the enumeration.
5. Sec. 9.3: "at 35, 36 it is one stage lower" holds only for the "fixed marks, no pencil" column (138, 145 against 139, 146);
   the least counts 135, 142 agree. Also, the assumed rule 9.2 adds three non-minimal recipes at orders 32 and 34.
6. Sec. 9.3: the stored logs were run with settings other than the defaults in `recipes2.py` (structure counts differ);
   record them. Recipes and summaries are unaffected.
7. Sec. 9.4 and Sec. 7: "rank 1 of 1" is a placeholder when there are no quadratic conditions (Section 6 (b)).

## 8. Files

In this folder: `check_dp.py`, `check_dp2.py`, `check_dp3.py` (exhaustive tests; run in a folder with `recipes.py`),
`logs/` (reruns: `enum_r3_rerun.log`, `enum2_all_rerun.log`, `enum2_upto17_rerun.log`; variants `var1.log` (I alpha for all
e), `var2.log` (count5 start formula), `var3.log` (count5's row rule in `recipes2.py`), `var4.log` (`QMAXD=16`); exhaustive tests `check_dp*.log`; profiles `prof_s39.log`,
`prof_s43.log`, `prof_s47.log` (from `prof_k.py` = `explicit4/prof.py` with `range(1, KTOP)`); tree test
`k15_s39_1.tree_chk.log`). Workstation: `~/rk_chk_rec_a` (r1, r2all, r2up17, var1-4, prof, tree; PIDs in `pids.txt`).
Nothing in `~/rk_recipes` was modified (one file, `w/data/k15_s39_1.json`, was copied out).
