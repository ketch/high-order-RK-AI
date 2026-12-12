# Enumeration of construction recipes for explicit methods of orders 17-40 (idea 6 of `../strategy_review/NEW_APPROACHES.md`)

Date: 2026-12-11. One agent, reporting to the realization supervisor.
**Checked 2026-12-11** by two independent checkers: `../checks/recipe_enum_a/CHECK.md` (Sections 1-9, programs; verdict
"holds with corrections") and `../checks/recipe_enum_b/CHECK.md` (numerical claims of Sections 7 and 9; verdict "holds with
corrections"). Their corrections are applied below and marked "[corrected after checks]"; none changes a count.
**Current status (2026-12-12):** the recipes are FINDINGS 181. The order-32 search with 115 stages of Section 7 (`Z32s`)
found 231 zeros; two of them give 115-stage methods of order 32, checked twice (`../diag32/NOTES.md`, FINDINGS 193). The
best known methods at the orders of this note are in `../../README.md` and `../../stage_bounds.md`.
Labels: [P] proved (quoted from the notes named); [X] exact; [M] modulo a prime; [N] numerical; [Q] quoted; [H] heuristic count.
**All counts here are heuristic [H]: a nonnegative surplus does not guarantee that the equations have a real, admissible zero.**

## 0. Sources read

`../moderate/explicit*/NOTES.md` (E3 to E32 below, as the notes call each other), the count programs
`explicit5/count5.py`, `explicit6/count6.py`, `explicit8/count13.py`, `explicit8/count5t.py`, `explicit11/countseed.py`,
`explicit14/count14.py`, `explicit17to21/count2.py`, `explicit20to22/countn.py`, FINDINGS 115-170, README table.

## 1. The model enumerated (two-part constructions, orders 18-36) [H, with the proved constraints marked P]

Notation of `../moderate/explicit5/NOTES.md` Section 1 and `explicit6/NOTES.md`: order p = K + e + 3; K: front of the first
part (dense order K+1); e: front of the second part (reversed time); total = X1(K) + K + R0(e), where X1 = stages of the
first part before its w1 marks, I = K - w1 = chain stages, R0 = stages of the second part before the chain. u_j = dim U(j);
a stage of order H has u_H - 2u_(H-1) + u_(H-2) parameters. w2 = u_e, l2 = u_(e-1) before the chain.

- **First parts** (`first_parts` in `recipes.py`): `count5.py` rules, all seeds of orders 8-17 (table SEEDS: stages M,
  valuation v of the stage errors, a profiles at h^v, b new ones at h^(v+1)); seed q >= K+1; rows of order 2v, 2v+1 carry
  a(a+1)/2 and a(a+1)/2 + ab quadratic conditions, rows of higher order are forbidden; surplus = parameters - quadratic
  conditions - (w1(w1+1)/2 - w1 - l1(l1+1)/2) >= 0 [H]. Proved: w1 <= (K-2)/2 (E3) and w1 <= K - q/2 (E5 Sec. 4) [P].
  Stages without parameters ("pencil" stages, allowed by count5 when u_(H-1) >= 4 and u_(H-2) = 0, E5 Sec. 4) are
  enumerated separately and flagged PENCIL: `fpt.jl`/`fp6.jl` do not support them (E32 Sec. 3).
- **Second parts** (`second_parts`): openings `open15` (the 15-stage openings of `explicit20to22`, u_7,8,9 = 2,5,8, first
  free stage of order 8; `count13.py` rules: no skipped level, p >= 0, p = 0 at a new level only for a triple (u_(H-2) <= 1)
  or for three special nodes (u_(H-2) = 2 and 12 <= H < e)), `Ialpha` (11 stages, one parameter D; same rules; used only
  for e <= 11, `recipes.py` l. 142; allowing it for all e changes no minimum, check A `var1.log` [corrected after checks]),
  reflected seeds of orders 12, 14, 16 (`count5.py` rules, no triples, E11 Sec. 2). End: u_(e-2) = 0, l2 <= 1, w2 >= 1.
  Surplus S = parameters + 2 (d, a) + I - (w2 + w2(w2+1)/2 - l2(l2+1)/2); visible = S - triples - 1 (`count13.py`).
  Constraints: e <= K+1 (Theorem E; a hypothesis of the construction), w2 <= I-1 (E6 Sec. 3, labeled there "[P, short;
  not checked by anyone else]"), w2 <= (K+1)/2 (E13 Sec. 3, labeled there "[P, short]"). Both propositions exclude only
  the generic case (distinct marks and chain nodes). Given w1 <= (K-2)/2 (so I >= (K+2)/2), the bound w2 <= (K+1)/2
  implies w2 <= I-1, so the E6 bound is redundant in the enumeration [corrected after checks].
  Exclusions applied: prefix 8,9,9,10,10 after open15 (E8 Sec. 3 [N]); prefixes 7,8,8,8 and 7,8,8,9 after I alpha
  (E20 Sec. 2 [X]).
- **Filter.** "fixed marks": first surplus >= 0 and visible second surplus >= 0. "joint": visible + min(first surplus, w1)
  >= 0 (the marks move inside the family of first parts; the second part depends on the first only through the marks).
  Order 20 with 47 is of this kind (E20b: the K = 8 first part from a 13-stage seed has a two-parameter family of marks).
- **Range.** A first part needs a seed of order q >= K+1, and the stored seeds reach q = 17, so K <= 16 and p <= 16+17+3
  = 36. Higher orders need a seed of order >= 18 or another structure.

## 2. Test: the enumeration reproduces the README totals [H]

Run `logs/enum_r3.log` (`python3 recipes.py 17 36 2`, workstation, 19 s). Columns: least total over all
counted recipes; with fixed marks; with fixed marks and no pencil stages; with a first part that was built; with both
parts built (a first part with the same K, X1, w1 and a second part with the same opening, e, R0, w2, l2 as a stored method).

| order | README | least (all) | fixed marks | no pencil | built first part | both built |
|---|---|---|---|---|---|---|
| 18 | 39 | 40 | 40 | 40 | 40 | 40 |
| 19 | 43 | 44 | 44 | 44 | 44 | 44 |
| 20 | 47 | 47 (joint) | 48 | 48 | 48 | 47 (joint) |
| 21 | 52 | 52 | 52 | 52 | 52 | 52 |
| 22 | 56 | 56 | 56 | 56 | 56 | 56 |
| 23 | 60 | 60 | 60 | 60 | 60 | 60 |
| 24 | 65 | 65 | 65 | 65 | 65 | 65 |
| 25 | 71 | 70 (joint) | 71 | 71 | 71 | 71 |
| 26 | 76 | 76 | 76 | 76 | 76 | 76 |
| 27 | 83 | 83 | 83 | 83 | 83 | 83 |
| 28 | 88 | 88 | 88 | 88 | 88 | 88 |
| 29 | 94 | 93 | 93 | 93 | 93 | 94 |
| 30 | 100 | 99 | 99 | 99 | 100 | 100 |
| 31 | 107 | 106 | 106 | 106 | 107 | 107 |
| 32 | 118 | 112 | 112 | 112 | 113 | 118 |
| 33 | none | 119 | 119 | 120 | 123 | none |
| 34 | none | 127 | 127 | 128 | 131 | none |
| 35 | none | 135 | 135 | 139 | none | none |
| 36 | none | 142 | 142 | 146 | none | none |

**The last column equals the README at every order from 20 to 32.** The recipe found for each record is the one the notes
describe (K, e, X1, R0 as in E17, E20, E20b, E9, E7, E8, E12, E13, E32; order 20 only with free marks, as in E20b).
Differences, all explained:
- Orders 18, 19: the two-part count gives 40 and 44 (the methods of E17, F 97, F 99); the records 39 and 43 come from the
  both-ends structure (Section 5), which this enumeration does not count. Order 17 is below the range of the two-part
  model (p >= 18 with K >= 7, e >= 8).
- Order 25, 70 stages "joint": the second part `t` with l2 = 1 has visible surplus -3 with fixed marks (E8 Sec. 5) and
  becomes nonnegative only if the marks move in the family of first parts. Freeing the marks failed in E6 (`sp8.jl`,
  1,000 starts for each of two cases) [N].
- Orders 29-32: the counts below the records are exactly the ones the notes list as open (E13 Sec. 4, E32 Sec. 1) and that
  were searched without success: TEq (l2 = 1) at e = 13, X1(14) = 47, TEPEt/TEPTt at e = 15 (Section 4).
- The free-marks gain is capped at min(first surplus, w1); without the cap the count gave 39 at order 18 and 51 at order 21,
  which E20b Sec. 5 had already found negative (`countb.py`: -4 and an excluded opening).

## 3. Recipes below the records [H]

Full lists: `logs/enum_r3.log` (sorted by total, then fixed marks before joint, no pencil before pencil, built before
hypothetical, larger visible surplus first) and `recipes_17_36.json` on the workstation. The log prints only the first 30
recipes per order, so the order-32 rows with totals 114-117 below are in the json, not in the log [corrected after checks].
Word names: `recipes.py` prints the R0 = 51 word at e = 15 as "TEPEp" (last letter p because u_(e-2) = 2 at the start of
level e); E32 and these notes call it TEPEt [corrected after checks]. "Built" means that an ingredient
with these numbers exists in the project; "hyp" that it was never constructed. Surplus values are counts [H].

**Orders 20-28: none with fixed marks.** The counted minimum equals the record (order 25: only the joint-only 70).

| order (record) | total | K, e, I | first part (seed, X1, w1, surplus, quad. cond.) | second part (word, R0, w2, l2, visible surplus) | ingredients |
|---|---|---|---|---|---|
| 29 (94) | 93 | 13, 13, 8 | s31_p16, 42, 5, 10, 0: built `k13_A1` | open15 "TEq" (l2 = 1), 38, 7, 1, 2 | first built; second searched, no zero (q29) |
| 30 (100) | 99 | 14, 13, 8 | s31_p16, 47, 6, 5, 15 | TEq, 38, 7, 1, 2 | both hypothetical; both searched without success |
| 31 (107) | 106 | 14, 14, 8 | s31_p16 or s28_p15, 47, 6, 5, 15/18 | TEPt, 45, 7, 0, 22 | second word built; X1(14) = 47 never found |
| 32 (118) | 112 | 14, 15, 8 | 47 as above | "TEPEt" (orders 13(5), 14(6), 15(8)), 51, 7, 0, 26 | both hypothetical; both searched |
| 32 | 113 | 14, 15, 8 | built `k14_E1` (48) | TEPEt, 51 | first built; second searched (V32e1..4), no zero |
| 32 | 113 | 15, 14, 9 | s35_p17, 54, 6, 7, 16, PENCIL | TEPt with l2 = 1, 44, 8, 1, 9 | both hypothetical |
| 32 | 114 | 15, 14, 9 | s35_p17, 54, PENCIL | **TEPt, 45, 7, 0, 23 (built word)** | first hypothetical (pencil) |
| 32 | 114 | 15, 14, 9 | s32_p16, 55, 6, 15, 33, no pencil; or s36_p17, 55, 23, 0, PENCIL | TEPt with l2 = 1, 44 | hypothetical |
| 32 | **115** | 15, 14, 9 | **s32_p16, 55, 6, 15, 33, no pencil** (orders 10, 11(2), 12(3), 13(4), 14(5), 15(2), T_5..T_1) | **TEPt, 45 (built word)** | first part hypothetical, programs exist |
| 32 | 115 | 15, 14, 9 | s36_p17, 55, 6, 23, 0, PENCIL (orders 10, 11(2), 12(2), 13(3), 14(4), 15, T_5..T_1) | TEPt, 45 | first part needs a pencil stage at level 13 (u_12 = 4, u_11 = 0) |
| 32 | **116** | 15, 14, 9 | **s32_p16, 56, 6, 32 (program: 24), 34, no pencil** | TEPt, 45 | first part hypothetical, programs exist |
| 32 | **117** | 15, 14, 9 | **s35_p17, 57, 6, 45, 17, no pencil** (orders 10, 11(2), 12(3), 13(4), 14(5), 15, T_5..T_1) | TEPt, 45 | first part hypothetical, programs exist |
| 32 | 117 | 15, 14, 9 | built `k15_S1` (58) | TEPt with l2 = 1, 44, 8, 1, 9 | first built; second needs the l2 = 1 equations at e = 14 (new code) |
| 33 (none) | 119-121 | 15, 15, 9 | s35_p17 54 (pencil), s32_p16 55, s36_p17 55 (pencil) | TEPEt (51) or l2 = 1 (50) | hypothetical |
| 33 | 123 / 124 | 15, 15, 9 | built `k15_S1` | l2 = 1 (50) / TEPEt (51) | first built; TEPEt searched (X33e1), no zero |
| 34 (none) | 127-131 | 15, 16, 9 or 16, 15, 9 | as for 33; K = 16: s36_p17 61 (pencil) | TEPEPt (58), l2 = 1 (50) | hypothetical |
| 35, 36 (none) | 135, 142 | 16, 16 / 16, 17, 9 | s36_p17 61 (pencil) | 58 / 65 | hypothetical; no K = 16 first part exists (E32 Sec. 6) |

Remarks.
1. **New at order 32: first parts with K = 15 and w1 = 6 from the stored seeds s32_p16 (32 stages, order 16) and s35_p17
   (35 stages, order 17), without pencil stages, with X1 = 55, 56, 57.** E32 Sec. 1 counted K = 15 only with s31_p16
   (X1 = 55, 50 quadratic conditions; `fpt.jl` reached 5 of 12 rows) and s36_p17 (X1 = 58, built). s32_p16 has one profile
   at h^7 (fewer quadratic conditions: 33), and s35_p17 has v = 7, a = b = 1 (17 conditions). Because w1 = 6, the chain has
   I = 9, as for the 118-stage method, so the second part TEPt has exactly the unknowns of the search Y32a, and its zeros
   can start the new searches (`popup2.jl`, `INIT`).
2. Orders above 32 have no method yet. The cheapest counted recipes all need a K = 15 first part other than `k15_S1`
   or second parts at e = 15, 16 that are new (TEPEt was searched twice without success).
3. All recipes with K = 16 need a first part that does not exist (E32 Sec. 6; Section 4 here). Orders above 36 need a seed of
   order >= 18 for this construction.

## 4. Recipes excluded or failed (from the notes; not recomputed here)

| recipe | order, stages | status | source |
|---|---|---|---|
| R0(8) = 16 after I alpha | 18 with 39, 19 with 43 (two-part) | count -6 to -2 | E17 Sec. 6 [H] |
| w2 = I (every chain stage completes the front) | e.g. 23 with 61 via I alpha l = 1 | impossible | E6 Sec. 3 [P, short; not checked by anyone else], E17 Sec. 6 [corrected after checks] |
| 7, 8, 8, 8 / 7, 8, 8, 9 after I alpha | 20-22 with one stage fewer | impossible (D = -1) | E20 Sec. 2 [X] |
| first stage of order 9 directly after the 15-stage openings | | not admissible | E20 Sec. 4 [N] |
| 8, 9, 9, 10, 10 after the openings | 24 with 64 | excluded for the six openings | E8 Sec. 3 [N] |
| triple directly after a seed in a first part | X1(12) = 36, X1(13) = 41, X1(14) = 46 | does not exist | E8 Sec. 7 [P, short] |
| triple after a reflected seed ("Tt" with seeds) | 29-32 with 95, 101, 108, 114 | "The triple does not exist" | E11 Sec. 2 [N] |
| K = 12 from the seed of order 15 with w1 = 5 | 27 with 84 | violates w1 <= K - q/2 | E5 Sec. 4 [P] |
| TEt with K = 12 (w2 = 7 > (K+1)/2) | 28 with 88 via TEt | impossible; pool points all had coinciding nodes | E13 Sec. 3 [P, short], [N] |
| e = 13 with R0 = 38 (l2 = 1, w2 = 7) for K = 12 | 28 with 87 | impossible (w bound) | E13 Sec. 3 [P, short] |
| e = 14 with R0 = 44 (w2 = 8) for K = 13, 14 | 30 with 99, 31 with 106 | impossible (w bound); allowed for K = 15 | E13 Sec. 3 [P, short] |
| X1(12) = 36 | 28 with 87 | count -2 | E6 Sec. 6 [H] |
| the 21-stage first part from a seed of order 8 | 19 with 43, 20 with 46 | impossible in the simplest way (count misleading) | E20b Sec. 3 [P] |
| TEp second branch (repeated node) | 28 with 88 | zeros R28 are not methods | E13 Sec. 2 [P, N] |

**Searched without success (nothing excluded):** X1(14) = 47 (g14e, fd..fh: 7 of 10 groups at most; eight searches aborted,
SUPERVISOR_STATE item 9); TEq at e = 13 (q29_1, q29_2: group with five equations unsolved); TEPTt and TEPEt with K = 14
(order 32 with 114, 113: groups 3 to 4 of 8); TEPTt and TEPEt with K = 15 (order 33 with 125, 124: groups 2 to 3);
K = 15 first part with s31_p16, X1 = 55 (5 of 12 rows in 2,000 s); K = 16 first parts (X1 = 65, 66: only nearly
degenerate points, rank varies, `fp6hp.jl` did not converge; the last "good" points of `i16_0`, `i16_8`, `i16_31` written
after 04:39 on 2026-12-10 were never refined, `~/rk_explicit32/data/i16_*.jsonl`); seed second parts for order 32 with 115
(Q32a/b, E12 Sec. 6); TTt at order 29 with 95 succeeded but is not below the record.

## 5. The both-ends family (orders 17-20) [Q]

Not enumerated by `recipes.py`: its count is a different one (left end, middle stages, reflected right end; equality in
n >= c + d_k + dh_j with k + j = p - 1, c = 10 at p = 18 and 11 at p = 19, 20; d_k, dh_k: dimensions of the defect spaces
of columns and rows, `explicit18two/NOTES.md` Sec. 2). What the notes have counted:

| order, stages | left + middle + right | count (linear; tree equations) | status | source |
|---|---|---|---|---|
| 17, 35 | two ends joined in the middle | | built (F 132, exact F 145) | `one_more/order17c` |
| 18, 39 | T' 18 + 4 + 17 (I alpha) | 3; none | built (F 142) | N18 Sec. 5 |
| 18, 38 | S' 17 + 5 + 16 | -2; 4 | overdetermined | N18 Sec. 5 [H] |
| 18, 38 | stages 1..17 of S'' + 4 + 17 | about -3 | overdetermined | N18 Sec. 5 [H] |
| 19, 43 | S'' 21 + 5 + 17 | 5; 1 | built (F 144) | N18, N19 |
| 19, 42 | S'' 21 + 5 + 16 | -2; 1 | overdetermined | N18 Sec. 5 [H] |
| 20, 46 | S'' 21 + 5 + 20 | -1 in the branch examined (numerical check of E8, E9) | overdetermined in that branch | N19 Sec. 6 [H, N] |

N18 Sec. 5 notes a correspondence (explicit order p with s stages and DIRK order p+2 with s+1 stages) [C]; the DIRK records
of orders 20, 21, 22 (39, 43, 47 stages) correspond to explicit 18 with 38, 19 with 42, 20 with 46, exactly the rows counted
negative above. Not examined (N19 Sec. 6): at order 20 with 46, one of 17', 18' with the node of 15' or 16' and the other
not; the branch g = J^2 om; right ends other than I alpha ("right ends of general position have by count one more visible
parameter", which is what is missing, but stage 12' has only useless nodes in general position). No both-ends structure
was studied at order 21 or above. **So the both-ends family has one open recipe below a record: order 20 with 46 in the
unexamined branches; its count is -1 or 0 [H].**

## 6. Recommendations (all based on heuristic counts [H]: a positive surplus does not guarantee a solvable system)

**1. Order 32 with 115, 116 or 117 stages: a new first part with K = 15, w1 = 6 (I = 9), and the second part TEPt of the
118-stage method.** Only the first part is new; every program exists.
- *First part* (`fpt.jl`, row by row; E6 Sec. 9, E14 Sec. 2): seed, endpoint, free stages, T_5..T_1, six marks.
  - 115 = 55+15+45: seed s32_p16 (`explicit4/data/s32_p16_first.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md), profiles `pr_s32_p16_first.txt`: v = 7, one profile
    at h^7, three new ones at h^8); free stages 10, 11 (2), 12 (3), 13 (4), 14 (5), 15 (2). Equations: no linear ones (the
    program reports 0); 33 quadratic conditions on the stage-error profiles (r t^2 = 0 for the 5 rows of order 14;
    r t^2 = 0 and r t ta_j = 0, j = 1..3, for the 7 rows of order 15); 48 unknowns. Count: surplus 15.
  - 116 = 56+15+45: the same seed with 14 (6); 34 conditions, 58 unknowns (program), surplus 24 (my count: 32; the
    difference was not examined).
  - 117 = 57+15+45: seed s35_p17 (`search/solutions/s35_p17_realization_first.txt`; profiles computed here [N]: v = 7, a = 1,
    b = 1); free stages 10, 11 (2), 12 (3), 13 (4), 14 (5), 15; 17 conditions (1 per row of order 14, 2 per row of
    order 15), 62 unknowns, surplus 45.
- *Second part:* word TEPt, K = 15, e = 14, I = 9, R0 = 45 (orders 8, 9 (3), 10 (4), 11 (4), 12 (5), 13 (6), 14 (7) after
  the 15-stage opening 5): the equations of `redup.jl` (E13 Sec. 2, admissible branch; groups chain, k and invariance,
  N in T(5), N in T(6), W_3, then (A), (A2), W_2 on E_2 and sE_2, W_2 J f_2 = W_2 J f_3 = 0), 15 independent equations by
  the count of E8 Sec. 6, in 37 visible unknowns for I = 8 (E8 Sec. 6 table) and one more chain node for I = 9. The unknowns are those of the search Y32a (same K, I, word), so its
  zeros (`~/rk_explicit32/data/Y32a.zeros.jsonl`) can start the search after the marks change (`popup2.jl`, `INIT`).
- After Section 7: the s35_p17 variant (117) gave only degenerate points in 15 minutes, as K = 16 with s36_p17 did; the
  s32_p16 variants (115, 116) are the ones to pursue (three runs of 115 are running).
- Risk: the second part for the 118-stage method needed about 4 hours on 5 cores for the first zero; the group
  W_2 J f_2 = W_2 J f_3 = 0 was the bottleneck (E32 Sec. 4). New marks may make this easier or harder.

**2. A first method of order 33** (none exists). Cheapest counted recipes: 119-121 with the new K = 15 first parts and
e = 15, R0 = 50 (TEPt-like with l2 = 1, w2 = 8: needs new code, as TEq) or R0 = 51 (TEPEt, `redue.jl`, ESEL = 1..4);
with the built `k15_S1`: 123 (l2 = 1) or 124 (TEPEt, searched once for 18,000 s on one core, group 3 of 8). Equations: as in
E32 Sec. 2 for TEPEt (letter E at level 14: three of the four new eigenvalues of the pencil M1 - y M0 chosen). I would first
try TEPEt with more cores and with starting points from the TEPt zeros, since TEPt and TEPEt share the first groups.

**3. Order 32 with 117 using the existing first part `k15_S1`:** second part e = 14, R0 = 44, w2 = 8, l2 = 1 (the analog of
TEq one level up; allowed by w2 <= (K+1)/2 = 8 and w2 <= I-1 = 8 only because K = 15). Visible surplus 9. New code is
needed (`redo.jl` handles l2 = 1 at e = 13 only), and TEq itself never gave a zero (q29), so this is third.

**Not recommended:** further random searches for X1(14) = 47 (orders 30, 31 with 99, 106): many hours without a zero; the
pencil variant from s28_p15 (level 12 without a parameter, E14 Sec. 1) is the only untried form. K = 16 first parts: the
count needs 21 quadratic conditions and the earlier points were degenerate; refine the unrefined i16 points before any new
search. Both-ends at order 20 with 46: possible, but the count is -1 or 0 and the branches left are those the notes judge
worse.

## 7. Numerical attempt: K = 15 first parts for order 32 with 115-117 stages (partly running)

Workstation folder `~/rk_recipes/w` = copies of the programs of `~/rk_explicit32` (unchanged) and the data named below;
nothing in `rk_explicit32` was changed. Started 2026-12-11 about 04:50, one single-threaded process per core, 16 GB cap,
time limit 10,800 s (PIDs in `~/rk_recipes/pids.txt`, copy `logs/pids_workstation.txt`; CORE in the commands is the CPU
number that `jr.sh` passes to `taskset`):

| job | first part | total at order 32 | command (in `~/rk_recipes/w`) |
|---|---|---|---|
| a55 | s32_p16, X1 = 55 | 115 | `./jr.sh CORE 10800 logs/a55.log fpt.jl 16 15 10,11,11,12,12,12,13,13,13,13,14,14,14,14,14,15,15 5 data/pr_s32_p16_first.txt 7 1 801 data/a55.jsonl 10600 10` |
| b56 | s32_p16, X1 = 56 | 116 | the same with 14 six times, seed 802, `data/b56.jsonl` |
| c57 | s35_p17, X1 = 57 | 117 | `./jr.sh CORE 10800 logs/c57.log fpt.jl 17 15 10,11,11,12,12,12,13,13,13,13,14,14,14,14,14,15 5 data/pr_s35_p17_first.txt 7 1 803 data/c57.jsonl 10600 10` |

The program's own counts at the start: a55 48 unknowns, 33 conditions; b56 58, 34; c57 62, 17; no linear equations in
any of them. After about 2 minutes: a55 at most 5 of 12 rows, b56 6 of 13, c57 9 of 11 rows solved at some start [N].

*After a zero* ("good" > 0 in the log; the zero is a line of `data/NAME.jsonl`):

    ./after_first.sh data/c57.jsonl LINE k15_c57 ../../search/solutions/s35_p17_realization_first.txt        # fp6hp.jl (high precision), mkmarks.py
    python3 -B fbuild.py data/k15_c57.json ../../search/solutions/s35_p17_realization_first.txt 0              # tree test of the first part (all trees through order 16; long)
    INIT=data/Y32a.zeros.jsonl ./jr.sh CORE 25000 logs/Z32c_1.log popup2.jl TEPt 5 15 data/marks_k15_c57.txt 1 Z32c 24800
    ./postR.sh Z32c LINE data/k15_c57.json ../../search/solutions/s35_p17_realization_first.txt 117 32       # high precision, 110-digit tableau, both tests through order 33

(For a55, b56: seed file `data/s32_p16_first.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md), totals 115, 116.)

**Result so far [N] (2026-12-11, 05:05 workstation time).**
- c57 (s35_p17, X1 = 57, order 32 with 117): 401 starts in 860 s, 9 candidate points, 1 accepted ("GOOD"). All nine have a
  nearly vanishing row (z = 2e-16 to 6e-9) and a numerical rank between 11 and 27 of 39 that differs from point to point
  (`logs/c57_state.txt`). High precision for the accepted point (`hpvar.sh`, `fp6hp.jl` with HPTOL = 1e-9 .. 1e-5 and
  LMD = 1e-8, 1e-6; `logs/hpvar_c57a.log`, `logs/k15_c57a.hp*.log`): the residual stagnates at 9e-11 for every rank cut,
  or diverges. So this is **not a regular zero**, the same failure as the K = 16 points of E32 Sec. 6 (also a seed of order
  17 with quadratic conditions). Stopped at 05:03. Nothing is excluded: one accepted point, one seed.
  Checker B agrees with this diagnosis, but notes that the evidence shows only that this one point cannot be refined
  (Newton-type iterations from it do not converge); it does not exclude a regular zero of the c57 equations elsewhere. B did
  not check the comparison with E32 Sec. 6 [corrected after checks].
  (For comparison: the accepted points of k15a, which gave the 118-stage first part without quadratic conditions, also had
  z = 2e-9 to 2e-8 and converged; so small z alone is not the sign, the varying rank and the stagnation are. The "rank 1 of 1"
  that `fpt.jl` reports for such points is a placeholder: `fpt.jl` sets `sv = [1.0]` when there are no quadratic
  conditions, so it says nothing about regularity; the evidence for regularity is the quadratic convergence in `fp6hp.jl`
  [corrected after checks].)
- b56 (s32_p16, X1 = 56): 102 starts in 381 s, at most 10 of 13 rows; stopped by me at 04:55.
- a55 (s32_p16, X1 = 55, order 32 with 115): 273 starts in 866 s, at most 5 of 12 rows (E32's s31_p16 version: 5 of 12 in
  2,000 s). **Still running**, with two more independent runs from 05:05: a55b (seed 811) and a55c
  (seed 812). All end by themselves after 10,800 s (about 07:48 and 08:05).
  Candidates go to `~/rk_recipes/w/data/a55*.jsonl`; a line "GOOD" in the log marks an accepted point. Before any second-part
  search, check that the point refines (`hpvar.sh data/a55.jsonl LINE k15_a55`), since c57 showed that accepted points can be
  degenerate. (The a55 runs were stopped at 05:55 without a zero; see the Log.)

**Status, 2026-12-11, 08:05 workstation time.** The order-32 search with 115 stages (`Z32s`: `popup2.jl` TEPt with the
first part `k15_s39_1`, Section 9.5 item 1) is running on 8 workstation cores until about 14:00 workstation time. It had
already found zeros, the first after 4,274 s of process c40, which started at 06:01 (so about 07:12 workstation time): zeros are printed on their own "zero r" lines and
counted in the "zeros N" field of the status lines, not kept in the group pools (`../diag32/NOTES.md`).

## 8. Files

| file | what |
|---|---|
| `recipes.py` | the enumeration (Sections 1-3): `python3 recipes.py [pmin pmax [slack]]`, writes `parts.json` (all counted parts) and `recipes_PMIN_PMAX.json`; about 20-35 s on one core |
| `show_parts.py` | prints the best first parts for a K or second parts for an e from `parts.json` |
| `run.sh` | launcher on the workstation (one core, 16 GB cap, detached, PID in `pids.txt`) |
| `logs/enum_r3.log` | output of the run reported in Sections 2-3 |
| `logs/pids_workstation.txt` | PIDs of all jobs started on the workstation |
| `ws/` | copies of `jr.sh`, `after_first.sh`, `postR.sh`; `hpvar.sh` (several rank cuts for `fp6hp.jl`) is in `~/rk_recipes/w` |
| `logs/c57_state.txt`, `logs/a55_state.txt`, `logs/hpvar_c57a.log`, `logs/k15_c57a.hp*.log` | Section 7 |
| workstation `~/rk_recipes/w/` | `jr.sh` (Julia launcher), `after_first.sh`, `postR.sh` (Section 7), copies of the `rk_explicit32` programs, `data/pr_s35_p17_first.txt` |


## 9. Extension to orders 33-40 (task of 2026-12-11, 05:15)

The obstacles were (a) the seeds stop at order q = 17, while a first part needs q >= K+1, and (b) count5 forbids rows of
order above 2v+1, so K <= 2v+1.

### 9.1 Profiles of seeds of orders 18-32 [N]

`seedprof.py` (new): the quantities of `prof.py` (v; numbers of new stage-error profiles at h^v, h^(v+1), ...), computed
from random elements of the spans of tree and forest stage vectors order by order, so that seeds with 40-118 stages and
v > 9 can be treated. A stage error counts as zero when it is below 1e-45 relative to the stage values (90 digits; the
stored methods have 80-110 digits and satisfy the order conditions to 1e-43 to 1e-100). Rank tolerance 1e-30.
*Validation* (`logs/prof_val_and_seeds.log`): it reproduces (v, a, b) of all four seeds with known profiles: s13_p9 (4, 1, 1),
s32_p16 (7, 1, 3), s35_p17 (7, 1, 1), s36_p17 (8, 2, 2). The first version used a test relative to each vector's own size
and counted rounding errors as profiles; corrected.

*Checks [corrected after checks].* `Basis.add` in `seedprof.py` accepts a vector only if its residual is above the tolerance
times the *largest norm seen so far*, not times its own norm. When the stage values span more than about 30 orders of
magnitude (orders 30-32: max|a| = 1.5e28, 1.9e38, 1.4e35), independent forest vectors are rejected and the pools are
truncated (check A Sec. 5). Together with the rank tolerance 1e-30, which for orders 31 and 32 falls inside the spectrum
of the stage-error spans, this makes the profile numbers of the order-31 and order-32 seeds wrong (check B Sec. 1, own
program, cut in the gap of the singular values):
- s118_p32 (`erk32_118_a`): v = 17, profiles **8, 1, 0** from h^17 on, not 7, 3 (8th singular value 6e-32 relative, next
  1e-90);
- s107_p31 (`erk31_107_a`): **7** profiles at h^16, not 4; at h^17 3 or 1 new ones, depending on whether two stages with
  weights 1e-27 and 1e-34 (relative) count as live; 0 at h^18. At order 15 there is one direction of size 2.5e-49, 18 decades
  above the noise at lower orders; the zero test (1e-45) gives v = 16, a cut below 1e-49 would give v = 15.
- The profile numbers beyond h^v of s100_p30, s107_p31, s118_p32 from `seedprof.py` are unreliable.
Checks A and B reproduce the other rows (B: all 17 seeds of orders 9-30, with large gaps in the singular values, so those
rows do not depend on the thresholds; A: `prof.py` on all trees for s39_p18, s43_p19, s47_p20). No count is affected:
`recipes2.py` uses only seeds with q <= K+5 <= 25. Several stored files (e.g. `erk23_60_a`, `erk30_100_a`,
`s13_p9_hpproj_khashin_j1`) carry weights of size 1e-80 to 1e-103 that are really zeros; a program that tests b_s != 0
exactly counts those stages as live and gets v = 2.

| seed (file) | q | M | live | v | new profiles from h^v on |
|---|---|---|---|---|---|
| s13_p9 (`search/solutions/s13_p9_hpproj_khashin_j1`) | 9 | 13 | 10 | 4 | 1, 1, 0, 0, 0 |
| s32_p16 (`explicit4/data/s32_p16_first`) | 16 | 32 | 23 | 7 | 1, 3, 0, 0, 0 |
| s35_p17 (`one_more/order17c/.../s35_p17_first`) | 17 | 35 | 25 | 7 | 1, 1, 2, 0, 0 |
| s36_p17 (`one_more/order17b/.../s36_p17_first`) | 17 | 36 | 24 | 8 | 2, 2, 0, 0, 0 |
| s39_p18 (`search/solutions/s39_p18_realization_first`) | 18 | 39 | 26 | 9 | 4, 0, 0, 0, 0 |
| s43_p19 (`search/solutions/s43_p19_realization_first`) | 19 | 43 | 28 | 9 | 1, 3, 1, 0, 0 |
| s47_p20 (`search/solutions/s47_p20_cgpt`) | 20 | 47 | 30 | 10 | 5, 0, 0, 0, 0 |
| s52_p21 (`search/solutions/s52_p21_realization_a`) | 21 | 52 | 31 | 11 | 6, 0, 0, 0, 0 |
| s56_p22 (`search/solutions/s56_p22_realization_a`) | 22 | 56 | 32 | 12 | 5, 1, 0, 0, 0 |
| s60_p23 (`search/solutions/s60_p23_cgpt`) | 23 | 60 | 36 | 12 | 5, 1, 0, 0, 0 |
| s65_p24 (`search/solutions/s65_p24_cgpt`) | 24 | 65 | 41 | 12 | 5, 1, 0, 0, 0 |
| s71_p25 (`search/solutions/s71_p25_cgpt`) | 25 | 71 | 42 | 13 | 7, 0, 0, 0, 0 |
| s76_p26 (`search/solutions/s76_p26_cgpt`) | 26 | 76 | 47 | 13 | 6, 0, 0, 0, 0 |
| s83_p27 (`search/solutions/s83_p27_cgpt`) | 27 | 83 | 48 | 14 | 6, 1, 0, 0, 0 |
| s88_p28 (`search/solutions/s88_p28_exactb28w_1`) | 28 | 88 | 53 | 14 | 6, 1, 0, 0, 0 |
| s94_p29 (`search/solutions/s94_p29_certify29_c29s`) | 29 | 94 | 54 | 15 | 6, 1, 1, 0 |
| s100_p30 (`search/solutions/s100_p30_certify30`) | 30 | 100 | 59 | 15 | 6, 1, 1, 0 (check B agrees; `seedprof.py` pools truncated beyond h^v) |
| s107_p31 (`search/solutions/s107_p31_exactj31P_94`) | 31 | 107 | 61 | 16 | 7, 3 or 1, 0 (check B; `seedprof.py` gave 4, 2, 2) [corrected after checks] |
| s118_p32 (`explicit32/methods/erk32_118_a` (removed 2026-12-12; see realization/cleanup/METHODS.md)) | 32 | 118 | 62 | 17 | 8, 1, 0 (check B; `seedprof.py` gave 7, 3) [corrected after checks] |

(Lists end where the run stopped: order 18, or four orders after v.) **Obstacle (b) disappears for these seeds:** v grows
with the order (about K+2 for the two-part methods, whose first parts have dense order K+1; 9 for the both-ends methods
of orders 18 and 19), so a first part with K <= 2v-1 has no quadratic conditions at all. The price is the length of the
seed (39-118 stages) and 4 to 8 profiles at h^v (10 to 36 conditions per row of order 2v and above) [corrected after
checks; was 4 to 7 (10 to 28)].

### 9.2 Rows of order above 2v+1 [H, assumed]

count5 derives a(a+1)/2 conditions for rows of order 2v and a(a+1)/2 + ab for 2v+1 (E4 Sec. 2). `recipes2.py` assumes
the natural continuation: a row of order H must annihilate every product of two profiles whose degrees add up to at most
H, and every product of three profiles from H = 3v on (products with powers of c not counted, as in count5 at 2v+1). Rows
above the last computed profile degree + v are forbidden. This is **assumed, not derived**; it matters only for the seeds
of orders <= 17 at K >= 2v+2 (35-stage seed at K = 16; marked BEYOND2v+1 in the output).

### 9.3 The extended enumeration (`recipes2.py`, `logs/enum2_all.log`) [H]

Same model as Sections 1-3, with the seeds of Section 9.1, the rule of 9.2, K <= 20, e <= 21, seeds q <= K+5 (a longer
seed only adds stages). 141 s on one core. Control: with the seeds of orders <= 17 only (`logs/enum2_upto17.log`) the
summary agrees with `recipes.py` through order 34; at 35, 36 the least counts are the same (135, 142), and only the "fixed
marks, no pencil" column is one stage lower (138, 145 against 139, 146; the 35-stage seed reaches K = 16 under the assumed
rule 9.2). The assumed rule also adds three recipes that are not minimal (order 32 with 117 and order 34 with 129, all
K = 16 from s35_p17). The stored logs `enum2_all.log` and `enum2_upto17.log` were run with settings other than the file
defaults of `recipes2.py` (probably `NEXTRA`, `KMAX`, `EMAX`; not recorded; the "structures" counts differ from a rerun
with the defaults). Check A's reruns with the defaults give the same recipe and summary lines [corrected after checks].

| order | least count | fixed marks, no pencil stages | cheapest recipes (total = X1 + K + R0; K, e, I) |
|---|---|---|---|
| 33 | 119 | 120 | 119: s35_p17 K = 15 (pencil) + l2 = 1, R0 = 50; **120: s39_p18 K = 15, X1 = 55 (no quadratic conditions) + l2 = 1, R0 = 50 (15, 15, 9)**; 121: the same first part + TEPEt (R0 = 51); **122: s39_p18 K = 16, X1 = 61 (no quadratic conditions, w1 = 7) + TEPt (R0 = 45, built word; 16, 14, 9)** |
| 34 | 127 | 127 | s39_p18 K = 16 (X1 = 61) + l2 = 1 at e = 15 (R0 = 50); s35_p17 K = 15 (pencil) + TEPEPt (R0 = 58) |
| 35 | 135 | 135 | s39_p18 K = 16 + TEPEPt (R0 = 58; 16, 16, 9); s43_p19 K = 17 (X1 = 68, pencil) + l2 = 1 at e = 15 |
| 36 | 142 | 142 | s39_p18 K = 16 + R0 = 65 at e = 17 (TEPEPEp); s43_p19 K = 17 + l2 = 1 at e = 16 (R0 = 57) |
| 37 | 149 | 150 | s43_p19 K = 17 (X1 = 68, pencil) or s39_p18 K = 17 (X1 = 69, no quadratic conditions) + l2 = 1 at e = 17 (R0 = 64); I = 10 |
| 38 | 157 | 158 | s43_p19 K = 18 (X1 = 75, pencil, 8 conditions) or s47_p20 K = 18 (X1 = 76, none) + l2 = 1 at e = 17 (R0 = 64) |
| 39 | 166 | 167 | s43_p19 / s47_p20 K = 18 + R0 = 73 at e = 18 |
| 40 | 174 | 175 | s43_p19 / s47_p20 K = 18 + R0 = 81 at e = 19 |
| 41, 42 | 183, 192 | 184, 193 | (beyond the brief) |

Every recipe at orders 33-40 is hypothetical in both parts, except the word TEPt (built at e = 14, I = 8 and 9) and the
first parts' seeds (all stored). Second parts with e >= 15 were never built (TEPEt and TEPTt at e = 15 were searched
without success, Section 4); words for e >= 16 and l2 = 1 at e >= 14 have no program. The I = 10 recipes (orders 37-40) also
need a chain of 10, which no program has used (`redup.jl` takes I from the marks file, so this may only need a new
first part; not checked).

*Growth.* The counted minima grow by 7-9 stages per order from 32 to 40 (112, 119, 127, 135, 142, 149, 157, 166, 174); the
records from 26 to 31 grew by 5-7 per order (76, 83, 88, 94, 100, 107), and the step 107 to 118 at order 32 is large
because the K = 14 recipes for 113-114 failed and K = 15 was used. An order-33 method with 119-122 stages would be in line
with the counted growth, not with the step 31 to 32. Lower bounds (F 161): 82, 85, 89, 92, 96, 99, 103, 106 at orders
33-40, so the counted recipes are 37 to 68 stages above them.
*Both-ends family.* No both-ends structure has been studied above order 20 (Section 5), so there is nothing to compare at
orders 33-40. At orders 18 and 19 it was one stage better than the two-part count.

### 9.4 Short tests of the new first parts from the 39-stage seed of order 18 [N]

Profile file for `fpt.jl`: `prof.py` (my copy in `~/rk_recipes/w`, tree loop extended to order 10 by the variable KTOP)
on `search/solutions/s39_p18_realization_first.txt`: v = 9, 4 profiles at h^9, none new at h^10, as `seedprof.py` found. Output
`~/rk_recipes/w/data/pr_s39_p18_first.txt`.

| test (10 min, one core) | command (in `~/rk_recipes/w`) | result |
|---|---|---|
| K = 15, X1 = 55, w1 = 6 (order 32 with 115, order 33 with 120/121) | `fpt.jl 18 15 11,12,12,13,13,13,14,14,14,14 5 data/pr_s39_p18_first.txt 9 4 901 data/s39k15.jsonl 600 10` | 30 unknowns, 29 linear equations (program's count), no quadratic conditions; 36,528 starts, all linear equations solved 28 times, **17 accepted points**, all reported as "rank 1 of 1" (the pattern of the search k15a that gave the 118-stage first part). [Corrected after checks: "rank 1 of 1" is a placeholder (`fpt.jl` sets `sv = [1.0]` when there are no quadratic conditions). The evidence for regularity is the quadratic convergence in `fp6hp.jl`, which reports rank 9 for the 29 linear equations in 30 unknowns (singular values 2.6 .. 2e-2, next 6.7e-8), so the program's count of 29 overstates the number of independent conditions.] |
| K = 16, X1 = 61, w1 = 7 (order 33 with 122, 34 with 127, 35 with 135) | `fpt.jl 18 16 11,12,12,13,13,13,14,14,14,14,15,15,15,15,15 6 data/pr_s39_p18_first.txt 9 4 902 data/s39k16.jsonl 600 10` | 47 unknowns, 41 linear equations; 19,668 starts, linear equations solved once (z = 9e-14, marks 6e-4 apart: not accepted) |

**High precision** (`after_first.sh` = `fp6hp.jl` with default settings, then `mkmarks.py`): accepted points 1 and 14 of
`data/s39k15.jsonl` converge quadratically (residuals 9e-117 and 2e-124 after 21 and 25 iterations;
`logs/k15_s39_1.hp.log`, `k15_s39_14.hp.log` there). First parts `data/k15_s39_1.json`, `k15_s39_14.json`, marks
`data/marks_k15_s39_1.txt` (0.6263, 0.5895, 0.2797, 0.6908, 0.8511, 0.0880) and `marks_k15_s39_14.txt`.
So **a K = 15 first part with X1 = 55 and six marks exists numerically**, three stages fewer before the marks than
`k15_S1` (X1 = 58). Tree test through order 16: `k15_s39_1` passed (Log, about 06:00; rerun by check A with the same
output, and by check B with its own code: dense output 5.2e-86, marks 6.1e-97). The second first part `k15_s39_14` also
passes (check B, `../checks/recipe_enum_b/logs/tree_k15_s39_14.log`: dense output 5.4e-89, marks 2.2e-100)
[corrected after checks].

### 9.5 Proposals for orders 32-40, ranked (all counts [H]; a nonnegative surplus does not guarantee a solution)

1. **Order 32 with 115 stages** (record 118): first part `k15_s39_1` (built numerically, Section 9.4; tree test passed, checked by A and B)
   + second part TEPt, K = 15, e = 14, I = 9, R0 = 45. Program: `INIT=data/Y32a.zeros.jsonl popup2.jl TEPt 5 15
   data/marks_k15_s39_1.txt SEED Z32s LIMIT` (several processes sharing the pool Z32s), then `postR.sh Z32s LINE
   data/k15_s39_1.json search/solutions/s39_p18_realization_first.txt 115 32`. Expected cost: the 118-stage search with the same word and I needed
   about 4 hours on 5 processes for its first zero; the 20-minute test reached group 4 of 8. Second first part
   `k15_s39_14` (also passes the tree test, check B) gives an independent problem.
2. **Order 33 with 121 or 122 stages** (no method yet):
   (a) 122 = K = 16 first part from s39_p18 (X1 = 61, w1 = 7, I = 9, no quadratic conditions) + TEPt (R0 = 45, e = 14):
   the second-part program and its starting points are those of item 1. The first part is the open step: `fpt.jl 18 16
   11,12,12,13,13,13,14,14,14,14,15,15,15,15,15 6 data/pr_s39_p18_first.txt 9 4 SEED OUT LIMIT 10` solved its linear
   equations once in 19,668 starts in the first test (Section 9.4; longer runs in the log).
   (b) 121 = `k15_s39_1` + TEPEt (R0 = 51, e = 15; `popupe.jl` with `redue.jl`, ESEL = 1..4). The same word with `k15_S1`
   (124) reached only group 3 of 8 in 18,000 s on one core (E32 Sec. 5).
   (c) 120 = `k15_s39_1` + a second part with l2 = 1 at e = 15 (R0 = 50, w2 = 8): no program (`redo.jl` covers l2 = 1 at
   e = 13 only).
3. **Orders 34-36 with 127, 135, 142:** the K = 16 first part of 2(a) + second parts at e = 15 (l2 = 1, R0 = 50), e = 16
   (TEPEPt, R0 = 58) and e = 17 (R0 = 65). E32 Sec. 8 says TEPEPt can be laid out by `layout` (never run); the others need
   new code. Everything depends on a K = 16 first part.
4. **Orders 37-40 with 149-150, 157-158, 166-167, 174-175:** first parts K = 17 (s39_p18, X1 = 69, no quadratic
   conditions) and K = 18 (s47_p20 = `search/solutions/s47_p20_cgpt`, X1 = 76, no quadratic conditions; v = 10), chains of
   I = 10, second parts at e = 17-19 with 64-81 stages before the chain (words TEPEPEp, TEPEPEPt, ...), most with l2 = 1.
   Programs: `fpt.jl` for the first parts (as in 9.4, untested at K = 17, 18); no tested program for these second parts.
   These are proposals from counts only.

## Log

- Seed profiles [N] (`../moderate/explicit4/prof.py`, laptop, a few seconds): `search/solutions/s13_p9_hpproj_khashin_j1.txt`
  (order 9, 13 stages): v = 4, one profile at h^4, one new one at h^5, i.e. (M, v, a, b) = (13, 4, 1, 1), the values that
  `explicit6/count6.py` assumed. (`s13_p9_quadstruct_m13fix34_seed101_32.txt` is stored with about 16 digits only, so
  prof.py sees errors 1e-16 at order 2; not usable for profiles.)
- 2026-12-11: all computation on the workstation (`~/rk_recipes`).
- 2026-12-11, about 04:45: `recipes.py` runs r1-r3 (13-34 s each). r1 had no free-marks filter and a duplicate
  pencil flag; r2 had the free-marks gain without the cap min(surplus, w1); r3 is the one reported.
- Profiles of `search/solutions/s35_p17_realization_first.txt` [N] (`prof.py`): v = 7, one profile at h^7, one new at
  h^8, as stated in E14 Sec. 1. Written to `~/rk_recipes/w/data/pr_s35_p17_first.txt`.
- The ssh connection to the workstation was refused several times (connection reset); a persistent master connection was
  used afterwards.

- 04:55 (workstation time): c57 reported its first accepted point after 303 s (line 1 of `data/c57.jsonl`): residual 8e-10,
  but z = 6e-9 (one row nearly vanishes), rank 27 of 39, two marks 1e-3 apart (0.3589, 0.3599), closest nodes 9e-5.
  This is the pattern of the K = 16 points of E32 Sec. 6 (z = 1e-9 to 2e-7, varying rank), none of which converged in
  high precision. Not refined yet; waiting for better separated points [N].
- 05:33-05:53 (workstation): second-part test for order 32 with 115 = 55+15+45 (`INIT=data/Y32a.zeros.jsonl ./jr.sh CORE 1260
  logs/Z32s_1.log popup2.jl TEPt 5 15 data/marks_k15_s39_1.txt 1 Z32s 1200`; the first launch failed because
  `data/openings.json` had not been copied): 24 starting points from Y32a; after 20 minutes the pools held points through
  group 4 of 8 (10 points entered group 3, 5 entered group 4), best residuals of groups 5-8 1e-4, 3e-3, 1e-2, 6e-2; no zero.
  The 118-stage search needed about 4 hours on 5 processes for its first zero, so this says nothing yet. A multi-hour search
  was proposed to the supervisor (05:55), not started.
- 05:35: K = 16 first part from s39_p18, two runs of 50 minutes (`s39k16b`, `s39k16c`, seeds 911, 912).
- 05:55: supervisor approved the search for order 32 with 115 (popup2.jl TEPt, `marks_k15_s39_1`, INIT from Y32a, 8 h,
  16 GB; conditions: the first part must pass its tree test through order 16 before any zero counts; any method goes
  through `postR.sh` and is reported at once). Started at 05:55 as four processes (common pool Z32s, which also holds the
  points of the 20-minute test).
- 05:55: stopped my a55, a55b, a55c after 41-66 minutes: 3,305 starts in all, 5 of 12 rows solved 961 times, 6 rows
  never [N]. Judged futile (supervisor allowed stopping them).
- About 06:00: **tree test of `k15_s39_1` passed** [N] (`fbuild.py`): all 376,464 rooted trees through order 16,
  dense-output defect 5.2e-86, defect at the marks 6.0e-97; 61 stages (X1 = 55 + 6 marks), largest coefficient 3.2e8.
  So the first part for order 32 with 115 stages meets the supervisor's condition 1. Reported to the supervisor.
