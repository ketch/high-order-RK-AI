# Check B of `realization/pair_bound/NOTES.md`

Date: 2026-12-12. Independent AI checker B. I did not look at `../pair_bound_a/`. Background read: FINDINGS 223,
`../../block_count/NOTES.md` ([BC]), `../../superlinear/step_two/NOTES.md` ([S2]), `../../growth_measure/NOTES.md` Section 1
([GM], Lemma A), `../block_count_b/` (check B of [BC]).

Labels: [P] proved (here: the author's argument checked line by line); [X] exact integer computation; [M] exact computation
modulo the prime P = 2147483579; [H] hypothesis or reading of data. "The note" = `../../pair_bound/NOTES.md`.

## Verdict

| Item of the note | Verdict |
|---|---|
| Lemma 1 (cut intervals) | holds [P]; checked on all 64 systems with own code [M] |
| Lemma 2 (persistence) | holds [P]; (i) and (ii) checked on all 870 common intervals with own code [M]; no interval with rank S > 0 exists in the data, so the rank part has no positive control (as the note says) |
| Corollary 3 | holds [P]; two summary sentences need qualifiers (Section 1.3) |
| Lemma 4 | holds [P] |
| Remark 5 | holds [P]; "after s" means "at the next stage, or at any later stage while U_k is unchanged" (Section 1.5) |
| Proposition 6 | holds [P, conditional on its hypothesis] |
| Section 1 data | reproduced exactly with own code [M], except one mislabeled row (kappa = 8 is kappa >= 8) |
| Item 4 (i) | holds [X] (for 20 <= p <= 37; the count is not run below p = 20) |
| Item 4 (ii), (iii) table values | all reproduced with own DP code from check B of [BC]'s own tables [X, conditional on H_L] |
| Item 4 (iii) "first gain at p = 120" | **false**: the first gain under H_1 is at p = 106 (379 against 378) [X, conditional] |
| Shortcut N_R = min(N_gen, N_0 + R) | verified [X] for every (g, h, R) the DP can use at p <= 300 (Section 2.2); the assumption can be removed from the note for these orders |
| Item 3 (1,058 insertions, greedy plays) | reproduced on a sample [M]; conclusion stated correctly as [M, heuristic] and "no example found", but the experiments are much weaker than the text suggests: the first stage of an inserted chain pair is never a rho stage at any level (Section 3) |

Errors and corrections (numbered B-1 ... B-7, Section 4): one false statement (B-1, first gain), one mislabeled table row
(B-3), the rest are wording, labels and missing qualifiers.

## 1. Proofs

### 1.1 Lemma 1 (cut intervals) [P, checked]

Every step holds. Details checked:
- s cuts U_j iff the level-j functional of s is not in M_j(s-1): by [GM] Lemma A (i) the quotient R_j(s)/R_j(s-1) has
  dimension <= 1, and it is 1 exactly for j <= h_s (a row of order j is a row of order j-1), so the new row at level j is,
  modulo R_j(s-1), the restriction of the order-h_s row. The restriction argument for "not cut at j => not cut at j-1" is
  correct (rows of order >= j are rows of order >= j-1).
- Down at j = cuts U_(j+1) and not U_j; this needs j+1 <= h_s, so j = L_s - 1, and only if L_s >= 2 and the interval is
  non-empty. (Summary item 2(a) says "a stage is a down stage at exactly one level"; it should say "at most one level",
  as Section 2 does; B-6.)
- kappa_j(a) = c_j(a) - c_(j+1)(a) follows from u_j(a) = j - c_j(a); the two counted sets are right.

Own check [M] (`pair_data.py`, built only on `../block_count_b/blk_own.py`): for every stage of all 64 systems (the 62 of
[BC] plus qr10, qr11), the cut levels over all levels 1..K form an interval ending at h_s, the down levels are exactly
{L_s - 1}, no stage cuts above its order, and the kappa formula holds at every (j, s). No failure.

### 1.2 Lemma 2 (persistence) [P, checked]

(i) correct: in B (exact at k) the new stages have h >= k+2; in B' (exact at k+1) they have h != k+2, hence h >= k+3 and by
Lemma 1 they are new at k+1; conversely a stage new at k+1 and not at k would be down at k.
(ii) correct. Z^(k+1)_s = W^(k)_s by definition (both are the image of V_(k+1)(s) under nu_1..nu_(k+1)); the truncation iota
is an isomorphism W_s/W_a -> Z_s/Z_a for every s in a block, so it induces rho: Q'_I -> Q_I for a <= a' < b'; S and tau
preserve the flags Q_s, so they act on subquotients; the computation rho S' = S rho (and rho tau' = tau rho) is right
(for w in V_(k+2), wA in V_(k+1), and the shift relations (1) of [S2]). The choice of w in V_(k+2)(b') uses only that B' is
a block at level k+1 (exactness of B' is used in (i)).

Own check [M]: for every pair of consecutive levels and every intersection I = (a', b'] of an exact block at k and one at
k+1 containing a new stage, the new stages of I agree at both levels and the invariants of (J, t) on the duals
U_k(a')/U_k(b') and U_(k+1)(a')/U_(k+1)(b') agree (dimension, rank J, eigenvalue multiset of t, rank of J on every
eigenspace). 870 intervals, as in the note; no failure. **None has rank > 0 and none has a repeated D-entry**, so the data
test (i) and the distinct-node part of (ii) only (the note says this; Section 5 item 3 there).

### 1.3 Corollary 3 [P, checked]

The proof is right: within the block, G_c is spanned by the eigenvectors x1 (in Q_(s1)) and x2; S preserves the flag and
G_c and is nilpotent, so S x1 = 0 and S x2 = lambda x1; the images of x1, x2 in Q_I = Q_(s2)/Q_(s1 - 1) are independent and
span the c-eigenspace of Q_I (the other new stages of I have other D-entries by hypothesis), so rank(S|G_c) = [lambda != 0]
is read off Q_I, which is the same at consecutive levels by Lemma 2. Excess = q - kappa - e = rank S - delta is an identity.

Qualifiers that the summary drops:
- Summary item 2(b), "the rank that a pair gives to S is the same at all consecutive levels at which the pair lies in a
  common exact block", needs the hypothesis of Corollary 3 (no other new stage with D-entry c in the block at those levels);
  with three or more such stages the "rank of the pair" is not defined (B-6).
- "Whether a pair produces excess at a level depends only on the deficiency delta there" (summary item 2(b)) and "the
  pair produces excess at level j exactly when the deficiency of its block is below the block's rank" (Corollary 3):
  excess is a property of the block, whose rank S is the sum of the ranks over all repeated D-entries. The first sentence
  is right only when the pair is the only repeated D-entry of its block (then rank S = 1 for a chain pair and excess iff
  delta = 0). The wm38 excess block (3 pairs, delta = 2, rank 3) shows the difference (B-6).

### 1.4 Lemma 4 [P, checked]

All steps hold: kappa >= 1 because a block with kappa = 0 has q <= 1 ([S2] Lemma 2) and kappa is constant in the block
(kappa_j(a) with a = s1 - 1 is the block's kappa, also when s1 is the first stage of the block); u_j(a) >= 2 since both
stages cut U_j(a); u_(j+1) = u_j + kappa_j + 1 gives u_(k+w+1)(a) >= 2w + 4; phi = functional of s1 kills JU and (t-c)U with
U = U_(H-1)(a) by [GM] Lemma A (ii) (this also holds for a repeated node c: alpha and sigma are rows of order H-1 on earlier
stages); phi != 0 on T_H because s1 cuts U_k(a) (the note does not say why; it is immediate); J is injective and, for
c != 0, (t-c)g has the least order m of vanishing in U while JU has orders >= m+1; and U_(k+w+1)(a) is contained in
U_(H-1)(a) since k+w+1 <= H-1. So 2w + 4 + [c != 0] <= H - 1.

### 1.5 Remark 5 [P, checked]

Correct. The functional of a down stage at level k kills U_k (not cut), and JU_k, (t-y)U_k by Lemma A (ii) (order >= k+1);
with an earlier node it must kill (t-y)U^(y)_k, a larger space. The example U_k = t^d(t-y)P_1, U_(k+1) = t^dP_3 checks:
U_k + tU_k + JU_k = t^dP_3 (dimension 4; J(t^d(t-y)) is not in t^d(t-y)P_2 since its value at y is
y^(d+2)(1/(d+2) - 1/(d+1)) != 0).
"A down stage at level k after s exists only if U_(k+1)(s) is strictly larger": proved for the next stage, and for any
later stage as long as U_k and U_(k+1) are unchanged; once a later stage cuts U_k, the sum can shrink and the condition must
be read at that stage. Section 3.3's use (keep u_16 = 2, so U_16 and U_17 stay fixed until a down stage) is covered.

### 1.6 Proposition 6 [P, conditional, checked]

The per-level inequality k - E_k <= B(g_k, g_(k+1)) holds with equal nodes: all ingredients of [BC] 3.2(a) except the block
bound are node-independent, and q_B <= kappa_B + 1 + max(0, q_B - kappa_B - e_B). Bad levels (E_k > eps k, k >= eps K)
number < F/(eps^2 K) = o(K). In the grouping of [BC] 3.2(b) each index uses the inequality at one level, and each level is
used by at most two indices (level a by the pair (a, a+1) of a run; level j by index j when j is a lone down index, and by
index j+1 when j+1 is a single of a run; these cases exclude each other). At good levels the bound uses the monotone
f(k) = sqrt((1 - eps)k/2) (not k - E_k, which is not monotone), so the constants of [BC] apply. The integral gives
(1 - eps)^(1/2)(sqrt 2/3)(1 - eps^(3/2)) K^(3/2), and the stage bound gives p^(3/2)/3 (1 - o(1)). The H_L step is right:
E_tot <= sum_c L floor(M_c/2) = L pi (per level, the blocks are disjoint, so sum_B floor(m_(c,B)/2) <= floor(M_c/2)), and
pi <= n/2.
Hidden assumptions made explicit: the excess is measured with the exact e, and the count's charge (beyond kappa + X) is at
most it because e <= [X(b) != 0] ([BC] B-2), so H_L bounds the count's charge too; the hypothesis must hold for the
(class-)minimal generalized tableau, not for the explicit method (the reduction of `lem:min` changes the blocks).

## 2. Item 4: what a per-pair bound would give

### 2.1 Own DP [X]

`own_budget.py`: own implementation of the count with an excess budget, written from the rules as stated in the docstrings
of `bounds_big.py` and `../block_count_b/own_bounds.py` (not from the author's `budget_dp.py`), with the tables of check B of
[BC] (`../block_count_b/tables/T_stored_80.txt`, `T_bud0_80.txt`; they agree with the author's tables at all 3,003 pairs).
Controls [X]:
- per-level path (budget that cannot bind): general, bud0, bud3, bud10 equal the stored [BC] values at every p = 20..260
  (`logs/control400.log`; stopped at p = 260 to free the core; 0 mismatches);
- full budget DP (state (g, budget used)) with non-binding budgets: equal to stored general, bud0, bud1, bud3, bud10 at every
  p = 20..100 (`logs/control2_100.log`, 0 mismatches).

Results [X, conditional on H_L]:
- **Claim (i)**: general = bud0 at every p = 20..37; p = 38: 100 against 99 (`logs/control400.log`). Holds. The count is
  run from p = 20 on, so "at orders <= 37" means 20 <= p <= 37 (B-5).
- **Table (ii)** (p = 38, 39, 40, 60, 80, 100; pi = 3, 5, 10, 15; L = 1, 2, 4; per-level columns): every entry equals the
  note's table (`logs/table.log`), e.g. p = 100: 384, 381, 378 (pi = 3), 378, 374, 368 (pi = 10), 376, 370, 364 (pi = 15),
  per level 374, 367, 354, 351.
- **Table (iii)** (all methods, least n with n >= S_lb(p; n/2, L n/2)): p = 120: 452, 446, 446; 150: 626, 604, 604;
  200: 954, 914, 890; 300: 1738, 1670, 1566 for L = 1, 2, 4 (`logs/general_*.log`). All equal the note.
- **"First gain over the general count at p = 120" is false.** The note computed only p = 40, 50, ..., 100, 120. At every
  p = 38..100 all three L give the general count (`logs/genall_*.log`), but for L = 1 the bound exceeds the general count at
  p = 106 (379 against 378), not at 107, and at every p = 108..119 (388/387, 394/392, 399/396, ..., 447/441 at p = 119)
  (`logs/general_L1_101_119.log`). So the first gain under H_1 is at p = 106 [X, conditional] (B-1). For the other L
  (not claimed in the note): L = 2 gives the general count at every p = 101..119, 155, 160..167, 169 and exceeds it at
  p = 168 (707 against 706), then 170 (718/717), 180 (782/772), 190 (847/830); L = 4 gives the general count at every
  p = 101..119, 210, 220, ..., 280, 281..285, 287, 289 and exceeds it at p = 286 (1459 against 1458), then 288, 290
  (1488/1486) and 300 (`logs/genall_101_119_L24.log`, `logs/genL2_*.log`, `logs/genL4_*.log`). Orders not listed (e.g.
  121-149 for L = 2, 121-199 for L = 4) were not computed, so 168 and 286 are the least gains among computed orders only.

### 2.2 The shortcut N_R = min(N_gen, N_0 + R) [X]

The note labels this formula as a shortcut, [X] only for R = 1, 3, 10 (g + h <= 80) and 2, 5, 20 (g + h <= 40). For the
validity of the DP only N_R <= min(N_gen, N_0 + R) is needed (the DP then allows at least every sequence the budR count
allows); equality matters only for sharpness.
- Which (g, h, R) the DP can use: at levels k < 100 (p <= 200) every transition with positive charge has g + h <= 40 and
  charge <= 39; at levels k < 150 (p <= 300) the charge is <= 61 inside g + h <= 40, and outside it only the ten pairs
  (2, 39..48) have positive charge, at most 29 (`own_budget.py nr_needed`).
- Check B of [BC]'s own count (`../block_count_b/bud_count.cpp`, unchanged) for every R = 1..62 at g + h <= 40 (703 pairs
  each; `logs/cmp_nr_40.log`), and a copy restricted to g = 2 (`bud_count_g2.cpp`, output filter only) for R = 0..62 at
  h <= 48 (`logs/cmp_g2_50.log`): **N_R = min(N_gen, N_0 + R) at every pair and every R**, no exception. The stored/bud0
  tables computed in these runs equal the g + h <= 80 tables. Largest run: 45 s, 4.1 GB.
So for p <= 300 the formula is [X] wherever the DP uses it; the note can drop "shortcut" for these orders (B-4).

### 2.3 Labels of item 4

- The table "methods with at most pi pairs" inherits the condition A-6 of [BC] (every rule of the full count holds for the
  class-minimal tableau), and H_L must hold for that reduced tableau. The note states neither (B-4).
- Summary item 4(ii) says "each pair produces excess at <= L levels"; H_L in Section 4.1 is per node value (a class of
  multiplicity >= 3 has no single "pair"); the bound E_tot <= L pi is derived for the per-node-value form. Use that form in
  the summary (B-6).

## 3. Item 3: constructions and experiments

### 3.1 Reproduction [M]

- Insertion sample (`ins_sample.py`: the author's construction code only to build the systems; `pair_data.py` analyzes them
  independently): wm22 at 10 positions, s24 at 6, mac20 at 4 with fresh and the last six earlier nodes; every feasible H.
  48 systems. For every inserted pair my analysis agrees with the author's (orders, cut levels, same-block levels)
  (`logs/pair_data_ins.log`, "agree True" 48 of 48). In all 48, the first stage is rho-new at no level; the second at one
  level in 6. No common rho level. In one system (s24, a = 5, H = 4) a re-added later stage gets order 5 instead of the stored
  4 (the inserted rows raise it); the author's analysis also uses the recomputed orders, so this is not an error.
- The author's 1,058 logged insertions (`parse_ins_logs.py` on `../../pair_bound/logs/ws/ins_*.log`): **the first inserted
  stage is rho-new at no level in any of the 1,058** (its cut interval is [H-1, H] or [H, H], or empty in 88 cases); the
  second is rho-new somewhere in 172. So no insertion could have given a common rho level, whatever the second stage does.
- Greedy plays: `construct.py 14 1 2 5 --extra` reproduces "candidates 0".
- Section 1 data [M]: 1,488 pairs, 40 pair-levels with both stages rho-new, 30 in one exact block (one level per pair),
  all 30 with rank(J|G_c) = 1, 3 with block excess (wm38, level 35); positions K - k = 2 (19), 3 (8), 4 (1), 12 (s24),
  18 (s29); 1,844 blocks (1,829 of [BC] plus 15 in qr10, qr11) (`logs/pair_data.log`). Deficiency (`deficiency_own.py`,
  exact e): saturated blocks with kappa >= 2 only at level 6 (16 blocks, kappa = 2, q = 2); interior (K - k >= 4) of wm30-wm36,
  s29, mac29: kappa = 3: 136 blocks, min delta 1, mean 1.93; kappa = 5: min 2, mean 2.37; no block with kappa >= 3 has
  delta = 0. **The note's row "kappa = 8: min 3, mean 7.24" is the bucket kappa >= 8** (`deficiency.py` uses min(kappa, 8)):
  kappa = 8: 9 blocks, mean 5.67; 9: 5 blocks, mean 7.80; 10: 7 blocks, mean 8.86 (B-3).

### 3.2 Why the chain-pair experiments cannot find a candidate [M]

`chain_s1_test.py`: at every state of a play and every H for which env.State.chain(y, 2, H) (fresh y) succeeds, is
U_(H-2)(a) = 0? (If so, the first stage, of order H, cannot be rho-new at any level: that needs j <= H-2 and U_j(a) != 0.)
- States of the stored plays wm22, s24, mac20, s29 (every position): 141 + 202 + 120 + 294 = 757 feasible (state, H)
  combinations, **all with U_(H-2)(a) = 0** (`logs/cs1_plays.log`).
- Random plays (random feasible order for each stage, fresh nodes), K = 10, 12, 14, 16, 20: all feasible chain pairs again have
  U_(H-2)(a) = 0 (`logs/cs1_random.log` and laptop runs), and `rand_pair_search.py` found the first stage rho-new in none
  of 1,556 (K = 12) and 1,025 (K = 16, low orders preferred, special nodes included) chain-pair trials
  (`logs/rand_K*.log`).
- Control: single stages (chain(y, 1, H)) in the same stored-play states do have U_(H-2)(a) != 0 and cut it in 53 cases
  (3, 17, 5, 28 in wm22, s24, mac20, s29).
So the obstruction is not only that near-optimal plays have narrow windows (the note's [H] reason): random plays, whose
windows are not optimized, show the same. In every state tested, a chain pair built by env.chain is feasible only where its
first stage cannot be rho-new [M, observation; no proof]. The 30 data pairs that are rho-new in one block are not such
pairs (the two interior ones have equal orders (14, 14) and (13, 13)).

Consequence for the wording: the note's statements ("in none are the two stages new rho stages at a common level"; "no
example ... was found") are true and labeled [M, heuristic], and Section 3.2 calls the greedy plays weak evidence. But the
insertion runs are equally weak: they never reach the question (a first stage that is rho-new), so they give no evidence
about whether one pair can lie in a common exact block at several levels. The [H] reason in 3.1 should mention that the
first stage is never rho-new and that this also holds in random plays (B-2). A search that can answer the question needs
pairs not of the env.chain(y, 2, H) type (e.g. equal-order pairs at an earlier node, as the data pairs, or non-adjacent
pairs).

## 4. Corrections for the note

- **B-1 (error).** Summary 4(iii) and Section 4.1: "the first gain over the general count is at p = 120 (452 vs 446)" is
  false; under H_1 the first gain is at p = 106 (379 vs 378), then at every p = 108..119; at every p = 38..100 all L give the
  general count. The table column "40-100" should say "38-100 (every p)", and a column p = 106 (379, 378, 378) could be
  added. (For L = 2 and 4 the least gains among the orders computed here are at p = 168 and 286, Section 2.1; not
  exhaustive.)
- **B-2 (wording, item 3).** Add to Section 3.1 and Summary 3: in all 1,058 insertions the first inserted stage is rho-new at
  no level (cut interval [H-1, H] at most), so no insertion could produce a common rho level; check B found the same for every
  feasible env.chain pair in all states of four stored plays and in random plays (U_(H-2)(a) = 0 whenever the pair is
  feasible). The [H] explanation (narrow windows of near-optimal plays) is incomplete; the insertion runs are weak evidence,
  like the greedy plays.
- **B-3 (data label).** Section 1, deficiency: "kappa = 8: min 3, mean 7.24" -> "kappa >= 8 (21 blocks): min 3, mean 7.24".
- **B-4 (labels, item 4).** (a) The shortcut N_R = min(N_gen, N_0 + R) is [X] for every (g, h, R) the DP uses at p <= 300
  (this check, Section 2.2); say so instead of "shortcut". (b) The table for methods with at most pi pairs is conditional
  also on A-6 of [BC] and on H_L holding for the class-minimal tableau; Summary 4(ii) should say "[X, conditional on H_L and
  on A-6 of [BC]]".
- **B-5 (range).** Summary 4(i): "at orders <= 37" -> "at orders 20-37 (the count is not run below 20)".
- **B-6 (qualifiers).** Summary 2(a): "down stage at exactly one level" -> "at most one level". Summary 2(b): add "if no other
  new stage of the block has the D-entry c"; "whether a pair produces excess depends only on delta" holds when the pair is the
  only repeated D-entry of its block (otherwise the block's rank counts all pairs). Corollary 3's last sentence: "the block
  has excess at level j exactly when delta_j(B) < rank S_B". Summary 4(ii): "each pair" -> "each node value" (as H_L).
- **B-7 (assessment, [H]).** Summary item 5, "a per-pair bound has to come from the deficiency, not from the pair", is too
  strong: a bound on the number of levels at which a pair lies in a common exact block (Lemma 4 gives O(h_(s1)); in all
  data and experiments it is at most 1) would also give a per-pair bound. Section 5's first bullet states the reduction
  correctly ("delta_j >= rank at all but few of the levels where a pair lies in a common exact block").

No error found in Lemmas 1, 2, 4, Corollary 3, Remark 5 or Proposition 6.

## 5. Should it be committed?

Yes, after B-1 (and preferably B-2, B-3) are applied: the proofs are right, the data reproduce, the item-4 numbers
reproduce. B-1 changes one claimed value; it does not affect (i), (ii), (iv) or any other table entry.

## 6. Reproduction

Laptop (seconds): `python3 -B parse_ins_logs.py ../../pair_bound/logs/ws/ins_*.log`;
`python3 -B own_budget.py control 44`; `python3 -B own_budget.py nr_needed 150`;
`python3 -B chain_s1_test.py 10 3 3`; `python3 -B pair_data.py OUT.json ../../game_search/res/s12_B20.json`.
Workstation (folder `rk_checks/pair_bound_b/R/realization/checks/pair_bound_b`, a mirror of the needed repository files;
one core per job, single-threaded, memory cap 8-12 GB; the author's construction code needs numba, so `ins_sample.py`,
`rand_pair_search.py`, `chain_s1_test.py` ran with an existing venv that has it):
- `job_nr.sh CORE 40 stored bud1 ... bud62` (tables `tabs/T_*_40.txt`), `cmp_nr.py 40 tabs 1 ... 62`;
  `job_g2.sh CORE 50 stored bud0 ... bud62` (g = 2 only), comparison in `logs/cmp_g2_50.log`;
- `own_budget.py control 400`, `control2 100`, `table "38 39 40 60 80 100" "3 5 10 15" "1 2 4"`,
  `general "P..." "L..."` (`run_general.sh`, `run_table.sh`; a few minutes per order at p <= 300, < 60 MB);
- `pair_data.py` on the 64 systems (41 s, 95 MB); `run_defic.sh`; `run_ins.sh` (insertion sample + analysis);
  `run_rand.sh`; `run_cs1.sh`.
Logs: `logs/` (copies of the workstation logs; the per-table time logs of the bud_count runs are concatenated in
`logs/table_runs_time.log`). Generated tables and inserted systems are left on the workstation (regenerable in minutes).

Code written here: `own_budget.py`, `pair_data.py`, `deficiency_own.py`, `cmp_nr.py`, `parse_ins_logs.py`,
`ins_sample.py`, `rand_pair_search.py`, `chain_s1_test.py`, `bud_count_g2.cpp` (copy of `../block_count_b/bud_count.cpp`
with an output filter), job scripts `job_nr.sh`, `job_g2.sh`, `job_py.sh`, `run_*.sh`.
