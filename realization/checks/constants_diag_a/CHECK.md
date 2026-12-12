# Check A of `../../constants_diag/NOTES.md` (diagnostics for the constants 0.236 and 0.943)

Date: 2026-12-12. One AI agent (checker A), independent of the author; checker B's folder was not read. Not peer reviewed, not
formalized. Focus (as assigned): the arguments and the use of the rules; the computations were rerun and partly redone with own code.

Labels: [P] proved (by hand here, or quoted as proved and checked); [X] exact integer computation; [M] modulo a prime;
[N] numerical; [H] hypothesis or heuristic reading; [Q] quoted (place given).
Notation as in the notes: d_k = dim F_k, g_k = d_(k+1) - d_k; alpha, beta, rho = stages of order exactly k, exactly k+1, >= k+2;
kappa = b - 1 (b = gap), x = dim U_k(s); N(g,h) = largest number of new stages that the event model of
`../../growth13/count13.py` allows when g_k = g, g_(k+1) = h. "Terminal state" = a state of the count with no alpha left.
[G13] = `../../growth13/NOTES.md`, [S2] = `../../superlinear/step_two/NOTES.md`, [CK13a] = `../growth13_a/CHECK.md`,
[H1I] = `../../h1_lemmaIprime/NOTES.md`, [G14] = `../../growth14/NOTES.md`. Events: A+ new alpha, A0 old alpha, B+/r+ new beta/rho,
rd down rho, B0 beta without effect.

## Verdict

1. **The rules encoded in `count_big` are exactly those of [G13] Section 2 with the base rules of [S2], and every one of them holds
   for every pair (g,h) and every degree k with k >= 6 and 2(k+1) <= p** [P, Section 1]. No rule was proved only for small g, h:
   the six flags are local statements about the stages <= s or the U-side at a state ([CK13a] Section 1, re-read and agreed); the
   base rules L1-L4, (a)-(c) are proved in [S2] for general k, g, h; the caps of the scenarios "stored" and "thm11" are Corollary
   12 (a) of [H1I], which holds for **every** kappa (Theorem 11 is stated and proved for every gap b; Theorem 10, Step 0 of
   `../../h1/NOTES.md` and [G14] 3.1 are for every b; all checked twice). The state reduction of `count_big` is exact (Section 1.1).
2. **The new lower bounds above order 100 are correct as computations from these rules** [X]: my own minimization (`mybounds.py`,
   written without `bounds_big.py`) gives the author's values at every order 20..5000 in the scenarios stored, thm11, stored12 and
   none (`logs/compare.log`): 3182 at order 500 and 8527 at 1000 (stored), 3198 and 8585 (thm11); stored = stored12 up to order 265,
   larger at 4735 of the orders 266..5000. The C++ count equals the Python `count_big` for all g + h <= 24 in all nine scenarios and
   for g + h <= 40 in stored and thm11 (Section 1.3), and the Python count equals `count13` for g + h <= 12 (rerun).
   **They can enter FINDINGS and `figures/lower_bounds.txt`** from the side of this check (rules and arguments), preferably the
   thm11 values, which are proved and larger (correction 2). With the table cut at g + h <= 40 (larger pairs allowed, which is
   valid) the bounds are the same at every order up to 1985 (thm11) and 2117 (stored) [X]; so up to those orders they depend only
   on table entries where the C++ and Python counts agree. Above them they also use entries with 41 <= g + h <= 80 (the least
   sequence for d_2500 uses pairs up to g + h = 49), which were not cross-checked here; recording orders up to 1985 is safe on this
   check alone, higher orders after the other checker's count agrees.
3. **The constant a = 1/(3 sqrt 2) in every scenario with caps only at terminal states is now proved [P]**, not only sketched:
   an explicit family of event sequences (Section 2.1) is valid for all g >= 4, h >= 3 under the most restrictive such scenario
   (cap0F, x <= 0 at every terminal state with kappa >= 1), so N(g,h) >= 2g^2 + 2gh - 8g - h + 3 in all of them; and L1 alone gives
   N(g,h) <= 2g^2 + 2gh + 3g + 2h + 1 in every scenario (Section 2.3). The sketch of NOTES 1.4 is correct; corrections 4-6 make it a
   proof. This concerns the count, i.e. what these rules can prove, not S(p).
4. **The statements about `bounds13.py` are correct** [X, P]: increments 2..12 (`range(2, 13)` in `fwd` and `bwd`), table only for
   g + h <= 12; `figures/lower_bounds.txt` (orders up to 100) is unaffected. The increment cap is in fact provably harmless up to
   order 481 (correction 3); it first changes the minimum at d_242.
5. **Diagnostic 2: the conclusion is worded too strongly** (corrections 7-12). The counts are reproduced [M]. But the gap
   N_pipe - N_best grew by about 0.58 per degree from k = 8 to 32, not 0.3 as stated; by the notes' own criterion that rate is
   what a constant near 0.86 would give. On k <= 40 a change of the constant cannot be separated from a change of the linear
   term, and the beam's relative effort falls as k grows. The data show neither a smaller constant nor its absence. "This search
   shows no smaller constant" is acceptable as [H] only with that qualification; "the data fit the pipeline's rate" and "a
   construction built from it would change the linear term, not the constant" are not supported.

## Numbered corrections

1. (NOTES Summary, 1.3) "[X, conditional ... computed by a new program, not checked]": the condition is met (Section 1). The new
   bounds can be labeled [X, from proved rules; P for the rules], once the second check also agrees.
2. (Summary, 1.3) With Theorem 11 for every kappa (scenario thm11, proved: Corollary 12 (a) of [H1I] holds for every kappa) the
   bounds are larger than the current table extension **from order 110 on**, not only above 265: 397, 403, 407 at orders 110-112
   (stored12/stored: 396, 401, 406), and at 83 orders <= 265 in all. Since thm11 rests on the same checked statements as "stored",
   the thm11 values are the ones to record (from order 101 on). The header of `figures/lower_bounds.txt` should then say "caps
   x <= kappa(kappa+1) for every kappa" for the new rows (for orders <= 100 the caps at kappa = 2, 3 give the same values).
3. (1.1, item 1) "not a valid restriction for large p ... Up to p = 100 it does no harm": correct, but it is provably harmless much
   further. With the table of `bounds13` (count only for g + h <= 12; N1, N2 also only for g + h <= 12), an increment above 12 can be
   replaced by 12 without breaking any condition as long as k + 1 <= 14^2 + 3*14 + 1 = 239 (pairs containing 12 have g + h >= 14, so
   only Theorem 1 applies; the special rules concern g = 2; the floors stay satisfied), so `bounds13` with increments 2..12 is exact
   for d_K, K <= 240, i.e. orders up to 481 [P]; `gmax12.py` confirms equality for K <= 240 and a first difference at K = 242 [X].
4. (1.4, Argument (i)) "for larger g, h by inspection of the rules" should be replaced by the explicit family of Section 2.1 with its
   rule-by-rule verification, valid for all g >= 4, h >= 3. Its value is exactly the cap0F table value at all 2775 pairs
   4 <= g, 3 <= h, g + h <= 80 [X], so it is the worst sequence of cap0F.
5. (1.4, Argument (ii)) "constant increments g_k = ceil(sqrt(k)/2) + c'": the increments change with k, so pairs (G, G+1) occur too;
   they are allowed because the family gives N(G, G+1) >= 4G^2 - 7G + 2 >= 4G^2 - 9G + 3 (Section 2.2). Also note that N1, N2 are
   infinite for g + h > 12, so the min with them does not matter for large g.
6. (1.4, "So no cap of this kind can touch the term 2g^2 + 2gh") and the Summary "[X, with the argument of 1.4: P, sketch]": with
   Sections 2.1-2.3 this is [P] for **every** set of caps at terminal states (any caps >= 0 there), not only for the listed
   scenarios, because cap0F is the most restrictive of them. The upper half (N <= 2g^2 + 2gh + O(g + h)) follows from L1 alone
   (Section 2.3), so the fitted closed forms of the table in 1.4 are [X] only for 10 <= g, h, g + h <= 80, but their quadratic part
   2g^2 + 2gh is [P] for all g >= 4, h >= 3.
7. (2.3, item 1) "The observed difference rises by about 0.3 per degree up to k = 32 (6 at k = 8, 20 at k = 32)": (20 - 6)/24 =
   0.58 per degree. By the criterion stated in the same item (a rise of 1.5 (0.943 - a_b) sqrt(k) per degree), 0.58 per degree at
   k of about 20 corresponds to a_b of about 0.86; from k = 20 to 32 (15 to 20) it is 0.42 per degree, a_b of about 0.89. So the
   data up to k = 32 are consistent with a smaller constant; only the plateau at k = 32-36 and the decline at 37-40 (where the notes
   say the beam is limited near its target) point the other way.
8. (2.3, item 1; Summary) The rise per degree of N_pipe - N_best is 1.5 (a_pipe - a_b) sqrt(k) + (b_pipe - b_b) + O(k^(-1/2)). With
   sqrt(k) between 4.5 and 6 on k = 20..36, a change of 0.1 in the constant is equivalent to a change of about 0.7-0.9 in the linear
   coefficient, so the per-degree data cannot separate the two either. Suggested wording: "[M] counts: the beam needs 14-20 fewer
   stages than the pipeline at k = 20-40; the difference grew by about 0.6 per degree up to k = 32, stayed at 20 for k = 32-36 and
   fell to 16 at k = 39, 40. [H] On k <= 40 these data neither show nor exclude a constant below 0.943."
9. (Summary) "the per-degree increments of the beam equal the pipeline's (7, 8, 9 per degree at k = 20-36)": over k = 21..36 the
   beam's increments sum to 128 and the pipeline's to 133 (the difference rose from 15 to 20). "Close to" is accurate; "equal" is not.
10. (Summary) "c_j = (1.41 +- 0.1) sqrt(j) - 0.4": this omits the k = 40 run (slope 1.64-1.73 in 2.2). State the exception.
11. (Summary, 2.3 item 3) "a saving of about 15-20 stages that comes from the 15-stage opening": the opening accounts for 6-8 stages
    (k = 8-10); the other 8-12 accrued between k = 10 and k = 32. Item 3 of 2.3 says this correctly ("grows to 15-20 and then stops");
    the Summary should say the same. "A construction built from it would therefore change the linear term, not the constant [H]"
    rests on the plateau of five values (k = 32-36); it should be stated as a possibility, not a consequence.
12. (2.1, 2.3) Two facts that bias the comparison and should be stated: (a) N_best mixes search efforts: B = 120 at k = 14, 16 and
    B = 60 at k = 11, 12, 15, 26 (sources printed by `diag2.py`), B = 20 elsewhere; (b) with fixed B and growing k, the beam's
    effort relative to the size of the search space falls, which by itself would make its advantage stop growing. Also, N_pipe for
    k = 31..45 is a count under generic independence that was confirmed only for k <= 30 (`../../quadratic/construct/`); label it
    accordingly. Minor: the fits table in 2.2 has a duplicated separator row.

## 1. Diagnostic 1: rules, reduction, validity for every (g,h)

### 1.1 `count_big` versus `count13` and [G13] Section 2

Events, base rules and flags of `count_big.py` and `count_big.cpp` are those of `count13.make` line by line (A+, A0, B+/r+, Bd/rd,
B0; (a) "X = 0 and kappa = 0: no beta or rho event"; (b) "a rho needs a beta before it"; (c) "B0 only when X != 0"; L1 run <= 2 kappa
+ 1 (2 kappa while X = 0); L2; L3 with 2; L4 strong; last; m2 (rows (2,2) <= 7 and Lemma 6'); m3 (rows (2,3) <= 11); l45 (caps 4
and 2 at kappa = 1, no alpha left); fxi; abr; caps at terminal states with "no beta left" or, for capkF/cap0F, at every terminal
state). They match the table of [G13] Section 2 and the base rules listed below it. The hidden 99-row default found by [CK13a]
(Section 2, item 1) is gone: `count13.py` now uses 10^9, and so do `count_big.py` and the C++ port.

**The state reduction is exact [P].** I checked every place where a reduced field is read:
- run0 only enters "kappa = 0 and run0 > 1", grows by 1 and is reset to 0; capping at 2 preserves this test and its evolution.
- With X = 1 the fields au, rows are never read, and bused is read only as "bused = 0" (rule (b)); X never returns to 0.
- With X = 0, au is read only as au = 1, au = 2 and in the row bounds keyed by (2,2), (2,3); bused as bused = 1, 2, 3 and bused = 0;
  na = rows - au in "na > 2" (L3), "au + na > 3" (L4, au = 1), "au + na > 7" (m2, Lemma 6', au = 2), "au + na > 11" (m3, au = 2),
  "au + na = 2" (fxi, abr). With AUC = 3, BUC = 4, NAC = 12 every one of these tests has the same truth value for the capped and
  the uncapped field, and capping commutes with the increments (min(min(x, C) + 1, C) = min(x + 1, C)).
- The C++ key packs fields with kappa, g, h < 256, run < 512 (run <= 2 kappa + 1 <= 159 for g + h <= 80), bused < 8, run0 < 4,
  au + 1 < 8, na + 1 < 16: no collision for g + h <= 80; values (at most about 2*80^2) fit in an int.

### 1.2 Validity of each rule for every (g,h) and every order

| rule | source; checked | why it holds for every (g,h) and every large k | range of k |
|---|---|---|---|
| event model, N >= min(k, p-k) | [S2] Sections 1, 4; `../step_two/CHECK.md` | general k, g, h | any |
| (a), (b), (c), L1, L2, L3 | [S2] Sections 1-3 | proofs about blocks and the first rows; g, h do not enter | any |
| L4 strong | [CS2] "Stronger Lemma 4", [G11] Lemma 1 | first rows with one alpha; local | k >= 6 |
| last | [CK11] 2.2; reproved in [CK13a] | last pivots of F_k, F_(k+1); g, h >= 1 only | p >= k+1 |
| m2, Lemma 6' | [G10] Lemma 6, [CK10] 2.2 | stages <= s only | k >= 5 |
| m3 | [G11] Lemma 3 | stages <= s only | k >= 6 |
| l45 | [G10] Lemmas 4 (repaired), 5 | U-side at s; U_k(n) = 0, U_(k+1)(n) = 0 | 2(k+1) <= p |
| fxi, abr | [S2] Lemmas 2, 4; [G12] 3 (b); reproved in [CK13a] | first three rows | k >= 3 |
| caps x <= kappa(kappa+1) (stored: kappa = 2, 3; thm11: every kappa) | [H1I] Theorem 11, Corollary 12 (a) (checked twice); [G14] 3.1 (checked twice); `../../h1/NOTES.md` Step 0 | Theorem 11 is proved by induction on the gap b for every b >= 2; Theorem 10 (n <= 2b - 2) and Step 0 and the reduction 3.1 hold for every b | 2(k+1) <= p |
| Theorem 1 | `../../superlinear/PROOF.md` | general | 2(k+2) <= p (rows: p - 1); used only for k <= q - 2 (q - 3 for the rows term) |
| no (2,2) for k >= 8, no (2,3) for k >= 13; d_9 >= 14, d_10 >= 17 | FINDINGS 160, 163, earlier floors | for all larger k, all p >= 20 | as stated |

Range of k in the stage bound: `bounds_big.py` and `mybounds.py` check the pair (g_k, g_(k+1)) only for k <= q - 2 (it enters d_K
with K <= q), so 2(k+1) <= p - 2 and min(k, p - k) = k; the smallest N of any pair is 8 (N(2,2)), so the conditions k >= 6 never
bind. Nothing in any of these proofs depends on the size of g or h or bounds the order from above. So the rules hold in the
generality in which the bounds above order 265 use them [P]. (The cap 2 at kappa = 1 of thm11 coincides with Lemma 5 of l45; the
caps act only at terminal states with no beta left, which is "F_(k+2) exhausted" by `last`, as [CK13a] notes for l45.)

### 1.3 Recomputations [X]

- `test_big.py` (author's; workstation): `count_big` = `count13` for all g, h >= 1, g + h <= 12, nine rule sets; worst sequences of
  [G13] reproduced (`logs/ws_test_big.log`).
- `test_cpp.py BIN 24` (author's test, larger range than the notes' 18): C++ = Python for all 276 pairs g + h <= 24 in all nine
  scenarios (`logs/ws_test_cpp24.log`). `cpp_vs_py.py BIN 40` (own driver): C++ = Python for all 780 pairs g + h <= 40 in stored
  and thm11 (`logs/ws_cpp_vs_py40.log`, 73 s, 1.1 GB).
- Rerun of `bounds_big.py` (stored, thm11, S = 80, K = 2500) on the workstation: table and bounds identical to `res1/`
  (`logs/ws_core15.log`, `logs/ws_rerun_author.log`).
- `control.py` (author's; workstation): all four controls pass (`logs/ws_control.log`): stored12 reproduces
  `figures/lower_bounds.txt` at 20..100; thm1only gives 139, 199, 267, 699, 2669, 7487 (row "with Theorem 1" of PROOF.md).
- `mybounds.py` (own minimization, written from the conditions of `bounds13.py`, not from `bounds_big.py`; increments 2..100, which
  is provably exact here: an increment above 100 can be replaced by 100, since pairs containing 100 have g + h > 80 and are allowed
  by the count, (102)^2 > 2500 satisfies Theorem 1, and the special rules concern g = 2): equal to the author's results (increments
  2..220) at **every** order 20..5000 in stored, thm11, stored12, none; stored12, stored and thm11 reproduce
  `figures/lower_bounds.txt` at 20..100 (`logs/compare.log`, `logs/ws_core13.log`).
- `mybounds.py` with the table cut at g + h <= 40: same bounds as with g + h <= 80 at every order 20..1985 (thm11) and 20..2117
  (stored), never larger (`logs/compare.log`, `logs/ws_S40.log`).
- The least sequence for d_2500 uses pairs with g + h <= 49 (largest increment 47, followed by 2 at the very end: the last increment
  enters only one pair), so the table range S = 80 is not reached; pairs outside the table are treated as allowed, which is valid.
- NOTES 1.4 table: the closed forms are exact on all 1891 pairs 10 <= g, h, g + h <= 80 in all eight scenarios (`logs/family.log`);
  N(2,h) = 5h - 2 for stored (h = 3..10); the pairs (16,16), (25,25) [stored], (17,17), (26,26) [capkF, cap0F], (29,2)/(2,29)
  [thm1only, stored12] are those of the least sequence for d_2500 at k = 1000 and 2400 (the notes say "at k = 1000", which is
  ambiguous; they are taken from the sequence for d_2500).

## 2. Diagnostic 1: the constant (NOTES 1.4)

### 2.1 An explicit family valid in every terminal-cap scenario [P]

For g >= 4, h >= 3:

    A+ B+ B+ | A+ r+ r+ r+ | for j = 3..g-1: A+ (r+)^(2j) | (h-3) times: B+ (r+)^(2(g-1)) | for j = g-2 down to 0: rd (r+)^(2j+1) | A0 r+ B0

Rule by rule (for every g >= 4, h >= 3):
- A+ B+ B+: (a) holds (kappa = 1 before the betas); (b) a beta comes first; L4 (one alpha, 3 rows) and L3 (after the first beta:
  one non-alpha row) hold; `last`: the second beta leaves h - 2 >= 1 betas. fxi is not triggered (the third row is a beta).
- A+ r+ r+ r+: two alpha, two beta, 7 rows: m2 holds with equality; L1 with X = 0: 3 <= 2 kappa = 4.
- A+ (r+)^(2j), j = 3..g-1: au >= 3, so L3, L4, m2, m3 do not apply; L1 with X = 0: 2j <= 2 kappa = 2j.
- (h-3) blocks B+ (r+)^(2(g-1)): each beta leaves at least 2 betas, so `last` holds; L1 with X = 0, kappa = g - 1.
- Descent: the first rd starts from X = 0 with au = g - 1 >= 3, so Lemma 6' and abr do not apply; then X = 1 and blocks of
  2 kappa + 1 (L1); at kappa = 0 one new stage after the down stage (L2).
- Up to here one alpha is left, so no terminal cap and no l45 applies anywhere. A0 r+ B0: A0 resets run0 (L2) and run (L1 at
  kappa = 0); B0 needs X = 1 (true) and is the last beta, after the last alpha (`last`). After A0, kappa = 0, so no cap with
  kappa >= 1 and no l45 applies; the fxi flag was never set.

Value: 3 + 4 + (g^2 - 9) + (h - 3)(2g - 1) + (g - 1)^2 + 1 = **2g^2 + 2gh - 8g - h + 3**. Hence, in every scenario whose only extra
rules are caps >= 0 at terminal states (stored, thm11, H1, capk, cap0, capkF, cap0F, none, and any other such choice),
N(g,h) >= 2g^2 + 2gh - 8g - h + 3 for g >= 4, h >= 3 [P]. `family.py` replays the family against my own encoding of the rules
(written from [G13] Section 2 and [S2], not from the count programs) for 4 <= g, 3 <= h <= 60, with three negative controls (an
extra rho in an X = 0 block, the last beta before the last alpha, the descent after the last alpha under cap0F), all rejected
[X]; the cap0F table equals the family value at all 2775 pairs 4 <= g, 3 <= h, g + h <= 80, and every other table is >= it [X].

### 2.2 The constant of the count [P]

Let G(k) be the least G >= 4 with 4G^2 - 9G + 3 >= k; G(k) <= sqrt(k)/2 + 3. Take g_k = G(k) (nondecreasing). Every pair is
(G, G) or (G, G+1); the family gives N(G, G) >= 4G^2 - 9G + 3 >= k and N(G, G+1) >= 4G^2 - 7G + 2 >= k; Theorem 1 allows them
(4G^2 + 6G + 1 >= k + 1); N1, N2 are infinite for g + h > 12 and never lower the count for g + h <= 12 (they come from fewer
rules; checked: `count_big stored 12` against the stored table), and the stored tables are >= the family (2.1); the
special rules and floors concern g = 2 and degrees <= 10 (with G >= 4: d_9 >= 5 + 16 = 21). So d_K <= 5 + sum_(k<K) G(k)
= K^(3/2)/3 + O(K) is allowed by the count in every terminal-cap scenario, and S_lb(p) <= p^(3/2)/(3 sqrt 2) + O(p). Corollary 2 of
`../../superlinear/PROOF.md` (Theorem 1 alone, part of every scenario) gives S_lb(p) >= p^(3/2)/(3 sqrt 2) - O(p). So the count's
constant is exactly 1/(3 sqrt 2) [P]. The fits of NOTES 1.3 (0.2350-0.2363) are consistent with this [N].

### 2.3 Upper bound for N from L1 alone [P]

New stages are new alphas (<= g), new betas (<= h) and new rhos. The new rhos lie in exact blocks, which are separated by alpha,
beta and down stages; the height kappa rises by 1 at A+ (U <= g times), falls by 1 at a down stage (D <= U times), and is unchanged
at A0, B+, B0 (at most g - U + h times). An exact block at height kappa has at most 2 kappa + 1 new stages (L1). The sum of
(2 kappa + 1) over the blocks is largest when all rises come first and all falls last, which gives at most
(U+1)^2 + (2U+1)(g - U + h) + U^2 = (2U+1)(g + h) + U + 1 <= (2g+1)(g + h) + g + 1. Hence, in every scenario (each contains L1),
**N(g,h) <= 2g^2 + 2gh + 3g + 2h + 1** [P]. `l1bound.py`: holds for the C++ counts without flags ("noflags") and with all rules
("none") at all 2415 pairs g + h <= 70 [X] (`logs/ws_l1bound70.log`).
Together with 2.1: N(g,h) = 2g^2 + 2gh + O(g + h) for all g >= 4, h >= 3, in every terminal-cap scenario [P]. So the quadratic part,
and hence the constant, can only change through a block bound stronger than L1 or a bound on the number of blocks at high kappa,
as the notes say (their "What would move the constant" is [H] and is worded as such; blkhalf is a correct illustration [X]).

## 3. Claims about `bounds13.py` [X, P]

- `fwd` and `bwd` use `range(2, 13)` for the increments; `table` evaluates the count only for g + h <= 12 (g, h in 2..10); N1 and
  N2 (`count10`) are finite only for g + h <= 12 (`../step_two/bounds.py`: g <= 6, h <= 10 - 2(g - 2)). Correct.
- Effect: with every larger pair allowed, the count adds only a constant to Theorem 1 for large p: stored12 - thm1only = 333 at
  p = 500, 1000, 2000, 5000 [X]. Correct.
- The increment cap: provably harmless for orders up to 481 (correction 3); `gmax12.py`, `logs/gmax12.log`. So
  `figures/lower_bounds.txt` (orders up to 100) is unaffected, and the control of the notes (control 1) agrees.
- The 40-element truncation of `fwd` is harmless: after degree 10 only the least d per last increment matters, and before it at
  most a few values per increment occur.

## 4. Diagnostic 2 [M, H]

`diag2.py ../game_search2/res res2` reproduces the table of 2.2 and the fits exactly (rerun on the laptop, a few seconds). The beam
systems were not re-verified (the author's `verify` fields are checked by `diag2.py`). My assessment of the wording is in
corrections 7-12 and Verdict 5. In short: the statement "this search does not show a smaller constant" is acceptable as [H] if it is
qualified (the k <= 32 data are as consistent with a constant near 0.86 as with 0.943 plus a smaller linear term; the plateau at
32-36 and the end effects at 37-40 are the only evidence the other way, and the beam's effort per degree shrinks as k grows); the
Summary sentences "they fit the pipeline's rate" and "the per-degree increments equal the pipeline's" and the conclusion that a
construction from these systems "would change the linear term, not the constant" are stronger than the data.

## 5. Not checked

- The count table was not recomputed by an implementation of my own; I checked the reduction of `count_big.py` by hand, and C++ =
  Python up to g + h = 40 (enough for all orders <= 1985). For 41 <= g + h <= 80 only consistency checks: the cap0F table equals my
  hand family on the whole range, and all tables lie between the family and the L1 bound.
- The quoted lemmas themselves were not proved again; I read their hypotheses (and relied on [CK13a] Section 1 and the two checks of
  [H1I] for the proofs).
- Diagnostic 2: no new beam runs; the per-order fits of `moves.py` were not rerun.

## 6. Files (this folder) and reproduction

| file | purpose | where, time |
|---|---|---|
| `family.py` | own rule replay; the family of 2.1 (g, h <= 60); negative controls; comparison with the author's tables and closed forms | laptop, 6 s |
| `mybounds.py` | own minimization of the stage bound from the C++ table | workstation, about 55 s and 2.2 GB per scenario (S = 80, K = 2500) |
| `compare.py` | own bounds against `../../constants_diag/res1/*.json` at all orders 20..5000; claims of NOTES 1.3 | laptop, 1 s |
| `gmax12.py` | the increment cap of `bounds13.py` (correction 3) | laptop, 20 s |
| `l1bound.py` | the bound of 2.3 against the C++ counts | workstation, 32 s (g + h <= 70) |
| `cpp_vs_py.py` | C++ = Python count, stored and thm11, g + h <= 40 | workstation |
| `run_ws.sh` | workstation launches (cores 13-15, 16 GB cap) | |
| `logs/` | all outputs; `my_*.json` own stage bounds | |

Workstation copy: folder `rk_cdiag_check_a` in the workstation home (repository subset). Build: `g++ -O2 -std=c++17 -o count_big count_big.cpp -lpthread` in
`realization/constants_diag`; then `python3 -B mybounds.py BIN SCEN 80 2500 OUT.json`.
