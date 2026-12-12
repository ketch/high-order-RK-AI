# Check B of the 131-stage methods of order 34 (2026-12-12)

Checker B, reporting to the realization supervisor; independent of checker A (no contact). Claims checked
(`realization/explicit34/NOTES.md`, Summary items 1-2, Log, "Searches without a zero", Open): the tableaux
`methods/erk34_131_B34a_1d.txt` (removed 2026-12-12; kept copy `search/solutions/s131_p34_exactB34a_1.txt`; see realization/cleanup/METHODS.md) and `erk34_131_B34a_59d.txt` (removed 2026-12-12; kept copy `search/solutions/s131_p34_exactB34a_59.txt`; see realization/cleanup/METHODS.md) (110 digits) are explicit Runge-Kutta methods with 131 stages
and classical order 34 [N], built by the recipe 131 = 69 + 17 + 45; their accuracy is limited by the 80-digit seed
`s20_47_a`; `hpr.jl` converges quadratically at both zeros; the searches below 131 found no zero and exclude nothing.
Focus of this check: construction and precision. I did not edit the author's folder.

Labels: [X] exact (bitwise comparison of files, or exact statements about files and code); [N] numerical; [P] proved;
[H] heuristic; [Q] quoted (location given). Notation as in the author's notes (`realization/explicit34/NOTES.md`, first
lines): order p = K + e + 3; total = X1 + K + R0; K = 17: front of the first part (dense order K+1); e = 14: front of the
second part; X1: stages of the first part before its w1 marks; I = K - w1: chain length; R0: stages of the second part
before the chain; w2, l2: dimensions u_e, u_(e-1) of the second part before the chain. "Seed": the 47-stage order-20
method `s20_47_a` (`realization/moderate/explicit20b/methods/s20_47_a.txt` (removed 2026-12-12; kept copy `search/solutions/s47_p20_cgpt.txt`; see realization/cleanup/METHODS.md), 80 digits). gamma(t): density of the tree t;
Phi(t): elementary weight. Defect measures: "forest" = the measure of the project tool `forest_random.py` (defect divided by
the largest term |b_i v_i|); in my own tree test, "relative" = |gamma(t) Phi(t) - 1| and "scaled" = |Phi(t) - 1/gamma(t)| /
max(max_j |b_j g_j(t)|, 1/gamma(t)), g(t) the stage vector of t.

## Verdict

**Holds with corrections.** The tableaux are what the notes say they are, and the precision explanation is right; in
fact it can be acted on at once. Main results:

1. **Rebuild [X].** In a scratch copy of the author's workstation folder, using only files that are in the repository
   (`explicit34/data/B34a.zeros_final.jsonl`, `k17T1.json`, `explicit20to22/data/openings.json`, the seed file),
   `hpr.jl` + `build12d.py` (as in `postX.sh`) reproduce `data/B34a_1.json` and `data/B34a_59.json` bit for bit (md5
   89057d70..., 31706cab...) and **tableaux whose data lines are identical to the stored files** (md5 of the non-comment
   lines d388f94e..., 150bcd72...); the build logs agree line for line.
2. **Bookkeeping [X].** 131 = 69 + 17 + 45 holds in the tableau itself (Sec. 2), and the recipe satisfies every
   constraint of R Sec. 1 (`realization/recipe_enum/NOTES.md`), with w1 = K - q/2 = 7 (tight).
3. **Precision [N].** The seed explanation is confirmed by experiment. The seed can be regenerated from the committed data
   of `explicit20b` with 110 digits in a few seconds (its defects drop from 3.0e-68 to 1.4e-96); rebuilding the two
   131-stage methods with it (same zeros, same first part, nothing else changed) **lowers the forest defects through order
   34 from 1.3e-48 to 9.5e-76 (zero 1) and from 5.3e-45 to 1.6e-72 (zero 59)**; order 35 still fails (5.2e-13, 4.2e-14).
   The improved tableaux are stored in `methods/` (Sec. 3). Neither a refinement of `k17T1` nor the B34s problem is needed
   for more digits (correction 3).
4. **Newton [N].** Both zeros are regular: the 20 equations have a 20 x 57 Jacobian of full rank 20 (exact Jacobian in
   1200-bit arithmetic, smallest scaled singular value 1.2e-5 and 6.9e-5), and Newton's method with this Jacobian
   converges quadratically. But `hpr.jl` itself is a chord iteration with a double-precision Jacobian and converges
   linearly (factor about 1e-11 per iteration), not quadratically (correction 1).
5. **Own tree test [N]** (`treetest.jl`, 488 trees through order 34 per tableau, 1024-bit arithmetic on the stored
   decimals): order 34 holds to the stored accuracy and order 35 fails, for the stored and for the improved tableaux (Sec. 5).
6. **Searches below 131.** The wording is mostly at the right strength ("nothing is excluded"), but two statements about
   the TEPu searches (130 stages) say more than the logs show, and one contradicts the search counters (correction 4).

### Numbered corrections (for `realization/explicit34/NOTES.md` and the method headers)

1. **"converges quadratically" (Summary item 1; Log 21:46 and zero 59).** `hpr.jl` applies the pseudo-inverse of a
   double-precision Jacobian (recomputed at iterations 1, 6, 11, 16) to BigFloat residuals: a chord iteration. The
   residuals 4.8e-15, 5.6e-61, 5.9e-102 at iterations 1, 5, 9 (zero 1) and 1.3e-14, 9.8e-61, 1.3e-104 (zero 59) mean a
   reduction by about 1e-10 to 1e-11.5 per iteration, i.e. fast **linear** convergence [X, from the logs and the code].
   Suggested wording: "the chord iteration of `hpr.jl` converges linearly with ratio about 1e-11; Newton's method with the
   exact Jacobian converges quadratically (check B: 4.9e-15, 5.3e-29, 3.4e-52, 1.6e-100, 2.6e-195 at zero 1); the 20
   equations are independent (rank 20)". The regularity of the zeros, which is what matters, is confirmed.
2. **Seed defect range and the amplification (Summary item 1, Log, method headers).** `logs/forest_s47seed.log` gives
   2.5e-74 (order 2) to 3.0e-68 (order 17) at orders 2-20, not "1e-68 to 3e-70" [X, from the log]. "Amplified by the
   coefficients (2e30)" is a heuristic [H]: the observed factor from seed defect to method defect is about 1e20 for zero 1
   (max |a| 2.3e30) and about 1e23 for zero 59 (max |a| only 9.0e28), and it is the same with the 110-digit seed
   (1.4e-96 -> 9.5e-76 and 1.6e-72). So the seed error propagates linearly with a fixed factor, but that factor is not the
   size of the coefficients.
3. **Open, first item ("a version with more digits needs either the B34s problem solved, or the seed `s20_47_a` and then
   `k17T1` refined to more digits").** Neither is needed. (a) The equations of the K = 17 first part do not contain the
   seed's numbers: `fp6.jl` builds U0 from the order q = 20 only (`seedU`), and the seed's nodes and weights in
   `pr_s47_p20_cb.txt` enter only the quadratic conditions, of which there are none for K = 17 [X, code; 41 linear
   equations in `explicit33/logs/pf17_hpz8.log` [Q]]; `k17T1` is refined to 2.4e-110 already. (b) The seed is rebuilt with
   110 digits by `build_n.py` from committed files (Sec. 3). The resulting tableaux (`methods/*_seed110.txt` here) have
   defects 1e-72 to 1e-76, comparable to the order-32/33 methods. I suggest that the author or the supervisor replace or
   supplement the stored tableaux with these (and the seed with 110 digits), after checker A has seen them.
4. **TEPu searches (Summary item 2; Log 01:00; table "Searches without a zero", row E34u/E34v/E34s; last paragraph of that
   section).** The notes say that points solving groups 3-4 "fail the rank test", that "no point [was] kept beyond group
   2", and conclude "the TEPu equations have rank below the count there, at least at the points found [N]". The status
   lines contradict this [X, from `logs/search_logs_heads_and_tails.txt` and the code of `popoe.jl`]: in `popoe.jl` a
   solved group counts in "ok" only after the acceptance test (`good = sv[4][GI[g]] > 1e-7 && (g == nG || cplx(P, z) ==
   0)`), and is then added to the next pool. The "ok" entries from pool 2 to group 3 are 116, 84, 25 (E34u, three
   processes), 123 (E34v), 82 (E34s), and from pool 3 to group 4 they are 1 and 1 (the two E34u processes). So points solving
   groups 1-3 (and twice groups 1-4) **passed** the rank test and entered the pools; pool 3 was empty at the end because
   pool points are dropped after TMAX tries (`filter!(p -> p.tries < TMAX, a)`), here after about 7,000 tries from pool 3
   without reaching group 5. Where a solution was rejected, the counters cannot tell the singular-value test from the
   complex-node test. Also "reaches group 3 only through its Newton-path solver" is not quite right (lm 9 of 16,842 tries,
   path 116 of 16,865, one E34u process). Suggested wording: "groups 1-3 solved and kept many times, groups 1-4 twice; group 5
   never (best 2e-3); the reason is not known". The statement about rank deficiency should be removed or relabeled [H]
   (the chain zeros with coinciding nodes, Log 22:00, are a separate observation and are not affected).
5. **"Below 131: no zero." (Summary item 2, bold heading).** Read alone it sounds like an exclusion. Suggested: "Below
   131: no zero found [N]". The rest of item 2 ("nothing is excluded", "no positive control") is at the right strength.
6. **Open, last item ("The counts 127-130 all need a second part (TEPEq, TEPEt, TEPu) that has never given a zero").** The
   list is incomplete: `recipe_enum/logs/enum2_all.log` (order 34) also has 127-129 recipes with other second parts that
   were not searched here, e.g. 128 = 55 + 15 + 58 (first part from `s39_p18` with K = 15, w1 = 6, the type of the built
   `k15_s39_1`; second part TEPEPt at e = 16, l2 = 0), 127 = 54 + 15 + 58 (pencil first part + TEPEPt), and at 129 the
   second parts TEPE, TEt, TEPEp with w2 = 6 [Q]. TEPEPt has never been programmed ("can be laid out by `layout` (never
   run)", `recipe_enum/NOTES.md` near line 433 [Q]). Suggested: "the counts 127-130 need second parts that have never given
   a zero; of these, TEPEq, TEPEt and TEPu were searched here; TEPEPt (e = 16) and others were not". No count is affected.
7. (Minor) Search table and text: "TEPEt ... now failed at the same group" means the searches stalled there; "the searches
   stalled at the same group" avoids reading it as a proof of failure.

Remarks, not errors: (a) the relative errors |gamma Phi - 1| of the stored tableaux through order 34 reach 8e-29 (zero 1)
and 1e-23 (zero 59) on my random trees (the forest-type measures are 1e-48..1e-53 because they divide by the size of the
cancelling terms); with the 110-digit seed they are 2.5e-56 and 3.7e-50, comparable to the order-33 method (8e-53). (b) Not
in the author's folder: `explicit33/NOTES.md` calls the profile columns of `pr_s47_p20_cb.txt` unused "since v = 20",
while `recipe_enum/NOTES.md` Sec. 9.1 lists v = 10 for s47_p20; either way K = 17 <= 2v - 1 gives no quadratic conditions.

## 1. Rebuild with the author's pipeline [X]

Scratch copy of the author's programs (`*.jl`, `*.py`, `*.sh`, `tools/` of the workstation folder `rk_explicit34/w`;
`hpr.jl`, `redup.jl`, `build12d.py` have the same md5 as there) with data copied from the repository only: the zeros
(`B34a.zeros_final.jsonl`, renamed to `B34a.zeros.jsonl`), `k17T1.json`, `marks_k17T1.txt`, `pr_s47_p20_cb.txt` (from
`explicit33/data`), `openings.json` (`moderate/explicit20to22/data`; same md5 as the workstation copy), and the seed
`moderate/explicit20b/methods/s20_47_a.txt` (removed 2026-12-12; kept copy `search/solutions/s47_p20_cgpt.txt`; see realization/cleanup/METHODS.md) (md5 77241ff7..., the same as the author's `data/s47_p20_first.txt`).
`ws_scripts/rebuild.sh LINE data/s47_p20_first.txt TAG` runs `hpr.jl` (w = 0) and `build12d.py` as `postX.sh` does.

| zero | `hpr.jl` residuals at iterations 1, 5, 9 | high-precision JSON vs repository | tableau data lines vs `methods/` | build log |
|---|---|---|---|---|
| 1 | 4.8e-15, 5.6e-61, 5.9e-102 (as the author) | identical (md5 89057d70...) | identical (md5 d388f94e...) | identical |
| 59 | 1.3e-14, 9.8e-61, 1.3e-104 (as the author) | identical (md5 31706cab...) | identical (md5 150bcd72...) | - |

(My first launch failed because `data/openings.json` was missing in the scratch copy; the files listed above are all
that is needed besides the programs.) Logs: `logs/B34a_*.hp0.log`, `logs/B34a_*.buildd.log`.

## 2. Bookkeeping [X]

`bookkeeping.py` (own; logs `logs/bookkeeping_1d.log`, `_59d.log`) on the stored tableaux: strictly lower triangular, no
duplicate entries, 131 stages, 8196 / 8191 nonzero a, all 131 b nonzero, max |a| 2.29e30 / 9.0e28, max |b| 1.14e7 /
2.0e5, sum b - 1 = 1.3e-86 / -4.8e-86. No stage is unused (every stage has b_j != 0). 14 pairs of equal nodes, all with
different rows (as in earlier methods of this construction).

- Stages 1-47 = the seed: rows 1-47 equal a * (seed rows) to 4.8e-110 (relative), a = 0.48548 (zero 1), 0.48369 (zero 59),
  the join scaling (first entry of "marks" in the zero).
- Stage 48 = seed endpoint (node a); stages 49-69: the 21 first-part stages of `k17T1` (orders 12, 13 (2), 14 (3), 15 (4),
  16 (5), 17 (6) = 15 free stages and T_6..T_1); **X1 = 47 + 1 + 21 = 69**. Stages 70-76: the w1 = 7 marks (nodes a x_k,
  the six T marks and the first of the two last-mark candidates, `which` = 0). The marks stored in the zero equal a times
  the marks of `k17T1` to 1e-130.
- Stages 77-131: 55 = R0 + I with R0 = 45 (15 opening stages + 30 stages of orders 8, 9 (3), 10 (4), 11 (4), 12 (5),
  13 (6), 14 (7): the word TEPt of R's enumeration, w2 = 7, l2 = 0) and **I = 10** chain stages (10 entries of "x").
  K = w1 + I = 17. **Total 69 + 17 + 45 = 131; order K + e + 3 = 17 + 14 + 3 = 34.**
- Constraints of R Sec. 1 [Q, `recipe_enum/NOTES.md`]: w1 <= (K-2)/2 = 7.5, w1 <= K - q/2 = 7 (equality: the tight
  case), e = 14 <= K + 1, w2 = 7 <= (K+1)/2 = 9 and <= I - 1 = 9; X1 = 69 is the count for K = 17 on the 47-stage seed,
  and 131 is the "built first part" minimum that `enum2_all.log` lists at order 34. No quadratic conditions: v = 10 for
  s47_p20 (R Sec. 9.1), K = 17 <= 2v - 1.
- One side observation that already points to the seed: the row sums of stages 48-69 differ from a times the intended
  nodes by up to 3.4e-68 in the stored tableaux, and by 3.2e-94 after the rebuild with the 110-digit seed
  (`logs/bookkeeping_1d_seed110.log`).

## 3. Precision: the seed with 110 digits and the rebuilt methods [N]

*Seed.* The workstation folder of `explicit20b` (programs + data; the three data files used have the same md5 as in the
repository) was copied; `build_n_dig.py` = `build_n.py` with `mp.dps` and the number of written digits taken from the
environment (two-line change, `ws_scripts/`). Command: `build_n_dig.py data/s20_47_e2_1.json
data/s20_47_e2_1.first.json:data/s20_47_e2_B.seed OUT` (as in `explicit20b/NOTES.md` Sec. 7).

| run | relation to `s20_47_a.txt` (removed 2026-12-12; kept copy `search/solutions/s47_p20_cgpt.txt`; see realization/cleanup/METHODS.md) | forest (seed 4711, 200 digits): orders 1-20 / 21 |
|---|---|---|
| dps 112, 80 digits | identical file (positive control of the procedure) | 3.0e-68 / 0.18 (as `logs/forest_s47seed.log`) |
| dps 112, 110 digits (`methods/s20_47_a_110d.txt` (removed 2026-12-12; kept copy `search/solutions/s47_p20_cgpt.txt`; see realization/cleanup/METHODS.md)) | same method: entries agree to 4.8e-80; 3 extra entries of size <= 1e-104 (rounding noise of structural zeros) | **1.4e-96** / 0.18 |
| dps 130, 120 digits | another member of the seed family: the free split of the repeated-node stages of its second part is chosen differently at higher precision (rho entries 12-15 differ) | 3.2e-107 / 0.043 |
| dps 150, 140 digits | another member (same reason) | 2.7e-111 / 0.020 |

*131-stage methods.* `build12d.py` with the same `B34a_1.json` / `B34a_59.json` and `k17T1.json` and only the seed file
changed (`ws_scripts/reseed.sh`); tests with the author's tools, own tree test in Sec. 5.

| tableau | forest (seed 4711, 160 digits): through 34 / at 35 | series (`series_test_dps.py`, 160 digits), systems 1-3: through 34 / at 35 |
|---|---|---|
| stored `erk34_131_B34a_1d` (author's logs) | 1.3e-48 / 5.2e-13 | 6.2e-40, 3.8e-40, 3.6e-28 / 0.1, 1.4, 3.1e4 |
| zero 1, 110-digit seed (`search/solutions/s131_p34_exactB34a_1.txt`) | **9.5e-76** / 5.2e-13 | **6.1e-67, 8.1e-67, 1.4e-55** / 0.1, 1.4, 3.1e4 |
| zero 1, seed member dps 150 | 6.5e-75 / 5.2e-13 | - |
| stored `erk34_131_B34a_59d` (author's logs) | 5.3e-45 / 4.2e-14 | 7.4e-35, 6.2e-35, 3.4e-24 / 0.8, 2.3, 2.8e5 |
| zero 59, 110-digit seed (`search/solutions/s131_p34_exactB34a_59.txt`) | **1.6e-72** / 4.2e-14 | **2.2e-61, 3.1e-61, 7.1e-50** / 0.8, 2.3, 2.8e5 |
| zero 59, seed member dps 150 | 1.1e-72 / 4.2e-14 | - |

The improved tableaux differ from the stored ones by at most 4.8e-42 (zero 1) and 1.9e-43 (zero 59) in absolute value
(entries up to 2.3e30, 9.0e28; `ws_scripts/cmp_tab.py`): they are the same methods with more correct digits. The forest
defects of the stored methods are flat at about 1e-82 through order 16 and jump at order 17 to 1e-63..1e-48 (zero 1); with
the 110-digit seed the jump disappears through order 20 and the level through 34 is 1e-76. A seed member with defects
1e-111 gives no further gain (6.5e-75, 1.1e-72), so the remaining limit (1e-72..1e-76) is set elsewhere (110 written
digits with entries up to 1e30, the build precision dps 115, or the second-part data: "coefficient rows 2e-85" in the
build log), not by the seed [H]. **Conclusion [N]: the 80-digit seed was the limiting factor, as the author says.**

## 4. Newton's method with the exact Jacobian [N]

`newton_check.jl` (own; runs in the scratch copy, uses `redup.jl`/`dd.jl` for the equations): starts as `hpr.jl` (same
double-double LM start, same column weights max(0.2, |v|)), then computes the 20 x 57 Jacobian exactly in 1200-bit
arithmetic (ForwardDiff with BigFloat partials, same chunking as the author's `jaco`, but without the conversion to
Float64) and takes minimum-norm Newton steps. Control: the Jacobian agrees with central differences (h = 1e-60) to 1e-113.

| zero | max residual at Newton iterations 0, 1, 2, 3, 4, 5 | singular values of the scaled Jacobian |
|---|---|---|
| 1 | 4.9e-15, 5.3e-29, 3.4e-52, 1.6e-100, 2.6e-195, below 1e-349 | 6.9e2 .. 1.2e-5, rank 20 |
| 59 | 1.3e-14, 2.7e-27, 7.2e-53, 3.7e-102, 5.6e-202, below 1e-349 | 1.8e3 .. 6.9e-5, rank 20 |

Quadratic convergence, and the 20 equations are independent at both zeros (the author's double-precision singular values,
smallest 1e-5 and 7e-5, agree). "Below 1e-349" = below 2^-1160, where the script stops (printed as 0 after conversion to
Float64). Logs `logs/newton_1.log`, `newton_59.log`.

## 5. Own tree test [N]

`treetest.jl` (own, Julia, 1024-bit BigFloat; decimals parsed exactly into BigFloat): for every order n = 1..36 the bush
tree [tau^(n-1)] and the tall tree, and 60 random trees for each order 28-36 (random parent arrays with a random window,
so the shapes range from tall to bushy; not a uniform sample); per tableau 488 trees through order 34. Positive controls:
RK4 (orders 1-4 exact to the 84 written digits, order 5 fails; `controls/rk4.txt`) and the checked order-33 method
`search/solutions/s122_p33_exactA33t_1.txt` (through 33: relative 8.1e-53, scaled 3.2e-77; order 34 fails).
Summary (`summarize_trees.py`, `logs/tree_summary.log`):

| tableau | through order 34: largest relative / scaled | order 35, largest relative: bush / tall / random |
|---|---|---|
| stored 1d | 8.1e-29 / 1.5e-53 | 1.4e-16 / 2.4e23 / 3.7e13 |
| stored 59d | 1.0e-23 / 8.9e-52 | 9.1e-16 / 2.9e24 / 2.9e24 |
| 1d, 110-digit seed | 2.5e-56 / 4.1e-80 | 1.4e-16 / 2.4e23 / 3.7e13 |
| 59d, 110-digit seed | 3.7e-50 / 2.3e-78 | 9.1e-16 / 2.9e24 / 2.9e24 |

So all four tableaux have order 34 to the accuracy of their digits and do not have order 35, in agreement with the
author's tools.

## 6. Searches below 131 (wording) [Q, X]

Read: Summary item 2-3, Log, the table "Searches without a zero" and the paragraph after it, Open; the status lines in
`logs/search_logs_heads_and_tails.txt`; the acceptance and pool code of `popoe.jl` (workstation copy). Findings in
corrections 4-7. Statements found at the right strength: "nothing is excluded", "no positive control" for l2 = 1, the [H]
labels on the structural explanations of the stalls, "may have only degenerate zeros ... [H]". The counts quoted for
TEPEt/TEPEq (groups 1-3 solved and kept, group 4 never; best 2e-4, 3e-4, 4e-3 and 3e-5 .. 2e-8) agree with the status
lines (C34e1-3: ok to group 3 = 1, 10, 2; D34q1-4: 17, 29, 5, 4; group 4: 0) [X]. I did not rerun any search and did not
check the chain-rank statements (`chkchain.jl`).

## 7. Files, reproduction, resources

| file | what |
|---|---|
| `treetest.jl`, `summarize_trees.py` | own tree test (Sec. 5) and its summary |
| `bookkeeping.py` | structure and block bookkeeping (Sec. 2) |
| `newton_check.jl` | Newton with the exact BigFloat Jacobian (Sec. 4); needs the author's `redup.jl`, `dd.jl` |
| `ws_scripts/` | workstation scripts: `rebuild.sh` (Sec. 1), `seeds.sh`, `seeds2.sh`, `build_n_dig.py` (Sec. 3, seed), `reseed.sh` (Sec. 3, methods), `trees.sh`, `trees2.sh`, `cmp_tab.py` |
| `search/solutions/s131_p34_exactB34a_1.txt`, `search/solutions/s131_p34_exactB34a_59.txt` | the two methods rebuilt with the 110-digit seed (defects 9.5e-76, 1.6e-72) |
| `methods/s20_47_a_110d.txt` (removed 2026-12-12; kept copy `search/solutions/s47_p20_cgpt.txt`; see realization/cleanup/METHODS.md) | the seed `s20_47_a` with 110 digits (defects 1.4e-96) |
| `controls/rk4.txt` | positive control of `treetest.jl` |
| `logs/` | all logs named above |

Workstation folder `rk_chk34b` (`w/` = scratch copy of the author's programs, `s20/` = copy of the `explicit20b` folder),
one process per core, 16 GB cap each (`systemd-run --scope -p MemoryMax=16G`); every step took under 6
minutes (forest tests about 5 minutes, Newton check about 5 minutes, tree tests about 3 minutes per tableau). All jobs have
ended; PIDs in `rk_chk34b/pids.txt`. Laptop: only `bookkeeping.py` (about 10 s) and the RK4 control.

Not done: existence of exact methods near these decimals (not claimed by the author); the series test with new random
systems and ODE integrations (checker A's or earlier checks' approach); the k17S / B34s part.
