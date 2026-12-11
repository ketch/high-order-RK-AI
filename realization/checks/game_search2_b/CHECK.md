# Independent check B of `realization/game_search2/NOTES.md`

Date: 2026-12-11. Checker B (one AI agent). Not peer reviewed. Labels: [P] proved (short argument here),
[M] exact computation modulo the prime P = 2147483579 (a statement about objects over F_P, not over Q or R),
[N] numerical (mpmath, 130 digits; rank from a gap), [Q] quoted, [H] hypothesis.
All computation on the workstation (folder `~/rk_chk_gs2_b`, cores 48 and 49, one single-threaded process per
core, memory cap 16 GB each; peak use well below 1 GB). Logs are in `logs/`.

**Verdict: holds with corrections.** Every stored play I tested satisfies what the notes say about it, the joined
tableaux are ordinary tableaux of the stated linear order (modulo P), and the finish-end plays and the stage-11
rank-drop claim are reproduced by my own code. The corrections (Section 5) concern a row of the results table
(k = 14-16 is off by one), the range "3 to 8" (it is 2 to 8), the description of two diagnostic logs (they do not
say "degree 0 for all"), an unlogged count ("37 dead ends"), and the statement "the opening gains 2 stages up to
k = 10" (the table shows 1).

## 0. Programs (all mine except `join_b_dump.py`)

- `verify_c.py`: reads (k, A, nodes, eta) of a stored system and nothing else, written from the definition in
  `../../growth_measure/NOTES.md`, Section 1. Checks A strictly lower triangular and A eta = C eta; builds
  V_j = span{(w(A,C)eta, w(J,t)1) : |w| <= j} level by level (python-flint `nmod_mat` for rref and rank);
  admissible at j iff rank V_j = rank of the vector part; dim E_j; d_j = dim E_j - (j+1); F_j = {x : (x,0) in V_j}
  and the order h_m of stage m = the largest j at which m is not a pivot of F_j (stage order); it asserts that
  these j form an interval, that d_j = #{m : h_m < j}, and compares the h_m with the stored orders.
- `controls_c.py` (`logs/controls.log`): positive controls are `game_search/res/s7_B20.json` and `s8_B20.json`
  (17 and 21 stages, checked twice before) and `wm13.json`; negative controls are the same systems declared at k+1,
  two systems per file with one entry of A changed (node re-solved so that A eta = C eta still holds) and one with
  the last node changed. All positives pass; all 12 negatives are rejected as inadmissible.
- `scale_c.py`: t -> alpha t (A -> alpha A, nodes -> alpha nodes), my own version of `scale.py`.
- `join_b_dump.py`: `../game_search_b/join_b.py` (the construction of Theorem 2 as written by the earlier checker B)
  unchanged, except that it writes the joined (A, b, c, z) to a JSON file. The construction is the author's tool;
  the *test* of its output is `linchk.py`.
- `linchk.py`: independent test of a joined tableau. It checks z_s != 0 for all s, A z = C z, forms the ordinary
  tableau A' = Z^-1 A Z, b' = b Z (Z = diag z), checks A' strictly lower triangular and A'1 = c, and then tests the
  caterpillar conditions b' w(A', C) 1 = int_0^1 w(J,t)1 for all words of length <= p-1 by a meet-in-the-middle
  bilinear form: row pairs (b' u(A',C), q_u) with q_(uA) = J* q_u (J* g = int_s^1 g), q_(uC) = t q_u, for |u| <= a,
  against column pairs (v 1, v(J,t)1) for |v| <= p-1-a; the form r.x - int_0^1 q f must vanish on the two bases. The
  same test with a + b = p must not vanish (order exactly p). It also evaluates random words directly (matrix-vector
  products, exact value of the integral). Controls: classical RK4 (passes with order exactly 4) and a joined tableau
  with one entry of b changed (fails at many words).
- `endc.py`: the finish end of a stored method in mpmath (130 digits), written from the definitions, not from
  `play.py`. Ranks by column-pivoted Gram-Schmidt (largest residual first, two projections); every rank decision
  prints the smallest accepted and the largest rejected relative residual. It computes the d-sequence; the orders h_m
  (pivots of F_j in stage order); U_j(m) = {q : (x, q) in V_j, x_1 = ... = x_m = 0} (the annihilator of M_j(m) when the
  end is admissible at j; short argument: rows supported on stages <= m restrict to the functionals of E_j that vanish
  on K_m = {x in E_j : x_1..x_m = 0}, and those of the form nu o p are the annihilator of p(K_m)); useful levels; and
  the rank-drop locus of X(y) = J U_(H-1)(m) + (t-y) U_(H-1)(m) (fresh node), optionally with the rows U_(Lc-1)(m),
  as the real roots common to det(L X(y) R) for two independent random pairs (L, R), each confirmed by a rank
  computation at the root.

## 1. The stored plays of the warm-started beam [M] (claim 1)

All 41 stored systems `res/w8.json`, `w9.json`, `w10*.json`, `wr10_*.json`, `wm*.json` pass every test of
`verify_c.py` (`logs/verify_modp.log`): A strictly lower triangular, A eta = C eta, admissible at every j <= k,
**dim E_k = number of stages**, stored orders equal the recomputed h_m, and d_j = #{m : h_m < j}. No entry of eta is
zero in any of them (so each can be the first part of a join without repair). The files in the repository are
identical to those on the workstation (`res2/`, md5 of two files compared).

| k | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 | 16 | 17 | 18 | 19 | 20 | 21 | 24 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| least stored, = dim E_k = stages [M] | 20 | 24 | 28 | 33 | 38 | 43 | 48 | 54 | 59 | 66 | 72 | 79 | 85 | 93 | 114 |
| file | w8 | w9 | w10_s3_B20 (and 9 others) | wm11_B60 | wm12_B60 | wm13, wm13_B60 | wm14_B120 | wm15_B60 | wm16_B60, wm16_B120 | wm17, wm17_B60 | wm18, wm18_B60 | wm19 | wm20, wm20_B60 | wm21 | wm24 |

This includes k = 13, 16 and 20, as asked. The other files also agree with the notes: B = 20 gives 34, 39, 43, 49,
55, 61 at k = 11-16; B = 120 gives 44 at k = 13. At k = 10: 28 for seed 1, for seeds 3-9 at B = 20 (seed 2: 29), and
for seeds 10 and 13 at B = 60 (seeds 11, 12: 29); rational mode (`wr10_*`) 29. All as stated.

The d-sequences printed in Section 3 of the notes agree with the recomputed ones (k = 10: `w10_s3_B20`; k = 14, 49
stages: `wm14`; k = 16: `wm16_B60`; k = 20: `wm20`), and so do the per-order counts at k = 16
(1,1,1,2,2,2,2,3,4,4,4,4,4,4,4) and k = 20 (1,1,1,2,2,2,2,3,3,3,5,5,4,4,5,5,5,5,6). The move counts at k = 16 (8 fresh
single stages, 10 special, 3 repeated-node, 7 layers) agree with the move log of `wm16_B60.json`. The transferred
quintic root is a root: 216k0^5 - 738k0^4 + 723k0^3 + 72k0^2 - 346k0 + 48 = 0 mod P for k0 = 516618248 [M].

**What these numbers are.** Upper bounds on N(k) for systems over F_P [M]. Except at k = 8, 9, 10 (lifted by the author
[X], not checked by me) nothing here says that a real system with these counts exists. I did not check the lifts
(Section 4 of the notes).

## 2. The joined tableaux for linear problems [M] (claim 2)

**Scaling [P].** For alpha != 0 the system (alpha A, alpha C, eta) is admissible at k iff (A, C, eta) is, with the
same dim E_j. Proof: w(alpha A, alpha C) eta = alpha^|w| w(A,C) eta, and w(J,t)1 = kappa_w t^|w| is homogeneous of
degree |w|. A relation sum a_w alpha^|w| w(A,C) eta = 0 gives, by admissibility of the original,
sum a_w alpha^|w| kappa_w t^|w| = 0, i.e. sum_(|w|=d) a_w kappa_w = 0 for each degree d, i.e. sum a_w w(J,t)1 = 0;
and conversely. A eta = C eta is multiplied by alpha. So the scaling is legitimate; `verify_c.py` confirms it on all 9
scaled parts used below (`logs/joins_c.log`). Scaling is only a device to separate the nodes of the two parts (both
contain the opening's nodes 0 and 1, so the reflected second part shares a node with the first part); the joined
tableau is then tested directly, so the argument of the joining theorem is not needed for the statements below.

**Joins tested** (parts scaled by 7919 and 104729 as in the notes, with my `scale_c.py`; `logs/joins_c.log`):

| order p | first + second | stages | z zero entries | linchk: all words <= p-1 | some word of length p fails | random words p-1 / p |
|---|---|---|---|---|---|---|
| 25 | w10_s3_B20 + wm13 | **71** | none | holds | yes | 0/100 fail, 100/100 fail |
| 27 | wm12_B60 + wm13 | **81** | none | holds | yes | 0/100, 100/100 |
| 32 | wm14_B120 + wm16_B60 | **107** | none | holds | yes | 0/100, 100/100 |
| 32 | same parts, scaled by 3 and 5 | **107** | none | holds | yes | 0/100, 100/100 |
| 42 | wm20 + wm20 | **170** | none | holds | yes | 0/100, 100/100 |

In all five the joined system has z without zero entries, so after Z = diag(z) it is an **ordinary explicit tableau**
(A' strictly lower triangular, c = A'1) with exactly N(e) + N(e') stages, satisfying all caterpillar conditions of
length <= p-1 and not all of length p [M]. The second order-32 join (alphas 3 and 5) shows that the count does not
depend on the particular scaling. The author's join logs (`../../game_search2/logs/joins*.log`) agree with the other
counts of the table in Section 5 of the notes (61, 66, 76, 86, 91, 96, 102, 113, 118, 125, 131, 144, 157 at orders
23, 24, 26, 28-31, 33-36, 38, 40), and the arithmetic N(e) + N(e') with the N of Section 1 gives every entry.

**What this establishes, and what it does not.**
- These are bounds for **linear problems only** (the caterpillar conditions, i.e. y' = M(t)y), not for all trees.
  The comparison with the record methods (83, 88, 94, 100, 107, 118 at orders 27-32) is between different problems.
- They hold **modulo P only**. A tableau over F_P satisfying these conditions does not imply a real one. A real tableau
  would follow from real (characteristic-0) versions of both parts (then the same construction applies, with distinct
  nodes after scaling and z_s != 0 to be rechecked). Only k <= 10 is lifted (and not by me); every join in the table
  uses at least one part with k >= 11, so **none of the joined counts is established over R.**

## 3. The plays of the finish ends [N] (claim 3)

`endc.py` on the stored record methods (`logs/end20.log`, `end23.log`, `end30.log`, `end32_t-30.log`, `end32_t-40.log`,
`end32_t-45.log`, `end32_orders.log`; file paths from `../../end_profiles/list.txt`):

| order | d_1 .. d_K (finish end) | smallest accepted / largest rejected relative residual |
|---|---|---|
| 20 (K = 10) | 0 1 2 3 5 7 9 11 14 19 | 1.1e-11 / 3.7e-64 |
| 23 (K = 11) | 0 1 2 3 5 7 9 11 14 18 23 | 1.9e-12 / 1.1e-56 |
| 30 (K = 15) | 0 1 2 3 5 7 9 11 14 18 22 26 31 37 44 | 3.6e-33 / 3.1e-48 |
| 32 (K = 16) | 0 1 2 3 5 7 9 11 14 18 22 26 31 37 44 53 | 2.0e-28 / 7.4e-49 |

These equal the d-sequences of `../../end_profiles/NOTES.md` and those stated in the notes. At order 32 the result is
the same with thresholds 1e-30, 1e-40 and 1e-45. At order 30, d_15 = 44 rests on a direction of relative size 3.6e-33,
so a threshold of 1e-30 gives 43; this agrees with the notes' remark on their 100-digit run. The order-30 file has
80 digits and the order-32 file 110, so these values stay [N] and keep the caveats of `../../end_profiles/NOTES.md`
(bracketed entries); my pivoted Gram-Schmidt sees a gap of about 15 (order 30) and 20 (order 32) decades at the last
level.

**Stage listing.** For orders 20 and 23, my orders, node classes and useful levels of stages 1-28 (1-25 at order 23)
agree with every entry of the listing "The first 26 stages" in Section 1 of the notes (I did not recompute the
"special node" marks except for stage 11). At order 32 the first 28 stages (`logs/end32_orders.log`) agree with the
listing too: as order 23 up to stage 13, then the pairs of order 20 (stage 14 repeats the node of stage 12, stage 15
that of stage 13), 16:8 [7-8], 17:9 [7-9], 18-19: 9 [8-9], 20:10 [8-10], 21-23: 10 [9-10], 24:11 [9-11], 25, 26: 11
[10-11]. (At order 32 the row-pivot decisions for F_j had their smallest accepted value 2.7e-20 against 1e-75 rejected,
with the threshold at 1e-20; the counts of pivots are asserted to equal d_j at every level, so no pivot was lost.) U_8 = 0 after stage 20 and U_9 = 0 after stage 24 at order 20
(d_8 = 11, d_9 = 14) [N]. Stages per order: order 32 gives 1,1,1,2,2,2,2,3,4,4,4 for orders 1-11, as stated; at
order 20 (K = 10) the last order is distorted by the end (1,1,1,2,2,2,2,3,5 for orders 1-9), so that sentence refers to
the larger orders. u_7, u_8, u_9 = 2, 5, 8 after stage 15 at order 20, as stated in Section 3.

## 4. The diagnosis (claim 4)

**The stage-11 claim, numerically [N]** (`logs/end20.log`, order-20 finish end, state after stage 10, H = 7):
- u_5 = 1 after stage 10 and after stage 11; U_5 = 0 after stage 12; stage 11 has order 7 and is useful only at
  levels 6 and 7. Node of stage 11: 1.55659498713719 (a node not used before).
- Lc = 0: generic rank of X(y) is 7 (dim U_6(10) = 4, 8 rows in P_7). The rank drops (to 6) exactly at three real
  points: y = 0, y = -0.12180793 (the node of stage 10) and y = 1.5565949871; no non-real common root. Gap at the
  roots: accepted >= 2.7e-3, rejected <= 1.2e-73.
- Lc = 6 (rows U_5(10) added, dim 1): generic rank 7, and the **only** drop (to 6) is at y = 1.5565949871 (no other real
  or non-real common root). So both claims of item 1 of Section 2 hold [N]. Since the generic ranks with and without
  U_5 are equal (7), U_5 lies in X(y) for generic y; at y = 0 and at the node of stage 10 it leaves the rank-6 space
  X(y), at 1.5566 it does not. That is a single extra condition on the state, which supports calling it a
  coincidence. The same holds at order 23 (stage 11, node 1.4147668921, the only drop with Lc = 6;
  `logs/end23.log`).

**Critical reading of the rest of Section 2.**
- The modular statements rest on the author's code (`tplay.py`, `tsolve.py`, `la.py`, `diag_*.py`). The logs do not
  fully support two sentences (corrections C3, C4 below): the functional of stage 8 *does* change the stage-11
  obstruction in `logs/dbg5.log`, and the node of stage 12 gives an inconclusive scan in `logs/ts8_20.log`, not degree 0.
- "37 dead ends at stage 11" has no stored log. I reran `diag_dfs.py` (copied unchanged, with the author's
  `env.py`, `env2.py`, `linalg.py`, `tplay.py` and `p20k8.json`; summary in `logs/diag_dfs_repl_summary.log`, the
  67 MB full log stays on the workstation). With seeds 1 and 2, each stopped by a 20-minute timeout, it reaches stage 10
  with the record's dims and signature (depth 7) and never gets past stage 11 [M]. The depth-first search backtracks
  over random fresh nodes at stage 10 and earlier, so the number of dead ends grows with the running time: 34 407 and
  35 347 dead ends at stage 11 (and 2 867, 2 945 at stage 10) in 20 minutes. So the qualitative statement is
  reproduced; the number 37 is not meaningful without the seed and a stopping rule. The search is not exhaustive (random
  fresh nodes), so "no continuation" is a statement about the candidates tried, not a proof.
- "The reason is the two coincidences, not the width of the beam" is an interpretation [H]: the pruned beams that found
  nothing (`logs/t8_B20.log`, `t8_B60.log`, `t9_B60.log`, all "no solution") and the template replay are consistent with
  it, but they do not exclude other obstructions or other routes to 20 stages at k = 8. The warm start that then finds
  20 at k = 8 is the stronger evidence that the opening is what the beam lacked.

## 5. Corrections

- **C1 (Section 0, table, row "least over the record finish ends").** With N = d_k + k + 1 and the end_profiles values
  d_14 = 37, d_15 = 44, d_16 = 53 (reproduced in Section 3 above), the entries at k = 14, 15, 16 are **52, 60, 70**, not
  51, 59, 69. (k = 8-13 are correct: 20, 24, 29, 34, 39, 45.) No conclusion changes.
- **C2 (Section 0, "drop by 3 to 8 stages at orders 32-42").** The drops against checker B's earlier joins are 4, 4, 8,
  3, 2, 3, 5 at orders 32, 34, 35, 36, 38, 40, 42; at order 38 it is 2 (146 -> 144). So "by 2 to 8".
- **C3 (Section 2, item 1, "The functionals of stages 4-10 ... do not change delta (degree 0) (`logs/dbg5.log`)").**
  The log says "param at step 4 func -> (8, 8) roots 2": step 4 is stage 8 (steps 0-6 are stages 2, 3, 4-5, 6-7, 8, 9,
  10, from the dims printed in the same log). So the functional of stage 8 changes delta (degree 8, 2 roots modulo P),
  like its node (degree 8, 4 roots). The functionals of stages 2, 4-5, 6-7, 9 and 10 give degree 0; for the functional
  of stage 3 and the node of stages 6-7 the reconstruction failed (no conclusion). This does not weaken the point of
  the section (the coincidence can be produced by a lookahead); it adds one more parameter that produces it.
- **C4 (Section 2, item 2, "no parameter of the three preceding moves changes this obstruction (degree 0 for all of
  them; `logs/ts8_20.log`)").** In that log the functionals of stages 11, 12, 13 (steps 7-9) give (0, 0), but the node
  of stage 12 (step 8) gives "None" in every scan, i.e. no result (too few evaluations, failed reconstruction, or the
  first 8 values all zero; `tsolve.py`, `scan`). The sentence should say: the functionals give degree 0; the scan over
  the node of stage 12 was inconclusive.
- **C5 (Section 2, "37 dead ends at stage 11 [M]").** No log; see Section 4. State the qualitative result (no
  continuation past stage 11 that keeps the record's dims and signature) and give the log, or drop the number.
- **C6 (Section 3, "[H] The opening gains 2 stages up to k = 10").** The table in the same section shows a gain of
  **1** stage at k = 8, 9, 10 (20, 24, 28 against 21, 25, 29). Unless another comparison is meant, "2" should be "1".
- Minor: the sentence "For orders 1-11, the record has 1,1,1,2,2,2,2,3,4,4,4 stages per order" holds for the larger
  orders (order 32 here); at order 20 the end gives 5 stages of order 9. Saying which play it is taken from would help.

## 6. Not checked

The lifts to K and L (Section 4 of the notes, [X]); the rank gaps quoted for `play.py` (my algorithm gives different,
also clean, gaps); the special-node marks of the stage listing other than stage 11; the k = 29 run (still running on
core 47 under the author's PID; I did not touch it).

## 7. Reproduce

In `~/rk_chk_gs2_b` on the workstation, with the venv of `~/rk_gamesearch2` (python-flint 0.9.0, mpmath 1.2.1):
`./run_verify.sh`, `./run_controls.sh` (Section 1), `./run_joins_c.sh` (Section 2), `./run_ends.sh a` and
`./run_ends.sh b` (Sections 3, 4), `repl/run_dfs.sh` (Section 4). The data files are copies of
`../../game_search2/res/w*.json`, `../../game_search/res/s7_B20.json`, `s8_B20.json` and the four method files.
