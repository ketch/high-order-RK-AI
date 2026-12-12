# How many levels can one equal-node pair lengthen an exact block?

Status: Checked twice (checks/pair_bound_a, checks/pair_bound_b); corrections applied 2026-12-12. The corrections are
marked "A-n" (`../checks/pair_bound_a/CHECK.md`, Section 8, item n) and "B-n" (`../checks/pair_bound_b/CHECK.md`,
Section 4).

Date: 2026-12-12. One AI agent; two independent AI checks; not peer reviewed, not formalized. Task (user's request):
bound the number of levels at which a single equal-node pair lengthens an exact block, to raise the lower constant for
all explicit methods.

Labels: [P] proved here by hand (proofs read line by line in both checks); [X] exact integer computation; [M] exact computation modulo the prime
P = 2147483579 (plays over Q reduced modulo P); [H] hypothesis or reading of data; [Q] quoted (place given).
[BC] = `../block_count/NOTES.md` (checked twice); [S2] = `../superlinear/step_two/NOTES.md`; [SL] = `../superlinear/PROOF.md`;
[GM] = `../growth_measure/NOTES.md`; [CD] = `../constants_diag/NOTES.md`.

**Notation** (as in [BC] and [S2] Section 1). Level k; U_j(s) = polynomials of degree <= j vanishing at 0 that are killed
by the functionals of the rows of order >= j on stages <= s; u_j(s) = dim U_j(s); h_s = order of stage s; kappa_k(s) =
u_(k+1)(s) - u_k(s) - 1. Alpha/beta/rho = order k / k+1 / >= k+2 at level k; *new* = cuts U_k; *down* = cuts U_(k+1)
but not U_k. Exact block (a, b] at level k with q new stages, operators S (from A) and tau (from D) on Q = Z_b/Z_a,
e in {0, 1} as in [BC]; dker = dim ker S; *deficiency* delta = kappa + e - dker >= 0 ([S2] Lemma 1); *excess* =
q - kappa - e = rank S - delta. G_c = eigenspace of tau for the D-entry c, m_c its dimension. An *equal-node pair* is
two stages s1 < s2 with the same node c (all pairs inside a node class); pi = sum_c floor(M_c/2) as in [BC]. A *chain
pair* has functionals psi o J (at s1) and psi (at s2). E_k = sum over the exact blocks of level k of max(0, excess).

## Summary

1. **Data [M]** (Section 1). In 64 stored one-end systems (the 62 of [BC] plus qr10, qr11), 1,488 equal-node stage
   pairs: **no pair is a pair of new rho stages in one exact block at more than one level**. 30 pairs are so at exactly
   one level, all with rank(S|G_c) = 1 (rank > 0 at every such level, none elsewhere); 27 of the 30 are at the top
   levels K-3, K-2 (stage orders capped at K), one at K-4 (wm38, level 34), the other two (s24 level 12, s29 level 11) have no excess. Only 3
   pair-levels carry excess, all in the one known excess block (wm38, level 35 = K-3). Interior blocks are far from
   saturation: for kappa >= 3 the deficiency delta is at least 1 in every interior block of the largest plays (mean
   1.9-7.2), so a block whose only repeated D-entry is one pair (rank 1) cannot have excess there (A-1).
2. **Structure [P]** (Section 2). (a) The levels at which a stage is new form an interval [L_s, h_s], and a stage is a
   down stage at most at one level: at L_s - 1 if the interval is nonempty and L_s >= 2, and at no level otherwise
   (A-6, B-6); kappa_k(a) = (new alphas of level k up to a) - (downs of level k up to a).
   (b) *Persistence lemma*: if an interval I of stages lies in an exact block at level k and in one at level k+1, it has
   the same new stages at both levels, and the subquotient of Q on I carries isomorphic operators (S, tau) at the two
   levels. Hence, if no other new stage of the block has the pair's D-entry c (B-6), the rank that the pair gives to S
   is the same at all consecutive levels at which the pair lies in a common exact block (1 at all of them for a chain
   pair). Excess is a property of the block: the block has excess at level j exactly when delta_j < rank S_B, and
   rank S_B counts all equal-node pairs of the block, whose contributions need not be level-independent (A-1, B-6).
   **When the pair is the only repeated D-entry of its block, whether the block has excess at a level depends only on
   the deficiency delta there** (excess iff delta = 0 for a chain pair). (c) At each such level kappa >= 1 and u >= 2
   before the pair; over w+1 consecutive levels this gives only w + 1 <= (h_(s1) - 3)/2 levels, an O(p) bound, not O(1).
   Checked on data: (a) on all 64 systems, (b) on all 870 common intervals of consecutive levels (invariants of
   (S, tau) equal at both levels) [M]; none of the 870 has rank S > 0, so the rank part of (b) has no positive control in
   data.
3. **Experiments [M, heuristic]** (Section 3). Inserting a chain pair after every stage of four stored plays
   (wm22, wm30 partly, mac20, s24; fresh, special and earlier nodes; 1,058 insertions) never gives a pair that is new
   as two rho stages at a common level. **These experiments could not have produced a candidate** (B-2): in all 1,058
   insertions the first inserted stage is rho-new at no level, and check B found U_(H-2)(a) = 0 (so the first stage,
   of order H, cannot be rho-new) for every feasible fresh-node chain pair in all states of four stored plays and in
   random plays [M, observation]. The insertion runs are therefore no evidence on whether one pair can lie in a common
   exact block at several levels. Greedy "highest order first" plays (K = 12..32, fresh, special and earlier nodes)
   have windows one level wide and give no candidate either; their chain pairs are of the same type, so this is weak
   evidence as well. A designed profile (u_j = 2, 4, 6, ..., kappa = 1 on a window) failed at its first step: a down
   stage at level j needs U_(j+1) != U_j + tU_j + JU_j, and the greedy prefix has equality there.
   **No example of excess at two levels for one pair was found; no proof of a bound either.** A useful search needs pairs
   whose first stage can be rho-new, i.e. pairs not built as one chain of two stages at a fresh node (for example
   equal-order pairs at an earlier node, like the data pairs, or non-adjacent pairs) (B-2).
4. **What a per-pair bound would give [X, conditional; P, conditional]** (Section 4). With the count of [BC] and a
   total-excess budget per end: (i) at orders 20-37 (the count is not run below 20) nothing, since even distinct nodes
   give the general count there (B-5) (only p = 38: 100 against 99); so no per-pair bound can raise the count at the
   orders of the record methods 33-37, and at 38 by at most 1 [X]. (ii) For methods with pi <= 10 (15) pairs and "each
   node value produces excess at <= L levels of each end" (B-6), order 100 gets 378, 374, 368 for L = 1, 2, 4 (376,
   370, 364 for pi = 15), between the general 351 and the distinct-node 388 [X, conditional on H_L and on A-6 of [BC],
   both for the class-minimal tableau, and on N_R <= N_0 + R, which is [X] wherever the DP uses it at p <= 300
   (Section 4.1)] (A-3, B-4).
   (iii) For all methods (pi <= n/2) under the same conditions, at every p = 38..100 all L give the general count; with
   L = 1 the first gain over the general count is at p = 106 (379 vs 378), there is none at 107, and there is a gain at
   every p = 108..119 (B-1); p = 120: 452 vs 446 (L = 1); p = 200: 954 (L = 1), 914 (L = 2), 890 = general for L >= 4;
   p = 300: 1738, 1670, 1566 for L = 1, 2, 4 against 1556 [X, conditional]. (iv) [P, conditional] If the total excess at
   each end of the minimal generalized tableau is o(p^2) (for example: every node class of that tableau produces excess
   at no more than L(p) = o(p^(1/2)) levels of each end) (A-4), then S(p) >= p^(3/2)/3 - o(p^(3/2)) for all explicit
   methods.
5. **Assessment [H].** The rank that a pair gives to S is level-independent (2b; no other new stage of the block with
   the same D-entry), so a per-pair bound can come from the
   deficiency (excess at a level needs rank S > delta, and in the interior of the largest plays every block with
   kappa >= 3 has delta >= 1, mean 2-7) or from a bound on the number of levels at which a pair lies in a common exact
   block (Lemma 4 gives O(h_(s1)); in all data and experiments it is at most 1) (B-7). The
   dimension count does not exclude Theta(k) levels for one pair (Section 3.3); the obstruction, if any, is structural
   (kappa = 1 with u >= 2 forces U_j to be nearly closed under t and J). I recommend a *deficiency lemma* (lower bounds
   on delta in interior blocks, or on the sum of delta over a level) as the next lever: it would act on distinct-node
   blocks as well, while a per-pair statement cannot change the count at orders 20-37 (B-5).

## 1. Data [M]

Programs (copies, not edits, of [BC] and its check A): `ops_base.py` = `../checks/block_count_a/lemD_ops.py`
(operators S, tau from (A, C, eta) on every exact block, with all fail-fast checks of Lemma D); `fromsys.py`, `linalg.py`,
`blocks.py`, `env.py` copied from `../block_count/`. New: `pairs.py` (per level: event of every stage, exact blocks,
rank(S|G_c) per node value; per pair: status of both stages at every level), `pair_intervals.py`, `rho_len.py`,
`satur.py`, `deficiency.py`, `persist_check.py`.

`pairs.py` also checks, on every stage of every system, that the new levels form an interval ending at min(h_s, K-2),
that a stage is down at most at one level, and that this level is L_s - 1 (Lemma 1 below). No check failed.

Results (`logs/pairs_all.log`, `logs/pairs_qr10_qr11.log`; the number-field plays qnf7, qnf7_test, qnf8 are skipped):

| | count |
|---|---|
| equal-node stage pairs (all pairs inside node classes) | 1,488 |
| pair-levels with both stages new rho stages | 40 |
| ... and in one exact block | 30 (30 pairs, one level each) |
| ... and rank(S on G_c) > 0 | 30 (all of them) |
| ... and block excess > 0 | 3 (wm38, level 35) |
| pairs with this at >= 2 levels | 0 |

Positions: 27 of the 30 are at levels K-3, K-2 (orders capped at K), one at K-4 (wm38, level 34); the two interior ones are adjacent stages with
equal orders (14, 14 at level 12 of s24; 13, 13 at level 11 of s29), each new at [h-2, h] only, so rho-new at one level.
Cut intervals of pairs (`logs/pair_intervals.log`, the 62 systems of [BC]): of the 560 pairs whose stages are both new somewhere, the overlap of
their rho-new levels is 0 for 522, 1 for 36, 2 for 2 (both at the top of wm38). Typical pair: orders (h, h+1), both down
at h-2, so the first stage is a beta where the second is a rho. Single stages are rho-new at up to 5 levels at K = 40
(`rho_len.py`, `logs/rho_len.log`: distribution 0:523, 1:363, 2:215, 3:125, 4:52, 5:5 over stages with 3 <= h_s <= K-3
in wm30-wm40, s29, mac29 (A-5)).

Saturation (`logs/satur.log`, all 62 systems of [BC]): saturated blocks (delta = 0) with kappa >= 2 occur only at
level 6 (kappa = 2, q = 2, the opening); with kappa = 1, 51 blocks. Deficiency by kappa in interior levels
(K - k >= 4) of wm30-wm36, s29, mac29 (`logs/deficiency_subset.log`): kappa = 3: 136 blocks, min delta 1, mean 1.93;
kappa = 5: min 2, mean 2.37; kappa >= 8 (21 blocks): min 3, mean 7.24 (A-5, B-3); no block with kappa >= 3 has
delta = 0.
[H] Reading: in these plays the excess route is closed in the interior by deficiency, not by the absence of pairs.
The plays are heuristic near-optimal constructions; they say nothing about all admissible systems.

## 2. Structure

**Lemma 1 (cut intervals) [P].** For a stage s >= 1 and a level j <= h_s: if s does not cut U_j, it does not cut
U_(j-1). Hence the levels at which s is new form an interval [L_s, h_s] (empty if s is an old alpha at h_s); s is a down
stage exactly at the level L_s - 1 if the interval is nonempty and L_s >= 2, and at no level otherwise (A-6); and with c_j(a) = number of stages 1..a new at level j,
u_j(a) = j - c_j(a) and

  kappa_j(a) = c_j(a) - c_(j+1)(a) = #{s <= a : h_s = j, L_s <= j} - #{s <= a : L_s = j+1}.

*Proof.* s cuts U_j iff nu_s|P_j is not in M_j(s-1), the span of the functionals (restricted to P_j) of the rows of
order >= j on stages < s ([GM] Lemma A). A row of order >= j has order >= j-1, so M_j(s-1)|P_(j-1) is contained in
M_(j-1)(s-1); if nu_s|P_j is in M_j(s-1), restriction gives nu_s|P_(j-1) in M_(j-1)(s-1). Down at j means cutting
U_(j+1) but not U_j, i.e. j+1 in [L_s, h_s] and j not, so j = L_s - 1. Every cut lowers u_j by exactly one ([GM]
Lemma A (i)), and u_j(0) = j (stage 0 is ev_0). The formula for kappa follows from the interval property. QED
(Checked on all stages of the 64 systems [M].)

**Lemma 2 (persistence) [P].** Let I = (a', b'] be an interval of stages contained in an exact block B of level k and in
an exact block B' of level k+1. Then (i) the stages of I that are new at level k are exactly those new at level k+1;
(ii) the subquotients Q_I = Z^(k)_(b')/Z^(k)_(a') at level k and Q'_I = Z^(k+1)_(b')/Z^(k+1)_(a') at level k+1, with the
operators induced by S and tau, are isomorphic (by truncation of the moment vectors).

*Proof.* (i) A stage of I new at k is not an alpha or beta at k (B is exact), so h_s >= k+2, and not of order k+2 (B' is
exact), so h_s >= k+3 and by Lemma 1 it is new at k+1. A stage of I new at k+1 but not at k would be down at k
(Lemma 1), which B excludes. (ii) Z^(k+1)_s = image of V_(k+1)(s) under (nu_1..nu_(k+1)) = W^(k)_s. In B the
inclusion gives the isomorphism iota: W^(k)_s/W^(k)_a -> Z^(k)_s/Z^(k)_a for every s in B ([S2] Section 1; Z and W
grow at the same stages), so iota induces rho: Q'_I = W^(k)_(b')/W^(k)_(a') -> Q_I, an isomorphism. S and tau preserve the
flags Q_s (for w in V_(k+1)(s), wA and wD lie in V_k(s)), so they act on the subquotients. For a class [z] in Q'_I pick
w in V_(k+2)(b') with (nu_1..nu_(k+1))(w) = z modulo Z^(k+1)_(a') (possible since B' is exact at level k+1). Then
rho S'[z] = [(nu_1..nu_k)(wA)]; and rho[z] = [(nu_1..nu_k)(w)], whose preimage under iota is [(nu_1..nu_(k+1))(w)]
(w is in V_(k+1)), so S rho[z] = [(nu_1..nu_k)(wA)] as well. The same computation with D gives rho tau' = tau rho. QED
(ii) uses only that B and B' are blocks (no new alpha and no down stage at the respective level); exactness is used in
(i) (A-7).
*Shorter proof of (ii) in the dual picture (check A, Section 3; A-7).* On Q_I* = U_k(a')/U_k(b'), the dual of Q_I, S
and tau are transposed to J* and t*: for f in U_k(a') write Jf = g + r with g in U_k(a'), r in U_(k+1)(b'), and set
J*[f] = [g] (t* in the same way with t). In a run without a new alpha of level k, U_k(a') cap U_(k+1)(s) = U_k(s) for
s >= a' (induction on s, using Lemma 1), and without down stages the cuts of U_k and U_(k+1) in (a', b'] coincide, so
the inclusion incl: U_k(a')/U_k(b') -> U_(k+1)(a')/U_(k+1)(b') is an isomorphism. Read at level k+1, the same
decomposition Jf = g + r holds (r is in U_(k+2)(b')), so the level-(k+1) operator sends incl[f] to incl[g]; the same for
t. Hence, for any polynomials f_i in U_k(a') whose classes form a basis of Q_I*, the matrices of (J*, t*) at the two levels are equal
in these bases; dualizing gives (ii). QED

**Corollary 3 [P].** Let s1 < s2 have the same D-entry c and be the only new stages with D-entry c in their common exact
block at each of the consecutive levels k, ..., k+m. Then rank(S on G_c) is the same (0 or 1) at all these levels; for a
chain pair it is 1 ([BC] Section 4). The block's excess at level j is rank S_B - delta_j(B), so **the block has excess
at level j exactly when delta_j(B) < rank S_B** (A-1, B-6). rank S_B counts all equal-node pairs of the block; the
pair's own contribution is level-independent and does not decay with j, but the contributions of other pairs of the
block need not be (they may lie in common exact blocks at some of the levels only). If the pair is the only repeated
D-entry of its block, rank S_B is the pair's rank (1 for a chain pair), and the block has excess exactly when delta_j = 0.
*Proof.* Apply Lemma 2 to I = (s1 - 1, s2]: the c-eigenspace of Q_I is spanned by the classes of the two stages, and
S x2 = lambda x1 in the block (x1, x2 the eigenvectors at s1, s2; [BC] Lemma D proof, step (i)) induces
S x2 = lambda x1 on Q_I with x1 != 0 there; so lambda != 0 in the block iff on Q_I, at every level. QED

**Lemma 4 [P].** If s1 < s2 (node c) are new rho stages in one exact block at each of the levels k, ..., k+w, and
a = s1 - 1, then kappa_j(a) >= 1 and u_j(a) >= 2 for these j, u_(k+w+1)(a) >= 2w + 4, and
w + 1 <= (h_(s1) - 3 - [c != 0])/2.
*Proof.* A block with kappa = 0 has q <= 1 ([S2] Lemma 2), and both stages cut U_j(a). u_(j+1) = u_j + kappa_j + 1.
The functional phi of s1 (order H = h_(s1) >= k+w+2) kills J U and (t - c) U for U = U_(H-1)(a), which contains
U_(k+w+1)(a) ([GM] Lemma A (ii); U_j(a) is contained in U_(j')(a) for j <= j'); phi != 0 on T_H, so
dim(JU + (t-c)U) <= H - 1. If c != 0, an element of U of least order of vanishing m at 0 gives (t - c)g of order m,
not in JU (orders >= m+1), so dim >= u + 1; in all cases dim >= u. QED
This is only an O(k) bound. A per-pair bound O(1) would need more than dimension counts (Section 3.3).

**Remark 5 [P].** U_(k+1)(s) contains U_k(s) + tU_k(s) + JU_k(s) ([S2] Section 1). A down stage of level k at a later
stage s' exists, as long as no stage between s and s' cuts U_k, only if U_(k+1)(s) is strictly larger (A-2), since its
functional kills U_k, JU_k and (t-y)U_k (with fresh node y; with an earlier node the condition is stronger) but not
U_(k+1); stages that cut neither space leave both unchanged. After a stage that cuts U_k, equality at s does not exclude
later down stages, and the condition must be read at the later stage. Independently of down stages, the inclusion gives:
kappa_k = 1 with u_k = 2 requires dim(U_k + tU_k + JU_k) <= u_(k+1) = 4 (A-2); examples: U_k = t^d(t-y)P_1 with
U_(k+1) = t^dP_3. Such near-closed spaces are what a
window of kappa = 1 levels needs (Section 3.3).

## 3. Constructions and experiments [M, heuristic]

### 3.1 Insertion into stored plays (`insert.py`; `logs/ws/ins_*.log`)
A stored play is replayed up to stage a, a chain pair (env.State.chain with m = 2; functionals psi o J, psi at one node,
orders H and >= H+1, every feasible H) is inserted, and the remaining stages are added again with their stored node,
order and functional. Lemma A conditions of later stages stay valid (available functionals only grow); the predecessor
rows of the re-added stages are taken from the original rows only, which reproduces the original rows on the original
stages, so later repeated-node conditions hold (`_pred_excl`). The whole system is then analyzed by `pairs.py` (all
fail-fast checks, admissibility at every level). Runs: wm22 (fresh nodes, all positions), wm30 (fresh, positions up to
42, stopped), mac20 (fresh and the last six earlier nodes, all positions), s24 (fresh and special nodes, all positions):
141 + 63 + 641 + 213 = 1,058 insertions; **in none are the two stages new rho stages at a common level**. But no
insertion could have given one (B-2): in all 1,058 the first inserted stage (order H) is rho-new at no level (its cut
interval is [H-1, H] or [H, H], or empty in 88 cases), and the second is rho-new at some level in 172 (check B,
Section 3.1) [M]. Check B also found, for every fresh-node chain pair (env.State.chain(y, 2, H)) that is feasible in
any state of the stored plays wm22, s24, mac20, s29 (757 combinations of state and H) or of random plays
(K = 10..20), that U_(H-2)(a) = 0, so the first stage cannot be rho-new (that needs a level j <= H-2 with
U_j(a) != 0); single stages in the same states do cut U_(H-2)(a) != 0 in 53 cases (control) [M, observation, no proof].
[H] So the obstruction is not only the narrow window of active levels of near-optimal plays (at a position a, the
levels below about H_max(a) - 2 are already dead, U_j(a) = 0): random plays, whose windows are not optimized, show the
same. These runs never reach the question of a pair in a common exact block at several levels and are no evidence on
it. A search that can answer it needs pairs whose first stage can be rho-new, i.e. pairs not of the
env.State.chain(y, 2, H) type: for example equal-order pairs at an earlier node (as the two interior data pairs of
Section 1), or non-adjacent pairs (B-2).

### 3.2 Greedy plays (`construct.py`; `logs/ws/con_*.log`, `conx_*.log`)
"Highest feasible order first" with generic functionals and fresh nodes; after every stage, chain pairs of every order
(fresh nodes; with --extra also special nodes and the last four earlier nodes) are tried, and a candidate needs both
stages new at >= 2 common rho levels. K = 12, 14 (laptop), 20, 24, 26, 30, 32: **no candidate**. These plays kill one
level at a time (window one level wide; trace in Section 3.3), so this is weak evidence. The pairs tried are chain
pairs as in 3.1; for those at fresh nodes the obstruction of 3.1 (first stage never rho-new) applies, and check B's
random-pair search with special nodes (K = 16) found no rho-new first stage either (B-2).

### 3.3 Designed profile and the dimension count (`profile.py`)
[H] A single chain pair in a common exact block at levels k..k+w with excess needs (Lemma 4, Corollary 3) kappa >= 1,
u >= 2 there, and for excess with kappa = 1, e = 0 nothing else new in the block. The chain's constraints (psi kills
J^2 U_(H-1) + J(t-y)U_(H-1) + (t-y)U_H, H = k+w+2) count about 2u_(H-1) + u_H <= H + 1 conditions with u_(H-1) >= 2w + 4,
which allows w up to about (k - 12)/5: **dimension counting does not exclude Theta(k) levels for one pair.**
`profile.py` tries to realize u_j = 2, 4, 6, ... (kappa = 1) from a greedy prefix with single-level stages (functional
killing U_(j+i-1)). It fails at the first step (K = 22, j = 16, w = 1): the greedy prefix has u_16 = 2, u_17 = 6 and
U_17 = U_16 + tU_16 + JU_16, so no down stage at level 16 exists (Remark 5). Realizing a near-closed U_j (Remark 5) needs
structured moves; not done.

### 3.4 Exact record tableaux
Not analyzed. The record methods of orders 33-38 are stored as 150-digit decimals of algebraic numbers, so a block
analysis would be numerical (rank decisions at about 1e-60); no rational record tableau exists in `search/solutions/`
(the rational files there are parallel-pipeline methods). By Section 4 (i), no per-pair statement could change the count
at orders 20-37 anyway (B-5), so I did not spend the time.

## 4. What a per-pair bound would give

### 4.1 The count with a total budget [X, conditional] (`budget_dp.py`; `logs/budget_table.log`, `logs/ws/budget_*.log`)
The count of [BC] 3.1 with the table N_R(g,h) = min(N_gen(g,h), N_0(g,h) + R) (N_gen = scenario stored, N_0 = bud0, both
from `../block_count/res/*_S80_K2500.json`, tables g + h <= 80). **Condition (A-3, B-4):** the DP gives valid lower
bounds only if a level with actual excess E is admitted, i.e. if N_R <= N_0 + R for every (g, h, R) the DP uses
(N_R <= N_gen holds since the budR count allows less than the general count). Evidence [X]: N_R = min(N_gen, N_0 + R)
for R = 1, 3, 10 (g + h <= 80) and R = 2, 5, 20 (g + h <= 40) ([BC] 3.1); check A: for R = 1, 2, 4-9, 11-40, 50, 60,
80, 100, 150 at all g + h <= 40 (check A, Section 6); check B: for R = 1..62 at g + h <= 40 and R = 0..62 at g = 2,
h <= 48, which covers every (g, h, R) the DP uses at p <= 300 (at levels k < 150 positive charges occur only inside
g + h <= 40, with charge <= 61, and at the ten pairs (2, 39..48), charge <= 29) (check B, Section 2.2). So the
condition is [X] wherever the DP uses it for the numbers below (p <= 300); it is not checked beyond. Each
transition at level k uses E = max(0, k - N_0(g,h)) units; per level E <= R_lev, per end sum E <= B_tot; DP over
(last increment, budget used). Controls [X]: B_tot = R_lev = 0 reproduces bud0, B_tot = R_lev = large reproduces the
general count, and R_lev = 3 with no total budget reproduces bud3, at every p = 20..400 (`budget_dp.py control`; 0
mismatches). Stage bounds are q + 1 + d_q + dh_(q-1) with the budget at each end (as in [BC]).

Hypothesis H_L [H]: every node value c (multiplicity M_c >= 2) has at most L levels of each end at which some exact block
with at least two new stages of D-entry c has q > kappa + e. Then E_tot <= L pi per end, since
E_k <= sum_B min(excess_B, pairs_B) and sum_B floor(m_(c,B)/2) <= floor(M_c/2).

The count is applied to the class-minimal generalized tableau (the reduction of `lem:min`), so H_L is needed for that
tableau, and the rows below are also conditional on A-6 of [BC] (every rule of the full count holds for the
class-minimal tableau) (B-4). The charge of the count beyond kappa + [X(b) != 0] is at most the excess, since the exact
e satisfies e <= [X(b) != 0] ([BC] B-2), so H_L bounds the count's charge too (check B, Section 1.6).

Methods with at most pi pairs, under H_L (B_tot = L pi, R_lev = pi) [X, conditional on H_L, A-6 of [BC] and the
condition above]:

| p | general | distinct | pi=3: L=1, 2, 4 | pi=5: L=1, 2, 4 | pi=10: L=1, 2, 4 | pi=15: L=1, 2, 4 | per level only ([BC]): pi=3, 5, 10, 15 |
|---|---|---|---|---|---|---|---|
| 38 | 99 | 100 | 99, 99, 99 | 99, 99, 99 | 99, 99, 99 | 99, 99, 99 | 99, 99, 99, 99 |
| 40 | 106 | 108 | 106, 106, 106 | 106, ... | 106, ... | 106, ... | 106, 106, 106, 106 |
| 60 | 178 | 187 | 185, 183, 181 | 183, 181, 179 | 181, 179, 178 | 181, 178, 178 | 181, 179, 178, 178 |
| 80 | 259 | 282 | 278, 275, 273 | 276, 273, 270 | 273, 270, 265 | 271, 267, 263 | 273, 269, 259, 259 |
| 100 | 351 | 388 | 384, 381, 378 | 382, 378, 374 | 378, 374, 368 | 376, 370, 364 | 374, 367, 354, 351 |

For p = 20..37 every column equals the general count (B-5) (`logs/budget_table.log`, all p = 20..100). The per-level
column reproduces [BC]'s rows (374, 367, 354 at p = 100 for pi = 3, 5, 10).

All methods (pi <= n/2) under H_L: least n with n >= S_lb(p; R_lev = n/2, B_tot = L n/2) (bisection; the predicate is
monotone in n) (`budget_dp.py general`) [X, conditional as above]:

| p | 38-100 (every p) | 106 | 120 | 150 | 200 | 300 |
|---|---|---|---|---|---|---|
| general count | as stored | 378 | 446 | 604 | 890 | 1556 |
| L = 1 | = general | 379 | 452 | 626 | 954 | 1738 |
| L = 2 | = general | 378 | 446 | 604 | 914 | 1670 |
| L = 4 | = general | 378 | 446 | 604 | 890 | 1566 |
| L = 8, 16 | = general (p = 40, 50, ..., 100) | - | 446 | 604 | 890 | 1556 |

(`logs/ws/budget_general.log`; 12 min, 0.23 GB for the eleven orders computed here, p = 40, 50, ..., 100, 120, 150,
200, 300. The values at the other p in 38-100 and the column 106 are from check B, Section 2.1
(`../checks/pair_bound_b/logs/`), for L = 1, 2, 4; "-" = not computed.) (B-1) Under H_1 the
first gain over the general count is at p = 106 (379 vs 378); there is none at p = 107, and there is a gain at every
p = 108..119 (for example 447 vs 441 at p = 119). Check B also found the least gains among the orders it computed at
p = 168 for L = 2 and p = 286 for L = 4 (not every order was computed, so these are not shown to be the first).

### 4.2 The constant under a total-excess bound [P, conditional]
**Proposition 6 [P, conditional on the hypothesis].** Suppose that at each end of every minimal generalized tableau of
order p the total excess sum_k E_k is at most F(p) with F(p) = o(p^2). Then S(p) >= p^(3/2)/3 - o(p^(3/2)) for all
explicit methods. In particular this holds if H_L, with L = L(p) = o(p^(1/2)), holds for every such minimal generalized
tableau (the tableau to which the count is applied, not the original method; the reduction of `lem:min` changes the
blocks, and pi of the minimal tableau is at most pi of the method) (A-4). The excess is measured with the exact e; the
count's charge beyond kappa + [X(b) != 0] is at most the excess since e <= [X(b) != 0] ([BC] B-2; check B,
Section 1.6).
*Proof.* Per level, [BC] 3.2(a) gives k - E_k <= B(g_k, g_(k+1)) (the excess enters the per-level count additively; Lemma D
is used only through the blocks). Fix eps in (0, 1/2) and K = q. Call k >= eps K *bad* if E_k > eps k; there are at most
F/(eps^2 K) = o(K) bad levels. At good levels m_k = k - E_k >= (1 - eps) k. In the grouping of [BC] 3.2(b) the estimate
of index j uses the inequality at level j or j - 1 only (down index: level j; first pair of an up run: level a; single j
of a run: level j - 1), so a bad level spoils at most two indices, each losing at most sqrt(K/2) + O(1) (using g >= 0).
Hence d_K >= sum_(eps K <= k < K) sqrt((1 - eps) k / 2) - O(K) - o(K) sqrt(K), i.e.
d_K >= (1 - eps)^(1/2) (sqrt 2/3) (1 - eps^(3/2)) K^(3/2) - o(K^(3/2)); eps -> 0 gives (sqrt 2/3) K^(3/2) (1 - o(1)) at
both ends and S(p) >= q + 1 + d_q + dh_(q-1) >= p^(3/2)/3 (1 - o(1)). Under H_L, E_tot <= L pi <= L n/2: if
n >= p^(3/2)/3 there is nothing to prove, otherwise E_tot <= L p^(3/2)/6 = o(p^2) when L = o(p^(1/2)). QED
(Lemma D alone gives E_tot <= pi K, which is o(p^2) when pi = o(p): this is [BC]'s statement.)

## 5. What is open

- A proof of any per-pair bound (O(1), o(sqrt p)) on the number of levels with excess. Lemma 2/Corollary 3 reduce it to a
  statement about deficiencies: a pair's rank is level-independent, so one needs delta_j >= rank at all but few of the
  levels where a pair lies in a common exact block.
- An example of one pair with excess at >= 2 interior levels (the exit criterion). Not found; the dimension count allows
  Theta(k) levels. The insertion and greedy experiments could not find one (their chain pairs never have a rho-new first
  stage, Section 3.1; B-2), and the designed profile failed for a structural reason (Remark 5), not a dimensional one.
  A useful search needs pairs whose first stage can be rho-new (not env.State.chain(y, 2, H) pairs; for example
  equal-order pairs at an earlier node, or non-adjacent pairs) (B-2), and a construction would have to build near-closed
  spaces U_j (kappa = 1 windows), for example from monomial-type spaces t^dP_m.
- A bound on the number of levels at which one pair lies in a common exact block (Lemma 4 gives O(h_(s1)); at most 1 in
  all data and experiments) would also give a per-pair bound (B-7).
- A positive control for the rank part of Lemma 2 (no pair in data lies in common exact blocks at consecutive levels).
- [H] Suggested next lever: lower bounds on the deficiency delta of interior exact blocks (data: delta >= 1 for every
  interior block with kappa >= 3, mean 2-7). Such a bound would improve the distinct-node count as well, while a per-pair
  statement cannot change the count at orders 20-37 (B-5).
- Not done: analysis of the exact record tableaux (Section 3.4).

## 6. Files and reproduction

Laptop (each under about a minute unless stated): `python3 -B pairs.py [-v] PLAY.json ...` (77 s for all 62 systems;
`PYTHONINTMAXSTRDIGITS=0` for qr10, qr11); `pair_intervals.py`, `rho_len.py`, `satur.py`, `deficiency.py`,
`persist_check.py` (same arguments); `python3 -B budget_dp.py control 200` (7 s), `budget_dp.py table 100 "3 5 10 15"
"1 2 4"` (70 s); `python3 -B construct.py 14 1 2 5 --extra`; `python3 -B profile.py 22 16 1 1 2`.
Workstation (folder `rk_pair_bound/pb`, plays in `plays/`, tables in `../block_count/res/`; scripts `run_ins.sh`,
`run_py.sh`, `run_bdg.sh`, single thread, 16 GB cap): `insert.py PLAY SEED [amin amax] [--earlier] [--special]` (a few
minutes per play), `construct.py K SEED 2 50 [--extra]` (1-2 min), `persist_check.py` on all plays (2 min),
`budget_dp.py control 400` (62 s, 0.19 GB). The mac20 and s24 insertion logs end with an IndexError raised after the
last position (a loop bound larger than the number of stages); all positions had been processed, `budget_dp.py general 0 "1 2 4 8 16" "40 ... 300"`. Logs: `logs/` and
`logs/ws/` (copies of the workstation logs).
Copied programs: `ops_base.py` (= `../checks/block_count_a/lemD_ops.py`), `fromsys.py`, `linalg.py`, `blocks.py`,
`env.py` (= `../block_count/`); nothing in those folders was edited.
