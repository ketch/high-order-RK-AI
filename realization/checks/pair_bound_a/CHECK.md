# Check A of `realization/pair_bound/NOTES.md`

Date: 2026-12-12. Independent AI checker (check A). Not peer reviewed.
Labels: [P] proved (here: the proof was read line by line and, where noted, reproved in a different way); [X] exact
integer computation; [M] exact computation modulo the prime P = 2147483579; [H] hypothesis or reading of data.
"NOTES" = `../../pair_bound/NOTES.md`; [BC] = `../../block_count/NOTES.md`; [S2] = `../../superlinear/step_two/NOTES.md`;
[GM] = `../../growth_measure/NOTES.md`. Notation as in NOTES. Notation added here: Ehat_j = span{(w(A,C)eta, w(J,t)1) :
|w| <= j} (pairs of a stage vector and a polynomial); J*, t* = the operators induced by J (integration from 0) and by
multiplication by t on the dual Q* = U_k(a)/U_k(b) of Q (defined in Section 2 below).

## Verdict

| item | statement | verdict |
|---|---|---|
| 1 | Lemma 1 (cut intervals, down level, kappa formula) | **holds** [P]; data check reproduced on all 4,628 stages of the 64 systems [M] |
| 2 | Lemma 2 (persistence) and Corollary 3 | **hold** [P]; shorter dual proof below; all 870 common intervals reproduced (stronger test: equal matrices) [M] |
| 3 | Lemma 4, Remark 5 | Lemma 4 **holds** [P] (its key inequality checked on 4,564 stages [M]); Remark 5 holds with one wording correction |
| 4 | Proposition 6 | **holds** [P, conditional on the hypothesis], with two clarifications |
| 5 | `budget_dp.py` controls, claim (i), sample of (ii)/(iii) | **reproduced** with my own DP [X]; one unstated condition (the shortcut N_R = N_0 + R) tested and found to hold where tested [X] |
| 6 | data of NOTES item 1 | **reproduced exactly on all 64 systems** (not only a sample) [M], with my own code in a different (dual) formalism |

No mathematical error found. Corrections are wording and precision (Section 7).

## 1. Own code (no reuse of the author's scripts)

`own_blocks.py` computes everything modulo P from (A, nodes, eta) of each play file; the stored NU are not used, the
stored orders and d are used only as a cross-check (all 64 files reproduced). It works in the polynomial (dual) picture,
not with row spaces as the author's `ops_base.py` (a copy of `../block_count_a/lemD_ops.py`) does:

- Ehat_j is built as Ehat_(j-1) + Ahat N + Chat N (N = the vectors added at step j-1; Ahat(v,f) = (Av, Jf),
  Chat(v,f) = (Cv, tf)).
- U_j(s) = {f : (v, f) in Ehat_j with v_0 = ... = v_s = 0}. Derivation: the rows of order >= j on stages <= s are the r
  supported on 0..s with r.v = nu(f) on Ehat_j; the pairs (r, -nu) are the annihilator of X_s = {(v_0..v_s, f)} (the
  projection of Ehat_j), so the polynomials killed by all such nu are those with (0, f) in X_s. No admissibility is needed.
  Read off from a row echelon form of Ehat_j with column order (v_0, ..., v_(n-1), f): U_j(s) is spanned by the f-parts of
  the echelon rows with pivot > s.
- Orders: F_j = {v : (v, 0) in Ehat_j}; h_s = largest j <= K such that s is not the first nonzero index of an element of
  F_j (then R_j(s)/R_j(s-1) is one-dimensional).
- Admissibility at every j (no (0, f), f != 0, in Ehat_j), u_j(0) = j, nesting of the F_j leads: checked, no failure.
- Block operators: on Q* = U_k(a)/U_k(b) (dual of Q = Z_b/Z_a), J* = incl^(-1) o J and t* = incl^(-1) o t, where incl is
  the inclusion U_k(a)/U_k(b) -> U_(k+1)(a)/U_(k+1)(b), an isomorphism in a block. These are the transposes of S and tau
  (truncation W -> Z is dual to the inclusion; S is the shift nu -> nu o J, tau is nu -> nu o t). rank(S|G_c) =
  rank(J* on ker(t* - c)). e = 1 iff the coefficient of t vanishes on U_(k+1)(b). Fail-fast checks on every block: the
  dimensions of both quotients equal q, kappa constant on the run, J*^2 = 0, J* t* = t* J*, t* diagonalizable with the
  nodes of the new stages as eigenvalues (with multiplicities), delta >= 0, Lemma D. No check failed on any of the 1,844
  blocks with q >= 1 (1,829 in the 62 systems of [BC], plus 6 and 9 in qr10, qr11, matching [BC]'s check B).

Runs (laptop, about 10 s for all 64 files): `PYTHONINTMAXSTRDIGITS=0 python3 -B own_pairs.py $(cat files64.txt)`
(`logs/own_pairs_all.log`), `own_extra.py` (`logs/own_extra_all.log`), `lemma4_check.py` (`logs/lemma4_check.log`),
`neg_control_l2.py` (`logs/neg_control_l2.log`). `files64.txt` = the 62 files of [BC] plus qr10, qr11 (qnf7, qnf7_test,
qnf8 and policy1 not included, as in NOTES).

## 2. Lemma 1 [P, confirmed; data M]

Proof read and redone. With phi_s the functional of the row of stage s of order h_s, M_j(s) = M_j(s-1) +
span(phi_s|P_j) for j <= h_s and M_j(s) = M_j(s-1) for j > h_s, so s cuts U_j iff j <= h_s and phi_s|P_j is not in
M_j(s-1). Restriction maps M_j(s-1) into M_(j-1)(s-1), so "no cut at j" implies "no cut at j-1" for j <= h_s: the cut
levels are an interval ending at h_s (or empty). Down at j = cut at j+1 and not at j, so j = L_s - 1, which needs
L_s >= 2 and a nonempty interval (the Summary item 2(a) drops these qualifiers; Lemma 1 itself states them). Each cut
lowers u_j by one and u_j(0) = j, so u_j(a) = j - c_j(a) and kappa_j(a) = c_j(a) - c_(j+1)(a), which splits as stated
(stages new at j and not at j+1 have h_s = j; new at j+1 and not at j have L_s = j+1).

Data [M], own code: on all 4,628 stages s >= 1 of the 64 systems, the cut levels j = 1..K form [L_s, min(h_s, K)] or are
empty, and the down levels are exactly {L_s - 1} (when L_s >= 2) and none otherwise; the kappa formula holds at all
111,649 pairs (j, a), 1 <= j <= K-1. (NOTES checks levels up to K-2 only; I checked cuts up to K.)

## 3. Lemma 2 and Corollary 3 [P, confirmed; data M]

**(i)** Read and correct: a new stage of I at level k has h_s >= k+2 (B exact at k), h_s != k+2 (no beta of level k+1
in B'), so h_s >= k+3 and, by Lemma 1, it is new at k+1; a stage new at k+1 but not at k has L_s = k+1 and is a down
stage at k, excluded by B.

**(ii)** The proof in NOTES (choose w in V_(k+2)(b') and compare rho S' and S rho) is correct. It uses only that B and B'
are blocks (no alpha and no down stage at the respective level), not exactness. A shorter proof in the dual picture,
which I used for the data check:
- In a run without a new alpha of level k, U_k(a') cap U_(k+1)(s) = U_k(s) for a' <= s (induction on s: a stage that cuts
  U_(k+1) restricts its functional to P_k; a stage that does not cut U_(k+1) and has h_s >= k+1 does not cut U_k by
  Lemma 1). Without down stages the cuts of U_k and U_(k+1) in (a', b'] coincide. So incl: U_k(a')/U_k(b') ->
  U_(k+1)(a')/U_(k+1)(b') is an isomorphism for a <= a' <= b' in a block.
- Let f in U_k(a'), Jf = g + r with g in U_k(a') and r in U_(k+1)(b') (this defines J*[f] = [g] at level k). Read at
  level k+1 (f in U_(k+1)(a'), Jf in U_(k+2)(a')), the same decomposition holds since r is in U_(k+2)(b'); so the level-
  (k+1) operator sends incl[f] to incl[g]. The same for t. Hence, in the basis of Q_I* given by any f_1, ..., f_q, the
  matrices of (J*, t*) at levels k and k+1 are **equal**. Dualizing gives (ii).

**Corollary 3**: correct. Detail of the step "lambda != 0 in the block iff on Q_I": G_c(Q) has dimension 2 and lies in
Q_(s2) (only s1, s2 are new with entry c up to the end of the block), and G_c(Q) cap Q_(s1-1) = 0, so the projection
Q_(s2) -> Q_I maps G_c(Q) isomorphically onto G_c(Q_I), commuting with S; so the ranks agree. The chain-pair rank 1:
with r2 the row of s2, r2 A has functional psi o J = the functional of s1, so S[x2] = [x1], whose c-component is nonzero
because Q_(s1)/Q_(s1-1) is the c-eigenspace; so rank(S|G_c) >= 1 [P].

Data [M]: my own computation of all common intervals I = (max(a, a'), min(b, b')] of exact blocks with q >= 1 at
consecutive levels gives **870** intervals with new stages on the 64 systems (qr10, qr11 add none), the same new stages
at both levels in each, and **equal** matrices (J*, t*) at both levels in each (stronger than the invariants compared by
NOTES). t* is not scalar in 388 of them; J* = 0 in all 870, so, as NOTES says, the rank part has no positive control
in data. Negative control (`neg_control_l2.py`): for exact blocks of level k that are *not* contained in one exact block
of level k+1, the comparison fails in 8 cases (dimension of U_(k+2)(a)/U_(k+2)(b) differs) and gives equal matrices in
the other 1,640. This is expected from the dual proof: once the two inclusions are isomorphisms, the matrices agree
automatically. So the data check of (ii) is in substance a check of the dimension conditions, i.e. of (i) and of the
block structure; the operator statement itself is a formal consequence [P].

Imprecision (Summary item 2(b), Corollary 3's last sentence): "whether a pair produces excess at a level depends only on
the deficiency delta there". The block has excess iff delta_j(B) < rank S_B, and rank S_B also counts other equal-node
pairs of the block, whose contributions need not be level-independent (they may lie in common exact blocks at some of
the levels only). Correct form: the pair's own contribution to rank S is level-independent; whether the block has excess
depends on delta_j and on the other pairs in the block.

## 4. Lemma 4 and Remark 5

**Lemma 4 [P, confirmed].** kappa >= 1 in the block since q >= 2 and kappa = 0 allows q <= 1 ([S2] Lemma 2); both stages
cut U_j(a), so u_j(a) >= 2; u_(j+1) = u_j + kappa_j + 1 >= u_j + 2 gives u_(k+w+1)(a) >= 2 + 2(w+1). The functional phi
of s1 (order H >= k+w+2) kills J U and (t - c) U, U = U_(H-1)(a), by [GM] Lemma A(ii) (alpha = rA and sigma = r(C - c)
are rows of order H-1 on stages <= a), and phi is nonzero on U_H(a) (H is a cut level of s1 by Lemma 1), so
dim(JU + (t-c)U) <= H - 1; J is injective, and for c != 0 an element of least order m gives (t-c)g of order m, not in
JU. With U_(k+w+1)(a) contained in U_(H-1)(a): 2w + 4 + [c != 0] <= H - 1, i.e. w + 1 <= (H - 3 - [c != 0])/2.
Data [M] (`lemma4_check.py`): for every stage s of the 64 systems that cuts U_H at its order H = h_s (capped at K),
4,564 stages: u + [c != 0] <= dim(JU + (t-c)U) <= H - 1 with U = U_(H-1)(s-1), and JU + (t-c)U lies in U_H(s); equality
dim = H - 1 in 825 of them. No failure.

**Remark 5 [P, with a wording correction].** The inclusion U_(k+1) containing U_k + tU_k + JU_k is [S2] Section 1. The
argument shows: a down stage of level k at stage s' needs U_(k+1)(s'-1) strictly larger than
U_k(s'-1) + tU_k(s'-1) + JU_k(s'-1) (its functional kills U_k, JU_k, (t-y)U_k, hence tU_k). "A down stage at level k
*after s* exists only if U_(k+1)(s) is strictly larger" is true for the next stage, and more generally as long as U_k is
not cut after s (stages that cut neither U_k nor U_(k+1) leave both unchanged, and a cut of U_(k+1) alone is the down
stage itself); after a new stage of level k, equality at s does not exclude later down stages (U_k shrinks faster than
the right-hand side's container). Section 3.3 uses it in the valid form (the profile needs u_16 = 2 kept). The sentence
"In particular kappa_k = 1 with u_k = 2 requires dim(U_k + tU_k + JU_k) <= 4" follows from the inclusion alone
(dim U_(k+1) = u_k + kappa + 1 = 4), not from the down-stage statement; the example U_k = t^d(t-y)P_1, U_(k+1) = t^dP_3
satisfies it (checked by hand).

## 5. Proposition 6 [P, conditional; confirmed with two clarifications]

- Per level: k = (new alphas) + (new betas) + sum_B q_B, and q_B <= kappa_B + e_B + max(0, excess_B) identically, so
  k - E_k <= B(g_k, g_(k+1)) by the same bounds on sum kappa_B and the number of blocks as [BC] 3.2(a) (e_B <= 1). Correct.
- Bad levels: E_k > eps k >= eps^2 K for k >= eps K, so at most F/(eps^2 K) = o(K) of them. Each index's estimate in the
  grouping of [BC] 3.2(b) uses one level (down alone: k; pair (a, a+1): a; single j: j-1); a level is used by at most two
  indices (an up level by the pair it starts or by the next single, a down level by itself only). Indices near eps K whose
  level is below eps K are O(1). Each spoiled index loses at most f(j) + O(1) <= sqrt(K/2) + O(1). Then
  d_K >= sqrt(1-eps)(sqrt 2/3)(1 - eps^(3/2)) K^(3/2) - o(K^(3/2)) for each fixed eps, hence liminf d_K/K^(3/2) >= sqrt 2/3,
  and S(p) >= p^(3/2)/3 (1 - o(1)). Correct.
- Clarification 1: the hypothesis (and H_L in the "in particular") must be stated for the generalized tableau to which the
  count is applied (the minimal one obtained by the reduction of `lem:min`), not for the original method; pi of that
  tableau is at most pi of the method ([BC] 3.2, A-5), so H_L for it is the natural reading. NOTES' wording "every minimal
  generalized tableau" in the hypothesis is right; the "in particular" sentence should say the same.
- Clarification 2: E_tot <= L pi under H_L (NOTES 4.1) is correct: in a block with excess, excess_B <= sum_c
  floor(m_(c,B)/2) over the c with m_(c,B) >= 2, each such c is "charged" at that level, and sum_B floor(m_(c,B)/2) <=
  floor(M_c/2); summing over the at most L charged levels of each c gives L pi. At the finish end the D-entries are
  1 - node with the same multiplicities.

## 6. The [X] numbers of NOTES item 4 (own DP, `own_dp.py`)

Own DP written from the description of the count (bounds_big.py docstring, NOTES 4.1); the tables N_gen ("stored") and
N_0 ("bud0") are **read** from `../../block_count/res/*_S80_K2500.json` (data reader only). Differences from
`budget_dp.py`: state (last increment, exact budget used) with the minimum over budgets taken at the end; floors handled
by keeping, per state, all d < 17 and the least d >= 17 (later rules see d only through the floors d_9 >= 14,
d_10 >= 17); the increment bound G is not a fixed GMAX but doubled until certified (least d_K < start + 2(K-6) + G + 1,
which every sequence with an increment > G exceeds), so the results are those of the unrestricted model.

- **Controls [X]** (`logs/own_dp_control400.log`, laptop 16 s): bud0 (per level 0), general (no budget) and bud3 (per
  level 3) reproduce the json stage bounds R(p) at **every p = 20..400, 0 mismatches**, with certified G = 1024 (so the
  GMAX truncations of `budget_dp.py` and of the json runs did not matter there).
- **Claim (i) [X]:** bud0 = general at p = 20..37 (and 47-49), and at p = 38 bud0 = 100, general = 99. Every budget
  variant lies between the two (its allowed transitions contain those of bud0 and are contained in those of the general
  count), so within this count no budget hypothesis changes anything at p <= 37 and gains at most 1 at p = 38. Confirmed;
  own DP at p = 38 for pi = 3, 5, 10, 15 and L = 1, 2, 4: all 99.
- **(ii) [X, conditional]** (`logs/ws/t*.log`): p = 38, 60, 80, 100, pi = 3, 5, 10, 15, L = 1, 2, 4, and the per-level
  column: every entry of the NOTES table reproduced (e.g. p = 100: general 351, distinct 388; pi = 10: 378, 374, 368;
  pi = 15: 376, 370, 364; per level 374, 367, 354, 351).
- **(iii) [X, conditional]** (`logs/ws/g*.log`): least consistent n = 452, 446, 446, 446(, 446) at p = 120 for
  L = 1, 2, 4, 8(, 16); 626, 604, 604 at p = 150 for L = 1, 2, 4; p = 200: 954 (L = 1), 890 (L = 4); the L = 2 run was stopped before it finished
  (value 914 reproduced independently by check B). NOTES: 452, 446, ...; 626, 604, ...; 954, 914, 890.
  All values obtained agree with NOTES. p = 300 not rerun.
- **Unstated condition (the shortcut), tested [X]:** the DP charges e = max(0, k - N_0(g,h)) units at a level. For the
  bounds to be valid lower bounds under H_L, a level with actual excess E must be admitted, i.e. k <= N_E(g,h) must imply
  k <= N_0(g,h) + E: the needed inequality is **N_R <= N_0 + R for every R that occurs**, which NOTES knows only for
  R = 1, 3, 10 (g + h <= 80) and R = 2, 5, 20 (g + h <= 40) and calls "shortcut". I see no proof from the count's rules (removing
  a charged stage changes the state fields na, run0, fxi, and the down-stage exclusions depend on na). Test: the copied
  `count_big.cpp` of [BC] (compiled unchanged) for scenarios bud0, stored and budR, R = 1, 2, 4-9, 11-40, 50, 60, 80, 100,
  150, at all 703 pairs 2 <= g, h, g + h <= 40 (`tables/`, `cmp_shortcut.py`, `logs/cmp_shortcut.log`): N_R =
  min(N_gen, N_0 + R) **exactly at every pair and every R tested**, and N_R <= N_gen everywhere [X]. (bud200 stopped at
  the 8 GB memory cap after 467 of 780 table lines; not needed.) So the shortcut is safe for (ii) (per-level excess
  <= pi <= 15) within g + h <= 40; for (iii) the per-level excess can be larger (pi = n/2) and pairs with g + h > 40 may
  occur at p >= 200, so there it remains an assumption, well supported. NOTES should list it as a condition of the
  (ii)/(iii) numbers, next to H_L.

## 7. Data claims of NOTES item 1 (all 64 systems) [M]

All reproduced with own code (`logs/own_pairs_all.log`, `logs/own_extra_all.log`):

| claim | NOTES | own |
|---|---|---|
| equal-node pairs (all pairs in node classes, stages >= 1) | 1,488 | 1,488 |
| pair-levels both new rho | 40 | 40 |
| ... in one exact block | 30 (30 pairs, one level each) | 30, one level each |
| ... rank(S on G_c) > 0 | 30 | 30, all with m_c = 2 and rank exactly 1 |
| ... and block excess > 0 | 3 (wm38, level 35) | 3 (wm38, level 35; pairs 194/198, 196/202, 197/199) |
| pairs with this at >= 2 levels | 0 | 0 |
| positions K - k | 27 at K-3, K-2; one at K-4 (wm38, 34); s24 level 12, s29 level 11 | same; s24 stages 37, 38 and s29 stages 33, 34 have cut levels [h-2, h], h = 14, 13 |
| overlap of rho-new levels (pairs both new somewhere, 62 systems) | 0: 522, 1: 36, 2: 2 | same (qr10, qr11 add 25 pairs with overlap 0) |
| rho-new levels per stage, wm30-wm40, s29, mac29 | 0:523, 1:363, 2:215, 3:125, 4:52, 5:5 | 0:541, rest equal; NOTES' script also excludes h_s < 3 (18 stages), which the text does not say |
| saturated blocks, kappa >= 2 | only level 6 (kappa 2, q 2) | 16 blocks, all at level 6 |
| saturated blocks, kappa = 1 | 51 (62 systems) | 51 (+4 in qr10, qr11) |
| deficiency, interior, wm30-wm36, s29, mac29 | kappa 3: 136 blocks, min 1, mean 1.93; 5: min 2, mean 2.37; 8: min 3, mean 7.24 | identical, all buckets |
| blocks with a pair / rank = pairs | 19 / sum 30 ([BC]) | 19 / 30 = 30 |

Note: the deficiency bucket "kappa = 8" is kappa >= 8 (`min(kappa, 8)` in `deficiency.py`). Over all 64 systems the
interior minimum of delta for kappa >= 3 is also >= 1 (buckets 3..8: min 1, 1, 2, 1, 2, 3).

## 8. Corrections and suggestions for NOTES

1. Summary 2(b) and Corollary 3, last sentence: "depends only on the deficiency" -> the block has excess iff
   delta_j < rank S_B; the pair's own contribution to rank S_B is level-independent, other pairs' contributions need not
   be (Section 3).
2. Remark 5: "after s" -> "at a later stage s' as long as no stage between s and s' cuts U_k"; the "In particular" is a
   consequence of the inclusion U_k + tU_k + JU_k in U_(k+1) (Section 4).
3. Section 4.1 and Summary item 4 (ii)/(iii): add the condition N_R <= N_0 + R for all R used (the shortcut), with the
   evidence of Section 6 (exact equality for R <= 40 and R = 50, 60, 80, 100, 150 at g + h <= 40).
4. Proposition 6, "in particular": state H_L for the minimal generalized tableau to which the count is applied.
5. Section 1: deficiency bucket "kappa = 8" is "kappa >= 8"; rho_len distribution is over stages with 3 <= h_s <= K-3.
6. Summary 2(a): "a stage is a down stage at exactly one level, L_s - 1" -> "... if its cut interval is nonempty and
   L_s >= 2, and at no level otherwise".
7. Optional: Lemma 2(ii) needs only that B, B' are blocks (no alpha, no down stage), and has the two-line dual proof of
   Section 3; exactness is used in (i).

## 9. Files

- `own_blocks.py` (system, U_j(s), orders, levels, blocks, dual operators), `own_pairs.py` (Lemma 1, Lemma 2, pair
  data, deficiency), `own_extra.py`, `lemma4_check.py`, `neg_control_l2.py`, `own_dp.py` (DP; reads the json tables of
  [BC]), `cmp_shortcut.py`, `files64.txt`.
- `logs/`: laptop logs; `logs/ws/`: workstation logs (DP runs with `/usr/bin/time -v`; peak memory below 0.1 GB per DP run;
  count tables 0.2-8 GB).
- `tables/`: raw budR / bud0 / stored tables, g + h <= 40, from the unchanged copy of `../../block_count/count_big.cpp`.
- Reused author code: none, except `count_big.cpp` of [BC] (compiled unchanged, as the generator of the count tables whose
  shortcut property is tested) and the json tables of [BC] (read as data).
