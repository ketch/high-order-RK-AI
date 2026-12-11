# Check of `realization/growth_measure/` (NOTES.md of 2026-12-10 and its programs): checker A

Date: 2026-12-11. One AI agent (independent checker A), line-by-line check plus reruns. Not peer reviewed.
Labels: [P] proved (here: checked by hand); [M] computation modulo the prime P = 268435399 (the prime of the item) or
another stated prime; [X] exact computation over Q; [N] numerical; [Q] quoted.

Notation (as in the item): P_j = polynomials of degree <= j; J = integration from 0; a system is (A, C = diag(c), eta) with
A strictly lower triangular; E_j = span of the columns w(A,C) eta, |w| <= j; w^ = w(J,t)1; R_j(m) = rows of order j
supported on stages <= m, M_j(m) their functionals, U_j = annihilator of M_j in P_j, u_j = dim U_j; h_m = order of stage m;
d_j = #{m : h_m < j}; W_x(H) = J U_(H-1) + (t - x) U_(H-1). "Stages" in the Status table = least dim E_k found.

## Verdict: **holds with corrections**

- The two proved statements, **the Fact (row form of admissibility) and Lemma A, are correct** [P]. Lemma A (i) needs one
  added hypothesis (admissibility at j) for the identity d_j = #{m : h_m < j} (correction 1). The derived claim that the
  U-game is exact for distinct nodes is correct.
- **The generic-beam numbers at k = 4..10 are reproduced exactly** (same seeds, same stage counts, same d-sequences and
  orders), and every best system at k = 4..12 was **realized independently as an actual system (A, C, eta) modulo P** and
  verified from the definitions (admissible at every level, dim E_k = number of stages, d agrees level by level). The
  row-model runs (`beam3.py`, repeated nodes, pair moves) at k = 4..10 are also reproduced and realized (Section C below).
- The **Status table understates what the stored runs found** (correction 2), and several "what the data show" items are
  stated more strongly or less accurately than the data support (corrections 3-9).
- Several statements are **superseded by later checked work** (FINDINGS 176, 177, 182) and should be marked so (list S1-S7).
- **Status item 5 is wrong even for ends of tableaux:** the distinct-node bounds d_5 >= 6, d_6 >= 8 (and the derived 10, 12 at
  k = 7, 8) are not proved; only d_4 >= 4 improves on the general bounds (Section E, the supervisor's question). This also
  affects committed text (FINDINGS 176, lift_play7, relaxed_games).

## Corrections

1. **Lemma A (i): the identity d_j = #{m : h_m < j} needs admissibility at j** [P]. The proof's step "d_j = n - dim R_j(n)" is
   not justified as written. The functional map R_j(n) -> P_j^* has kernel the rows annihilating E_j (dimension n - dim E_j)
   and image M_j(n), so in general
   #{m : h_m < j} = n - dim R_j(n) = dim E_j - dim M_j(n) = dim E_j - (j + 1) + u_j.
   This equals d_j = dim F_j = dim E_j - (j + 1) exactly when U_j = 0, i.e. when the system is admissible at j (the Fact). For
   a system admissible at k this holds for all j <= k, which is how it is used; for intermediate states of a play,
   #{h_m < j} is not d_j. The same hypothesis is needed for the parenthesis "U_j(m) = the polynomials of the columns of E_j
   that vanish on stages 1..m" (it uses the map phi: E_j -> P_j); for partial systems U_j must be read as the annihilator of
   M_j, which is how the programs use it. Parts (ii) and (iii) are correct as written (details in Section A).

2. **The Status table row "stages found here" understates the stored runs.** A system admissible at k is admissible at every
   j <= k, and its dim E_j = d_j + j + 1. Taking the least d_j + j + 1 over all prefixes of the d-sequences in
   `beam_results.txt` gives (table value in parentheses):

   | k | 10 | 13 | 15 | 17 | 18 | 19 | 20 | 21 | 22 | 23 | 24 | 25 | 26 | 27 | 28 | 29 |
   |---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
   | least dim E_k in `beam_results.txt` | **32** (33) | 48 | 60 | 74 | **82** (84) | 89 | **97** (98) | 105 | **114** (116) | 123 | **132** (136) | 142 | **152** (157) | 163 | **174** (179) | 185 |

   (k = 4-9, 11, 12, 14, 16, 30: as in the table.) The k = 10 value 32 is also found directly: my rerun of `beam.py` at
   k = 10 with B = 40 (seed 1040, the seed of the original job file; this batch did not finish in the original run) gives 32
   stages, d_10 = 21, for all three lam, and the 32-stage system realizes correctly (Section B). The d row should be
   corrected accordingly (21, 63, 76, 91, 107, 125, 145 at k = 10, 18, 20, 22, 24, 26, 28).

3. **"What the data show" item 1, comparison with the pipeline.** "The same at k = 20, 24 (98, 136 against 99, 137 at 20, 25)"
   is not accurate: 98 against 99 at k = 20 is one fewer, and 136 (k = 24) against 137 (k = 25) compares different k. With
   correction 2, the beam has 97 at k = 20 (2 fewer than the pipeline's 99) but **142 at k = 25, against 137 for the
   pipeline**, and 185 against 169 at k = 29. So the beam falls behind the pipeline by k = 25 at the latest, not "from k = 28
   on". The qualitative conclusion (the beam is myopic at large k) stands. The fit a = 1.94 is reproduced from the table
   values (a = 1.945, b = -4.55, c = 16.1 for stages; the same a for d_k). The per-degree increments 10-11 at k = 29 are
   those at the end of the k = 30, B = 40 run; in the middle of the same run (j = 19..25) they are 6-9, below 2 sqrt(j).
   They are partly an end effect of each run.

4. **Section 3 and item 2: the row-model batch finished for k = 4..10, not only k = 4..6.** `beam_results.txt` contains all 42
   `beam3.py` runs at k = 4..10 (B = 20, 60; three lam each), and the workstation logs of the original run show all of them
   finished (72-230 s each at k = 10). They give exactly the generic-beam counts 9, 12, 15, 19, 23, 28, 33. So item 2 should
   read "does not find it either (k = 4..10)", and Section 3 "batch 3 only for k = 4..6" should be removed.

5. **Item 3, "the d-sequences agree up to k = 18".** The common prefix of the minimal-stage paths (the B = 10 runs at
   k = 11..30) holds through j = 16 only: the k = 18 run has d_17 = 57 against 56 in the runs at k >= 20, the k = 10 run has
   d_10 = 22 against 21, and the B = 40 runs differ from j = 19 on. The listed increments 5, 6, 7, 7, 7, 8, 9, 10, 10, 11 for
   k = 5..14, the single pair (3,3) at k = 6 and the absence of (2,4) are correct for this prefix. Also correct: no line of
   `beam_results.txt` has d_(k+2) - d_k <= 6 for k >= 7 (checked over all 144 lines).

6. **Item 3, window list.** "6, 7, 8, 8, 9, 10, 11, 11, 12, 14, 15 for K = 6..14, 16, 18, 20" has 11 values for 12 values of
   K. The stored values are 6, 7, 8, 8, 9, 10, 11, 11, 12 (K = 6..14), 14 (K = 16), 15 (K = 18) and **16 (K = 20)**, which is
   missing. The comparison "larger than on the minimal-stage paths" holds (also at K = 16, 18: 13 and 14 on the paths).

7. **Item 4 [H], "the data suggest that this [the generic game's constant] is near the construction's".** The data do not
   support this. The beam values are upper bounds for the generic game, they exceed the pipeline from k = 25 on (correction 3),
   and the fit gives 1.94 k^(3/2), twice the pipeline's 0.943 k^(3/2). Item 1 itself says the beam measures neither constant.
   The sentence should be removed or reduced to "the data do not determine the constant of the generic game".

8. **Section 2, observation on dim W_x(H).** In my test (`wtest.py`, x random), dim W_x(H) = min(u_H, 2u_(H-1) - u_(H-2)) held in
   all 6708 cases from 40 random plays at k = 10 (consistent with "940 cases in random play"), but **failed in 4 of 169 states
   along the stored 35-stage k = 10 beam play** (dim W one below the formula, e.g. u = (0,0,0,0,0,1,3,6,8,9,10), H = 8: dim W = 7,
   formula 8). So the formula is not a rule of the generic game even for generic x. This agrees with the later facts (F5)
   and C1 of `../../relaxed_games/NOTES.md` (generic dim W_x(H) = 2u_(H-1) - v_(H-1), with v_(H-1) >= u_(H-2)).

9. **Smaller points.**
   - Section 1, "by the joining theorem ... the least number of stages at even order p is determined by N near p/2, up to
     O(p)". The lower bound side holds (n >= dim E_q + dim Fh_(q-1), both ends admissible). For the upper side, Theorem 2 of
     `../../quadratic/construct/NOTES.md` takes systems (A, C, 1) with A1 = c; for systems with weights z it is Corollary 3(a)
     there (needs A eta = C eta). That a least system of the general class (A, C, eta), where A eta != C eta is allowed (d_1 > 0),
     can be converted to such a system, and to an ordinary tableau (all eta_s != 0), with O(p) extra stages is shown in the
     record only for the pipeline (`ORDINARY.md`). The sentence should say "for systems with A eta = C eta" or note the gap.
     (All 86 systems realized in this check have A eta = C eta; 84 have no zero entry of eta, and two row-model systems have
     one zero entry each, with my random choices.)
   - Item 5, `exhaust.py` "too slow from k = 3 on at q = 11": `exhaust.py 11 3 3` finishes in 10 s (laptop); it returns
     d = (0,1,2), (0,1,3), (1,2,3) and min d_3 = 2. The bottleneck is k >= 4 (not timed here). `exhaust.py 11 2 2` reproduces
     "4 stages, d = (0,1) or (1,2)".
   - Section 3, "varying lam changed almost nothing": at k = 10, B = 10, lam = 2 gives 33 and lam = 0.5, 1 give 35.
   - Section 2, `special_nodes`: the code returns special nodes only when a generic node has no move at level H
     (generic W_x(H) = U_H), not whenever dim W_x(H) drops below its generic value, as the text says.
   - Section 1, "Every end of a tableau of order p >= 2k+1 (and ... 2k <= p) is admissible at k": correct when read as
     "the start end for 2k <= p, the finish end for 2k <= p-1" (PROOF.md, Setting).

## Statements superseded by later work (to be marked in NOTES.md)

S1. **Status table, rows "stages found here" and "best known in fact".** Superseded as upper bounds on N(k) by
   `../../game_search/NOTES.md` (FINDINGS 177, checked): 8, 11, 14, 17, 21, 25, 29, 34, 39 at k = 4..12 [M], exact over Q or
   real number fields at k = 4..11 (8, 11, 14, 17 or 18, 21 or 22, 26, 31, 36), and 50, 61, 73, 87, 114 at k = 14..24 [M].
   N(4) = 8 is now exact (d_4 >= 3 for every admissible system, checker A of game_search). The unchecked
   `../../end_profiles/NOTES.md` reports finish ends of real methods with d_8 = 11 (dim 20) and d_9 = 14 (dim 24) [N], below
   the game_search values.

S2. **Item 2 and Section 4: why the searches miss the opening.** Section 4's analysis of lem:opening is correct (stage 4 has
   order 3 and functional int_0^xi, its predecessors need f -> int_0^xi (xi - s) f(s) ds at order 2 from stages 1-3, and stage 5
   has sigma = 0). But "a coordinated non-generic choice over three stages" and "a search must anticipate the node, which random
   choices do not" are overstated: game_search Section 2 shows that after two generic stages the node xi can be computed
   afterwards as a root of a rank-drop polynomial (one root in F_P), and the two-stage chain with that node gives d_4 = 3. What
   the searches here lack is the special node (the pair moves of `beam3.py` use a fresh random xi).

S3. **Item 3 ("no system found has d_(k+2) - d_k <= 6 for k >= 7"), item 4 ("K0 about 7 ... nothing <= 6 from k = 7 on") and
   Section 5 ("no counterexample to d_(k+2) >= d_k + 7 from k = 8 on").** True for these searches, but later systems have
   increments 6: I computed dim E_j of stored game_search systems directly from their (A, C, eta) (`dimsQ.py`):
   - `game_search/res/qr9.json` (exact over Q; rank modulo a second prime equals the upper bound from the stored orders):
     d = (0,0,1,2,3,5,7,10,13,16), so **d_9 - d_7 = 6 at k = 7** [X];
   - `s10_B20.json` [M]: d_8 = 12, d_10 = 18, **6 at k = 8**; `w14_B60.json` [M]: d_9 = 16, d_11 = 22, **6 at k = 9**.
   The unchecked end_profiles note reports finish ends with d_9 - d_7 = 5 [N]. So the [H] about K0 near 7 and the Section 5
   sentence should be marked as superseded.

S4. **Item 5, distinct-node bounds and "the first open small case for distinct nodes is k = 7 (10 or 11)". This is an error,
   not only superseded; see Section E.** Even for ends of tableaux only d_4 >= 4, d_5 >= 5, d_6 >= 7, d_7 >= 9, d_8 >= 11 are
   proved for distinct nodes; the claimed 6 and 8 at k = 5, 6 (and the derived 10, 12 at k = 7, 8) are not. For game plays
   nothing beyond the general bounds is proved (`../relaxed_games_a/CHECK.md`, item 5; FINDINGS 182); searches find no
   distinct-node play with d_4 <= 3 or d_5 <= 5 over F_11, F_13 [M]. The k = 7 case: d_7 <= 10 in the distinct-node game, exact
   over Q (FINDINGS 176). The first open small cases for distinct-node tableau ends are k = 5 (d_5 = 5 or 6) and k = 6, 7
   (7 or 8, 9 or 10).

S5. **Section 2, special nodes "did not lower any count at k <= 10".** Special nodes (in exactly the case the code handles,
   generic slack 0) do lower the distinct-node count: d_7 = 10 < 11 and d_8 = 13 < 14 (FINDINGS 176, 182); the searches here did
   not find those plays (the second special move needs a codimension-one condition on an earlier state, `../../lift_play7/`).
   The statement is true only of these runs. (The count "12 times in 1910 checks" has no stored log; not checked.)

S6. **Section 5, recommendations.** The beam over structured moves (chains with a special node, layer macro moves) was done in
   game_search; an exhaustive distinct-node search at k = 4, 5 over F_11, F_13 was done by relaxed_games checker A.

S7. **Section 2, "the generic game is not a game on dimension vectors".** Refined by relaxed_games (F5)-(F7) and C1: the extra
   invariant v_j = dim Delta(U_j) explains the deviations (see correction 8).

## What I checked and how

### A. Proofs [P]
- **The Fact.** (<=) if sum a_w w eta = 0, apply a row of order k with functional nu: nu(sum a_w w^) = 0 for every nu.
  (=>) admissibility gives phi: E_k -> P_k with phi(w eta) = w^; extend nu o phi from E_k to a row. Correct for general eta.
- **Lemma A (i).** R_j(m) -> K, r -> r_m has kernel R_j(m-1), so the quotient has dimension <= 1; since rows of order j+1 have
  order j and delta_m has order 0, the j with quotient 1 form an interval [0, h_m]. Identity: correction 1.
- **(ii).** For |w| <= H-1: (rA) w eta = r (Aw) eta = nu(J w^); r(C - y) w eta = nu(t w^) - y nu(w^). rA is supported on
  stages < m (A strictly lower triangular); sigma_m = r_m (y - y) = 0 and sigma_i = r_i(c_i - y) = 0 when c_i = y. Rows on
  stages < m have the same order in the subsystem of the first m-1 stages. Correct.
- **(iii).** With r as stated, r(C - y) = sigma (at stages with node y both sides are 0). Put row m of A equal to
  alpha - sum_(i<m) r_i A_i, so rA = alpha, and eta_m = nu(1) - sum_(i<m) r_i eta_i. Induction on |w| <= H:
  r eta = nu(1), r A w eta = alpha w eta = nu(J w^), r C w eta = y nu(w^) + nu((t-y) w^) = nu(t w^). Correct; it agrees with
  Lemma 1 of LOWER (sigma = -m', m = m'(C_O - x)^(-1)), including its remark for an old node, where Az = Cz is also kept.
- **Distinct nodes, U-game exact.** For a fresh node the sigma condition is empty, so a stage of order H with functional nu
  exists iff nu kills J U_(H-1) and (t - x) U_(H-1); the new M_j are M_j + span(nu|P_j) for j <= h_m, i.e.
  U_j <- U_j cap ker nu. Correct. Node 0 reused without the row condition gives d_k = 0 for all k (U_j = t^m P_(j-m) after m
  stages with functional f -> f^(m-1)(0)); the statement "gives d_2 = 0" is true.
- **Section 4** (opening): checked against lem:opening in `writeup/proof/short_proofs.tex` (lines 630-678); see S2.

### B. Generic beam (`beam.py`, `gen.py`) [M]
Workstation, core 8, one single-threaded process, cap 8 GB (peak well below 1 GB), about 5 minutes. A copy of the item's
programs (`orig/`) and my scripts (`mine/`); `job8.sh` here.
- The workstation copy used for the original runs differs from the repository copy only by the optional `special` argument
  (default off), so the reruns use the repository code.
- `rec_beam.py` runs `beam.py` unchanged (via runpy; `gen.Game` replaced by a subclass whose `try_move` is a verbatim copy that
  also records the top functional of each move; the random number streams are the same). Seeds from the original job file
  (k*100 + B).
- **k = 5..10, B = 10, lam = 0.5, 1, 2: identical to `beam_results.txt` and the original logs** (stages 12, 15, 19, 23, 28;
  35, 35, 33 at k = 10; same orders). k = 4 (not run originally): 9 stages, d = (0,0,1,2,4). B = 40 (not finished originally):
  9, 12, 15, 19, 23, 28 at k = 4..9 and **32 at k = 10**. k = 11, 12 (B = 10, lam = 1): 37, 42, as stored.
- **Independent realization (`realize.py`, no code from the item).** For each stage, alpha and sigma are found by solving
  r x = mu(q) over a basis of the stacked pairs (w(A,C) eta, w^), |w| <= h-1 (sigma also zero at earlier stages with the same
  node; free variables random); then r, row m of A and eta_m by Lemma A (iii). At the end the closure of (eta, 1) under
  (A, J), (C, t) up to length k gives dim E_j and admissibility at each j. **All 44 best systems (k = 4..12) are admissible
  at every j <= k, have dim E_k = number of stages, and their d_j agree with the play's d_j at every level**; all have
  A eta = C eta and no zero entry of eta.
- **Negative controls** (`neg.py`): adding 1 to the top moment of one stage, or replacing its node by a fresh value, makes the
  realization fail at that stage (k = 7 and k = 10 plays; alpha and/or sigma do not exist).

### C. Row model (`beam3.py`, `rows.py`) [M]
Workstation, core 9, same setup (`job9.sh`), seeds from the original job file, nrep = 3, pairs = 1.
- **All 42 runs at k = 4..10 (B = 20, 60; lam = 0.5, 1, 2) reproduce the original logs exactly** (same stage counts, d_k and
  numbers of repeated nodes; first lines identical apart from the run time). Stage counts 9, 12, 15, 19, 23, 28, 33, the same
  as the generic beam; every best system uses repeated nodes (1 to 21 repeated stages).
- `rec_beam3.py` runs `beam3.py` unchanged and dumps the best system's nodes, orders and functionals; `realize.py` rebuilt all
  42 from Lemma A (iii) with my own row solver, **including the condition that sigma vanishes at the earlier stages with the
  same node**. All 42 are admissible at every j <= k, have dim E_k = number of stages, and agree with the stored d level by
  level; all have A eta = C eta. Two (k = 6, B = 60, lam = 0.5 and k = 7, B = 60, lam = 2) have one zero entry of eta with my
  random choices; this matters only for an ordinary tableau, not for admissibility.
- This is a direct computational test of Lemma A (ii)-(iii) with repeated nodes: every stage of every play was realizable at
  its stated order.

### D. Data claims
- Status table, items 1-4 and the window list recomputed from `beam_results.txt` (corrections 2-6); the fit reproduced.
- Pipeline values [Q] match `../../quadratic/construct/NOTES.md` (9, 12, 15, 20, 26, 31, 36, 47, 99, 169).
- `exhaust.py` at (q, k) = (11, 2), (11, 3) on the laptop (correction 9).
- Not rechecked (no stored script or log): the BFS over dimension vectors (56 at k = 14), the special-node count
  "12 times in 1910 checks", the window-mode runs (`res2`), and the large-k runs (k >= 14), whose numbers I took from
  `beam_results.txt`.

### E. Supervisor's question: is d_5 >= 6 (or d_5 >= d_4 + 2) proved for distinct nodes? **No** [P, by search and reading]
Item 5 of the Status derives d_k >= 4, 6, 8 at k = 4, 5, 6 for distinct nodes from "lem:opening forces a repeated node for
d_4 = 3, and d grows by at least 2 per degree". The second part is not available at k = 4:
- `writeup/proof/short_proofs.tex`, lem:growth (line 458): only F_j != F_(j+1), i.e. growth by **one** per degree.
  cor:surplus (line 834): d_5 >= 5 (if d_4 >= 4 this is lem:growth; if d_4 = 3 it is lem:six). Line 1181 uses only these.
- Growth by two: `realization/growth/PROOF.md`, Lemma 2 (line 63, FINDINGS 49): "Let 5 <= k <= p-5. Then d_(k+1) >= d_k + 2",
  so d_6 >= d_5 + 2 but not d_5 >= d_4 + 2. Its Section 7 (line 138): "For k = 4 the proof does not apply", because the node
  c_(m+4) is left free. `realization/checks/growth/CHECK.md`, Remarks item 3 (lines 97-100): no proof at k = 4 ("If d_5 >= d_4 + 2
  held in general, cor:surplus would follow from lem:growth ... I have no proof").
- `realization/one_more/LEADS.md` (line 6) lists d_k >= 0,0,1,2,3,5,7,9,11 (k = 0..8), "two per degree from 5 on"; nothing for
  distinct nodes.
- The only "dim F_5 >= 6" statements in the repository (`realization/order12/NOTES.md` Section 2, `checks/order12/`,
  `checks/growth9/`) concern the rows when h = bA - b(I-C) != 0 (dh_5 >= 6), not columns with distinct nodes.
  `realization/dirk/lower2/NOTES.md` line 110 treats d_5 >= 6 as a case, for DIRK methods. The growth_measure_b check reaches the
  same conclusion; the relaxed_games checks report d_5 >= 6 only as search evidence over finite fields [M].
So for ends of tableaux (p >= 8 at k = 4; p large enough for Lemma 2 above) with distinct nodes the proved bounds are:
d_4 >= 4 (lem:opening: d_4 = 3 forces d_j = j-1 for j <= 4 and then c_4 = c_5), d_5 >= 5 (lem:growth), d_6 >= 7, d_7 >= 9,
d_8 >= 11 (Lemma 2 from k = 5). From k = 5 on these are the general bounds. **I agree with the other checker.** Consequences:
- growth_measure Status item 5: "4, 6, 8" should read "4, 5, 7"; "the first open small case is k = 7 (10 or 11)" is wrong
  (S4).
- Committed text that relies on the distinct-node bounds 6, 8, 10, 12 should be corrected: FINDINGS 176 ("For ends of tableaux
  the proved distinct-node bound d_7 >= 10 is thus attained" — the proved bound is 9, so attainment is not shown; d_7 <= 10 is
  unaffected); `realization/lift_play7/NOTES.md` item 1; `realization/relaxed_games/NOTES.md` Section 0 (the quoted d_k >= 4, 6, 8),
  Summary item 4 and Section 2 "Consequence" (the bounds 10 and 12, and the gaps 0, 1, 2, 4 computed from 10, 12, 14, 16 in
  NOTES2). The statements there that use only the upper bounds (d_7 <= 10, d_8 <= 13, ...) are unaffected.

### Files here
`rec_beam.py`, `rec_beam3.py` (rerun drivers), `realize.py` (independent realization and verification), `neg.py`
(negative controls), `wtest.py` (dim W test), `dimsQ.py` (dim E_j of stored game_search systems), `job8.sh`, `job9.sh`
(workstation batches), `logs/` (all run logs, realization results `realize_g.log`, `realize_r.log`, `neg.log`, `wtest.log`).
Workstation runs finished; no process of this check is running.
