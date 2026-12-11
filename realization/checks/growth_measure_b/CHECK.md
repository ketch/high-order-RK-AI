# Check B of `realization/growth_measure/NOTES.md` (2026-12-10) and its programs

Date: 2026-12-11. Independent checker B (one AI agent). Not peer reviewed.
Labels: [P] proved here by hand; [S] symbolic computation (sympy, exact over Q(a, b, x4, x5)); [M] exact computation
modulo the prime Q = 2^61 - 1 with random choices; [Q] quoted.

## Verdict: **holds with corrections**

The setting (the Fact, Lemma A, the exactness of the U-game for distinct nodes, the failure of the U-game for repeated
nodes) is correct; I derived it from the definitions and found no error. The generic-beam stage counts 9, 12, 15, 19, 23 at
k = 4..8 are reproduced by my own engine, and every system found was rebuilt as a matrix triple (A, C, eta) and verified
directly. The analysis of the opening (Section 4) is correct; I sharpen it to an exact condition and add a short proof that
the distinct-node game cannot reach d_4 = 3. The corrections concern the bookkeeping of the Status table (it understates the
recorded runs, and the comparison with the pipeline is wrong from k = 22 on) and the lower bounds quoted in Status item 5
(d_5 >= 6 for distinct nodes is not given by any cited theorem, even for tableaux).

## 1. What I did

1. **Derivations first.** From the definitions (system, admissible at k, rows of order j) I derived the Fact, Lemma A (i)-(iii)
   and the legality condition with repeated nodes (Section 2), then compared with Section 1 of the notes. (The statements of
   the Fact and of Lemma A are in the same paragraph as the definitions, so I saw the statements but not the proofs.)
2. **Own engine** `engine.py`, written without reading `growth_measure/*.py`: arithmetic modulo Q = 2^61 - 1 with Python
   integers. Two layers: `UGame`, the distinct-node game on the spaces U_j, with greedy extension of a move to higher orders;
   and `System`, an actual (A, C, eta) built stage by stage by Lemma A (iii), with rows, functionals and the repeated-node
   condition computed from the matrices. `System.verify` recomputes everything from scratch: the spaces
   V_j = span{(w(A,C)eta, w(J,t)1) : |w| <= j} by closure under (A, J) and (C, t); admissible at k iff no element of V_k has
   column 0 and polynomial != 0; dim F_j = dim V_j - (j+1); dim E_j = rank of the column parts.
3. **Beam** `beam_distinct.py`: own beam search in the distinct-node game (fresh random node for every stage, all (H, L)
   with 0 <= L <= H <= k, key = cost + lam * sum_j dim U_j/(k+1), at most two states per (dim vector, d vector)). The best
   play is realized as (A, C, eta) and verified by `System.verify`. Runs on the workstation (two pinned single-threaded
   workers, 8 GB cap, under 1 hour in all): k = 4..10 complete, B = 10, 40, 150, lam = 0, 0.5, 1, 2, 5, seeds 1, 2
   (30 runs per k; `logs/`, `summarize.py`); k = 11, 12 stopped early.
4. **Opening**: `opening_symbolic.py` [S], `controls.py` [M] (degenerate branches; negative controls of the verifier),
   `opening_rows.py` [M] (row model with repeated nodes), `node0.py` [M] (reuse of node 0), `dimW.py` [M].
5. **Data audit** of `beam_results.txt` against the Status table and the three "What the data show" items, and of the
   pipeline values against `realization/quadratic/construct/NOTES.md` and its `sequences.json`.

## 2. Derivations [P]

Notation as in the notes: a system (A, C, eta) on n stages, A strictly lower triangular, C = diag(c); w^ = w(J,t)1;
P_j = polynomials of degree <= j. Let alpha_j: (formal combinations of words of length <= j) -> K^n, w -> w eta, and
beta_j: the same -> P_j, w -> w^. beta_j is onto (C^i -> t^i).

**The Fact.** Admissible at k means ker alpha_k <= ker beta_k. A row r has order j with functional nu iff
r o alpha_j = nu o beta_j. If admissible, beta_k = phi o alpha_k on E_k for a linear phi, and every nu o phi extends from E_k to
a row. Conversely, if every nu o beta_k equals some r o alpha_k, then ker alpha_k lies in the kernel of every nu o beta_k,
hence in ker beta_k. So: admissible at k iff every nu in P_k^* is the functional of a row of order k. Since beta_j is onto,
nu is determined by r, and the rows of order j form a subspace R_j = annihilator of F_j := alpha_j(ker beta_j) (the columns
with polynomial 0); this holds without admissibility, so dim F_j = n - dim R_j always. Agrees with the notes.

**Lemma A (i).** R_j(m) = R_j(m-1) + (at most one row with r_m != 0), so the quotient has dimension <= 1; a row of order
j+1 has order j, so the indicator is nonincreasing in j, and h_m is well defined (infinite for a stage like stage 1, ev_0).
d_j = n - dim R_j(n) = #{m : h_m < j}. Agrees.

**Lemma A (ii).** If r (r_m = 1, supported on stages <= m) has order H and functional nu, then for |w| <= H-1:
rA w eta = nu(J w^) and r(C - y) w eta = nu(t w^) - y nu(w^). rA is supported on stages < m (A strictly lower), and
sigma = r(C - y) has sigma_m = 0 and sigma_i = r_i (c_i - y), so it vanishes at every earlier stage with node y. Agrees.

**Lemma A (iii), including repeated nodes.** Given y, nu in P_H^* and rows alpha, sigma of order H-1 on stages < m with
functionals nu o J and nu o (t-y), sigma = 0 at the stages with node y: put r_i = sigma_i/(c_i - y) where c_i != y, r_i
arbitrary where c_i = y, r_m = 1; row m of A = alpha - r'A (r' = r without stage m); eta_m = nu(1) - r' eta. Then
r(C - y) = sigma, rA = alpha, r eta = nu(1), and induction on the word length gives order H. Earlier rows keep their orders
(earlier entries of the columns do not change). If H >= 1 and A eta = C eta held before, it still holds:
r(A - C)eta = nu(t) - nu(t) = 0 gives ((A - C)eta)_m = 0. Agrees with the notes, which take r_i = 0 at the stages with
node y. *Remark (not an error):* these entries are free, and different choices give different row spaces R_j(m), which matter
for later repeated-node moves; the row model of `rows.py` uses only r_i = 0, so it explores a subfamily.

**The repeated-node condition with U^(y).** Let M^(y)_{H-1} be the functionals of the rows of order H-1 that vanish at all
earlier stages with node y, and U^(y)_{H-1} its annihilator (with admissibility: the polynomials of the columns of E_{H-1}
that vanish at all earlier stages except those with node y). By (ii) and (iii), a stage with node y, order H and functional
nu exists iff nu kills J U_{H-1} + (t-y) U^(y)_{H-1}; it is useful iff nu does not kill U_H. U^(y) contains U_{H-1}, and
(t-y) U^(y)_{H-1} lies in U_H, so a repeated node is never easier for a fixed state. For a new node, U^(y) = U and this is
the game of `quadratic/construct/NOTES.md`, Section 1; the update U_j <- U_j cap ker nu (j <= H) follows from (i), and the
levels that change form an interval [L, H] because U_j <= U_{j+1}. So the U-game is exact for distinct nodes, and the state
must contain rows for repeated nodes. Both statements agree with the notes; `game_search/NOTES.md` writes the same condition.

**Node 0 reused** [M, `node0.py`]: in the U-game without the row condition, stage 2 with node 0 is legal at orders 1, 2, 3 and
gives d = (0, 0, 0, 0) at k = 3; in the row model no useful stage with node 0 exists at stage 2. Confirms the notes.

**dim W_x(H) = min(u_H, 2u_{H-1} - u_{H-2})** for generic x: 1880 cases in random play at k = 10, no exception [M, `dimW.py`].

## 3. Generic beam counts at k = 4..8 [M]: confirmed

Every row: 30 runs (B = 10, 40, 150; five values of lam; two seeds). Every best play was realized as (A, C, eta), and
`System.verify` confirmed admissibility at k, n = dim E_k, and dim F_j equal to the game's d_j for all j.

| k | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---|---|---|---|---|---|---|
| least dim E_k found, own beam | 9 | 12 | 15 | 19 | 23 | 28 | 32 |
| notes (Status table) | 9 | 12 | 15 | 19 | 23 | 28 | 33 |
| d_k | 4 | 6 | 8 | 11 | 14 | 18 | 21 |

The d-vector of every best run is (0, 0, 1, 2, 4, 6, 8, 11, 14, 18, 21), with orders 1, 2, 3, 3, 4, 4, 5, 5, ... after
stage 1, as in `beam_results.txt`. No wider beam (B = 150) or other lam found fewer stages at k = 4..9. At k = 10 my beam
found 32 in 16 of 30 runs (B = 40 and 150), one fewer than the table; this agrees with correction 1. The runs at k = 11, 12
were stopped after 9 runs at k = 11 with B = 10 only (best 38, against 37 in the notes); they are not needed for this check
and say nothing about the notes' value at k = 11. Summary: `logs/summary.txt`.

Negative controls of the verifier (`controls.py`): removing the last stage, changing one entry of A, or changing one node of
a verified k = 5 system makes `verify` report "not admissible" in each case.

## 4. The opening: confirmed, with a sharper statement

**4a. The distinct-node game cannot reach d_4 = 3 [P, S, M].** In the game, stage 1 must be node 0 with ev_0 (for x != 0,
J P_{H-1} + (t-x) P_{H-1} = P_H). After stage 1, U_j = t P_{j-1}, and W_x(H) = U_H for every x != 0 and H >= 2, so stage 2
has order <= 1. Stages that change no U_j can be dropped with distinct nodes. Since U_0 = 0 after stage 1, stage 2 has order
exactly 1 and then U_1 = 0; stage 3 has order <= 2 by the same computation, hence exactly 2; stage 4 has order <= 3, and if it
had order 2, then U_3 = t P_2 would be unchanged and stage 5 would have order <= 3 (four stages of order < 4). So d_4 <= 3
forces orders 1, 2, 3 at stages 2, 3, 4 and order >= 4 at every later stage. Write
g = a t + b t^2 for the kernel of stage 3's functional on U_2 = t P_1. Stage 4 (node x4) is forced: K = span{Jg, (t-x4)g}.
A stage 5 of order 4 with node x5 needs dim(J U_3 + (t-x5) U_3) <= 3; the 4x4 determinant is
**-a^3 b x4 x5 (x4 - x5)/144** [S, `opening_symbolic.py`]. With distinct nonzero nodes, a = 0 or b = 0. In both cases stage 5
is possible, but afterwards U_3 = t P_1 (b = 0) or t^2 P_1 (a = 0) and W_x(4) = U_4 for every x, so no stage 6 of order 4
exists [hand computation, confirmed in `controls.py`]. So **d_4 >= 4 in the distinct-node game**, i.e. N(4) >= 9 for
distinct nodes. This is a proof for game plays, not only for tableau ends.

**4b. With a repeated node y = c_4 = c_5** [S]: rows of order 3 on stages 1..3 are multiples of e_1, so U^(y)_3 = t P_2 and
the condition is J U_3 <= (t-y) t P_2, i.e. (Jf)(y) = 0 for f in U_3. Both generators give y^3 (2a + b y)/12. So stage 5
exists iff **2a + b y = 0**, i.e. iff stage 3's functional is, modulo ev_0, f -> int_0^y (y - s) f(s) ds, and then
stage 5 has nu = ev_y and sigma = 0. This is the statement of Section 4. Precision: the coordination can be done in either
order. Given a generic stage 3, the node y = -2a/b works (if it differs from 0, c_2, c_3). So the opening needs a repeated
node and a node or functional chosen in terms of the other (non-generic), not necessarily a functional "chosen in terms of
the node" in advance.

**4c. Row model** [M, `opening_rows.py`]: the coordinated choice gives an 8-stage system, verified: admissible at 4,
dim F_j = (0, 0, 1, 2, 3), one repeated node. With a generic stage 3 and node c_4 for stage 5, no useful order-4 stage 5
exists (3 of 3 trials). Over all 120 coincidence patterns of the nodes of stages 2..5 (fresh, or equal to an earlier node,
including 0), generic choices otherwise: none gives a useful order-4 stage 5. An extra stage of order 4 with an already
available functional between stages 4 and 5 does not help either (3 of 3). This supports item 2 ("the model with repeated
nodes and pair moves, also with generic choices, does not find it").

## 5. Corrections

1. **The Status table understates the recorded runs.** A system admissible at k' is admissible at every k <= k', with
   dim E_k = d_k + k + 1, so the prefixes of the stored d-vectors give upper bounds too. From `beam_results.txt` alone, the
   least dim E_k is: k = 10: **32** (table 33; k = 11 runs have d_10 = 21; confirmed by my own beam, Section 3),
   18: **82** (84), 20: **97** (98), 22: **114** (116), 24: **132** (136), 26: **152** (157), 28: **174** (179), and at the
   odd k not in the table 13: 48, 15: 60, 17: 74, 19: 89, 21: 105, 23: 123, 25: 142, 27: 163, 29: 185. (The improvements at
   k >= 20 come from the B = 40 runs at k = 28, 30.) The fit a k^{3/2} + bk + c reproduces a = 1.94 on the table's values
   and gives a = 2.04 with the prefix values; the conclusion of item 1 (the beam is myopic) is unchanged.
2. **The comparison with the pipeline is wrong from k = 22 on** (Status item 1). The pipeline counts (best sequences with
   known starting systems, `quadratic/construct/sequences.json`, built and tested in `check_table.log`) are 106, 113, 121,
   129, 137, 145, 161, 169, 178 at k = 21, 22, 23, 24, 25, 26, 28, 29, 30. The notes compare 136 at k = 24 with 137 at k = 25
   and call it "the same". Correct comparison: the beam has fewer stages for 7 <= k <= 21 (at k = 20: 97 or 98 against 99; at
   k = 21: 105 against 106) and **more from k = 22 on** (114 or 116 against 113 at k = 22; 132 or 136 against 129 at 24; 152
   or 157 against 145 at 26; 174 or 179 against 161 at 28), not "from k = 28 on". Values quoted in the table itself
   (9, 12, 15, 20, 26, 31, 36, 47, 99, 169) match the source.
3. **Status item 5: the lower bounds d_k >= 4, 6, 8 for distinct nodes.**
   (a) They come from theorems about tableaux of order p, not about systems admissible at k (already noted by
   `checks/relaxed_games_a/CHECK.md`, item 5). For the game itself, d_4 >= 4 is proved in Section 4a above.
   (b) **d_5 >= 6 is not given by the cited results, even for tableaux.** The growth by two (FINDINGS 49,
   `growth/PROOF.md` Lemma 2) is proved for 5 <= k <= p-5, so it gives d_6 >= d_5 + 2 but not d_5 >= d_4 + 2;
   `checks/growth/CHECK.md`, item 3, states that k = 4 is not proved ("I have no proof"). cor:surplus gives d_5 >= 5. So for
   distinct nodes the cited results give d_4, d_5, d_6, d_7, d_8 >= 4, 5, 7, 9, 11 for tableau ends, which are the general
   bounds from k = 5 on. I did not find a proof of d_5 >= 6 elsewhere in the repository (searched `realization/`,
   `writeup/proof/short_proofs.tex`). Searches support it: my 30 beam runs at k = 5 all give d_5 = 6, and
   `checks/relaxed_games_a/` found no distinct-node play with d_5 <= 5 over F_13 [M].
   (c) Hence "the first open small case for distinct nodes is k = 7 (10 or 11)" should read: d_5 in {5, 6} is open (for
   tableau ends and for game plays), and so are the later cases. **This also affects later checked text** that calls
   d_7 >= 10 and d_8 >= 12 "proved for ends of tableaux" for distinct nodes: FINDINGS 176 ("For ends of tableaux the proved
   distinct-node bound d_7 >= 10 is thus attained"), `lift_play7/NOTES.md` item 1 ("the distinct-node bounds d_4, d_5, d_6 >=
   4, 6, 8 and hence d_7 >= 10, d_8 >= 12 are proved for ends of tableaux"), and the "proved bounds" quoted in
   `relaxed_games/NOTES.md` (Section 0, Summary item 4). Unless a proof of d_5 >= d_4 + 2 at d_4 = 4 exists that I did not
   find, these should say that only d_4 >= 4 (and the general bounds) are proved for distinct nodes.
4. **Status item 3: "the d-sequences agree up to k = 18" is not what the file shows.** The minimal-stage runs differ
   already at d_10 (22 in the best k = 10 run, 21 in the k = 11 runs) and at d_17, d_18 (57, 65 in the k = 18 runs; 56, 63
   in the k = 20 runs). The increments listed (5, 6, 7, 7, 7, 8, 9, 10, 10, 11 for k = 5..14) are the minima over all recorded
   runs, which I confirm, as well as "the only pair (3,3) is at k = 6", "no (2,4)" (on that sequence) and "no system found has
   d_(k+2) - d_k <= 6 for k >= 7" (all 144 recorded runs).
5. **Status item 3: the window list has 11 values for 12 values of K**; the value at K = 20 (16, from the k = 22 runs) is
   missing. The other values match `beam_results.txt`.
6. **Status table, k = 4:** the value 9 comes from `beam3.py` (row model with repeated nodes; `res3`); the distinct-node runs
   of `beam.py` (`res1`) start at k = 5. My distinct-node beam also gives 9, so the value is right for both models.
7. **"pipeline" row at small k:** the values 9, 12, 15, 20, 26 (k = 4..8) in the construct table come from starting systems
   taken from known methods with repeated nodes (Butcher, Cooper-Verner, Stepanov; `sequences.json`), not from the
   distinct-node pipeline of Theorem 1 (whose plain count N1(k) is larger). The label should say so.
8. **Section 3:** the notes say batch 3 finished only for k = 4..6, but `beam_results.txt` contains six `res3` runs at
   each of k = 7..10 (same counts as the distinct-node beam).

Side remark, outside this item: FINDINGS 177 compares its counts with "77, 89, 99 for the pipeline construction at
k = 16, 18, 20". 77 and 89 are the plain pipeline N1(16), N1(18) (my computation of the formula of construct Theorem 1;
N1(20) = 101), while 99 is the best-sequence count; the best-sequence counts at k = 16, 18 are 71 and 85
(`sequences.json`). The conclusion (61 < 71, 73 < 85, 87 < 99) is unchanged.

## 6. Statements superseded by later checked work

- **Status table, "stages found here" and item 1 (comparisons with the pipeline):** superseded by FINDINGS 177
  (`game_search/`, repeated nodes, chains, special nodes): 8, 11, 14, 17, 21, 25, 29, 34, 39 stages at k = 4..12 and 50, 61,
  73, 87, 114 at k = 14, 16, 18, 20, 24, below both the generic beam and the pipeline.
- **Item 2 ("both searches miss the known optimum at small k by one stage"):** the structured search of FINDINGS 177 reaches
  8, 11, 14 at k = 4, 5, 6 with the opening chain; N(4) = 8 is exact (d_4 >= 3 for all admissible systems, checker A of
  `game_search`).
- **Item 3 (the least increments) and item 4 [H] (generic choices close to optimal; constant near 2/3; K0 about 7):** these
  are statements about generic searches; FINDINGS 177 finds far fewer stages with special moves (and beats the formula
  N(k) = k + 1 + sum ceil(j/3) from k = 16 on), so the data of this note no longer describe the best known systems. The
  increments of the best systems of FINDINGS 177 were not examined here.
- **Generic distinct-node counts at k = 7, 8 (19, 23):** correct as results of generic beams (Section 3), but the
  distinct-node game itself does better with special nodes: exact plays with 18 stages (d_7 = 10) and 22 stages (d_8 = 13),
  and d_9 <= 16, d_10 <= 20 (FINDINGS 176, 182).
- **Item 5 ("the first open small case for distinct nodes is k = 7 (10 or 11)"):** answered in the upper direction by
  FINDINGS 176 (d_7 <= 10 in the game); the scope of the lower bounds was restricted to tableau ends by FINDINGS 182; see
  correction 3 for d_5.
- **Section 5, recommendations 1 and 2:** carried out in `game_search/` (structured moves, chains, special nodes, seeded
  searches) and `relaxed_games/` (searches over F_q at k = 4, 5).
- "best known in fact" 8 at k = 4: now exact (N(4) = 8, FINDINGS 177).

## 7. Files

`engine.py`, `beam_distinct.py`, `summarize.py`, `opening_symbolic.py`, `opening_rows.py`, `controls.py`, `node0.py`,
`dimW.py`; `jobs_core11.sh`, `jobs_core13.sh` (workstation job lists); `logs/out_core11.log`, `logs/out_core13.log`
(beam runs). Laptop runs took under a minute each.
