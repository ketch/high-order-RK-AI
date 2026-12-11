# Measuring the growth of d_k = dim F_k for linear problems (one end)

Date: 2026-12-10. One AI agent. Not peer reviewed. Labels: [P] proved here (short argument, not checked);
[M] exact computation modulo the prime P = 268435399 with random choices; [Q] quoted; [H] hypothesis drawn from the data.

**Checked twice (2026-12-11), both verdicts "holds with corrections":** `../checks/growth_measure_a/CHECK.md` (check A) and
`../checks/growth_measure_b/CHECK.md` (check B). Both confirm the Fact, Lemma A and the exactness of the U-game for distinct
nodes, reproduce the generic-beam counts at k = 4..10, and realize the systems found as actual (A, C, eta). Corrections are
applied below and marked "[corrected, check A]", "[corrected, check B]" or "[corrected, checks A and B]"; statements made out of
date by later checked work are marked "[superseded: ...]". Values that the two checks state differently were rechecked against
`beam_results.txt` and `../quadratic/construct/sequences.json`. **Important correction (Status item 5):** for distinct nodes only
d_4 >= 4 improves on the general bounds; d_5 >= 6, d_6 >= 8 (and the derived d_7 >= 10, d_8 >= 12) are not proved.

## Status

| k | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 14 | 16 | 18 | 20 | 22 | 24 | 26 | 28 | 30 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| stages found here, generic beam [M] | 9 | 12 | 15 | 19 | 23 | 28 | 32 | 37 | 42 | 54 | 67 | 82 | 97 | 114 | 132 | 152 | 174 | 197 |
| d_k of these | 4 | 6 | 8 | 11 | 14 | 18 | 21 | 25 | 29 | 39 | 50 | 63 | 76 | 91 | 107 | 125 | 145 | 166 |
| pipeline with the best sequences, `../quadratic/construct/` [Q] | 9 | 12 | 15 | 20 | 26 | 31 | 36 | 41 | 47 | 59 | 71 | 85 | 99 | 113 | 129 | 145 | 161 | 178 (169 at k=29) |
| best known in fact [Q] | 8 | 11 | 14 | | | | | | | | | | | | | | | |

Stages = least dim E_k found for a system admissible at k (N(k) below); d_k = stages - k - 1. Last row: d_4 = 3, d_5 = 5,
d_6 = 7 occur in known methods (lem:opening of `writeup/proof/short_proofs.tex`; order 12 with 19 stages).

[corrected, checks A and B] The first two rows first gave the least count over the runs *at* k only: 33, 84, 98, 116, 136, 157,
179 stages (d_k = 22, 65, 77, 93, 111, 130, 150) at k = 10, 18, 20, 22, 24, 26, 28. A system admissible at k' is admissible at every
k <= k', with dim E_k = d_k + k + 1, so the prefixes of the stored d-sequences also count; the least values over all prefixes in
`beam_results.txt` are now in the table (rechecked from the file). The k = 10 value 32 is also found directly by beams with
B = 40 (check A's rerun of `beam.py`, check B's own beam). At odd k not in the table the prefixes give 48, 60, 74, 89, 105, 123, 142,
163, 185 stages at k = 13, 15, ..., 29 (d_k = 34, 44, 56, 69, 83, 99, 116, 135, 155). The improvements at k >= 20 come from the
B = 40 runs at k = 28, 30. [corrected, check B] The k = 4 value 9 comes from `beam3.py` (row model, `res3`); the distinct-node
runs of `beam.py` start at k = 5, but check B's distinct-node beam also gives 9 at k = 4. [corrected, check B] The pipeline row
gives the best sequences of `../quadratic/construct/sequences.json` (values at k = 11, 14, ..., 30 added from that file). They
start from systems taken from known methods with repeated nodes (Butcher; Cooper-Verner and Stepanov at k = 5..9), so they are
not counts of the distinct-node pipeline of Theorem 1, whose plain count N1(k) is larger (N1 = 12, 15, 18, 25, 29, 33, 37 at
k = 4..10; 77, 89, 101, 120, 134 at k = 16, 18, 20, 22, 24; formula of Theorem 1 of `../quadratic/construct/NOTES.md`).

[superseded: `../game_search/NOTES.md`, FINDINGS 177, checked] As upper bounds on N(k), rows 1 and 4 are superseded by the
structured searches with repeated nodes, chains and special nodes: 8, 11, 14, 17, 21, 25, 29, 34, 39 stages at k = 4..12 [M]
(exact over Q or real number fields at k = 4..11) and 50, 61, 73, 87, 114 at k = 14, 16, 18, 20, 24 [M], below both the generic
beam and the pipeline. N(4) = 8 is now exact (d_4 >= 3 for every admissible system, checker A of game_search).

**What the data show, and what they do not.**
1. The beam search finds fewer stages than the pipeline for 7 <= k <= 21 (19, 23, 28, 32, 42 against 20, 26, 31, 36, 47 at
   k = 7, 8, 9, 10, 12; 97 against 99 at k = 20; 105 against 106 at k = 21), and **more** from k = 22 on (114 against 113 at k = 22,
   132 against 129 at 24, 142 against 137 at 25, 174 against 161 at 28, 185 against 169 at 29, 197 against 178 at 30).
   [corrected, checks A and B: the text said "the same at k = 20, 24 (98, 136 against 99, 137 at 20, 25)", which compares different
   k at 24/25, and "more from k = 28 on". Check A located the crossing "by k = 25 at the latest", check B at k = 22, using the
   pipeline values of `../quadratic/construct/sequences.json` at every k; rechecked from that file and `beam_results.txt`: k = 22.
   Against the plain distinct-node pipeline N1(k) (formula of Theorem 1 there) the beam has fewer stages through k = 24 (132
   against 134) and more from k = 25 on (142 against 141).]
   Its d-increments per degree grow like about 2 sqrt(k) (10-11 at k = 29), faster than the pipeline's sqrt(2k) (7.6).
   [corrected, check A: the increments 10-11 are those at the end of the k = 30, B = 40 run; in the middle of the same run
   (j = 19..25) they are 6-9, below 2 sqrt(j), so they are partly an end effect of each run.]
   So the beam is myopic at large k. It improves the lower-order terms. **It measures neither the true constant nor the
   constant of the generic game.** A fit a k^{3/2} + b k + c to k = 10..30 gives a = 1.94, which only reflects this.
   [corrected, check B: a = 1.94 is the fit to the table's earlier values; with the prefix values at k = 10..30 it is a = 2.04.]
   [superseded: FINDINGS 177, `../game_search/NOTES.md`: the structured searches beat both the generic beam and the pipeline.]
2. Both searches use generic choices. They miss the known optimum at small k by one stage (d_4 = 4 instead of 3, so
   d_5 = 6 and d_6 = 8 instead of 5 and 7). The opening of lem:opening needs a coordinated non-generic choice over three
   stages and a repeated node (Section 4). The model with repeated nodes and pair moves, also with generic choices,
   does not find it either (k = 4..10 [corrected, checks A and B: the text said k = 4..6; `beam_results.txt` holds all 42
   `beam3.py` runs at k = 4..10, with the generic-beam counts 9, 12, 15, 19, 23, 28, 33]).
   [superseded: FINDINGS 177, `../game_search/NOTES.md`, Section 2: a structured search reaches 8, 11, 14 at k = 4, 5, 6 with the
   opening chain. "Coordinated non-generic choice" is overstated (check A, S2): after two generic stages the node can be computed
   as a root of a rank-drop polynomial; what the searches here lack is the special node.]
3. **Increments.** In all systems found, the d-increments over two degrees are far above Theorem 1 of
   `../superlinear/PROOF.md` and above 6 from about k = 9 on:
   - on the minimal-stage paths (the d-sequences agree up to k = 18; `beam_results.txt`), d_(k+2) - d_k = 5, 6, 7, 7, 7, 8, 9, 10, 10, 11
     for k = 5, 6, ..., 14; the only pair (3,3) is at k = 6 (d_6, d_7, d_8 = 8, 11, 14), and no (2,4) occurs;
     [corrected, checks A and B: the d-sequences of the minimal-stage runs at k = 11..30 agree only through j = 16 (the k = 18 runs
     have d_17, d_18 = 57, 65, the runs at k >= 20 have 56, 63; the B = 40 runs differ from j = 19 on), and the best k = 10 run has
     d_10 = 22 against 21 in the k = 11 runs. The increments listed, the single pair (3,3) and the absence of (2,4) are correct for
     the common prefix.]
   - no system found has d_(k+2) - d_k <= 6 for k >= 7.
   The window search (cost = number of stages of order k or k+1, other stages free) gives 6, 7, 8, 8, 9, 10, 11, 11, 12, 14, 15, 16
   for K = 6..14, 16, 18, 20 [corrected, checks A and B: the value 16 at K = 20 was missing], larger than on the minimal-stage
   paths (13, 14 there at K = 16, 18), so it is the weaker heuristic. **These are upper
   bounds on the least increments and say nothing about whether 6 is impossible.**
   [superseded: FINDINGS 177 (`../game_search/`), check A, S3: systems found later have increments 6 for k >= 7, e.g.
   `game_search/res/qr9.json` (exact over Q) with d = (0,0,1,2,3,5,7,10,13,16), so d_9 - d_7 = 6 at k = 7 [X], and d_10 - d_8 = 6,
   d_11 - d_9 = 6 in `s10_B20.json`, `w14_B60.json` [M]. "No system found has d_(k+2) - d_k <= 6 for k >= 7" holds only for the
   searches of this note.]
4. **[H]** If generic choices were close to optimal, the true constant would be that of the generic game. The data
   suggest that this is near the construction's (2/3 per order). [corrected, check A: the data do not support this sentence and
   it is withdrawn; the beam values are upper bounds for the generic game, they exceed the pipeline from k = 22 on (item 1), and the
   fit gives about 2 k^{3/2}, twice the pipeline's 0.943 k^{3/2}. The data do not determine the constant of the generic game.]
   They do not test special choices at large k, so
   they do not decide between 0.236 and 0.667. For the threshold K0 of "7 per two degrees", the data are consistent with
   K0 about 7 (6 found only at k = 6, by both searches; nothing <= 6 from k = 7 on). This is weak
   evidence: the searches are heuristic and miss the known optimum at k = 4..6.
   [superseded: FINDINGS 177 (`../game_search/`; check A, S3; check B, Section 6): later systems have d_(k+2) - d_k = 6 at
   k = 7, 8, 9, so the [H] about K0 near 7 no longer describes the best known systems, and these generic searches do not
   describe the best known stage counts.]
5. **Not done:** the exhaustive enumeration modulo small primes. A Python engine (`exhaust.py`, distinct nodes) is
   too slow from k = 3 on at q = 11 [corrected, check A: `exhaust.py 11 3 3` finishes in 10 s on the laptop (min d_3 = 2); the
   bottleneck is k >= 4]. It would need a C++ implementation of Section 1, with the row model of Section 2 for
   repeated nodes. In the distinct-node game, the known theorems already give d_k >= 4, 6, 8 at k = 4, 5, 6 (lem:opening
   forces a repeated node for d_4 = 3, and d grows by at least 2 per degree), which the generic beam reaches. So the
   first open small case for distinct nodes is k = 7 (10 or 11).
   [corrected, checks A and B: **this is wrong.** Growth by two per degree (`../growth/PROOF.md`, Lemma 2) is proved only for
   5 <= k <= p-5, so it gives d_6 >= d_5 + 2 but not d_5 >= d_4 + 2; its Section 7 and `../checks/growth/CHECK.md`, Remarks
   item 3, say that the proof does not apply at k = 4, and lem:growth gives only one per degree. These are theorems about ends of
   tableaux, not about systems admissible at k. What is proved for ends of tableaux with distinct nodes is d_4 >= 4 (lem:opening),
   d_5 >= 5 (lem:growth), d_6 >= 7, d_7 >= 9, d_8 >= 11 (Lemma 2 from k = 5); from k = 5 on these are the general bounds.
   For plays of the distinct-node game, check B (Section 4a) proved d_4 >= 4 [P, S, M]. So the first open small case for
   distinct nodes is **k = 5 (d_5 = 5 or 6)**, for tableau ends and for game plays; later cases are open too (at k = 6, 7 the
   proved bounds 7, 9 for tableau ends are below the least values found in the game, 8 and 10; check A, S4). Search evidence
   for d_5 >= 6: all 30 beam runs of check B at k = 5 give d_5 = 6, and `../checks/relaxed_games_a/` found no distinct-node play with d_5 <= 5 over F_11, F_13 [M].]
   [superseded: FINDINGS 176 (`../lift_play7/NOTES.md`, exact over Q) and FINDINGS 182: d_7 <= 10 and d_8 <= 13 in the
   distinct-node game, with special nodes; "the generic beam reaches" the optimum is not the case at k = 7, 8 (19, 23 stages
   against 18, 22). The exhaustive distinct-node search at k = 4, 5 over F_11, F_13 was done by checker A of `../relaxed_games/`.]

## 1. The one-end problem

Source: `../quadratic/lower/NOTES.md` (Lemma 1, the Fact), `../quadratic/construct/NOTES.md` (Section 1), `../superlinear/PROOF.md` (setting).

A *system* is (A, C, eta) on n stages with A strictly lower triangular and C = diag(c). It is *admissible at k* if every linear
relation sum a_w w(A,C) eta = 0 among words of length <= k implies sum a_w w(J,t) 1 = 0 (unique polynomials up to degree k).
Every end of a tableau of order p >= 2k+1 (and, with the conventions of PROOF.md, 2k <= p) is admissible at k. E_k, F_k, d_k as in
PROOF.md. **N(k)** = least dim E_k of a system admissible at k. By the joining theorem of `../quadratic/construct/` (FINDINGS 53),
the least number of stages at even order p is determined by N near p/2, up to O(p). The *sequences* (d_1, ..., d_k) are those
of systems admissible at k.
[corrected, check A: "Every end ... is admissible at k" is correct when read as "the start end for 2k <= p, the finish end for
2k <= p-1" (PROOF.md, Setting). The joining sentence is shown only for systems with A eta = C eta: the lower-bound side holds
(n >= dim E_q + dim Fh_(q-1), both ends admissible), but the upper side, Theorem 2 of `../quadratic/construct/NOTES.md`, takes
systems (A, C, 1) with A1 = c, and with weights z it is Corollary 3(a) there (needs A eta = C eta). That a least system of the
general class (A eta != C eta allowed, d_1 > 0) can be converted to such a system, and to an ordinary tableau (all eta_s != 0),
with O(p) extra stages is shown in the record only for the pipeline (`../quadratic/construct/ORDINARY.md`). All systems realized
by check A have A eta = C eta.]

Row form (the Fact): admissible at k iff for every nu in P_k^* there is a row r of *order* k with functional nu
(r w eta = nu(w^) for |w| <= k). R_j(m) = rows of order j supported on stages <= m; M_j(m) their functionals; U_j(m) = annihilator of M_j(m)
in P_j (the polynomials of the columns of E_j that vanish on stages 1..m).

**Lemma A [P].** (i) R_j(m)/R_j(m-1) has dimension <= 1. Call the *order* h_m of stage m the largest j for which it is 1. Then
d_j = #{m : h_m < j}. (ii) If stage m has node y, order H and new row r (r_m = 1) with functional nu, then alpha = rA and
sigma = r(C - y) are rows of order H-1 on stages < m with functionals nu o J and nu o (t-y), and sigma vanishes at all earlier stages with
node y. (iii) Conversely (Lemma 1 of LOWER and its remark), any such (y, nu, sigma, alpha) is realized by a new stage, with
r_i = sigma_i/(c_i - y) for c_i != y and r_i = 0 for c_i = y.
*Proof.* (i) R_j(m) is R_j(m-1) plus at most one row with nonzero entry at m; d_j = n - dim R_j(n). (ii) sigma w eta = nu(t w^) - y nu(w^)
for |w| <= H-1, and sigma_m = 0, sigma_i = r_i (c_i - y). (iii) Lemma 1 of LOWER. QED

[corrected, check A] In (i), the identity d_j = #{m : h_m < j} needs admissibility at j. In general the functional map
R_j(n) -> P_j^* has kernel the rows annihilating E_j and image M_j(n), so #{m : h_m < j} = n - dim R_j(n) = dim E_j - (j+1) + u_j
(u_j = dim U_j), which equals d_j = dim E_j - (j+1) exactly when U_j = 0. For a system admissible at k this holds for all j <= k,
which is how (i) is used; for intermediate states of a play #{h_m < j} is not d_j. The same hypothesis is needed for the
parenthesis "U_j(m) = the polynomials of the columns of E_j that vanish on stages 1..m"; for partial systems U_j is the
annihilator of M_j, which is how the programs use it. (Check B derives d_j = n - dim R_j with d_j read as dim F_j, F_j the
columns of E_j with polynomial 0 in the stacked space; the two readings agree under admissibility.) Parts (ii) and (iii) are
correct as written. [Remark, check B, not an error: in (iii) the entries r_i at stages with c_i = y are free; different choices
give different row spaces R_j(m), which matter for later repeated-node moves, and `rows.py` uses only r_i = 0, so it explores a
subfamily.]

So a system is exactly a sequence of such moves. **With distinct nodes** the state is (U_0, ..., U_k), and a move with node x and order H is a
hyperplane K of U_H that contains W_x(H) = J U_{H-1} + (t-x) U_{H-1}, followed by U_j <- U_j cap K for j <= H (the game of
`../quadratic/construct/NOTES.md`, Section 1, which is therefore exact for distinct nodes). A move is useful at an interval of levels [L, H].
**With repeated nodes** the condition on sigma involves its entries, so the state must contain the rows themselves (`rows.py`). Allowing a
repeated node in the U-game without this condition is wrong: it lets the node 0 be reused and gives d_2 = 0 (C is then not diagonal in effect).

## 2. Programs

- `game.py`, `exhaust.py`: exact U-game over F_q, all nodes distinct and all hyperplanes (maximal moves only), identified up to the scaling t -> ct.
  Correct at k = 2 (4 stages, d = (0,1) or (1,2)); too slow beyond. [corrected, check A: `exhaust.py 11 3 3` finishes in 10 s
  (d = (0,1,2), (0,1,3), (1,2,3), min d_3 = 2); too slow from k = 4 on.]
- `gen.py`: the U-game modulo P with random ("generic") choices. Move (x, H, L): fresh random node x, random hyperplane of U_H containing
  W_x(H) + U_{L-1}, extended greedily to the highest order (a stage of order H whose row extends is dominated by the extension).
  `special_nodes`: nodes x where dim W_x(H) drops below its generic value (roots of a determinant modulo P). They occur, rarely
  (12 times in 1910 checks), and did not lower any count at k <= 10.
  [corrected, check A: the code returns special nodes only when a generic node has no move at level H (generic W_x(H) = U_H),
  not whenever dim W_x(H) drops below its generic value. The count "12 times in 1910 checks" has no stored log and was not
  checked.] [superseded: FINDINGS 176, 182 (`../lift_play7/`, `../relaxed_games/`): special nodes, in exactly the case the code
  handles (generic slack 0), do lower the distinct-node counts, to d_7 = 10 < 11 and d_8 = 13 < 14; the runs here did not find
  those plays (the second special move needs a codimension-one condition on an earlier state). The statement holds only for
  these runs.]
- `beam.py`: beam search over the number of stages, all (H, L) and the node 0, key = cost + lam * sum_j dim U_j/(k+1); cost = number
  of stages with order in a window ([0, k-1] gives d_k; [K, K+1] with k = K+2 gives d_(K+2) - d_K).
- `rows.py`, `beam3.py`: exact row model with repeated nodes (Lemma A), random choices; candidate nodes: fresh, 0, three earlier nodes;
  pair moves: a fresh node xi used for two stages with nu_B o J = nu_A modulo old rows.
- `run_jobs.sh`: one pinned single-threaded worker per given core, memory cap, PIDs recorded.
- `beam_results.txt`: all completed runs (k, window, stages, cost, beam width B, lam, d_0..d_k).

Observations used above [M]: dim W_x(H) = min(u_H, 2u_{H-1} - u_{H-2}) (u_j = dim U_j) in all 940 cases checked in random play at k = 10.
Transitions looked like functions of (u, H, L) at k = 7, but **not in general**: a BFS over dimension vectors that assumed this gave 56 stages at
k = 14, where the beam found 54. So the generic game is not a game on dimension vectors.
[corrected, check A: the formula for dim W_x(H) is not a rule of the generic game. Check A confirmed it in all 6708 cases of 40
random plays at k = 10 (check B: 1880 cases, no exception), but it fails in 4 of 169 states along the stored 35-stage k = 10 beam
play (dim W one below the formula, e.g. u = (0,0,0,0,0,1,3,6,8,9,10), H = 8: dim W = 7, formula 8). The BFS over dimension vectors
(56 at k = 14) has no stored script or log and was not checked.] [superseded: `../relaxed_games/NOTES.md`, facts (F5)-(F7) and
C1, FINDINGS 182: generic dim W_x(H) = 2u_(H-1) - v_(H-1) with the extra invariant v_j = dim Delta(U_j), v_(H-1) >= u_(H-2),
which explains the deviations.]

## 3. Runs

Workstation, 2026-12-10, about 30 minutes, 22 cores, at most 4 GB each (peak far below). Batch 1: `beam.py`, k = 5..30, B = 10, 40,
lam = 0.5, 1, 2. Batch 2: window mode, K = 6..20, B = 20, 60. Batch 3: `beam3.py`, k = 4..10. Batches were stopped after 30 minutes;
the results are in `beam_results.txt` (B = 40 finished only for k = 28, 30; batch 3 only for k = 4..6). Varying lam changed almost nothing; B = 40
helped at k = 30 (197 against 203).
[corrected, checks A and B: batch 3 finished for k = 4..10 (all 42 `beam3.py` runs are in `beam_results.txt`; check A found them
finished in the workstation logs). corrected, check A: varying lam did matter at k = 10, B = 10 (lam = 2 gives 33, lam = 0.5 and 1
give 35); B = 40 at k = 10, not finished in the original run, gives 32 (check A's rerun with the original seed).]

## 4. Why the generic searches miss the opening

lem:opening (d_j = j-1 for j <= 4) has c_4 = c_5 = xi, the row u_3 of stage 4 has functional int_0^xi, and u_4 = ev_xi with u_4 C = xi u_4,
so sigma = 0 for stage 5. This requires (Lemma A) that int_0^xi (xi - s) f(s) ds be available at order 2 from stages 2, 3: the functional of stage 3 must
be chosen in terms of the node of stages 4 and 5. A search must anticipate the node, which random choices do not. The pipeline of LOWER also uses
special functionals (nu(J^l p_i f)), which the beam does not offer, and this is the likely reason why it loses to the pipeline at large k.

[corrected, checks A and B] The analysis is correct (check B gives the exact condition: with y = c_4 = c_5, stage 5 exists iff
2a + by = 0, where g = at + bt^2 spans the kernel of stage 3's functional on U_2 = tP_1). But "the functional of stage 3 must be
chosen in terms of the node" and "a search must anticipate the node" are overstated: the coordination can be done in either
order. Given a generic stage 3, the node y = -2a/b works (if it differs from 0, c_2, c_3); `../game_search/NOTES.md`, Section 2,
computes it after two generic stages as a root of a rank-drop polynomial. What the searches here lack is this special node (the
pair moves of `beam3.py` use a fresh random xi). Check B also proved that the distinct-node game cannot reach d_4 = 3 (its
Section 4a), and found in the row model that no generic choice of node coincidences (120 patterns) gives a useful order-4 stage 5,
which supports item 2.

## 5. Recommendations

- To measure the truth, the searches need structured candidate moves: functionals of the forms ev_xi o J^l o p(t) for planned nodes xi (as in the
  pipeline and the opening), and repeated nodes with sigma = 0. A beam over such structured moves, seeded with the pipeline, is the next step.
- An exhaustive C++ enumeration of the U-game (distinct nodes) at k = 7, 8 over F_q, q about 23-29, would settle the first open small cases for
  distinct nodes. The row model with repeated nodes needs a canonical form up to changes of basis within each node class.
- For the lower-bound program (FUTURE_TASKS, High), the data give no counterexample to d_(k+2) >= d_k + 7 from k = 8 on, but they are not evidence
  of impossibility either.

[superseded: recommendation 1 was carried out in `../game_search/` (FINDINGS 177: structured moves, chains, special nodes, seeded
searches), and an exhaustive distinct-node search at k = 4, 5 over F_11, F_13 by checker A of `../relaxed_games/` (FINDINGS 182).
With the correction to Status item 5, the first open small case for distinct nodes is k = 5, not k = 7, 8. The last item is
superseded by check A, S3: systems of `../game_search/` (FINDINGS 177) have d_(k+2) - d_k = 6 at k = 7, 8, 9, so they are
counterexamples to d_(k+2) >= d_k + 7 at those k for admissible systems (not shown for ends of tableaux; the end_profiles note,
unchecked, reports finish ends of real methods with d_9 - d_7 = 5 [N]).]
