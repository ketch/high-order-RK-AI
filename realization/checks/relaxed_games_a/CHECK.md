# Check of `realization/relaxed_games/` (NOTES.md with its correction note, NOTES2.md): checker A

Date: 2026-12-11. One AI agent (checker A), line-by-line check. Not peer reviewed.
Labels: [P] proved (here: checked by hand); [X] exact computation; [M] computation over a finite field F_q; [N] numerical;
[H] hypothesis.
Computation: workstation, folder `~/rk_chk_rg_a` (`orig/` = copy of `realization/relaxed_games/`, `mine/` = this folder),
core 34, one single-threaded process, memory cap 8-16 GB (peak below 0.3 GB). Nothing was run on the laptop.

**Verdict: holds with corrections.** Every proved fact (F1)-(F8) is correct, up to two small imprecisions in the rules for the
defect when L = H. Every stored play passes an independent exact replay over F_q: d_7 = 10, d_8 = 13, and the k = 10 play
gives d_9 <= 16 [M]. The H1' counterexample is confirmed [M], and the h1p_search tables are reproduced exactly. exact.py
reproduces its log. Several statements in NOTES2 A1 are stated more strongly than the stored files support (items 4b-4d
below). The quoted bounds are quoted correctly. But the distinct-node bounds 4, 6, 8 (and 10, 12, ... derived from them)
come from theorems about tableaux. Neither note shows that they hold in the one-end game, and "d_7 = 10 attains the proved
bound" depends on that (item 5). [corrected 2026-12-11, checks growth_measure_a/b: of the bounds 4, 6, 8 only d_4 >= 4 is proved, even for tableau ends; see item 5.]

## 1. Facts (F1)-(F8) of NOTES.md Section 1 [P]: hold, with two imprecisions (1e)

Each fact was checked by hand, line by line. Each was also tested over F_q by `facts_check.py` (independent code,
`gf.py`, `game.py`): all states of 60 random plays at k = 5 (q = 11), 30 at k = 6 (q = 13), 6 at k = 7 (q = 31), and all states of the
three stored d_7 = 10 plays and of the d_8 = 13 play. That is 1276 states, 48 792 pairs (level, node) for (F1), (F2), (F5), 45 598 with x != 0 for (F3), (F4), and
73 197 pairs (x, x') for (F6), including every pair with an excess node. No failure (`logs/run3.log`). Notation: u_j = dim U_j, W_x(H) = J U_(H-1) +
(t-x) U_(H-1), Delta(U) = {g in P_(j-1) : g, Jg, tg in U}, v_j = dim Delta(U_j), eps_j = v_j - u_(j-1).

a. (F1) closure: correct. For j <= H and g in U_(j-1) cap ker nu: Jg is in J U_(H-1), and (t-x)g is in (t-x)U_(H-1), both inside
   W_x(H) (U_(j-1) is inside U_(H-1) by the chain of inclusions), so nu(Jg) = 0 and nu(tg) = x nu(g) = 0.
b. (F2), (F3), (F4): correct as written. In (F2), ((t-x)Jg)' = Jg + (t-x)g lies in W_x(H-1), which lies in U_(H-1). In (F4), x != 0 is
   used to get h(0) = 0 from (t-x)h(0) = 0. (F2) holds for every x, including x = 0.
c. **The slack bound (F5): correct.** For g in Delta(U), h = Jg satisfies h(0) = 0 and ((t-x)h)' = Jg + tg - xg, which lies in U. So
   J Delta(U) lies in T_x, and slack = u_H - dim W_x(H) >= u_H - 2u_(H-1) + v_(H-1). Small gap: the text deduces the bound
   through (F4), which is stated only for x != 0, while it claims the bound "for every x". For x = 0 the bound also holds:
   g -> tJg maps Delta(U) injectively into JU cap tU, since (tJg)' = Jg + tg lies in U. The test confirms this at x = 0.
   Also: U_(j-1) is inside Delta(U_j) by (F1), so v_(j-1) >= u_(j-2) and (F5) improves (F2).
d. **(F6) T_x cap T_x' = J Delta(U): correct.** If h is in both, then (x - x')h' is in U, so g = h' is in U; h = Jg since h(0) = 0,
   and tg = (h + th') - h is in U. The Kronecker remark is also correct: the common kernel of N and D is exactly J Delta(U)
   (h' in U and h + th' in U give g = h' in Delta(U)). So the pencil has v blocks L_0, and the generic dim T_x = v + #(right
   minimal indices >= 1).
e. **(F7) and (F8), the rules for eps: correct for L < H. Two statements need the restriction L < H:**
   - (F7) "eps_H changes by 1 - (drop of v_H)". If L = H, then u_(H-1) does not change, and the change is -(drop of v_H).
   - (F7) and (F8) "eps_L drops by 0 or 1". If L = H, the rule for eps_H applies instead (F8: eps_H' >= eps_H - 3, and the
     observed generic rule max(0, eps_H - 3) drops by up to 3).
   Everything else holds as written:
   - Delta(U_j cap ker nu) = Delta(U_j) cap ker nu for j <= H-1.
   - v_j drops by at most 1 there, and by exactly 1 if j-1 >= L.
   - v_j does not change for j > H.
   - eps_j does not change for j < L and for L < j < H.
   - eps_(H+1) grows by 1.
   - The formula of (F8): for L < H, eps_H' = dim{e in E : nu(Je) = nu((t-x)e) = 0}. The proof substitutes nu(a) = -nu(e) into
     nu(tg) = x nu(a) + nu(te). For L = H, eps_H' = dim{e in E : nu(e) = nu(Je) = nu(te) = 0}.

   `facts_check.py` tests each of these, including the exact formula of (F8), in every move of the plays above, and none fails.
   (The (F8) formula holds with equality, not only as a lower bound.)
f. Outside (F1)-(F8): Section 3 lists "v_j <= u_j - 1" as proved. It needs U_j != 0. (If U_j != 0 and Delta(U_j) = U_j, then
   U_j lies in P_(j-1) and is closed under t, which is impossible.)

## 2. The plays [M]: confirmed

**replay.py** (read line by line) checks every move:
- the node is new; the first node is 0, so node 0 is used only once;
- nu is supported on P_H;
- nu kills W_x(H) (explicit check when U_(H-1) != 0);
- nu does not kill U_H (assert in `engine.State.apply`);
- the levels that drop form an interval [L, H] (assert in `apply`);
- closure after every move;
- U_k = 0 at the end;
- d_k equals the claimed value.

It does not check that the node lies in 0..q-1 (the stored nodes do). It relies on the numba kernels of `engine.py`. "Special"
is taken against the largest dim W_x(H) over F_q^*. That is a lower bound on the generic value, which is enough for the label.

Rerun of `replay.py` on all stored plays (`logs/run1.log`): `s7r2b_best.json` plays 0, 1, 2 (k = 7, q = 31), `big8_101_best.json`
(k = 8, q = 31) and `r10_304_best.json` (k = 10, q = 41). All pass and reproduce the logs (`pat8.log`, `replay_r10.log`).

**Independent replay** (`verify_plays.py` with `game.py`, `gf.py`; pure Python modular arithmetic written from the definitions
of NOTES Section 0, nothing imported from the author's code; `logs/run2.log`) gives the same results:
- d_7 = 10, 18 stages, for all three F_31 plays. Their cut intervals are exactly the table of NOTES Section 2. Stages 10 and 12
  have slack 1 at a node where the generic slack (largest over F_31^*) is 0.
- d_8 = 13, 22 stages (F_31). Stages 10 and 12 are special at levels 6 and 7, and no other stage is special.
- k = 10, 31 stages (F_41): d = (0, 0, 1, 2, 4, 6, 8, 10, 13, 16, 20). The special stages are 10, 12, 14, 17, 19, 21, at top levels
  6, 7, 8, 9, 9, 10 (slack 1, generic slack 0), as stated in NOTES2 A2.

**d_9 <= 16 from the k = 10 play: correct.** 16 stages have order < 9. Restrict every functional to P_9. Each move with H <= 9
is unchanged. A move of order 10 becomes a move of order 9 cutting [L, 9] (nu|P_9 kills W_x(9), which lies inside W_x(10)), or it
cuts no level <= 9 and can be dropped. U_9 lies inside U_10 = 0. So the restriction is a k = 9 play with the same d_9.

The F_101 and F_211 versions (NOTES Sections 2, 5) come from `pattern_play.py` successes, which the author did not store.
See item 2b below for their reproduction.

**Reproduced** (`logs/run9.log`). `pattern_play_save.py` reruns the author's commands with the same seeds. It gives the same
success counts: 1/200 over F_211 at k = 7; 1/300 over F_211 and 4/300 over F_101 at k = 8. It stores the successful plays
(`logs/pp_saved_*.json`), and all six pass the independent replay, with d_7 = 10 or d_8 = 13 [M].

All of this is [M]: plays over F_q. No play over Q or a number field exists (NOTES2 A1).

## 3. The refutation of H1' (NOTES2 B) [M]: confirmed, with remarks

a. **Instance x = 1, kappa = 1 after stage 12 of the d_7 = 10 plays: confirmed** independently in all three F_31 plays. Here
   u = (0, 0, 0, 0, 0, 1, 3, 6), j = 5, and stages 13-18 all have order 7 = j+2. `verify_plays.py` lists every such state, and it
   finds more instances, all consistent with H1'' (x <= kappa):
   - d_7 plays: after stage 11, x = 1, kappa = 2;
   - d_8 play: after stages 11 and 12 (j = 5; kappa = 2, 1); after stage 14, x = 1, kappa = 2 (j = 6), as stated in NOTES2;
     after stage 15, x = 1, kappa = 1 (j = 6);
   - k = 10 play: after stages 11 and 12 (j = 5).
   These are complete plays, so they refute H1' in the distinct-node game over F_31 (and F_211, F_101 via pattern_play). That
   is [M]: as long as the d_7 = 10 play is not constructed in characteristic 0, H1' is refuted only modulo primes. The heading
   "false" in NOTES2 B should say [M].
b. **h1p_search.py (read line by line): correct for what it decides.**
   - It enumerates every node x in F_q^* and every hyperplane of U_H that contains W_x(H), once per hyperplane. A projective
     point of the functionals on U_H that kill W_x(H) is lifted to P_H through the RREF pivot columns, which is valid
     because W_x(H) lies in U_H.
   - Each search runs breadth-first over all moves of order >= j+2, with deduplication of states. "Exhausted" means that the
     whole reachable set was searched.
   - **The claim that it covers repeated nonzero nodes is correct.** By Lemma A(ii) of growth_measure Section 1, a real stage
     with a repeated node y needs nu o J in M_(H-1) and nu o (t-y) in the functionals of rows that vanish at the earlier
     y-stages. That forces nu to kill J U_(H-1) + (t-y) U^(y)_(H-1), with U^(y) containing U_(H-1), which is stronger than the
     relaxed condition. The state update is the same in both games (U_j <- U_j cap ker nu for j <= H), because the new row has
     order j for every j <= H.
   - Node 0 is excluded after stage 1, as the note says. The note's argument for excluding it is correct: right after stage 1
     no real stage with node 0 exists, while the relaxed W-condition would allow one.
   - Limits: (i) The program decides only whether U_j **can be killed** by stages of order >= j+2. It does not decide whether
     the play can then be completed with such stages. So its "instances" are not complete counterexamples to H1'. The refutation
     rests on the stored complete plays (item a). For the evidence about H1 and H1'' this is the right direction: if U_j cannot
     be killed, no counterexample exists from that state. (ii) The prefix states are random states of the relaxed game, so they
     include states that are not real. (iii) `logs/h1p5.log` and `h1p6.log` were written by an earlier version of the script
     (`h1p_search.py` on the workstation; the repository file is the workstation's `h1p_search2.py`). The only difference is
     the (x, kappa) counters. (iv) `h1p6.log` also contains a run at k = 7, q = 11 (203 searches, none kills U_j). NOTES2 does
     not mention it.
   - **Reproduction:** I reran the repository version with the arguments of `h1p7.log` (`5 11 60 50000 15`, `6 11 25 50000 16`;
     `logs/run7.log`). Both tables of NOTES2 B come out exactly: k = 5, 148 completed searches, killable only at (1,1) (2 of 19);
     k = 6, 232 completed searches, killable only at (1,1) (1 of 17). The counts in the text match the logs: k = 4, q = 7: 13;
     k = 5, q = 7: 82 and 3; k = 5, q = 11: 144 and 3; k = 6, q = 11: 240 and 3. The distinct-node instance (prefix nodes 4, 6, 9,
     3, 1, 7, continuation node 2) is in `h1p6.log` as stated. In this case it is only a killable state, see (i).
c. **The proved part [P]: correct.** Assume U_j(s) != 0, that the play ends with U_k = 0 (so U_j is killed after s), and that every
   later stage has order >= j+2 and a nonzero node. Each such stage cuts a set of levels [L, H] with H >= j+2. So if it cuts
   level j, it also cuts level j+1, and b = u_(j+1) - u_j never increases. A stage that cuts U_j != 0 has nu|P_(j+1) killing
   W_x(j+1), which lies inside W_x(H), but not U_(j+1). So the slack at level j+1 is >= 1, and (F3) gives u_(j+1) >= u_j + 2 at
   that time. Hence b(s) >= 2, that is, kappa(s) >= 1. The hypotheses (complete play, nonzero nodes) are the ones the note
   states. The relaxed node-0 example of NOTES2 (x = 1, kappa = 0) shows that the nonzero-node hypothesis is needed.

## 4. The exact partial construction (NOTES2 A1) [X]: computations reproduced; four statements need correction

I reran `exact.py logs/s7r2b_best.json 0 1 out.json` (46 s, 0.27 GB; `logs/run4.log`). It reproduces `ex7.log` line by line.
I read the code against the text of steps 1-5.

- **Stage 10 rational [P, X]: confirmed.** After stage 8, h in T_y(U_5) is restricted to the kernel of nu_8 and nu_8 o D_y
  (dimension >= 2, asserted). For stage 9, the functional must kill J u, (t-x)u, h, D_y h on U_5 of dimension 4. In
  coordinates this is a 4x4 determinant in which only the row (t-x)u depends on x, so it is linear in x (asserted degree 1).
  The run passes the exact checks: slack 1 at y, slack 0 at the test node 7919/13 (which implies generic slack 0). The
  nodes of stages 1-10 are 0, -37/7, -32/7, 51/2, -58/7, 3, 2, -17, x_9 (a rational number with about 60 digits), 29.
- **The stage-12 curve: confirmed.** The condition "z special at level 7 after stage 11" is that the 3x4 matrix of the
  conditions D_z h in U_6' on h in U_6' (dim 4) has rank <= 2. I checked that its three rows (two annihilators of U_6 and the
  stage-11 functional) express exactly D_z h in U_6'. The gcd G of the four 3x3 minors has total degree 9, with factors X, Z,
  X - Z and one factor of bidegree (1, 1). After division by G the resultant is constant, so there are no isolated solutions.
- **The degree-11 polynomial: confirmed.** On the curve the condition U_5 in W_z(7) (the 7x7 determinants [6 of the 8 rows of
  W_z(7); f]) has gcd of degree 11, with factors of degrees 1, 1 (squared) and 2 (fourth power). Equivalence used: at a node
  with slack exactly 1, the functional is unique up to scale, and its kernel in U_7 is W_z(7); so the cut is [6, 7] iff U_5
  lies in W_z(7). That is correct.

Corrections and gaps:

a. **G has a fifth factor that NOTES2 does not mention:** g(X)^2, with g quadratic in X alone. Degrees: 1 + 1 + 1 + 2 + 4 = 9.
   The roots of g are not real (-0.480 +- 0.770 i). `analyze_G.py` shows that at these roots the leading entry n[pidx] of
   the stage-11 functional vanishes. So the basis of U_6' that exact.py builds from it degenerates, and the minors vanish
   there for every z. The factor is an artifact of the parametrization, not a component of special nodes. But for these two
   (non-real) values of x_11 the method decides nothing. NOTES2 step 3 should list the factor and say why it is discarded.
b. **"More than 80 rational points of the curve tried" is not supported by the stored files.** exact.py tries 2 points per run
   (`for trial in range(2)`), with a fixed seed. The log, and my rerun, show the same two points x = 116/9 and x = 58. Since
   step 4 proves that the cut at z is [5, 7] at every point of the curve outside the degree-11 locus, the claim is not needed
   for the conclusion. It should be removed or backed by a stored run.
c. **"[X] ... the resulting state (u = (0, 0, 0, 0, 0, 0, 3, 6)) has generic slack 0 at level 7 and cannot be finished with
   stages of order 7" is not shown.** `rebuild()` tries only stages at random rational nodes. With generic slack 0 such a stage
   can never cut level 7, so failure is certain and says nothing about special nodes. Such a finish would also give d_7 = 10,
   since stage 12 and all later stages have order 7. So this branch should be labeled "not finished with generic nodes; special
   nodes not tried", not [X]. F_31 evidence [M] (`branch57.py`, `logs/run8.log`): 200 random prefixes following the pattern of stages 1-11 (133 completed).
   Every stage-12 move was tried, and every continuation by stages of order 7, at all nodes (special ones included) and on all
   hyperplanes. Results: 77 states after a [5, 7] cut, none of which can be finished; 4 states after a [6, 7] cut, all of which can.
   So the claim is supported over F_31 [M], but it is not [X]. In the three stored F_31 plays the only unused node with slack >= 1
   at level 7 after stage 11 cuts [6, 7], and the play then finishes (`finish_search.py`, `logs/run7.log`).
d. **Step 4, the two linear factors.** **Correction** (`analyze_L.py`, `logs/run8.log`). The two linear factors are:
   - x = -0.3235..., the squared factor, where c1 = 0 (z at infinity), as stated;
   - **x = 0**, the node of stage 1.

   So stage 11 fails at x = 0 because the node is already used, not because no move cuts [5, 6]: at x = 0, some functionals
   that kill W_0(6) do cut U_5. The quadratic factor (fourth power) has non-real roots. These are the same roots as the
   artifact factor g of item a (the basis degenerates there), so the reading "points where W_z(7) has rank 5" is not what
   happens. Neither of these changes the conclusion of step 5.
e. Steps 3-5 cover only one choice of stages 1-10 (seed 1). The text says so.

## 5. The quoted "proved bounds": quoted correctly; their validity for the one-end game is not shown

- d_k >= 0, 0, 1, 2, 3, 5, 7, 9, 11 (k = 0..8): `one_more/LEADS.md` line 6, verbatim.
- d_k >= 4, 6, 8 at k = 4, 5, 6 for distinct nodes: `growth_measure/NOTES.md` Status item 5, verbatim ("lem:opening forces a
  repeated node for d_4 = 3, and d grows by at least 2 per degree").
- The derived bounds are correct arithmetic from these: 10, 12 (k = 7, 8) in NOTES, and 14, 16, 18 (k = 9, 10, 11) in NOTES2.
  The same holds for the gaps 0, 1, 2, 4 to the found values 10, 13, 16, 20.
  [corrected 2026-12-11, checks growth_measure_a/b: the source statement is wrong. d_5 >= d_4 + 2 is not proved at k = 4 (`../../growth/PROOF.md`, Lemma 2, needs
  k >= 5; its Section 7 and `../growth/CHECK.md`, Remarks item 3), so for tableau ends with distinct nodes only d_4 >= 4, d_5 >= 5,
  d_6 >= 7, d_7 >= 9, d_8 >= 11 are proved; 14, 16, 18 at k = 9..11 hold as general tableau-end bounds (d_9 >= 14, FINDINGS 153,
  and growth by two). Gaps to the plays at k = 7..10: 1, 2, 2, 4.]
- The generic and beam values quoted (4, 6, 8, 11, 14, 18 at k = 4..9 from `growth_measure`; 0 0 1 2 4 6 8 11 14 17 20 from
  `logs/reps1.log`) match their sources.

**Caveat (affects NOTES Summary item 4, Section 2 "Consequence", Section 6, and NOTES2 A2).** The sources of the distinct-node
bounds are theorems about tableaux of order p, not about systems admissible at k:
- lem:opening of `writeup/proof/short_proofs.tex` assumes p >= 8;
- `growth/PROOF.md` and lem:growth use the weights b and the minimality of the tableau (lem:min).

A one-end play of the game need not be an end of a minimal tableau. So "d_7 >= 10 for distinct nodes" is not shown for the game
itself, and neither is anything above d_k >= k - 1 (the bound of the u-only relaxed game, NOTES Section 2).
`quadratic/construct/NOTES.md` line 139 says the same thing: "I did not check whether these bounds hold for all admissible
systems." So these statements are proved only for ends of tableaux:
- "d_7 = 10 (... modulo characteristic 0)";
- "the proved bound d_7 >= 10 is attained";
- "the first open small case ... is answered".

What the plays show is d_7 <= 10 and d_8 <= 13 in the game [M]. The statement that a valid relaxed game for distinct nodes cannot
exceed 10 at k = 7 is correct as it stands, since it uses only the upper bound.

Evidence for the game itself [M] (`d4_search.py`: exhaustive depth-first search over all distinct-node plays, all
hyperplanes, first nonzero node fixed to 1 by the scaling t -> ct; `logs/run6.log`, `logs/run7.log`):
- no distinct-node play has d_4 <= 3 over F_11 or F_13 (also none over F_7, where nodes are scarce);
- control: d_4 <= 4 is found at once.
- k = 5, q = 13: no distinct-node play has d_5 <= 5; control: d_5 <= 6 is found. (Over F_7 both runs fail because F_7 has too
  few nonzero nodes, so they say nothing.)

So the game agrees with the quoted bounds d_4 >= 4 and d_5 >= 6 over these fields [M]. That is evidence, not proof.
[corrected 2026-12-11, checks growth_measure_a/b: d_4 >= 4 for game plays is now proved (`../growth_measure_b/CHECK.md`, Section 4a); d_5 >= 6 is not proved for
game plays or for tableau ends.] Growth
by 2 per degree at k >= 6, and hence d_7 >= 10, is untested in the game.

A smaller point: NOTES Summary item 3 and Section 3 say that the relaxed value k - 1 is "below the proved bounds from k = 4 on".
Against the general bounds it is equal at k = 4 (3 = 3) and below only from k = 5 on. It is below from k = 4 on only against the
distinct-node bound 4.

## Files

In `realization/checks/relaxed_games_a/`:
- `gf.py`, `game.py`: independent linear algebra over F_q and the U-game, written from the definitions.
- `verify_plays.py`: independent replay of stored plays; also lists the H1' instances.
- `facts_check.py`: test of (F1)-(F8) on random and stored states.
- `d4_search.py`, `d4_search_lib.py`: exhaustive search for distinct-node plays with d_k <= T.
- `analyze_G.py`, `analyze_L.py`: the factors of the stage-12 condition in exact.py (run in a copy of `relaxed_games/`; they
  import `exact.py` and `engine.py`).
- `finish_search.py`, `branch57.py`: can stage 12 and the rest of a d_7 = 10 play be completed with stages of order 7 (all
  nodes, special ones included)?
- `pattern_play_save.py`: copy of `pattern_play.py` that stores its successful plays (same random calls).
- `logs/`: outputs of the workstation runs (`run1.log` ... `run9.log`) and the saved plays.
