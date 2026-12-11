# Check B of `realization/relaxed_games/NOTES.md` and `NOTES2.md`

Date: 2026-12-11. Independent checker B (one AI agent). I checked from the statements, with my own code. I did not read
or run the author's programs; I used only the stored plays (`../../relaxed_games/logs/*.json`, read as data). Labels:
[P] proved, [X] exact, [M] modulo a prime (over F_q), [N] numerical, [H] hypothesis.
All computation ran on the workstation (`~/rk_chk_rg_b`, core 37, one single-threaded process at a time, 4 GB cap,
peak memory far below the cap). Logs and plays are in `logs/`.

## Verdict

**Holds with corrections.** All checked [M] statements about the stored plays hold. These are d_7 = 10, d_8 = 13,
d_9 <= 16 (with d_10 = 20), the H1′ counterexample, and the special stages. My own redraws reproduce d_7 = 10 and d_8 = 13
over further primes. The proved statement "x >= 1 forces kappa >= 1" is correct with its stated proviso (the stage that
first cuts level j has a nonzero node). Section 3 shows that the proviso cannot simply be dropped in the game as
defined. My search finds no distinct-node play with d_7 <= 9. Corrections:

1. **H1′′ evidence (NOTES2 B).** In the relaxation that NOTES2 uses for its adversarial search (free reuse of nonzero
   nodes), H1′′ (x <= kappa) is **false** [M]. (x, kappa) = (2, 1) is killable in many reachable distinct-node states at
   k = 6, 7, 8. Even H1 (x <= 2 kappa) fails there: (3, 1) and (4, 1) are killable. NOTES2 reports no killable case with
   x = 2 at k = 5, 6, q = 11; I find none at k = 5 either, but many at k = 6 (q = 13) and above. Every such kill path I
   found reuses one node of an earlier stage, two or three times. With unused distinct nodes I found **no** kill path
   in 3,477 candidate states with x > kappa (Section 4). So H1′′ survives every distinct-node test, but the free-reuse
   relaxation cannot support it (or H1). Whether these reuses are real moves needs the row model (Lemma A(ii) of
   `../../growth_measure/NOTES.md`); the U-game cannot decide it.
2. **Why the pattern redraws fail at stage 12 (NOTES Section 2).** NOTES gives the reason as "no special node at level 7
   is rational over F_q", and adds that in characteristic 0 the special nodes are algebraic. That is not what I find
   [M, F_31]. After stage 11 the special nodes at level 7 are the node of stage 11 itself (94 of 94 redraws) and at most
   one more node, which is rational. Of 95 redraws that reached stage 12 with u = (0,0,0,0,0,1,4,7):
   - in 64, an unused special node exists, but the move there can only cut [5, 7], not [6, 7] (U_5 is not inside
     W_z(7));
   - in 30, no unused special node exists: the second special node was already used (23), or there is none (7);
   - in 1, the stage works.

   NOTES2 A1 (steps 3-5) identifies the inclusion condition correctly. The sentence in NOTES Section 2 should be
   corrected: the obstacle is an extra polynomial condition, not rationality, so passing to characteristic 0 does not
   remove it.
3. **Minor precision (NOTES2 A1 step 5, `stage12_check.log`).** The statement "exactly two nodes x in F_q^* with slack
   >= 1 at level 7" is right, but one of the two is the node of stage 11, which is already used. Only one is available
   to a distinct-node play (all 4 stored plays).

## 1. Engine (`geng.py`)

I wrote the engine from the definition in the task and in `NOTES.md` Section 0 only, before looking at any of the
author's code (I never read that code).
- P_j: coefficient vectors of length k+1 over F_q. J: t^i -> t^(i+1)/(i+1). t: multiplication. U_j starts as P_j.
- A move (x, H, nu), with nu(p) = sum_i nu_i p_i, is checked before it is applied, and any violation raises an error:
  - x is unused;
  - nu_i = 0 for i > H;
  - nu kills a basis of W_x(H) = J U_(H-1) + (t-x) U_(H-1);
  - nu does not kill U_H.
- Then U_j <- U_j cap ker nu for j <= H. The engine asserts that the levels cut form an interval [L, H], and it checks
  closure (F1), U_(j-1) + t U_(j-1) + J U_(j-1) in U_j, after every move.
- d_j = number of stages of order < j. "Special" means slack u_H - dim W_x(H) above the generic slack, taken as the
  maximum over x in F_q^*. That maximum is the generic value here, because the rank-drop locus has degree < q - 1.

## 2. Stored plays (task steps 2, 3) [M]

`chk_replay.py` checks every move of every play with the engine (`logs/rep7.log`, `logs/rep8_10.log`).

| file | k, q | plays | result |
|---|---|---|---|
| `s7r2b_best.json` | 7, F_31 | 3 | all moves legal, distinct nodes, U_7 = 0; d = (0,0,1,2,4,6,8,**10**); special stages 10 (H=6) and 12 (H=7); cut pattern as in the NOTES Section 2 table |
| `big8_101_best.json` | 8, F_31 | 1 | legal; d = (0,0,1,2,4,6,8,10,**13**); special stages 10, 12; first 14 stages have the d_7 = 10 pattern |
| `r10_304_best.json` | 10, F_41 | 1 | legal; d = (0,0,1,2,4,6,8,10,13,16,**20**); special stages 10, 12, 14, 17, 19, 21 at top levels 6, 7, 8, 9, 9, 10, as stated |

**d_9 <= 16.** The k = 10 play, with functionals restricted to P_9 and order min(H, 9), is a legal play of the game
at k = 9. Stages that cut nothing at levels <= 9 are dropped. The result has 26 stages, U_9 = 0 and d_9 = **16**. The
same restriction gives d_8 = 13 and d_7 = 10 (from the k = 10 and k = 8 plays), and d_6 = 8 from the k = 7 plays.

**H1′ counterexample (step 3).** In all three d_7 = 10 plays, after stage 12, u = (0,0,0,0,0,1,3,6). So dim U_5 = 1,
and stages 13-18 all have order 7. So x = 1 and kappa = 1, which refutes H1′ [M]. After stage 11 the state is
(x, kappa) = (1, 2). In the k = 8 play, after stage 14, u = (0,0,0,0,0,0,1,4,8) and stages 15-22 all have order 8:
x = 1, kappa = 2, as stated.

**Stage 12 (NOTES2 A1 step 5).** Before stage 12, u = (0,0,0,0,0,1,4,7) in all 4 plays. The slack at the node used is 1
and the generic slack is 0. U_5 lies in W_z(7) at the node used, and exactly two x in F_q^* have slack >= 1 at level 7.
One of them is always the node of stage 11 (correction 3).

**Independent redraws of the patterns** (`chk_pattern.py`: my own redraw within the cut pattern, with one-step
lookahead, then a full replay, `logs/pat.log`, `logs/rep_pat*.log`):

| pattern | F_31 | F_101 | F_211 | F_401 |
|---|---|---|---|---|
| d_7 = 10 | 7/200 | 0/200 | 1/200 | 1/200 |
| d_8 = 13 | - | 1/200 | 2/200 | - |

Every success was replayed and checked: legal, distinct nodes, d_7 = 10 or d_8 = 13, special stages 10 and 12. So
NOTES' d_7 = 10 over F_211 and d_8 = 13 over F_101 and F_211 are confirmed by plays I generated myself. The author's
F_211 and F_101 plays are not stored. Most failures are at stage 12 (correction 2). All of this is [M]; nothing here
is in characteristic 0.

## 3. "x >= 1 forces kappa >= 1" (task step 5) [P]

Setting: a play of the game (distinct nodes, or any nodes). Fix a state s and a level j with j + 2 <= k. Assume:
- every stage after s has order >= j + 2;
- U_j(s) != 0, and U_j is 0 at the end of the play;
- the first stage after s that cuts level j has a nonzero node.

Claim: b(s) = u_(j+1)(s) - u_j(s) >= 2, that is, kappa(s) = b(s) - 1 >= 1.

**(a) Closure.** In every state, U_(i-1) + t U_(i-1) + J U_(i-1) is in U_i, so U_i is in U_(i') for i <= i'.

Proof by induction over moves. The claim holds initially. Take a move (x, H, nu) and i <= H. For g in
U_(i-1) cap ker nu, g lies in U_(i-1), which is in U_(H-1), so Jg and (t-x)g lie in W_x(H). Hence nu(Jg) = 0 and
nu(tg) = nu((t-x)g) + x nu(g) = 0. So g, tg and Jg lie in (old U_i) cap ker nu. For i = H+1, the new U_H is in the old
U_H. Levels above H do not change.

**(b) Lower bound at a nonzero node.** If x != 0 and 0 != U is in P_m with m + 1 < q, then
dim(JU + (t-x)U) >= dim U + 1.

Proof. Let f in U have the least order of vanishing a at t = 0. Then (t-x)f has order a, since its t^a coefficient is
-x f_a != 0. Every element of JU has order >= a + 1. So (t-x)f is not in JU, and dim(JU + (t-x)U) >= dim JU + 1 =
dim U + 1, because J is injective.

**(c) b never increases after s.** Take a stage after s, of order H >= j + 2. If it cuts level j (nu does not kill U_j),
then nu does not kill U_(j+1), which contains U_j by (a). So it cuts both levels, and b is unchanged. Otherwise it
lowers u_(j+1) by 0 or 1, so b does not increase.

**(d) The first cut of level j.** Let r be the first stage after s that cuts level j, with node x != 0. Write U for
the state just before r. Then U_j = U_j(s) != 0, and nu kills W_x(H). Since U_j is in U_(H-1) (by (a), because
j <= H - 2), nu kills W_x(j+1) = J U_j + (t-x) U_j. W_x(j+1) is in U_(j+1) by (a), and nu does not kill U_(j+1) by
(c). So dim W_x(j+1) <= u_(j+1) - 1. By (b), dim W_x(j+1) >= u_j + 1. Hence b >= 2 just before r, and b(s) >= 2
by (c). QED.

The argument is the one sketched in NOTES2 B, and it is correct. Two remarks:
- **Repeated nonzero nodes.** The proof also covers them, because the real condition for a repeated node is stronger
  than killing W_x(H).
- **The proviso is needed in the game as defined.** At the start, every stage of order 0 is legal at any node, so node
  0 need not be the first node. Example (any q > 3, j = 1): order-0 stage at x_1 != 0 (U_0 = 0); order-1 stage with
  nu = coefficient of t (U_1 = span{1}); order-2 stage at x_3 != 0 with nu = coefficient of t^2, which kills
  W_(x_3)(2) = span{t, t - x_3}, so U_2 = span{1, t}. Now u_1 = 1 and u_2 = 2, so (x, kappa) = (1, 0). Node 0 is
  unused, and the stage (0, H >= 3, ev_0) is legal and kills U_1. In this example the play cannot then be finished
  with orders >= 3: U_2 becomes span{t}, and span{t} is contained in W_y(H) for every y and every H >= 3. I did not
  decide whether some complete play violates the statement through a late node-0 stage. In all stored plays node 0 is
  the first stage, so the proviso holds there.

**Lemma R (used in Section 4) [P].** Assume nonzero nodes may be reused (the relaxation of NOTES2 B). Then whether U_j
can be killed by moves of order >= j + 2 depends only on (A, B) = (U_j, U_(j+1)). It is decided by the following
two-level game:
- a move picks x != 0 and a hyperplane K of B that contains W_x cap B, where W_x = J B + (t-x) B in P_(j+2);
- the move maps (A, B) to (A cap K, K).

Proof.
- A move of order H >= j + 2 kills W_x(H). W_x(H) contains J U_(j+1) + (t-x) U_(j+1), because U_(j+1) is in U_(H-1).
  The move acts on levels j and j+1 by intersecting with ker nu = ker(nu restricted to P_(j+2)). So it is either a
  two-level move or has no effect on (A, B).
- Conversely, a functional on P_(j+2) that kills W_x and not B is a legal move of order j + 2 (it does not kill
  U_(j+2), which contains B).
- The hyperplanes of B of the form B cap ker nu, with nu killing W_x, are exactly those that contain W_x cap B.

With distinct nodes, the same holds with "x unused" added. By (c) and (d), a state with b <= 1 and A != 0 is dead.

## 4. H1′′ (x <= kappa) (task step 4) [M]

**Stored plays.** I checked every prefix state s and every j such that all later orders are >= j + 2 and u_j(s) >= 1.
These are (x, kappa) = (1, 2), (1, 1) in each d_7 = 10 play and the k = 10 play, and (1, 2), (1, 1), (1, 2), (1, 1) in
the k = 8 play. There are no violations of H1′′ or H1. I also searched all prefix states of these plays with the
two-level game. With reuse allowed, every killable state there has x <= kappa: (1,1), (1,2), (1,3), (2,2), (2,3) (`logs/h1pp_stored*.log`).

**Random states, relaxation with reuse** (`chk_h1pp.py`: DFS over the two-level game, all x in F_q^*, all hyperplanes,
cap 20,000 states, never reached; prefix states from random distinct-node plays with a random policy that often
prefers special nodes; `logs/h1pp_k*.log`). Killable / tested, for the cases with x > kappa:

| k, q | plays | (2,1) | (3,1) | (3,2) | (4,1) | other x > kappa |
|---|---|---|---|---|---|---|
| 5, 13 | 400 | 0/151 | 0/10 | - | - | - |
| 6, 13 | 300 | **26/192** | 0/220 | 0/9 | 0/10 | - |
| 7, 31 | 200 | **55/245** | **3/215** | 0/191 | 0/188 | 0/7 |
| 8, 31 | 100 | **31/135** | **1/119** | **1/139** | **1/112** | 0/172 |

So in this relaxation H1′′ fails, and (3,1) and (4,1) also violate H1 (x <= 2 kappa). I re-applied 19 of these kill
paths (k = 7, q = 31) move by move in the full engine, with reuse allowed. Each kills U_j (`logs/cex_rel2_k7_q31.log`).

**The same states with distinct nodes** (`chk_h1cex.py`: kill paths that use only nodes unused by the prefix and
distinct from each other; `logs/cex_*.log`):

| k, q | candidate states (x > kappa, b >= 2) | killable with reuse | killable with distinct nodes |
|---|---|---|---|
| 6, 31 | 271 | not tested | 0 |
| 7, 31 | 335 | not tested | 0 |
| 6, 13 | 873 | 35 | 0 |
| 7, 31 | 1112 | 63 | 0 |
| 8, 41 | 536 | 20 | 0 |
| 7, 31 | 350 | 19 | 0 |

Each of the 137 reuse kill paths uses one node of an earlier stage of the prefix two or three times (`logs/cex_rel*.log`). So:
- H1′′ has no counterexample in the distinct-node game in 3,477 tested states [M];
- in the free-reuse relaxation both H1′′ and H1 fail [M].

The relaxation therefore cannot be the basis of a proof of H1′′ or H1. The NOTES2 sentence "all of this is consistent
with H1′′ (x <= kappa) and with H1" holds for the distinct-node game but not for that relaxation. These tests are
random, not exhaustive: weak evidence for H1′′ in the distinct-node game, not a proof.

## 5. Search for d_7 <= 9 with distinct nodes (task step 6) [M]

`chk_search7.py`: random plays with a random policy per play. At each state it lists every move class (H, L) over all
unused nodes, and weighs the classes by exp(alpha H + beta L). Classes realizable only at special nodes get a bonus
(1 + gamma), with gamma drawn from {0, 0.5, 2, 10, 100}. Functionals are random among those that cut exactly [L, H]. A
play is abandoned at its 10th stage of order < 7.

| run | q | plays | time | result |
|---|---|---|---|---|
| calibration, target 10 | 31 | 23,188 | 600 s | **24 plays with d_7 = 10** (all replayed: 20 with d = (…,2,4,6,8,10), 4 with d_3 = 3; all use special stages 10, 12) |
| target 9 | 31 | 127,360 | 3000 s | none; all abandoned |
| target 9, continuations of random prefixes of the 3 stored d_7 = 10 plays | 31 | 155,899 (about 106,900 useful; the rest started from prefixes that already had 10 stages of order < 7) | 1200 s | none |
| target 9 | 101 | 10,764 | 900 s | none |

No play has d_7 <= 9. In every play, the final values satisfy d_4 >= 4, d_5 >= 6 and d_6 >= 8, and every completed
play has d_7 >= 10, in agreement with the proved distinct-node bounds [corrected 2026-12-11, checks growth_measure_a/b: d_5 >= 6, d_6 >= 8, d_7 >= 10 are not
proved for distinct nodes; only d_4 >= 4 is. The search results are consistent with those values but do not rest on a proof]. The search finds d_7 = 10 about once per 1,000
plays, so it is not blind to near-optimal plays. But it is random and far from exhaustive, so it is only a sanity check.

## 6. Files

All files are in `realization/checks/relaxed_games_b/`.

| file | purpose |
|---|---|
| `geng.py` | engine |
| `chk_replay.py` | replay, checks of d and H1/H1′′, restriction to a smaller k |
| `chk_pattern.py` | redraws within a cut pattern |
| `chk_h1pp.py` | two-level game search (reuse allowed) |
| `chk_h1cex.py` | the same with distinct nodes, completion attempts, relaxed diagnostics |
| `chk_search7.py` | the d_7 <= 9 search |
| `logs/` | all logs, run scripts, and the plays I generated (`pat7_q*.json`, `pat8_q*.json`, `s7_calib10.json`) |

A literature download would not help with this check.
