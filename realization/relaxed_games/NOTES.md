# Relaxed games with inequalities found from data (idea 3 of `../strategy_review/NEW_APPROACHES.md`)

Date: 2026-12-11. One AI agent. Not peer reviewed. Written as the work goes on.
**Checked 2026-12-11** by two independent checkers: `../checks/relaxed_games_a/CHECK.md` (checker A) and
`../checks/relaxed_games_b/CHECK.md` (checker B), both "holds with corrections". The corrections are applied below and marked
"[corrected, check A]" or "[corrected, check B]". The plays of Sections 2 and 5 were later constructed exactly over Q
(`../lift_play7/NOTES.md`, FINDINGS 176).
Labels: [P] proved here (short argument, not checked); [X] exact computation; [M] computation over a finite field F_q;
[Q] quoted; [H] hypothesis (in particular every facet found from samples, until proved).

All computation runs on the workstation (user's instruction 2026-12-11: laptop on battery), in the folder
`rk_relaxed/` of the agent's home directory there, cores 0 and 4, one single-threaded process per core.

## Summary

1. Invariants chosen: per level j, u_j = dim U_j, v_j = dim Delta(U_j) with Delta(U) = {g : g, Jg, tg in U} (equivalently the
   defect eps_j = v_j - u_(j-1) >= 0), vv_j = dim Delta(Delta(U_j)), and the slack u_j - dim W_x(j) (generic, best special,
   at the node used). Proved facts (F1)-(F8) [P]: the slack is at least u_j - 2u_(j-1) + v_(j-1); T_x cap T_x' = J Delta(U);
   exact rules for how eps changes in a move.
2. Facets [M, H]: C1 (generic slack = u_j - 2u_(j-1) + v_(j-1), 3730 of 3730 cases); special extra slack at most
   (u_(j-1) - v_(j-1))/2; (u_(j-1) - v_(j-1)) <= (u_j - u_(j-1)) + eps_j; generic defect rule eps_H' = max(0, eps_H - 2)
   (L < H), max(0, eps_H - 3) (L = H), with 0.3% exceptions. C3 (tower slack rations the exceptions) is refuted [M].
3. Relaxed-game values [X]: with proved rules only, or with any rule that admits the rare moves, d_k = k - 1 (equal to the
   general proved bound at k = 4 and below it from k = 5 on; below the distinct-node bound from k = 4 on [corrected, check A]). With the generic rules only (not a bound): 0, 0, 1, 2, 4, 6, 8, 11, 14, 17, 20 (k = 0..10).
   **No relaxed value exceeds a proved bound; no new inequality proved beyond (F5)-(F8).**
4. Distinct-node game over F_q [M]: plays with **d_7 <= 10** (F_31, F_211; checker B adds F_401) and **d_8 <= 13** (F_31,
   F_101, F_211), below the generic/beam values 11 and 14. Exact plays over Q: `../lift_play7/NOTES.md` [X].
   [corrected, check A] The distinct-node bounds 10 and 12 are proved for ends of tableaux, not for game plays. So
   "d_7 = 10 attains the proved bound" and "the first open small case of `../growth_measure/NOTES.md` is answered" hold only for
   tableau ends; in the game the plays give d_7 <= 10 and d_8 <= 13. A valid relaxed game for distinct nodes cannot exceed 10 at
   k = 7 (this uses only the upper bound).
   [corrected 2026-12-11, checks growth_measure_a/b: the bounds 10 and 12 are not proved for tableau ends either. They were derived from d_5 >= 6, d_6 >= 8, but
   d_5 >= d_4 + 2 is unproved at k = 4 (`../growth/PROOF.md`, Lemma 2, needs k >= 5; its Section 7 and
   `../checks/growth/CHECK.md`, Remarks item 3). For tableau ends with distinct nodes the proved bounds are d_4 >= 4, d_5 >= 5,
   d_6 >= 7, d_7 >= 9, d_8 >= 11 (the general bounds from k = 5 on); for game plays d_4 >= 4 is proved
   (`../checks/growth_measure_b/CHECK.md`, Section 4a). So d_7 = 10 attains no proved bound, the first open small case is
   d_5 = 5 or 6, and the gaps at k = 7, 8 between the proved bounds and the plays are 1 and 2 (9 against 10, 11 against 13).]
5. H1 of growth14 [M]: no violation in 17339 checks and 2642 targeted trials (largest x seen 1, resp. 0); weak evidence.
   The stronger H1' (U_j = 0 once F_(j+2) is exhausted) would give N(4,2) = 30, d_(k+2) >= d_k + 7 for k >= 31 [X, conditional].
   H1' is false [M] (correction at the end, and `NOTES2.md` B).

## 0. Setting and notation

The distinct-node one-end game of `../growth_measure/NOTES.md`, Section 1 [Q]: P_j = polynomials of degree <= j;
the state is (U_0, ..., U_k), U_j a subspace of P_j; initially U_j = P_j. J = integration from 0, t = multiplication by t.
A move (a stage) has a node x (all nodes distinct), an order H and a functional nu on P_H that kills
W_x(H) = J U_(H-1) + (t-x) U_(H-1) but not U_H; then U_j <- U_j cap ker(nu|P_j) for j <= H. The levels that drop
form an interval [L, H]. u_j = dim U_j. d_j = number of stages of order < j. The goal is U_k = 0 with d_k smallest.

Plan: invariants of a state -> sampled transitions -> facets (conjectures) -> relaxed game by dynamic programming
-> compare with the proved bounds d_k >= 0, 0, 1, 2, 3, 5, 7, 9, 11 (k = 0..8; `../one_more/LEADS.md` [Q]) and, for
distinct nodes, d_k >= 4, 6, 8 at k = 4, 5, 6 (`../growth_measure/NOTES.md`, Status item 5 [Q]).
[corrected 2026-12-11, checks growth_measure_a/b: of these only d_4 >= 4 is proved (for tableau ends by lem:opening, for game plays by
`../checks/growth_measure_b/CHECK.md`, Section 4a); d_5 >= 6 and d_6 >= 8 are not proved (growth by two is proved only from
k = 5 on). For distinct nodes the proved bounds are therefore d_k >= 0, 0, 1, 2, 4, 5, 7, 9, 11 (k = 0..8), for tableau ends.]

## 1. Facts used by the engine [P]

(F1) Closure: U_(j-1) + t U_(j-1) + J U_(j-1) is contained in U_j (C diagonal, A strictly lower triangular), and every
move keeps this: for g in U_(j-1) cap ker nu, nu(tg) = nu((t-x)g) + x nu(g) = 0 and nu(Jg) = 0.

(F2) dim W_x(H) <= 2 u_(H-1) - u_(H-2) for every x. Proof: for g in U_(H-2), h = Jg satisfies h(0) = 0 and
((t-x)h)' = Jg + (t-x)g, which lies in W_x(H-1), contained in U_(H-1) by (F1). Then (t-x)h = J(((t-x)h)') lies in
J U_(H-1) cap (t-x) U_(H-1); h -> (t-x)h is injective, so the intersection has dimension >= u_(H-2).

(F3) dim W_x(H) >= u_(H-1) + 1 for x != 0 if U_(H-1) != 0: an element f of U_(H-1) of least order of vanishing a at 0
gives (t-x)f of order a, while J U_(H-1) has orders >= a+1.

(F4) In general J U ∩ (t-x) U = (t-x) T_x with T_x = {h in U : h(0) = 0, ((t-x)h)' in U} (x != 0), so
dim W_x(H) = 2 u_(H-1) - dim T_x(U_(H-1)), and T_x contains J U_(H-2).

(F5) Let Delta(U) = {g in P_(j-1) : g, Jg, tg in U} for U in P_j, and v_j = dim Delta(U_j). Then U_(j-1) is in Delta(U_j)
(by (F1)), and T_x(U) contains J Delta(U) for every x (for g in Delta(U), h = Jg is in U, h(0) = 0 and
((t-x)h)' = Jg + tg - xg is in U). Hence dim W_x(H) <= 2u_(H-1) - v_(H-1) and the slack at every node satisfies
u_H - dim W_x(H) >= u_H - 2u_(H-1) + v_(H-1).
[corrected, check A] This derivation goes through (F4), which assumes x != 0. The bound also holds at x = 0: g -> tJg maps
Delta(U) injectively into JU cap tU, since (tJg)' = Jg + tg lies in U.

(F6) For x != x' (both nonzero), T_x(U) cap T_x'(U) = J Delta(U). (If h is in both, (x-x')h' is in U, so g = h' is in U,
h = Jg, and tg = th' = (h + th') - h is in U.) So the excess of T_x over J Delta(U) is concentrated at single nodes;
in Kronecker terms, T_x is the kernel of the pencil N - xD : U ∩ tP -> P/U (N h = (th)', D h = h'), and generic
dim T_x = v + (number of right minimal indices >= 1); the conjecture C1 below says there are none.

(F7) How v changes in a move cutting [L, H] with functional nu [P]: for j <= H-1, Delta(U_j cap ker nu) = Delta(U_j) cap ker nu
(for g in Delta(U_j), Jg and (t-x)g lie in W_x(H), so nu(Jg) = 0 and nu(tg) = x nu(g)); so v_j drops by at most 1 for
j <= H-1, by exactly 1 if U_(j-1) is cut (j-1 >= L), since U_(j-1) is in Delta(U_j); v_j is unchanged for j > H.
Write eps_j = v_j - u_(j-1) >= 0 (the *defect* at j). Then in a move [L, H]: eps_j is unchanged for L < j < H,
eps_(H+1) grows by 1; if L < H, eps_L drops by 0 or 1 and eps_H changes by 1 - (drop of v_H); if L = H, eps_H changes by
-(drop of v_H) and can drop by up to 3 (F8) [corrected, check A: the original text stated the L < H rules for all moves]. The slack bound of (F5) at level j is
(u_j - u_(j-1)) - (u_(j-1) - u_(j-2)) + eps_(j-1): a second difference of u plus a defect. A stage of order H < k is what
creates defect at H+1, hence slack at H+2.

## 2. First runs

**Relaxed game on u alone with (F1)-(F3) [X]** (`relaxed_u.py`, `relaxed_slack.py ... proved`; log `logs/relaxed_u.log`):
value d_k = 0, 0, 1, 2, ..., k-1 for distinct nodes (growth by one per degree), and 0 for all k if node 0 may be reused
(the U-game without the row condition for repeated nodes, as in `../growth_measure/NOTES.md`, Section 1).

**Generic slack, u alone [X, not a bound]**: with the slack taken as max(0, second difference of u) (equality in (F2)),
the dynamic program gives d_k = 0, 0, 1, 2, 4, 6, 8, 11, 14, 17 for k = 0..9: the beam values for k <= 8
(`../growth_measure/beam_results.txt` [Q]) and one less than the beam at k = 9 (18). This is not a lower bound: (F2) gives
slack >= that value, not <=.

**The slack is not a function of (u_(j-2), u_(j-1), u_j) [M]** (`slack_table.py`, 4 sample files, k = 6..8, q = 31):
of 72 local patterns, 20 show a larger slack than the second difference, e.g. (0, 2, 4) with slack 1 in many states.
The invariant that explains it is v (F5): **C1 [H, M]**: the generic dimension of T_x(U_(H-1)) equals v_(H-1) whenever
W_x(H) is not all of U_H (3730 of 3730 uncapped cases in `s7bD.npz`, k = 7, q = 31; `tau_check.py`). The special
excess (largest dim T_x minus the generic one, x in F_q^*) was 0 in 9693, 1 in 1645 and 2 in 2 states of that file.

**Distinct nodes, k = 7: d_7 = 10 is reached over F_31 and over F_211 [M]** (this answers the "first open small case" of
`../growth_measure/NOTES.md`, Status item 5, modulo the step to characteristic 0, **for ends of tableaux only**: the lower
bound 10 is proved for tableau ends, not for game plays; in the game this shows d_7 <= 10 [corrected, check A].
[corrected 2026-12-11, checks growth_measure_a/b: the lower bound 10 is not proved for tableau ends either (the proved bound is 9), and that "first open small case"
was misplaced: the first open case for distinct nodes is k = 5 (d_5 = 5 or 6). An exact play
over Q was later built: `../lift_play7/NOTES.md`, FINDINGS 176 [X]). Random play (`sample.py 7 31 rand 3000 25
s7r2b.npz`, 61434 transitions; workstation, 65 s) found 3 plays with 18 stages and d = (0, 0, 1, 2, 4, 6, 8, 10), all with
the same pattern (`replay.py s7r2b_best.json 0..2`, every move checked exactly: distinct nodes, nu kills W_x(H), U_7 = 0):

| stage | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 | 16 | 17 | 18 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| levels cut [L,H] | [0,7] | [1,1] | [2,2] | [2,3] | [3,3] | [3,4] | [4,4] | [4,5] | [4,5] | [5,6]* | [5,6] | [6,7]* | [5,7] | [6,7] | [6,7] | [7,7] | [7,7] | [7,7] |

(* = the node is special at H: dim W_x(H) is below its generic value.) At stages 10 and 12 the generic slack is 0
(stage 10: u_5 = 3, u_6 = 6, v_5 = 0, so u_6 - 2u_5 + v_5 = 0), so these moves exist only at special nodes; the beam
searches (generic choices) and the generic dynamic program give 11. `pattern_play.py` redraws all choices at random
within this pattern (special node where the pattern has one, functional cutting exactly [L, H]): 3 of 200 attempts
succeed over F_31, 0 of 200 over F_101, **1 of 200 over F_211**; the failures are mostly at stage 12.
[corrected, check B] The original text said the cause is that no special node at level 7 is rational over F_q. That is
not so [M, F_31]: after stage 11 the special nodes at level 7 are the node of stage 11 itself (already used) and at most
one other node, which is rational. The obstacle is the extra condition U_5 ⊂ W_z(7) at that node (otherwise the move cuts
[5, 7] instead of [6, 7]); it is a polynomial condition, so passing to characteristic 0 does not remove it (see `NOTES2.md`
A1 and `../lift_play7/NOTES.md`). Checker A reproduced the F_211 success and stored it; checker B redrew the pattern
independently and stored successes over F_31 (7/200), F_211 (1/200) and F_401 (1/200) (0/200 over F_101). So the pattern is
not an artifact of one prime. A construction over Q was done later (`../lift_play7/NOTES.md` [X]).
Consequence: for ends of tableaux with distinct nodes the proved bound d_7 >= 10 (from d_6 >= 8 and growth by two) is
attained by the rules of the game; for game plays only d_7 <= 10 is shown [corrected, check A]. [corrected 2026-12-11, checks growth_measure_a/b: d_7 >= 10
is not proved for tableau ends either, because d_6 >= 8 rests on d_5 >= 6, which is unproved; the proved bound is d_7 >= 9, so
the play attains no proved bound. Only the upper bound d_7 <= 10 is shown.] The relaxed game for distinct
nodes cannot exceed 10 at k = 7 unless it is wrong. Game evidence for the lower bounds [M] (checker A, exhaustive search):
no distinct-node play has d_4 <= 3 (F_11, F_13) or d_5 <= 5 (F_13); growth by two per degree from k = 6 on is untested in
the game. Checker B's random search (about 245,000 plays over F_31 and F_101) found no play with d_7 <= 9 [M].

## 3. Facets from the samples, and the relaxed games built from them

**Samples [M]** (workstation; `sample.py`, files `bD5..8.npz` (beam, q = 37), `rD5..8.npz` (2000 random plays each,
q = 37), `s7rD.npz`, `s7bD.npz` (q = 31), `big8_*.npz` (k = 8, q = 31, 4000 plays per seed)). Each record holds the
invariants before and after the move: u_j, v_j = dim Delta(U_j), vv_j = dim Delta(Delta(U_j)), the largest and smallest
dim W_x(j) over x in F_q^* (all x, and unused x), the number of unused special nodes per level; the order H, the lowest
level cut L, and the slack u_j - dim W_x(j) at the node used at every level. Every record passes the proved checks
(F1)-(F3), (F5) (asserted while sampling).

**Raw convex-hull facets [M]** (`facets.py facets7.txt bD7.npz rD7.npz bD6.npz rD6.npz`; output `facets7.txt`).
Qhull returns, in the local coordinates, mostly facets that only describe the range of the sample (bounds such as
u_j <= 7 at k = 7). Read as general statements, the facets that are not range artifacts are:
- states: u_(j-1) <= v_j and v_j <= u_j - 1 (both proved, (F5) and closure of Delta(U); the second needs U_j != 0
  [corrected, check A]); u_j + v_(j-1) + v_j >= 3 u_(j-1),
  that is, **(u_(j-1) - v_(j-1)) <= (u_j - u_(j-1)) + eps_j [H]** (not proved);
- slack at the node used: s_j >= u_j - 2u_(j-1) + v_(j-1) (proved, (F5)); s_j <= u_j - u_(j-1) - 1 (proved, (F3)); and
  **s_j <= u_j - 2u_(j-1) + v_(j-1) + (u_(j-1) - v_(j-1))/2 [H]**: the extra slack of a special node is at most half of
  u_(j-1) - v_(j-1).

**Defect dynamics.** Data (`eps_table.py bD7.npz rD7.npz bD8.npz`, `logs/eps7.log`) and proof:

(F8) [P] In a move [L, H] with functional nu at node x, write Delta(U_H) = U_(H-1) + E with dim E = eps_H. For
g = a + e (a in U_(H-1), e in E), the conditions for g to stay in Delta are nu(a) + nu(e) = 0, nu(Je) = 0 and
nu((t-x)e) = 0 if L < H (because nu kills J U_(H-1) and (t-x)U_(H-1)); and nu(e) = nu(Je) = nu(te) = 0 if L = H
(then nu kills U_(H-1)). Hence eps_H' = dim{e in E : nu(Je) = nu((t-x)e) = 0} >= eps_H - 2 if L < H, and
eps_H' >= eps_H - 3 if L = H; eps_(H+1) grows by exactly 1; eps_L drops by 0 or 1 if L < H (if L = H the rule for eps_H
applies, and eps_H can drop by up to 3 [corrected, check A]); eps_j is unchanged for L < j < H. (Checker A: the formula for
eps_H' holds with equality.)

Observed [M]: eps_H' = max(0, eps_H - 2) (L < H) and max(0, eps_H - 3) (L = H) in all but 0.3% of the moves; the
exceptions keep one more (e.g. 107 of 4067 moves with L < H, eps_H = 2, non-special node: eps_H' = 1); eps_L is almost
always 0 before the move.

**Relaxed games and their values [X]** (`relaxed_uv.py`, `relaxed_eps.py`; logs `logs/ruv1.log`, `logs/reps1.log`). State
(u, eps); legality at each cut level j: slack bound >= 1; transitions as in (F8).

| game | rules | d_k, k = 0..10 | status |
|---|---|---|---|
| u only | (F1)-(F3) | 0 0 1 2 3 4 5 6 7 8 9 | valid bound (weak) |
| (u, v), player keeps v | (F1)-(F7), C1, no special allowance | 0 0 1 2 3 4 5 6 7 8 9 | valid given C1; weak |
| (u, eps), 'nosp,gen' | C1, generic drop of (F8) only, no special node | **0 0 1 2 4 6 8 11 14 17 20** | not a bound: special nodes and non-generic functionals exist |
| (u, eps), 'nosp,exc' | as above, plus the observed exceptions (one more defect kept) | 0 0 1 2 3 ... 9 | collapses |
| (u, eps), 'half,gen' | generic drop, plus the special allowance (u_(j-1) - v_(j-1))/2 [H] | 0 0 1 2 3 ... 9 | collapses |
| (u, eps), 'half,prv' | proved ranges of (F8), special allowance (u_(j-1) - v_(j-1))/2 | 0 0 1 2 3 ... 9 | valid given C1 and the allowance [H]; collapses |
| (u, eps), 'nosp,prv' | proved ranges of (F8), no special node | 0 0 1 2 3 ... 9 | collapses even without special nodes |

So: **every relaxed game built from these local invariants and inequalities, as soon as it admits the rare moves
(special nodes, or functionals that keep one more defect), has the value k - 1, below the proved bounds from k = 5 on
(from k = 4 on against the distinct-node bound 4) [corrected, check A].**
The collapse uses a staircase (L, H) = (1,1), (2,2), (2,3), (3,4), (3,5), (4,6), ...: each stage of order H gives one
defect at H+1 and, through it, one unit of slack at H+2, and one exceptional move per level suffices to keep the chain
going. In the real game these exceptions are rare and, by the experiments, cannot be repeated at every level; the local
invariants do not see what limits them. The generic game ('nosp,gen') reproduces the beam values exactly (k <= 8),
but it is not a lower bound: at k = 7 a distinct-node play (over F_31 and F_211; over Q in `../lift_play7/NOTES.md`) has
d_7 = 10, not 11 (Section 2), and at k = 8 random play found 13 (below). (The original text called 10 the "true" value; for
game plays only the upper bound is shown [corrected, check A].)

**A conjecture refuted [M].** C3: "a move keeps more defect than the generic rule only if u_H - 2v_H + vv_H >= 1" (the
analog of C1 for Delta(U_H)). `exc_check.py bD7.npz rD7.npz bD8.npz rD8.npz` (`logs/exc.log`): of 237 moves with L < H
that keep one more defect, 26 have tower slack -1 and 209 have 0; so C3 is false, and the tower invariant vv alone does not
ration the exceptions.

## 4. Hypothesis H1 of growth14 in the game

In game terms H1 reads: if every stage after s has order >= j+2 ("F_(j+2) exhausted at s"), then
x = u_j(s) <= 2 kappa, kappa = u_(j+1)(s) - u_j(s) - 1. This is a statement about the value of a sub-game, not a one-step
inequality, so it cannot appear as a facet of the transition hull; it was tested directly.

- `h1_test.py` on all prefixes of 2100 saved random plays (k = 8, q = 37; k = 10, q = 37) and the best plays of k = 7, 8:
  17339 checks, **no violation**, but the largest x seen is only 1 (kappa = 1, 2, 3) [M]. Weak test: ordinary plays rarely
  have U_j != 0 when only stages of order >= j+2 remain.
- `h1_target.py` (random prefix, then only moves of order >= j+2, special nodes preferred half of the time):
  k = 7, q = 31: 2063 of 3000 trials finished; k = 9, q = 37: 579 of 2000. **In every finished trial x = 0** [M]
  (the listed "violations" all have u_j = u_(j+1) = 0, kappa = -1, outside H1). So in the distinct-node game the data
  suggest the much stronger **H1' [H]: if F_(j+2) is exhausted at s, then U_j(s) = 0.** (Refuted [M] by the d_7 = 10 play
  itself; see the correction at the end and `NOTES2.md` B.) Evidence is weak: the
  continuations are random, and H1' is false in the relaxed model of `../growth14/NOTES.md` Section 3 (which kills
  x = 2 kappa); repeated nodes are not covered.
- Gains in the event model (`h1_gain.py` with `../growth13/count13.py`, `logs/h1gain.log`) [X]: controls reproduce
  N(2,4), N(3,2), N(3,3), N(4,2) = 18, 21, 28, 36 (checked rules) and 16, 18, 24, 31 (H1, as in growth14). With the cap
  x = 0 for kappa = 1, 2, 3 (or 2, 3 only): N(2,3) = 10, N(2,4) = 15, N(3,2) = 17, N(3,3) = 23, N(4,2) = 30, so
  d_(k+2) >= d_k + 7 would follow for k >= 31 (now 37; 32 with H1). So H1' would add little beyond H1.

**H1 does not appear as a facet** in this setting, since the relaxed games above have no notion of "the remaining stages
all have order >= j+2". It could be added as a terminal condition of a sub-game; not done.

## 5. Distinct nodes, k = 8: d_8 = 13 [M]

`sample.py 8 31 rand 4000 101` (seed 101 of the batch `big8`, `logs/big8.log`) found one play with 22 stages and
d = (0, 0, 1, 2, 4, 6, 8, 10, 13) (`logs/big8_101_best.json`, checked by `replay.py`, `logs/pat8.log`). Its first 14 stages
have the pattern of the d_7 = 10 play (special nodes at stages 10 and 12, levels 6 and 7); no other special node is used.
`pattern_play.py` with fresh random choices: 1 of 300 attempts over F_211 and 4 of 300 over F_101 succeed (reproduced and
stored by checker A; checker B's own redraws: 1/200 over F_101, 2/200 over F_211, all stored and replayed). The beam and
the generic game give 14; the proved distinct-node bound is 12 (d_6 >= 8 plus two per degree), **for ends of tableaux only**;
in the game the play gives d_8 <= 13 [corrected, check A]. [corrected 2026-12-11, checks growth_measure_a/b: 12 is not proved (d_6 >= 8 is not); the proved bound for
tableau ends is d_8 >= 11.] Other seeds of the batch: 14 (`logs/big8.log`). A play with
d_8 = 13 over Q: `../lift_play7/NOTES.md` [X].

## 6. Assessment and next steps

- The data-driven relaxed games give nothing above the proved bounds at k <= 8. More than that: a distinct-node play has
  d_7 = 10 (Section 2; [M], later [X] in `../lift_play7/NOTES.md`), so no valid relaxed game for distinct nodes can exceed 10
  at k = 7; at k = 8 the gap between the proved 12 and the found 13 remains open. [corrected, check A] The bounds 10 and 12
  are proved for ends of tableaux, not for game plays, so "the proved bound d_7 >= 10 is attained" holds only for tableau ends.
  [corrected 2026-12-11, checks growth_measure_a/b: the bounds 10 and 12 are not proved for tableau ends either; the proved bounds are 9 and 11, so the gaps
  to the plays are 1 at k = 7 and 2 at k = 8, and "attained" does not hold.]
- The local invariants (u, v = dim Delta(U), eps, vv) explain the generic game exactly (C1 and the generic defect rule
  reproduce the beam values 4, 6, 8, 11, 14 at k = 4..8), but the moves that beat the generic game (special nodes;
  functionals that keep defect) occur rarely and are not rationed by any local inequality found; admitting them in a
  relaxed game makes its value collapse to k - 1. A useful relaxed game needs a global resource that limits these moves,
  e.g. the number of finite eigenvalues (with multiplicity) of the pencil N - xD : U ∩ tP -> P/U at each level (F6), with
  its dynamics under cuts. I did not get to this.
- The two plays found (k = 7, 8) are concrete objects for the "structured moves" recommendation of
  `../growth_measure/NOTES.md`, Section 5: after a generic opening, two special nodes at levels 6 and 7 save one stage
  each. A construction over Q (exact special nodes as roots of the determinant of the pencil) would turn Sections 2 and 5
  into [X] statements (done later: `../lift_play7/NOTES.md`); and the same pattern might be tried at larger k (special nodes at every second level).
- H1 (growth14) cannot appear as a facet of one-step transitions; the game data are consistent with it and even with
  the stronger H1' (Section 4), but the test is weak (H1' was later refuted [M], `NOTES2.md` B).

## 7. Files and commands

All programs run on the workstation in `rk_relaxed/` with a venv (numpy, scipy, numba), launched with `run.sh CORE LOG cmd`
(one pinned single-threaded process, memory cap 16G, PID in `pids.txt`). Logs copied to `logs/`.

| program | purpose | example command (time) |
|---|---|---|
| `engine.py` | exact U-game over F_q (numba), closure check | (module) |
| `delta.py` | Delta(U) and its dimension | (module) |
| `sample.py k q rand|beam n seed out.npz` | sampled transitions with invariants; `*_best.json` best plays (`SAVE_ALL=1`: all plays) | `sample.py 7 31 rand 3000 25 s7r2b.npz` (65 s) |
| `analyze1.py`, `slack_table.py`, `tau_check.py` | distributions of slack and of dim T_x | a few s |
| `facets.py out.txt files` | Qhull facets of local vectors | `facets7.txt` (about 2 min) |
| `eps_table.py`, `exc_check.py` | defect dynamics (F8), test of C3 | about 1 min |
| `relaxed_u.py`, `relaxed_slack.py`, `relaxed_uv.py`, `relaxed_eps.py` | dynamic programs of the relaxed games | each < 1 min for k <= 10 |
| `replay.py plays.json i`, `pattern_play.py plays.json i q tries seed` | exact replay of a play; redraw of its pattern over F_q | seconds |
| `h1_test.py`, `h1_target.py`, `h1_gain.py` | H1 in the game; gains in count13 (needs `../growth13/count13.py` copied alongside) | < 2 min |

**Correction (follow-up, `NOTES2.md`).** H1' of Section 4 and Summary item 5 is false [M]: in the d_7 = 10 play, U_5 has
dimension 1 after stage 12 and all later stages have order 7 = 5 + 2 (x = 1, kappa = 1). The exact construction of the
d_7 = 10 play did not succeed in NOTES2.md, A1. At k = 10 a play with special nodes at every level from 6 on gives
d = (..., 10, 13, 16, 20) over F_41 [M].
**Update (2026-12-11).** A later construction succeeded: `../lift_play7/NOTES.md` (FINDINGS 176) gives exact distinct-node
plays with d_7 <= 10 and d_8 <= 13 over Q and with d_9 <= 16, d_10 <= 20 over a real quadratic field [X]. So Sections 2 and 5
are now [X] as upper bounds for the game; the lower bounds remain proved only for tableau ends (see the corrections above).
[corrected 2026-12-11, checks growth_measure_a/b: and for distinct nodes only d_4 >= 4 improves on the general bounds d_k >= 5, 7, 9, 11 at k = 5..8.]
