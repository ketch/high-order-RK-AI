# Exact distinct-node plays: d_7 <= 10 and d_8 <= 13 over Q; d_9 <= 16 and d_10 <= 20 over a real quadratic field

Date: 2026-12-11. One AI agent. Not peer reviewed.
**Checked 2026-12-11** by two independent checkers: `../checks/lift_play7_a/CHECK.md` (checker A: "holds with corrections")
and `../checks/lift_play7_b/CHECK.md` (checker B: "holds"). The corrections of checker A and the remark of checker B are
applied below (Summary items 1, 4; Sections 2, 3, 4).
Labels: [P] proved here (short argument, not checked); [X] exact computation over Q or a number field; [M] over a finite
field F_q; [Q] quoted from another note; [H] hypothesis.

All computation ran on the workstation (folder `rk_lift7/`, cores 46-49, one single-threaded process per core, memory caps
4-8 GB; peak use far below, each job under 3 minutes except the slow pure-Python checks of the k = 10 play, about 10 minutes).

## Summary

1. **[X] d_7 <= 10 in the distinct-node one-end game** (the game of `../growth_measure/NOTES.md`, Section 1 [Q]), in
   characteristic 0. An explicit play with 18 stages, **all nodes rational** (so real) and distinct, d = (0, 0, 1, 2, 4, 6, 8, 10),
   U_7 = 0, is in `play_best.json` (key `k7`) and in the table of Section 3. Every move was checked in exact rational
   arithmetic by three separate programs (Section 4). The earlier statement was [M] (F_31, F_211).
   **Scope of the matching lower bound** (supervisor's checker, `../checks/relaxed_games_a/CHECK.md`, caveat after its
   item list [Q]): the distinct-node bounds d_4, d_5, d_6 >= 4, 6, 8 and hence d_7 >= 10, d_8 >= 12 are proved for ends of
   tableaux of order p (they use lem:opening with p >= 8, the weights b and minimality), not for all plays of the game.
   [corrected 2026-12-11, checks growth_measure_a/b: only d_4 >= 4 is proved for distinct nodes. d_5 >= d_4 + 2 is not proved
   at k = 4 (lem:growth gives one per degree; `../growth/PROOF.md`, Lemma 2, needs k >= 5, and its Section 7 and
   `../checks/growth/CHECK.md`, Remarks item 3, say the proof does not apply at k = 4). For ends of tableaux with distinct nodes
   the proved bounds are d_4 >= 4, d_5 >= 5, d_6 >= 7, d_7 >= 9, d_8 >= 11, the general bounds from k = 5 on. For game plays,
   d_4 >= 4 is proved by checker B of growth_measure (`../checks/growth_measure_b/CHECK.md`, Section 4a).] So
   this play shows d_7 <= 10 in the game; "d_7 = 10 in the game" would need the lower bound for game plays, which is not
   shown (the earlier checker's exhaustive F_q search supports it at k = 4 and k = 5 only, [M]: no distinct-node play with
   d_4 <= 3 over F_11, F_13, none with d_5 <= 5 over F_13). For ends of minimal tableaux with distinct
   nodes the bound 10 is proved [Q]; whether this play is the end of such a tableau is not addressed here.
   [corrected 2026-12-11, checks growth_measure_a/b: the bound 10 is not proved for tableau ends either; the proved bound is 9,
   so this play does not attain a proved bound. Its upper bound d_7 <= 10 is unaffected.]
2. **[X] d_8 <= 13 in the distinct-node game**: a play with 22 stages over Q (`play_best.json`, key `k8`), same checks. The
   distinct-node bound 12 is proved only for ends of tableaux [Q], as in item 1. [corrected 2026-12-11, checks
   growth_measure_a/b: 12 is not proved; the proved bound for tableau ends is the general d_8 >= 11 (item 1).]
3. **[X] The k = 10 play of `../relaxed_games/NOTES2.md`, A2, exists over a real quadratic field**: d = (0, 0, 1, 2, 4, 6, 8,
   10, 13, 16, 20), 31 stages, special nodes at stages 10, 12, 14, 17 (rational) and 19, 21 (in K = Q(a), a root of an
   irreducible quadratic with positive discriminant). Dropping its stages that cut only level 10 gives a k = 9 play with
   26 stages and d_9 = 16. So **d_9 <= 16 and d_10 <= 20 for distinct nodes, with real nodes** [X]. Built for 4 of 4 seeds;
   checked independently for seeds 1, 3, 4 (Section 4).
4. **Why the first attempt (`../relaxed_games/exact.py`, NOTES2 A1) failed, and what the F_q plays do** [X for the seeds
   shown, M]. With the stage-8/9 design of exact.py (stage 10's special node y rational, an element h = c1 + p c2 of
   T_y(U_5) that survives stages 8 and 9), the cut [6,7] at stage 12 is **one polynomial condition C(p) = 0 on the state after
   stage 10, independent of the node x11 of stage 11**. exact.py fixed p at a random rational value and searched over x11;
   for a generic state after stage 10 no x11 gives the cut [6,7] ([M], 6 of 6 states over F_101; consistent with exact.py's
   result). This says nothing about the other branch of exact.py, where stage 12 cuts [5,7] and later stages might use
   special nodes. The supervisor's checker tested that branch over F_31 (`../checks/relaxed_games_a/CHECK.md`, items 4c, 4d;
   `branch57.py`, log `~/rk_chk_rg_a/run8.log` [Q, M]): every node, special ones included, and every hyperplane; none of the
   77 states left by a [5,7] cut at stage 12 can be finished, while all 4 states left by a [6,7] cut can. So the [6,7] cut
   is the real target, which is what this construction achieves. Keeping p unknown, C(p) has a simple rational root in every case where C(p) was computed (460 seeds),
   and the whole play is rational. This reduction to C(p) = 0 covers the generic part of the configurations with y special
   (for fixed stages 1-8 and fixed y), not all of them; see the qualification in Section 2.

## 1. Setting

The game [Q]: P_j = polynomials of degree <= j; state (U_0, ..., U_k), U_j a subspace of P_j, initially U_j = P_j;
J = integration from 0; a move has a node x (distinct from all earlier nodes), an order H and a functional nu on P_H that
kills W_x(H) = J U_(H-1) + (t - x) U_(H-1) but not U_H; then U_j <- U_j cap ker(nu|P_j) for j <= H; the levels that drop form
an interval [L, H]. d_j = number of stages of order < j. A node x is *special* at level H if dim W_x(H) is below its value at
a generic node. T_y(U) = {h in U : h(0) = 0, h + (t - y) h' in U}, and dim W_x(H) = 2 u_(H-1) - dim T_x(U_(H-1))
(`../relaxed_games/NOTES.md`, (F4) [Q]). Functionals are stored as vectors nu with nu(t^i) = nu[i].

By Lemma A (iii) of `../growth_measure/NOTES.md` [Q, not rechecked here], every move of the distinct-node game is realized
by a new stage of a system (A, C, eta) with entries in the same field, so the plays below give systems admissible at k over
Q (k = 7, 8) and over the real quadratic field K (k = 9, 10). I did not build these systems.

## 2. The construction (k = 7; the pattern of the F_q plays)

Pattern (stage: order, levels cut): 1: (7, [0,7]) at node 0 with nu = ev_0; 2: [1,1]; 3: [2,2]; 4: [2,3]; 5: [3,3]; 6: [3,4];
7: [4,4]; 8: [4,5]; 9: [4,5]; **10: [5,6] at a node special at level 6**; 11: [5,6]; **12: [6,7] at a node special at
level 7**; 13: [5,7]; 14, 15: [6,7]; 16-18: [7,7].

- Stages 1-8: random small rational nodes and random small-integer combinations of the functionals killing
  W_x(H) + U_(L-1), accepted when they cut exactly [L, H] (`construct.py`, `generic_move`).
- Stage 10 made special with a rational node (the design of `../relaxed_games/exact.py` [Q]): after stage 7 fix y and
  Fy = T_y(U_5) (dimension 4); after the generic stage 8, h = c1 + p c2 runs over the 2-dimensional subspace of Fy killed by
  nu_8 and nu_8 o D_y (D_y h = h + (t - y) h'); the node x9 of stage 9 is the root of a determinant that is linear in x9,
  so that nu_9 kills W_x9(5), h and D_y h. Then h is in T_y(U_5) after stage 9 and y is special at level 6. The design is
  a necessary condition [P]: if y is special after stage 9, a nonzero h in T_y(U_5) exists there; it lies in T_y(U_5)
  after stage 7 and is killed, with D_y h, by nu_8 and nu_9, so h lies in span(c1, c2) and the four vectors J u,
  (t - x9) u, h, D_y h are dependent. **Qualification (checker A, Section 4):** the one-parameter design h = c1 + p c2,
  x9 = d0(p)/d1(p), with the first basis functional as nu_9, does not cover three cases: (i) h proportional to c2
  (p = infinity); (ii) values of p with d1(p) = 0 (then no x9 exists, or, if also d0(p) = 0, every x9 works, a family the
  analysis of C(p) does not see); (iii) configurations where J u, (t - x9) u, h, D_y h span only 2 dimensions, so that nu_9
  is not unique and the program takes the first basis functional. So the reduction to C(p) = 0 describes the generic
  part of the configurations with y special, for fixed stages 1-8 and fixed y. This does not affect the plays, which are
  checked directly.
- Stage 11: generic node x11; its functional is unique up to the annihilator of U_6.
- Stage 12: after stage 11, u = (0,0,0,0,0,1,4,7) and T_z(U_6) always contains J f, f spanning U_5. Removing this vector
  leaves a 3x3 pencil N(z); z is special at level 7 iff det N(z) = 0, a cubic with the roots 0 and x11 [X, asserted in every
  run], so the third root z is rational over the field of the state. The functional nu_z (with nu_z(1) = 0) that kills
  W_z(7) is unique up to scale; the cut is [6,7] iff it kills U_5, i.e. **C = nu_z(f) = 0**. Otherwise it cuts [5,7], as
  found in NOTES2 A1.
- Solve C(p) = 0: the state after stage 11 is computed over the field of rational functions Q(p) (`gengine.RF`), C(p) is a
  rational function, and each irreducible factor of its numerator is tried.
- Stages 13-18 generic.

Results [X]:
- Seed 1 (`eb1.log`): numerator of C(p) of degree 3 = (linear) x (linear)^2. The simple root gives the play; at the double
  root det N(z) is not a cubic (degenerate). Seed 2 (`eb2.log`): the same factorization, same outcome.
- `sweep.py` (seeds 1000-1299 and 2000-2299): every seed for which C(p) was computed (460 of 600) gave a complete
  rational play for k = 7 and k = 8. The 140 failures (counted by checker A): 114 at a random generic stage of the opening
  (not an obstruction); 15 where the random x11 was a used node; 11 where the design forced x9 = 0, the used node, for every
  p (d0 identically 0). The
  smallest height (largest numerator or denominator, functionals scaled to coprime integers) was 52 bits for k = 7 and
  57 bits for k = 8 (seed 1263); this is the play in `play_best.json`.
- `xind.py` (seed 1): at the root p, C computed over Q(x11) is **identically zero**: every node of stage 11 works, and
  z(x11) is a Moebius map with trace 0, i.e. **an involution**. The F_31 plays show the same (`play_x_scan.py`, [M]): after stage 10,
  the unused x11 in F_31 pair up with partners z with cut [6,7], and the pairs are symmetric (2 <-> 11, 10 <-> 17, ...).
  There are exceptions (checker A): in play 0, x11 = 26 is a fixed point of the involution (no partner other than itself),
  and for x11 = 20 and 21 the partner (13, resp. 3) is a used node; plays 1 and 2 have similar cases (fixed points 8, 13, 23
  in play 1 and 2, 13, 20, 23 in play 2, and several partners that are used nodes). For random states after stage 10 over F_101 (stages 1-9 generic), no x11 works (6 of 6 states,
  `explore_fq.py`, [M]). So the cut [6,7] at stage 12 is a condition of codimension 1 on the state after stage 10, and not
  a condition on stage 11. This explains why exact.py, which fixed p and solved for x11, found no cut [6,7] at stage 12
  (its [5,7] branch is dead modulo 31 by the checker's test, Summary item 4).
- `invariants.py` (seed 1): the state after stage 10 at the good root p has the same u, v = dim Delta(U_j),
  vv = dim Delta(Delta(U_j)) and the same generic dim T_x(U_5), T_x(U_6) as at generic p. So the condition is not seen
  by these invariants; I did not find an intrinsic description of it.

**d_8 <= 13.** Levels j <= 7 of the k = 8 game evolve exactly as in the k = 7 game under stages of order <= 7, so stages
2-12 of the k = 7 play (stage 1 with order 8) are a valid prefix; stages 13-22 then follow the F_q pattern
(13: [5,7], 14: [6,7], 15: (8, [7,8]), 16: [6,8], 17: [7,8], 18: [8,8], 19: [7,8], 20-22: [8,8]) with generic choices.

## 3. The k = 7 play (`play_best.json`, key `k7`) [X]

Functionals: nu(t^i) for i = 0..7 (scaled to coprime integers). Stages 1-12 (the rest are in the file):

| stage | node | order | cut | nu(1), nu(t), ..., nu(t^7) |
|---|---|---|---|---|
| 1 | 0 (special at every level, see below) | 7 | [0,7] | 1, 0, 0, 0, 0, 0, 0, 0 |
| 2 | -16/3 | 1 | [1,1] | -4, 5, 0, ... |
| 3 | -34/5 | 2 | [2,2] | 5, 2, 4, 0, ... |
| 4 | -2 | 3 | [2,3] | 36, 15, 20, 60, 0, ... |
| 5 | -6 | 3 | [3,3] | -2, 3, 4, -3, 0, ... |
| 6 | -18/7 | 4 | [3,4] | -60, -17, -18, -36, 60, 0, ... |
| 7 | 4 | 4 | [4,4] | 5, -3, -1, -2, 2, 0, ... |
| 8 | 2/3 | 5 | [4,5] | 43800, -13579, 0, -1332, -3552, 8760, 0, 0 |
| 9 | -407632/8778247 | 5 | [4,5] | 0, 1832798, 80373, 10620, 40584, 0, 0, 0 |
| 10 | 3 (special at level 6) | 6 | [5,6] | 0, -20938818, -991267, 0, -194472, -648240, 1918440, 0 |
| 11 | -11/2 | 6 | [5,6] | 0, 69365928660, 3558889649, -225656505, 645854652, 952777020, 0, 0 |
| 12 | -4121580/94371593 (special at level 7) | 7 | [6,7] | 0, -210325959319, -6114134856, -434174946, 0, -141964560, -567858240, 1960645680 |

Nodes of stages 13-18: -9, 10, -11, 5, -7/4, -8. The k = 8 play shares stages 2-12 and has nodes -23, -5/4, -9, -17/4, -22/7,
-53/2, 2, -29, -50/3, -14/5 at stages 13-22.

## 4. Checks

- During construction, every move is checked by `gengine.GState.apply` (distinct nodes, nu supported on P_H, nu kills
  W_x(H), nu does not kill U_H, levels cut form an interval). Closure U_(j-1) + tU_(j-1) + JU_(j-1) in U_j is not checked
  after every move there (three functions call apply with check=False; it is checked only at a few points); the
  verifiers below check closure after every stage.
- `verify_frac.py` (Python fractions only, no shared code): the same checks, plus the cut interval of every stage equals the
  pattern, U_k = 0, the d-sequence, and the slack at the node versus the slack at 5 random rational nodes. Logs
  `chk/verify_frac_k7.log`, `chk/verify_frac_k8.log`: all checks passed; stages 10 and 12 have slack 1 where the
  generic slack is 0. Stage 1 (node 0, nu = evaluation at 0) is also special by this definition, in every play
  (dim W_0(k) = k against the generic value k + 1 at the start; remark of checker B); the logs mark it, the summary lists only the
  special stages after stage 1.
- `check_sympy.py`: replay with the sympy engine of `../relaxed_games/exact.py` (another agent's code, copied):
  `chk/check_sympy_k7.log`, `chk/check_sympy_k8.log`, passed.
- k = 9, 10: `verify_quad.py` (fractions, arithmetic in Q(a) written out by hand; no shared code), keys `k10` and `k9`
  (the projection by `project9.py`). Logs `chk/verify_quad_k10_s*.log`, `chk/verify_quad_k9_s*.log`: seeds 1, 3 and 4 all
  passed for k = 10 and k = 9 (each over its own real quadratic field: the discriminant of the field polynomial is > 0, so a
  and all nodes are real).
  The k = 10 plays were not replayed by `check_sympy.py`.

## 5. The k = 10 play (d_9 <= 16, d_10 <= 20) [X]

`build10.py`: pattern of `../relaxed_games/logs/r10_304_best.json` [Q] (stages 6, 7 cut [4,4], [3,4]; special stages 10, 12,
14, 17, 19, 21). Stages 1-12 as above (C(p) had a single simple linear factor in all 4 seeds). At a later special stage of
order H, the special nodes are the roots of P(x) = gcd of det(R1 M(x) R2) over three random compressions R1, R2 of the matrix
M(x) = M0 - x M1 of W_x(H) in coordinates of U_H; the roots 0 and the used nodes are divided out. Results in all 4 seeds
(`b10_*.log`):

| special stage | level | remaining special polynomial | node |
|---|---|---|---|
| 14 | 8 | degree 1 | rational |
| 17 | 9 | degree 1 | rational |
| 19 | 9 | degree 2, irreducible over Q, discriminant > 0 | in K = Q(a), real |
| 21 | 10 | degree 2 over K, splits over K | in K, real |

The F_q exploration agrees [M] (`explore10_fq.py`, q = 1009, 12 trials): one free special node at stages 14 and 17 every time;
at stage 19 two or none (a quadratic); at stage 21 two whenever stage 19 had two. Since a is real (positive discriminant)
for the real embedding, all nodes are real. All later stages are generic; the coefficients grow to thousands of digits
because the generic functionals are random combinations over K (no attempt was made to reduce them).

## 6. Files

All in this folder; the programs ran on the workstation in `rk_lift7/` with the python-flint venv of
`~/rk_gamesearch/venv` (python-flint 0.9, sympy 1.12) and, for the F_q replays, the numba venv of `~/rk_relaxed/venv`.

| file | purpose |
|---|---|
| `gengine.py` | exact game engine over Q, F_q, Q(p) (rational functions) and number fields Q[a]/(g) |
| `construct.py` | stage design: opening, stage 9 (node from a linear determinant), special z at level 7, condition C |
| `exact_build.py seed out` | C(p) over Q(p), factorization, plays for k = 7 and 8 over Q or Q[a]/(g) (`eb1.*`, `eb2.log`) |
| `sweep.py seed0 n out.json` | many seeds, keeps the play of smallest height (`sweep1.log`; best: `play_best.json`) |
| `verify_frac.py file key`, `check_sympy.py file key` | independent checks over Q (`chk/`) |
| `xind.py seed`, `invariants.py seed` | C over Q(x11) at the root p; invariants at good and generic p |
| `explore_fq.py`, `play_x_scan.py`, `scan_fq.py`, `explore10_fq.py` | F_q experiments (need `engine.py` of `../relaxed_games/`) |
| `build10.py seed out`, `project9.py`, `verify_quad.py file key` | the k = 10 play over a real quadratic field, its k = 9 projection, independent check |
| `play10_s3.json` | k = 10 and k = 9 plays over K, seed 3 (scalars as [c0, c1] = c0 + c1 a; `field_poly` gives a; 0.8 MB, regenerated in about 3 minutes by `build10.py 3 b10_3e.json` and `project9.py`; seeds 1, 4 only on the workstation, `rk_lift7/out/`) |

## 7. Open points

- An intrinsic description of the codimension-1 condition on the state after stage 10 (C1-type invariants do not see it).
- Lower bounds in the game itself: d_7 >= 10, d_8 >= 12 are proved for ends of tableaux, not for game plays (Summary item 1).
  [corrected 2026-12-11, checks growth_measure_a/b: they are not proved for ends of tableaux either; proved there are d_7 >= 9,
  d_8 >= 11 (and d_4 >= 4 for distinct nodes, also for game plays). The first open small case for distinct nodes is d_5 = 5 or 6.]
- Whether d_8 = 12 is possible for distinct nodes remains open; this work gives only the upper bound 13. [corrected 2026-12-11,
  checks growth_measure_a/b: so is d_8 = 11, the proved lower bound.]
- At k = 9, 10 the plays are those found by random search over F_q; whether they are optimal is open (the tableau-end bounds
  are 14, 16 [Q]).
