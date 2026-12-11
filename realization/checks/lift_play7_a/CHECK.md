# Check of `realization/lift_play7/` (NOTES.md and its code): checker A

Date: 2026-12-11. One AI agent (checker A), line-by-line check. Not peer reviewed.
Labels: [P] proved (here: checked by hand); [X] exact computation over Q or a number field; [M] computation over a finite
field F_q; [N] numerical; [Q] quoted.
Computation: workstation, folder `~/rk_chk_lift_a` (`orig/` = copy of the repository's `realization/lift_play7/`, `run/` = a
second copy in which the author's programs were rerun, `mine/` = my programs, `rg/` = `relaxed_games/exact.py` and `engine.py`),
cores 46 and 47, one single-threaded process per core, `ulimit -v` 6 GB (peak resident memory 56 MB). Nothing was run on the
laptop. python-flint 0.9 from `~/rk_gamesearch/venv`; numba from `~/rk_relaxed/venv` for the F_q replays.

Notation (as in the notes): P_j = polynomials of degree <= j; J = integration from 0; t = multiplication by t; U_j = the
subspace of P_j in the state; u_j = dim U_j; W_x(H) = J U_(H-1) + (t - x) U_(H-1); D_y h = h + (t - y) h';
T_y(U) = {h in U : h(0) = 0, D_y h in U}; slack at level H and node x = u_H - dim W_x(H); nu_m = functional of stage m.

## Verdict: holds with corrections

- Claims 1-3 hold [X]. Every stored play passes the author's three verifiers again, and also a fourth verifier that I wrote
  from the definition in a different (dual) formulation. The author's programs reproduce the stored plays bit for bit.
- Claim 4 [P] holds as stated: it is a necessary condition. The wording "covers every configuration" needs one qualification
  (item 4).
- Claim 5 holds, and I strengthened its evidence [X]. For 3 seeds and 7 values of x_11 each, the simple root p of C(p) does
  not depend on x_11.
- The scope statement is correct, with one small error: the earlier checker's exhaustive F_q search covered k = 4 **and
  k = 5**, not k = 4 only. Nowhere do the notes claim a lower bound for game plays.
- Corrections needed: (a) the account of the failed sweep seeds is wrong for 26 of the 140 failures; (b) closure is not checked
  after every move during construction; (c) the F_31 partner statement has exceptions; (d) the k = 4-only remark. Details below.
  None of them affects claims 1-3.

## 1. The verifiers: do they test every condition of a move? Yes

A move (x, H, nu) is valid when all of the following hold:
- x differs from all earlier nodes;
- nu is a functional on P_H, i.e. nu(t^i) = 0 for i > H;
- nu kills W_x(H), computed from the current U_(H-1);
- nu does not kill U_H.

The update is then U_j <- U_j cap ker(nu|P_j) for j <= H. A play shows d_k <= D when U_k = 0 at the end and D stages have
order < k.

**`verify_frac.py` (read line by line).** It tests:
- distinct nodes, exactly (Fraction equality);
- nu supported on P_H;
- nu.w = 0 for every spanning vector w of W_x(H). It builds J and (t - x) correctly on coefficient vectors; the truncation at
  index k is harmless, since U_(H-1) lies in P_(k-1);
- nu cuts U_H (some basis vector of U_H has a nonzero value);
- the update, by elimination in each U_j, with the dimension asserted to drop by 1.

Beyond the move conditions it checks:
- the cut levels form an interval [L, H], and [L, H] equals the pattern;
- closure U_(j-1) + t U_(j-1) + J U_(j-1) inside U_j after every stage (a consequence, (F1));
- U_j = 0 for all j at the end, and the d-sequence.

The "generic slack" is the minimum over 5 random nodes. Since the slack is >= 0 and is smallest at generic nodes, a value of 0
proves that the generic slack is 0. So the SPECIAL labels are justified. Minor: it does not check len(nu) = k + 1. A shorter
nu would be read as zero-padded, consistently, so this cannot make an invalid play pass.

**`verify_quad.py`.** It runs the same checks with arithmetic in K = Q(a), a^2 + g1 a + g0 = 0. I checked the formulas:
- multiplication uses a^2 = -g1 a - g0;
- the conjugate is a -> -g1 - a;
- division goes through the norm, with the norm asserted rational and nonzero;
- equality is coefficientwise, which is valid because g is asserted irreducible (the discriminant is not the square of a
  rational).

It reports a real field when g1^2 - 4 g0 > 0. Then both embeddings of K are real, so every node is real, and distinct
elements of K stay distinct in R.

**`check_sympy.py`** uses `replay` of `relaxed_games/exact.py` (class XS, read line by line). It checks the same four move
conditions, the interval of cut levels, closure after each move and U_j = 0 at the end. It prints d but does not compare it
with a target and does not check the pattern. The printed d values are the claimed ones.

**My verifier `verify_rows.py`** shares no code and uses a different formulation. After stages 1..m-1,
U_j = {p in P_j : nu_i(p) = 0 for every earlier i with H_i >= j}. Let M_j be the span of those restrictions nu_i|P_j. Then:
- nu kills W_x(H) iff nu o J and nu o (t - x), as functionals on P_(H-1), lie in M_(H-1);
- nu does not kill U_H iff nu|P_H is not in M_H;
- level j drops iff nu|P_j is not in M_j;
- U_k = 0 iff M_k = P_k^*.

Everything is a rank test with flint `fmpq_mat`. A matrix over K is replaced by its regular representation over Q (each entry
becomes the 2x2 matrix of multiplication by it), and then rank_Q = 2 rank_K. The verifier also checks distinct nodes, the
support of nu, the irreducibility of the field polynomial, and slack at the node versus 4 random nodes.

**Negative controls** (`logs/neg2_*.log`). I added 1 to nu(t^2) of stage 12 (k = 7), stage 10 (k = 8), stage 21 (k = 10) or
stage 19 (k = 9), or moved the node of stage 10 (k = 7), 12 (k = 8) or 19 (k = 10) by 1/7. Each perturbed play fails with
"nu does not kill W_x(H)" at the perturbed stage. My first version of the control changed nu(1) instead (`logs/neg_k7_nu12.log`,
`neg_k10_nu21.log`), and those plays still passed. This is correct, not a weakness: changing nu(1) alone adds a multiple of
ev_0, and every U_j lies in ker ev_0 after stage 1, so the perturbed move is still valid.

## 2. Reruns [X]

| play | verify_frac | check_sympy | verify_quad | verify_rows (mine) | result |
|---|---|---|---|---|---|
| `play_best.json` k7 | pass | pass | | pass | 18 stages, d = (0,0,1,2,4,6,8,10), U_7 = 0, nodes rational, distinct |
| `play_best.json` k8 | pass | pass | | pass | 22 stages, d_8 = 13 |
| `play10_s3.json` k10, k9 | | | pass | pass | 31 / 26 stages, d_10 = 20, d_9 = 16, field real |
| seed 1 (workstation `rk_lift7/out/play10_s1.json`) k10, k9 | | | pass | pass | same |
| seed 4 (`play10_s4.json`) k10, k9 | | | pass | pass | same |

In all plays, every stage cuts exactly the interval of the stated pattern. The special stages (slack 1, generic slack 0) are
exactly the ones the notes give:
- 10 and 12 at k = 7, 8;
- 10, 12, 14, 17, 19, 21 at k = 10;
- 10, 12, 14, 17, 19 at k = 9 (stage 21 of the k = 9 play has slack 2 there and is not special, which is fine).

The nodes of stages 19 and 21 lie in K \ Q. Logs: `logs/vf_*.log`, `cs_*.log`, `vq_s*_*.log`, `rows_*.log`. verify_quad
takes 4-5.5 min at k = 10.

**Reproduction of the constructions** (`run/`, author's code unchanged):
- `exact_build.py 1` reproduces `eb1.log` line by line (`logs/eb1r.log`).
- `sweep.py 1263 1` writes a file identical to `play_best.json`.
- `build10.py 3` + `project9.py` give k10, k9 plays and a field polynomial identical to `play10_s3.json`, and the same log as
  `b10_3e.log`.
- `xind.py 1` reproduces its statements: C over Q(x_11) is identically 0 at the simple root, and z(x_11) is a Moebius map with
  trace 0.
- `invariants.py 1` reproduces Section 2's statement that u, v, vv and the generic dim T_x are the same at the roots and at
  generic p.

The Section 3 table matches `play_best.json` entry by entry. The k8 play shares stages 2-12 with the k7 play (with nu padded),
and the nodes of stages 13-22 are as listed.

Lifting from k = 7 to k = 8 (Section 2), checked [P]: under moves of order <= 7, levels <= 7 evolve identically, and the move
conditions at order H <= 7 involve only U_(H-1) and U_H. So stages 2-12 remain valid after stage 1 is changed to order 8 with
nu = ev_0. The projection from k = 10 to k = 9 was already confirmed by the earlier checker, and here the k9 plays are
verified directly.

## 3. Claims 1-3: hold [X]

d_7 <= 10 over Q, d_8 <= 13 over Q, d_9 <= 16 and d_10 <= 20 with nodes in real quadratic fields, all in the distinct-node
one-end game.

On Section 1's remark that a play yields a system (Lemma A (iii) of growth_measure, [Q]): the realized stage has a new row r
with r_m = 1, so its order h_m is at least H, and it may be higher. So the system's d_j is at most that of the play, and its
U_j lies inside the play's U_j. The upper bounds therefore transfer. This is not a correction, only the direction of the
inequality.

## 4. Claim 4 [P]: correct as a necessary condition; "covers every configuration" needs a qualification

The argument, line by line:
1. After stage 9, u = (0,0,0,0,0,3,6,7). By (F4) (y != 0, which holds since node 0 is used), slack at level 6 equals
   dim T_y(U_5).
2. "y special" means slack above the generic value, so T_y(U_5) contains some h != 0.
3. U_5 after stage 9 lies inside U_5 after stage 7, and h(0) = 0, so h lies in T_y(U_5) after stage 7. That space is Fy.
4. h and D_y h lie in U_5 after stage 9, which is U_5(7) cap ker nu_8 cap ker nu_9. So nu_8 and nu_9 kill h and D_y h, and h
   lies in span(c1, c2). This span is exactly what `opening` computes: the null space in Fy of nu_8 and nu_8 o D_y.
5. nu_9 is nonzero on U_5 after stage 8 (dimension 4) and kills J u, (t - x_9) u, h and D_y h. So these four vectors are
   dependent, and det(...) = d0 - x_9 d1 = 0, which is linear in x_9.

Correct.

The text implies that the one-parameter design with p, x_9 = d0(p)/d1(p) and a unique nu_9 is everything. It is not, for
three reasons:
- **h proportional to c2** (p = infinity) is not covered by h = c1 + p c2.
- **Values of p with d1(p) = 0.** There, either no x_9 exists, or (if also d0(p) = 0) every x_9 works, which is a family the
  analysis of C(p) does not see.
- **Configurations where J u, (t - x_9) u, h and D_y h span only 2 dimensions.** Then nu_9 is not unique on U_5, and the
  program takes the first basis functional only.

So the reduction to "C(p) = 0" describes the generic part of the configurations with y special, for fixed stages 1-8 and
fixed y. It should say so. This does not affect claims 1-3, which rest on the verified plays.

Also stated without comment in Section 2, and correct [P]:
- J f lies in T_z(U_6) for every z, by closure.
- N(z) omits the condition h(0) = 0. This is justified because every U_j lies in ker ev_0 after stage 1.
- det N(z) has degree <= 3 in z, so interpolation at 4 points is exact.
- The cut at z is [6,7] iff nu_z(f) = 0, given that the slack is 1, so nu_z is unique up to scale modulo ann(U_7).

## 5. Claim 5: holds; evidence strengthened

The claim: the [6,7] cut at stage 12 is one condition C(p) = 0 on the state after stage 10, not a condition on x_11.

**Code.** exact.py fixes p = randint(1,9)/randint(1,9) and then solves for (x_11, z) (read in `relaxed_games/exact.py`,
function `run`). So the description of exact.py is right.

**New test** (`test_x11.py`, `logs/tx11_*.log`) [X]. For the openings of exact_build seeds 1 and 2 and sweep seed 1263, I
computed C(p) over Q(p) for 7 different x_11 (-149, 7, 13, 101, -149/2, 5/3, -22/7):
- The numerator always factors as (linear) x (linear)^2.
- The simple root p is **the same for all 7 values of x_11** in each seed.
- The double root changes with x_11. At the double root det N(z) is not cubic, the degenerate case the notes mention.

So the only nondegenerate solution p does not depend on x_11. Together with xind (at that p, C vanishes for every x_11), this
supports the claim for these seeds. Precision: "independent of x_11" holds for the simple factor. The degenerate double factor
depends on x_11.

**F_q evidence [M].**
- `explore_fq.py 101 8 1`: 7 random states after stage 10 (one opening failed), and no x_11 gives a [6,7] cut in any of them
  (`logs/efq_101.log`). This agrees with "6 of 6".
- `play_x_scan.py` on the three F_31 plays (`logs/pxs_*.log`): the partners are symmetric (an involution), as stated.
  **Correction:** "every unused x_11 in F_31 has exactly one partner z" is not literally true. In play 0, x_11 = 26 has no
  partner other than itself (a fixed point of the involution), and for x_11 = 20 and 21 the partner (13, 3) is a used node.
  The other two plays also have nodes with no partner other than themselves (play 1: 8, 13, 23; play 2: 2, 13, 20, 23), and several whose partner is a used node.

## 6. Other statements

a. **Sweep failures (Section 2, "Results").** The notes say: "every seed whose stages 1-8 were built (460 of 600; the rest
   failed at a random generic stage of the opening, which is not an obstruction) gave a complete rational play". The count 460
   is right (232 + 228; my reruns with a traceback, `sweep_diag.py`, reproduce every success line of `sweep1.log` and
   `sweep2.log`). **The description of the other 140 is wrong for 26 of them** (`logs/sd1.log`, `sd2.log`):

   | where it failed | seeds |
   |---|---|
   | opening, stages 2-8 | 114 |
   | stage 11: the random x_11 equals an earlier node (harmless) | 15 |
   | stage 9: the design's x_9 equals node 0 identically in p (d0 = 0 in Q(p); `diag9.py`, `logs/diag9.log`) | 11 |

   In the last 11 cases, stages 1-8 were built, and the design gives no play for any finite p with d1(p) != 0. That is a real
   failure of the design for those openings, not a random failure of the opening. The text should list these cases. Also,
   "C(p) has a simple rational root in every case tried (460 seeds)" should read "in every case where C(p) was computed".
b. **Section 4, first bullet.** "During construction, every move is checked by GState.apply (... closure ...)". `apply` is
   called with check=False in `generic_move`, `stage9` and `stage_unique`. Closure is checked only at the end of the opening,
   after stage 12 (exact_build) and at the end. The other move conditions are checked at every move. The independent
   verifiers check closure after every stage, so nothing is lost; only the sentence is inaccurate.
c. **Section 5.** `special_poly` (gcd of the determinants of three random r x r compressions of M(x)) cannot miss a special
   node: at a node where the rank drops, every compressed determinant vanishes. Spurious common roots would be rejected when
   the move is applied. The degree-1 and degree-2 results match all four logs. The F_q statements match `e10_1.log` and
   `e10_2.log` (12 trials).
d. **Section 4 / Summary item 3.** "checked independently for seeds 1, 3, 4": confirmed. Seed 2 (`b10_2.json`) was built but
   not verified, as the notes say.

## 7. Scope statement: correct, one small error

Summary item 1 says that d_4, d_5, d_6 >= 4, 6, 8, and hence d_7 >= 10 and d_8 >= 12, are proved for ends of tableaux and not
for game plays. [corrected 2026-12-11, checks growth_measure_a/b: only d_4 >= 4 of these is proved, even for tableau ends (d_5 >= d_4 + 2 is unproved at k = 4);
the proved tableau-end bounds are d_5, d_6, d_7, d_8 >= 5, 7, 9, 11. Summary item 1 of `../../lift_play7/NOTES.md` is corrected.] It says that the play shows only d_7 <= 10 in the game. This matches `checks/relaxed_games_a/CHECK.md` item 5.
Items 2 and 3 and Section 7 say the same.

I found no statement that claims d_7 = 10, or any lower bound, for game plays.

**One error:** "the checker's exhaustive F_q search supports it at k = 4 only, [M]". That check also found no distinct-node play
with d_5 <= 5 over F_13 (control: d_5 <= 6 is found). It should read "at k = 4 and 5 only [M]".

## Files

In `realization/checks/lift_play7_a/`:
- `verify_rows.py`: independent verifier, dual (row) formulation, exact ranks over Q and over K through the regular
  representation; optional negative control (`node:S` or `nu:S`).
- `test_x11.py`: C(p) for several x_11.
- `diag9.py`: x_9(p) for the seeds that fail at stage 9.
- `qA.sh`, `qB.sh`, `qC.sh`, `qD.sh`: the job queues that were run.
- `logs/`: all outputs. `sweep_diag.diff` is the only change made to the author's `sweep.py` (it prints the traceback).
