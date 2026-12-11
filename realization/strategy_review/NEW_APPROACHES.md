# Approaches not yet tried in this project

Date: 2026-12-11. Written by the research-strategy agent, after `REVIEW.md` in this folder. Not checked by
anyone else. These are proposals. Nothing here is a result, except the small numerical experiment in
Section 5, which is labeled.

**Labels.** [R] from the project record (file or FINDINGS item "F n" cited); [J] my judgment; [N] numerical,
computed here on the laptop; [H] hypothesis. Notation as in `REVIEW.md`: A, b, c = A1, C = diag(c); words in
A, C; E_k, F_k, d_k; J = integration from 0; R = CA - AC - A^2 (the stage form of the relation tJ - Jt = J^2).

**What I checked before proposing.** `realization/connections/NOTES.md` and `CONNECTIONS.md` already cover:
Butcher group and Hopf algebras, realization theory and Hankel ranks, tensor rank and border rank, the Jordan
plane, Nullstellensatz certificates (NulLA) and exceptional primes, quadrature, continuous methods, parallel
methods, RKN, IMEX, splitting, stochastic RK. I do not repeat those. A text search of the repository's `.md`
and `.tex` files (2026-12-11) found: homotopy continuation only as a search tool that was judged unsuitable
and never run (`analysis/OPTIMIZATION_LIBRARIES.md`) and once as a plan (`FUTURE_TASKS.md`); sums of squares
and Positivstellensatz only as one remark (`connections/NOTES.md` Section 3.3); "potential function" only as
one suggested lead (`realization/quadratic/LEADS.md`, item 8); no machine-learning or program-search method;
linear programming only in the nonnegative-method proofs (F 73).

**Literature.** I did not search the literature in this session (to keep the context below the limit set in
the task). External references below are given from memory and are marked so; they must be verified before
they are cited anywhere.

Ranking (my judgment): 1 and 2 first; 3 and 4 next; 5 has a first experiment done; 6 is cheap housekeeping.

| # | approach | attacks | first experiment | main risk |
|---|---|---|---|---|
| 1 | Certified numerics for the finite exclusion steps, with a modular degree count for completeness | order 14 with 24; orders 15, 16, 19 | redo a settled exclusion (order 16 with 30, kinds A and B) this way | multiple roots and roots at infinity |
| 2 | Machine search (tree search or program evolution) on the one-end game | the constant 0.667; S_lin at orders 14-20 | reproduce d_4, d_5, d_6 = 3, 5, 7, then k = 7..12 | special moves have measure zero |
| 3 | A hierarchy of relaxed games with inequalities found from data | the constant 0.236; "3.5 per order" | facets of invariant vectors for k <= 8 over a small field | relaxations may stop at the known bounds |
| 4 | Real-field certificates: sign variation and sums of squares | DIRK order 16 with 25 and 17 with 28; classical order 14 with 24 | defect supports and weight signs of the stored linear tableaux | theorems over the reals only |
| 5 | Effective order without the Jordan relation | lower bounds for S_eff | done here: the relation fails; Hankel ranks vary | Hankel ranks alone stay at or below p |
| 6 | Enumerate all construction recipes by integer programming | upper bounds at orders 17-32 | reproduce the known totals from the count programs | the counts are heuristic |

---

## 1. Certified numerics for the finite exclusion steps

**What it would attack.** The unfinished nonexistence proofs, above all order 14 with 24 stages for linear
problems. [R] Its open pieces on 2026-12-11 are: completeness of the degree-97 eliminant of branch 1 (known
modulo primes; an exact basis was reconstructed from 1200 primes, with coefficients of up to 5814 digits, and
its verification over Q crashed three times and then ran for more than 25 hours); A2 mixed and regular/regular
(orders of vanishing 240 and 833 at w = 0, 1 to be proved in characteristic 0); the seven B-B pairs (finite,
not excluded) (`realization/SUPERVISOR_STATE.md`; `one_more/order14_24_finish/NOTES.md`;
`cgpt/order14-24/README.md`).

**Idea.** All these pieces have the same form: a system with finitely many solutions, at each of which one
more polynomial must be nonzero. The project does this in exact arithmetic over Q, where the cost is set by
coefficient size. An alternative, valid in characteristic 0 because every solution over the algebraic closure
of Q is a complex solution:

1. compute all complex solutions numerically (homotopy continuation; monodromy from one known solution if the
   total degree is too large);
2. certify each as an isolated regular zero by interval arithmetic in complex balls (Krawczyk's test, which
   the project already uses for existence, F 93 and `REVIEW.md` T12), and certify that they are distinct;
3. prove that the list is complete by a degree bound: if the system is closed (projective, or saturated as in
   the "[C0-p]" argument of `one_more/order14_proof6/NOTES.md` Section 3), the number of solutions in
   characteristic 0, counted with multiplicity, is at most the degree D found by one Groebner basis modulo
   one prime [H: the precise statement needs the same care as that Section 3]. If D distinct certified
   solutions are found, the list is complete;
4. evaluate the extra polynomial at each certified ball and check that 0 is excluded.

One modular basis (cheap; the project has them) plus certified numerics would replace rational reconstruction
and verification of a basis over Q.

**Why it might work [J, medium confidence].** Interval certificates have not failed once in the project for
systems of up to 25 equations (T12), and the one nonexistence proof done with certified numerics on boxes
succeeded (F 73). The cost of numerical solving grows with the number of solutions (97 in branch 1), not with
the height of rational coefficients.

**First experiment.** A case whose answer is known exactly: the special ends of `one_more/order16_30b/NOTES.md`
(kinds A and B, excluded over Q with resultants), or the twelve cases of F 164. Solve, certify, count against
the modular degree, exclude. Then branch 1 of order 14 (`one_more/order14_24_branches/`): 97 solutions in 7
Galois orbits are expected [R], so the output can be compared orbit by orbit. Tools: HomotopyContinuation.jl
(arXiv:1711.10911, cited in `analysis/OPTIMIZATION_LIBRARIES.md`) has a certification routine [from memory:
Breiding, Rose and Timme, "Certifying zeros of polynomial systems using interval arithmetic"; and Hauenstein
and Sottile's alphaCertified]; the project's own ball-arithmetic certificates could be reused.

**Main risks.** (i) Multiple solutions: step 2 fails at a multiple zero, and the A2 pieces are exactly about
high multiplicity at w = 0 and w = 1, so this approach probably does not help A2 without a local change of
coordinates there. (ii) Solutions at infinity or positive-dimensional components break step 3. (iii) The
degree bound in step 3 must be proved for each system. (iv) The certified solve needs the system in square,
well-scaled form.

## 2. Machine search on the one-end game

**What it would attack.** The upper constant 0.667 and the true values of S_lin(p) at moderate orders.
[R] By the joining theorem (F 53) the least number of stages for linear problems at even order p is
determined, up to p/2, by N(k) = the least dim E_k of a system admissible at k, k near p/2, and a system is
exactly a sequence of moves: add a stage with node x, order H and a functional subject to two linear
conditions (`growth_measure/NOTES.md`, Section 1, Lemma A). The nonlinear upper bound has the same constant
(F 55), so the constant is a question about this game (`FUTURE_TASKS.md`, first High item).

**Evidence that the known constructions are not optimal [R].** A beam search with generic choices already
needs fewer stages than the pipeline for 7 <= k <= about 24 (19, 23, 28, 33, 42 against 20, 26, 31, 36, 47),
but more from k = 28 on, and it misses the known optimum at k = 4, 5, 6 by one stage because that optimum
needs a coordinated non-generic choice over three stages with a repeated node (`growth_measure/NOTES.md`,
Status items 1, 2).

**Idea.** Treat the game as a search problem for a learning or evolving searcher instead of a fixed
heuristic:
- Monte Carlo tree search over moves, with the exact row model (`growth_measure/rows.py`) as the environment
  and minus the number of stages as the reward; or
- evolution of short *policy programs* by a language model with an automatic evaluator [from memory:
  Romera-Paredes et al., "Mathematical discoveries from program search with large language models", Nature
  2024]. A policy program takes k and returns the move sequence, so a good one is a new construction for all
  k and can change the constant; a good move sequence for one k cannot.
The action set must contain the special moves: "choose the node as the root of the polynomial that makes a
given functional vanish" (the slack construction of `cgpt/lower-bound-slack-constructions.md`) and "repeat an
earlier node".

**First experiment.** Environment over a prime field with exact linear algebra (milliseconds per move at
k <= 12). Targets in order: (a) rediscover d_4, d_5, d_6 = 3, 5, 7 (known optimal [R]); (b) beat the beam at
k = 7..12 (19, 23, 28, 33, 37, 42 stages [R]); (c) a policy whose stage count fitted to a k^(3/2) has a
constant below the pipeline's. Any system found modulo a prime is then rebuilt over Q, as in F 53.

**Main risks.** Special moves form sets of measure zero, so the action set has to be designed, not sampled;
a searcher may only tune lower-order terms, as the beam did; results modulo a prime need lifting.
[J] Medium-low confidence of changing the constant, medium confidence of improving S_lin bounds at orders
14-24, which would also give designs for the constructions of `REVIEW.md` T7.

## 3. A hierarchy of relaxed games, with inequalities found from data

**What it would attack.** The lower constant 0.236 and the target "about 3.5 stages per order from a small
degree" (`FUTURE_TASKS.md`, High items).

**Background [R].** The present lower bounds are counts in an "event model" with hand-proved local lemmas
(F 51, 160, 161, 163, 173), and `growth14/NOTES.md` computes the gain of a hypothetical lemma before proving
it. Theorem 1 of `superlinear/PROOF.md` uses three consecutive degrees only; `quadratic/LEADS.md`, item 8,
suggests that a potential function over all cuts and degrees might give more.

**Idea.** Make the search for lemmas systematic. In the distinct-node game the state is the flag
(U_0, ..., U_k) of polynomial spaces, and a move replaces U_j by its intersection with a hyperplane containing
J U_(H-1) + (t - x) U_(H-1) (`growth_measure/NOTES.md`, Section 1). Choose a finite vector of integer
invariants of a state (dim U_j; dimensions of U_j intersected with tU_(j-1), with JU_(j-1), with their sum;
the same for neighboring cuts). A *relaxed game* keeps only these numbers and allows every transition that
satisfies a given list of linear inequalities. Its value is computable exactly by dynamic programming and is
a rigorous lower bound once the inequalities are proved. The inequalities are proposed from data: enumerate
or sample states and moves over a small field, compute the convex hull of the observed transition vectors,
and read off its facets as conjectures. This resembles the analysis of pebble games in complexity theory,
where a move at one level needs resources at the level below [J: an analogy, not a reduction].

**First experiment.** For k <= 8 over a field with 11 or 13 elements: sample states from `gen.py` beam runs
and from special constructions, record the invariants before and after each legal move, compute facets with
an LP or convex-hull code, solve the relaxed game, and compare its value with the proved bounds (d_k >= 0, 0,
1, 2, 3, 5, 7, 9, 11 for k = 0..8, `one_more/LEADS.md`). If the relaxed value is already above a proved
bound, the facets involved are the candidate lemmas.

**Main risks.** The chosen invariants may give nothing beyond growth by two per degree; sampled states miss
special ones, so facets can be false (each must be proved; the two-check rule applies); repeated nodes need
the row model, not the flag model. [J] Medium confidence of finding at least one new provable inequality;
low confidence that this alone closes the factor 2 sqrt 2.

## 4. Real-field certificates: sign variation and sums of squares

**What it would attack.** Cases where tableaux for linear problems exist with fewer stages than any known
method, so that the caterpillar conditions cannot give the bound: DIRK order 16 with 25 stages and order 17
with 28 (F 76, 157, 167), and possibly classical order 14 with 24 if a linear tableau turns up. All lower
bounds so far hold over every field of characteristic 0; a theorem over the reals is weaker but is what
"minimum over the reals" (F 70, 75) needs.

**Background [R].** Real arguments already appear: the order-13 proof ends with an integral of a square
(F 48); `one_more/LEADS.md` has a sign condition (at least k+1+r positive and r negative weights, r = rank of
F_k on the weighted stages), which gives the distance theorem for nonnegative methods (F 61).

**Idea A (sign variation) [H, short argument below, not checked].** Let x be a combination of elementary
weight vectors of trees with at most k+1 vertices whose exact polynomial is zero (a defect of degree k for
all trees). For classical order p and j + 2k + 1 <= p the conditions for the trees with root label c^j and two
such branches give sum_i b_i c_i^j x_i^2 = 0 for j = 0, ..., m, m = p - 1 - 2k. Group the stages by node:
w_nu = sum over stages with c_i = nu of b_i x_i^2. Then sum_nu w_nu nu^j = 0 for j <= m, so either all w_nu
vanish or the sequence w_nu, ordered by nu, has at least m + 1 sign changes, hence at least m + 2 nodes.
For low-degree defects m is large: such a defect must be carried by zero-weight stages (as in every minimal
method of F 67, 71, 74, 82), or by clusters whose weights cancel, or the weights alternate in sign many
times. Counting zero-weight stages, clusters and sign alternations against s is a new kind of count, and it
uses nonlinear trees.

**Idea B (sums of squares).** For the small real systems left after a reduction, infeasibility over the reals
can be certified by a Positivstellensatz identity found by semidefinite programming and rounded to rational
numbers [from memory: Lasserre 2001; Parrilo 2003]. This is the real analog of the exact linear-algebra
certificates of F 164, 166.

**First experiment.** On the stored linear tableaux `realization/dirk/order16/methods/` (25 stages) and
`dirk/order17_28/methods/` (28 stages): compute the defect spaces F_k, their supports, the zero-weight stages
and the signs of the weights by node. This shows which sign-variation inequality these families violate, and
whether the violation is forced by the dimensions that 25 or 28 stages impose (F 157).

**Main risks.** The result holds over the reals only; the structure may always allow zero-weight carriers;
semidefinite certificates in 10 to 20 variables at the needed degree may be too large.
[J] Medium-low confidence for a full proof at DIRK order 16; the first experiment is cheap.

## 5. Effective order: the count framework does not transfer directly (experiment done)

**What it would attack.** Lower bounds for the least number of stages S_eff(p) at effective order p, where
only S_eff(p) >= p is proved (F 171) and the methods found have 6, 8, 10, 12 stages at p = 6..9.

**Question.** Every lower bound in the project rests on the relation R = CA - AC - A^2 acting as zero in the
pairing: b u R v 1 = 0 when the word lengths fit the order. Does this survive for effective order? If it
did, the proofs would carry over.

**Experiment [N]** (`eff_order_probe.py` in this folder; mpmath, 60 digits; a few seconds per method). For
stored methods of `realization/effective_order/methods/` I computed (1) max |b u R v 1| by total word length
|u| + |v| + 2 <= p - 1, and (2) the rank of the Hankel matrix (b u v 1) over |u| <= j, |v| <= k, j + k = p - 1.
Control: the classical 13-stage method of order 9 `search/solutions/s13_p9_hpproj_khashin_j1.txt` gives
(1) zero to 1e-59 at all lengths and (2) ranks 2, 3, 4, 5 = min(j,k) + 1, as it must.

| method file (p = effective order, s stages) | first word length with b u R v 1 != 0 (size) | Hankel ranks for j = 1, 2, 3, (4) |
|---|---|---|
| `s6_p6_eff_p6test_1`, `..._8` (6, 6) | 3 (about 2e-2) | 2, 4 |
| `s6_p6_eff_p6test_5` (6, 6) | 2 (about 2e-2) | 3, 6 |
| `s7_p7_eff_cat_p7s7C_1`, `..._10`, `..._17` (linear problems; 7, 7) | 3 (6e-4 to 1.5e-2) | 2, 4, 7 |
| `s8_p7_eff_p7s8A_1`, `..._3` (7, 8) | 4 (about 1e-3, 2e-4) | 2, 4, 7 |
| `s9_p8_eff_cat_p8s9D_1`, `..._10` (linear; 8, 9) | 4 (about 6e-4, 3e-3) | 2, 4, 7 and 2, 4, 8 |
| `s10_p8_eff_d1_p8s10_ar21_1`, `s10_p8_eff_vp_p8s10F_28` (8, 10) | 5 (about 1e-3, 4e-4) | 2, 4, 6 |
| `s12_p9_eff_d1cat_p9s12r1_1` (linear; 9, 12) | 4 (about 7e-4) | 2, 4, 7, 12 |
| `s12_p9_eff_p9s12G_4` (9, 12) | 5 (about 6e-4) | 2, 4, 7, 6 |
| `s13_p9_eff_c3k3_p9s13_ar1_1` (9, 13) | 5 (about 5e-4) | 2, 4, 8, 6 |
| classical control (9, 13) | none up to length 8 (all below 1e-59) | 2, 3, 4, 5 |

At the lengths before the first failure the values are below 1e-58 in every case.

**What this shows [N, 15 methods, not checked by anyone else].**
- The relation b u R v 1 = 0 fails for every effective-order method tested, from word length 2, 3, 4 or 5 on
  (in these samples one length later for the methods found for all trees than for those found for linear
  problems only, at the same p). So the spaces F_k of the project's proofs are available only up to a small
  degree, and the lower-bound proofs do not carry over as they stand.
- The Hankel ranks are larger than in the classical case (4 instead of 3 at j = 2 in all methods but one, which has 6) and
  are not determined by (p, s): at p = 9 the block j = k = 4 has rank 12 at one method and 6 at two others.
  So the conjugating element is of different types at different methods.
- A bound from Hankel ranks must hold at every method, so it cannot exceed the smallest value seen: the
  largest Hankel rank of a single method is 4 at p = 6, 7 at p = 7, 6 at p = 8 and 7 at p = 9 for some stored
  method (rank 12 occurs at one (9, 12) method only). So, as in the classical case (`connections/NOTES.md`,
  Section 2.2), Hankel ranks alone will not give bounds above p; triangularity must be used.

**Proposed approach [H].** Replace "E_k modulo F_k is the polynomials of degree at most k" by "E_k modulo the
right kernel of the Hankel pairing has dimension r_(j,k)", where the rank profile r depends on the conjugating
element beta, and redo the pivot count of `writeup/proof/short_proofs.tex` with r in place of k + 1. Then
classify the possible rank profiles from the characters alone (no method needed): the conditions at order n
are linear in beta on trees of order n - 1 (`effective_order/NOTES.md`, Section 1), and for linear problems
there are 2^(n-3) conditions at order n [R, same file].

**Next experiment.** Compute beta^(-1) e beta on caterpillar words directly (`effective_order/effcheck.py`
has the product), and determine for p = 7, 8, 9 which Hankel rank profiles occur as beta varies: the generic
one and the smallest. Then test whether the profile with the smallest ranks is compatible with p stages.

**Main risk.** The minimum over beta is a minimum-rank problem and may be hard; the result may be S_eff(p) = p
for all p, in which case there is no lower bound to prove and the right goal is a construction.
The paper already requested in the record would help here: Butcher and Sanz-Serna, Appl. Numer. Math. 22
(1996), doi:10.1016/S0168-9274(96)00028-1 (`SUPERVISOR_STATE.md`).

## 6. Enumerate all construction recipes by integer programming

**What it would attack.** Upper bounds at orders 17 to 32, where each record of 2026-12-08/10 came from a
hand-made change of a recipe (which seed, which first part of dense order K, which word structure of the
second part, how many marks), usually saving one stage (F 90-170).

**Background [R].** The notes contain heuristic count programs and bounds: p = K + e + 3, e <= K + 1,
w <= (K+1)/2, totals X1(K) + K + R0(e) (`moderate/explicit32/NOTES.md`, Section 1;
`explicit5/count5.py`, `explicit8/count13.py`, `explicit14/count14.py`). They were run case by case.

**Idea.** Put all seeds stored in the project (orders 9 to 17), all first parts and all word structures in
one integer program or exhaustive enumeration, with the proved bounds as constraints and the heuristic
surplus as a filter, and list every recipe whose total is below the current record at each order, before any
equations are solved. Add the both-ends structure of F 142, 144 as a second family.

**First experiment.** Reproduce the current totals of the README table from the enumeration (a test of the
count), then list the recipes below them.

**Main risks.** The counts are heuristic [R: labeled [H] in those notes]; a positive surplus did not
guarantee a solvable system (`explicit11/NOTES.md`, Section 2: "The triple does not exist"). [J] Low cost,
modest expected gain (one or two stages at some orders); it does not address the main gap at orders 20-32.

---

## Approaches I considered and do not recommend [J]

- **More memory or more primes for Groebner bases on unreduced systems**: failed at every size tried
  (`REVIEW.md` T4).
- **Hankel-rank or tensor-rank bounds without triangularity**: they stop at p (`connections/`), and Section 5
  suggests the same for effective order.
- **A graphics processor for the searches**: already assessed as low priority in `FUTURE_TASKS.md` (10c), and
  least-squares search is no longer the bottleneck (`REVIEW.md` T1).

## Files

- `eff_order_probe.py`: the experiment of Section 5. Command, from the project root:
  `python3 realization/strategy_review/eff_order_probe.py <method file> <p> [<method file> <p> ...]`.
  Each run on the laptop took a few seconds and one process.
