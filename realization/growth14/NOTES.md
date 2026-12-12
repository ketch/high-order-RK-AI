# growth14: which missing lemma of growth13 pays most, and a test of the best candidate

Date: 2026-12-11. One AI agent, time limit about 60 minutes. Not peer reviewed, not formalized.

**Checked twice** (2026-12-11): `../checks/growth14_a/CHECK.md` (check A) and `../checks/growth14_b/CHECK.md` (check B). Both:
holds with corrections; no number of these notes changes. The corrections are applied below and marked [corrected, check A] or
[corrected, check B]. The main ones: the caution about H1 in Section 2 drew the wrong conclusion; the model of 3.1 is a relaxation
of a stronger model ("model+", 3.1), in which two of the three sharp examples of 3.2 are not killable.

**Current status (2026-12-12):** H1 is still open for kappa >= 2, and work on it is paused (FINDINGS 210). Later results:
Lemma M of `../h1/NOTES.md` (proved, checked twice) shows that the free-reuse kill paths discussed in Section 2 are not real
moves, and the reduction of H1 to Lemma I fails because Lemma I is false (FINDINGS 192); the weaker cap
x <= kappa(kappa + 1) is proved and raises the lower bounds at 37 orders from 46 on (`../h1_lemmaIprime/`, FINDINGS 205); Claim D [H]
implies H1 [P], and T1(3) in its local form is false (`../h1_next/`, `../h1_t1/`, FINDINGS 210).

Labels: [P] proved here (by hand); [Q] quoted from a checked file; [X] exact computation over the integers (in the checks also over Q and Q-bar); [M] computation modulo
primes; [H] hypothesis. [G10], [G11], [G13] = `../growth10/NOTES.md`, `../growth11/NOTES.md`, `../growth13/NOTES.md`;
[CK10] = `../checks/growth10/CHECK.md`; [S2] = `../superlinear/step_two/NOTES.md`.

**Summary.**
1. Gains of the candidate lemmas of [G13], Section 3, computed with `count13.make` and the stage-bound code of `bounds13.py` [X]
   (Section 1). A row bound for (2,4) gives **no** better stage bound at any order 18-100. The best gain per effort is a cap for
   states with b = 3 (kappa = 2) and no alpha and no beta later, the analog of [G10] Lemma 5 (Section 2).
2. Hypothesis H1 [H]: *if F_(k+2) is exhausted at s (no alpha, no beta after s), then x(s) <= 2 kappa(s).* For kappa = 1 this is
   [G10] Lemma 5. With H1 for kappa = 2, 3: N(4,2) = 31, N(3,3) = 24, N(3,2) = 18, N(2,4) = 16, so d_(k+2) >= d_k + 7 for k >= 32
   (now 37), and better stage bounds at 50 orders from 42 on (114 at order 42, 265 at 80, 357 at 100) [X, conditional on H1].
3. Evidence for H1 [M]: in the model of [G10] Lemma 5 (Section 3, valid for every b), over two families of spaces, the largest x that
   can be killed is 2, 4, 6 for b = 2, 3, 4, attained (so x <= 2 kappa would be sharp in this model). **H1 is not proved.**
   [corrected, check A] By family: b = 2, 3 and 4 come from the chain family only (b = 4 only with exactly three chains,
   k = 8..10); the second family (`closure3.py`) covers only b = 3, where the largest x killed is 3. For the two chain families
   of `closure2.py`, check A computed the closure exactly over Q-bar (the algebraic closure of Q) with all nodes: none of the
   4,141 spaces with x > 2 kappa is killed, and the sharp examples are killed over Q with rational nodes [X].
   [corrected, check B] Check B searched about 154,000 spaces in six families (about 39,600 with x > 2 kappa) and found no
   killable space with x > 2 kappa [M]. The model of 3.1 is a relaxation of a stronger model, "model+" (3.1). In model+ the
   examples k = 6 and k = 9 of 3.2 are not killable; sharpness there rests on k = 8 (b = 3, x = 4) and k = 12 (b = 4, x = 6)
   [M] (3.2).
4. What I proved [P] is only the reduction (Section 3): the model and its closure criterion hold for every b, W contains no monomial,
   and dim Lambda = dim G_c = b. The proof of H1 is the task for the next agent (Section 4).

## 0. Notation

As in [G10], Section 1 and [G13], Section 0. k fixed; alpha, beta, rho = stages of order exactly k, exactly k+1, >= k+2.
R_j(s), U_j(s), x = dim U_k(s), b = dim U_(k+1)(s) - x, kappa = b-1, X(s), J (integral from 0), t (multiplication by t), V_k as there.
"F_(k+2) exhausted at s": every pivot of F_(k+2) is <= s, i.e. no alpha and no beta after s.
N(g,h): the largest k allowed by the count of [G13] (`count13.py`) when d_(k+1)-d_k = g, d_(k+2)-d_(k+1) = h.
In `count13.make`, `caps={(kappa, True): c}` bounds by c the new stages still to come at a state with that kappa when no alpha and no
beta are left; `caps={(kappa, False): c}` the same when no alpha is left (beta may come); `rows={(a, b): c}` bounds the rows while X = 0
after a alpha and b beta.

## 1. Gains of the candidate lemmas [X]

`gains.py` (each candidate about 25 s): N(g,h) from `count13.make(ALL, rows=..., caps=...)` for g+h <= 12, combined with the old
tables exactly as in `bounds13.table`, then the stage bounds of `bounds13.py` (first minimization, orders 18-100, never below the
stored table). Control: with no new rule nothing changes (349 at order 100, as in `../growth13/logs/bounds13.log`).
Logs: `logs/gains1.log`, `logs/gains2.log`, `logs/gains3.log`, `logs/h1_bounds.log`.

| candidate (hypothetical rule) | N(2,4) | N(3,2) | N(3,3) | N(4,2) | orders improved | sum of gains | first | p = 100 |
|---|---|---|---|---|---|---|---|---|
| none (now) | 18 | 21 | 28 | 36 | 0 | 0 | | 349 |
| (a) rows(2,4) <= 15, 13 or 11 | 17, 15, 15 | 21 | 28 | 36 | **0** | 0 | | 349 |
| (b) rows(3,h) <= 9 (three alpha, X = 0, any h; also <= 7) | 18 | 21 | 27 | 36 | 35 | 122 | 64 | 353 |
| (c) cap (2, no beta later) <= 6 | 18 | 20 | 27 | 35 | 36 | 69 | 46 | 351 |
| (c) cap (2, no beta later) <= 5 | 17 | 19 | 26 | 34 | 44 | 142 | 44 | 353 |
| (c) cap (2, no beta later) <= 4 | 16 | 18 | 25 | 33 | 48 | 219 | 42 | 355 |
| (c) **H1: caps (2, no beta) <= 4 and (3, no beta) <= 6** (same with all kappa >= 2) | 16 | 18 | 24 | 31 | 50 | 300 | 42 | 357 |
| (c) cap (3, no beta later) <= 6 alone [corrected, check B: added row, from `../checks/growth14_b/logs/gains_own.log`, H1_k3only] | 18 | 21 | 27 | 34 | 34 | 69 | 64 | 351 |
| (c') cap (2, beta may come) <= 9 or 8 (analog of [G10] Lemma 4) | 13, 12 | 19 | 28 | 36 | 5 | 8 | 44 | 349 |
| (b) rows <= 9 and (c) cap <= 6 / <= 5 | 18 / 17 | 20 / 19 | 26 / 25 | 35 / 34 | 42 / 46 | 199 / 280 | 46 / 44 | 355 / 357 |

"cap (2, no beta later)" is the state kappa = 2 with no alpha and no beta later. In the count it is now effectively 7
(an exact block of 2 kappa + 1 = 5 new stages with X != 0, a down stage, then 2 by [G10] Lemma 5).

[corrected, check B] The value N(2,4) = 17 for rows(2,4) <= 15 in row (a) is in no log of `logs/` (only rows <= 13 and <= 11
were logged). It is correct: recomputed by check B with its own code (`../checks/growth14_b/logs/gains_own.log`, r24_15) and
by check A's rerun of `gains.py all` (`../checks/growth14_a/logs/gains_all.log`). Check B also found that the kappa = 3 cap
alone (the added row above) gives 34 orders and a total gain of 69, first at order 64; the kappa = 2 cap alone gives 48 and 219.

Conclusions:
- (a) only moves the degree from which (2,4) is excluded; it changes no stage bound up to order 100, and not the threshold 37 of
  d_(k+2) >= d_k + 7 (which comes from N(4,2) = 36).
- (c), the analog of [G10] Lemma 5 for kappa = 2, gives the most per unit of expected work: Lemma 5 has a one-paragraph proof,
  while (b) would need analogs of [G10] Lemma 6 and [G11] Lemmas 1-3. (c') (the analog of Lemma 4) gives almost nothing.
- With H1, the pairs with g+h <= 6 have N <= 31, so **d_(k+2) >= d_k + 7 would hold for k >= 32** (instead of 37), and the stage bounds
  of `logs/h1_bounds.log` would follow: 114, 119, 122, 126, 129, 133, 136 at orders 42-48; 180 at 60; 265 at 80; 357 at 100.

## 2. The candidate: H1

**H1 [H].** Let F_(k+2) be exhausted at s (2(k+1) <= p, minimal tableau). Then x(s) <= 2 kappa(s) = 2(b(s) - 1).

[corrected, check A] H1 is meant, and used in the count, at either end: for (A, C, eta) and for the transposed and reversed
form, as in [G10], Section 1 (the stage bounds combine both ends). The reduction of 3.1 applies at both ends for the same reason
as [G10] Lemma 5.

For b = 2 this is [G10] Lemma 5 [Q]. For the count, H1 is needed only for kappa = 2 and 3 (the gain with all kappa >= 2 is the same).
The weaker caps 6 and 5 for kappa = 2 would still give 69 and 142 (Section 1).

*Note added 2026-12-11.* In the one-end game relaxation with reusable nonzero nodes (`../relaxed_games/NOTES2.md`, B), x <= 2 kappa
fails for some states [M]: in states with (x, kappa) = (3, 1) and (4, 1), U_k can be killed by stages of order >= k+2 (k is the
level, as here; j in that note), by kill paths that reuse a node of an earlier stage (`../checks/relaxed_games_b/CHECK.md`, Section 4). With distinct unused nodes no such kill path was found.
[corrected, check A; corrected, check B] All these violations have kappa = 1 (b = 2), where H1 is [G10] Lemma 5, which is proved
and checked twice under the hypotheses of H1 (F_(k+2) exhausted, 2(k+1) <= p, minimal tableau). So these states cannot be killed
in a tableau. The violations show only that the free-reuse game lacks constraints that tableaux satisfy: (b) and (c) of 3.1, and
(check B, from its reading of the game's move rule) the requirement that U_(k+1) be killed (the f_i span W1*). The model of 3.1
already kills nothing with b = 2 and x > 2 (3.2 control; check A: none of 960 spaces with b = 2, x = 3..8, exact). The only
kappa = 2 kill in the game has x = 3 <= 4 (`../checks/relaxed_games_b/CHECK.md`, Section 4). So the game's failures say nothing
about H1 for kappa >= 2. (This replaces the sentence "Whether this affects H1 for tableaux is open", which was wrong.)

## 3. The model of [G10] Lemma 5 for any b, and computations

**3.1 Reduction [P]** (the derivation is that of [G10], proof of Lemma 5; I checked that it does not use b = 2).
Let F_(k+2) be exhausted at s, W = U_k(s), W1 = U_(k+1)(s), dim W = x, dim W1 = x+b. For u in W1 let y_u be its column (zero at the
stages <= s). For w in W: A y_w = y_(Jw), C y_w = y_(tw), and A^2 y_w - C A y_w + A C y_w = 0 (y_w is in F_(k+2)). Let f_i (i > s) be
the entry at stage i, a functional on W1, c_i the node, g_i = sum_(s<j<i) a_ij f_j. Row i of the three identities gives, for all w in W:

    (a) f_i((t - c_i)w) = 0,   (b) f_i(Jw) = g_i(w),   (c) g_i(Jw) + g_i(tw) = c_i g_i(w).

The f_i span W1* (a polynomial of W1 killed by all of them is in U_(k+1)(n) = 0, as 2(k+1) <= p). Nothing else is used.

[corrected, check B] *Model+.* (a)-(c) are not all the relations that hold. For u, v, z in W1 with Ju + tv = z, the column
A y_u + C y_v - y_z has polynomial 0, so it is in F_(k+2); it is zero at the stages <= s, hence 0 (all pivots of F_(k+2) are
<= s). Row i gives [P, check B]

    g_i(u) + c_i f_i(v) = f_i(z)   for all (u, v, z) in W1^3 with Ju + tv = z.

(a) is the case (0, w, tw), (b) the case (w, 0, Jw), and (c) follows from (Jw + tw, -Jw, 0) together with (b). "Model+" means
these relations with the spanning condition. So the model used below (only (a)-(c)) is a relaxation of model+, which is itself a
relaxation of the tableau. In model+, no W with W1 = V_(k+1) and k >= 2 can be killed [P, check B]; this excludes two of the
sharp examples of 3.2. A proof of H1 may use model+.
- *No monomial in W* ([G9] Lemma 1, as quoted in [G10] Lemma 5): for w = t^a, (b) and the column identity give C y' = (a+2) A y' for
  y' = y_(t^(a+1)); at its first nonzero entry the node is 0, but y' = C y_(t^a) is 0 at nodes 0. This uses no property of b.
- *Closure.* S_0 = 0, S_(r+1) = S_r + {f : (a), (b), (c) hold for some node c and some g in S_r}. By induction on i every f_i is in
  S_infinity (g_i is in the span of earlier f_j). So **if dim S_infinity < x + b, then W cannot be killed, and x(s) is not possible.**
- Lambda = {f in W1*: f(JW) = 0} has dimension b (J is injective). For every c, D_c = J + t - c is injective on polynomials
  (Jw + (t-c)w = 0 gives, after differentiation, (t-c)w' = -2w, which has no polynomial solution w != 0), so
  G_c = {g in W1*: g(D_c w) = 0 for w in W} has dimension b. Level 1 of the closure is the span [corrected, check A] of the union of
  Phi_c = {f in Lambda: f((t-c)w) = 0 on W}, and dim Phi_c = b - x + dim{w in W: ((t-c)w)' in W}.

**3.2 Computations [M].** `closure.py` computes S_infinity modulo a prime P, with all c in F_P as nodes. The spaces (W, W1) come from
chains of functionals E_n(xi) (n >= 0: n-fold integral, then value at xi; n = -i: i-th derivative at xi). E_n o J = E_(n+1) and
E_n o t = xi E_n - n E_(n+1) [P], so a chain of consecutive indices at level k, shortened by its last element at level k+1, is closed
under A and C, and each chain at a node xi != 0 adds 1 to b. W = the polynomials of V_k killed by the level-k rows, W1 = those of
V_(k+1) killed by the level-(k+1) rows (only spaces with Q_1(W) in W1 and without monomials are used).
- `closure.py 31 6 9` and `closure.py 41 5 9 2 3` (one or two chains at 3, 7 and coefficient rows), `closure2.py 37 6 9 2 2` (chains
  at 0, 3, 7, 11, indices -3..3), `closure2.py 37 8 10 4 3 3 2 4` (three chains, b up to 4): largest x that can be killed:
  **b = 2: 2 (control: [G10] Lemma 5 says <= 2, so the program can reach the bound); b = 3: 4; b = 4: 6.**
  Examples (killed modulo 43, 59, 101; `logs/sharp_examples.log`): b = 3, x = 4: k = 6, chains (3, 2, 0), (7, 2, 0); k = 8,
  chains (3, 2, 1), (7, 2, 1). b = 4, x = 6: k = 9, chains (3, 2, 0), (7, 2, 0), (11, 2, 0).
  [corrected, check A] b = 4 was tested only in `closure2.py 37 8 10 4 3 3 2 4` (exactly three chains, k = 8..10, |j0| <= 2,
  L <= 3, x >= 4). The final lines of `logs/closure_a.log` (P = 31) and `logs/closure2_b4.log` (P = 37) print "3: 5": that
  count comes from the single-prime artifacts below, not from real kills. The three examples are killed over Q with rational
  nodes [X] (k = 6 with nodes 0, 3, 7, 1, 2; k = 8; k = 9 with nodes 0, 3, 7, 11, 1, 2, 5;
  `../checks/growth14_a/logs/examples.log`).
  [corrected, check B] These kills are in the model of 3.1, a relaxation. In model+ (3.1), the examples k = 6 and k = 9 are
  **not** killable: they have W1 = Q_1(W) = V_(k+1), and their closure in model+ has dimension 1 [P, and check B's
  `myclosure.py`]. So they are killable only in the relaxation. The examples to cite as sharp are those that stay killable in
  model+ [M, check B]: **b = 3, x = 4: k = 8, chains (3, 2, 1), (7, 2, 1); b = 4, x = 6: k = 12, chains (3, 2, 1), (7, 2, 1),
  (11, 2, 1)** (mod 43, 59, 101). (The k = 12 example is stated in check B's text but is not in its logs; its logged b = 4
  model+ kill uses nodes 1, 2, 5: k = 12, chains (1, 2, 1), (2, 2, 1), (5, 2, 1), `../checks/growth14_b/logs/chain_plus.log`.
  When these corrections were applied, check B's `myclosure.py` was rerun on both cited examples: k = 8 (x = 4, b = 3) and
  k = 12 (x = 6, b = 4) are killed in the model of 3.1 and in model+ modulo 43, 59 and 101.)
  Reconciling the two checks: in the model of 3.1, x = 2 kappa is attained exactly over Q for b = 3 (k = 6 and k = 8) and
  b = 4 (k = 9) [X, check A]; in model+, it is attained for b = 3 (k = 8) and b = 4 (k = 12) [M, check B]. The k = 8 example
  is killed in both models (over Q in the model of 3.1). The two checks do not conflict: check A's exact runs are in the model
  of 3.1, and a kill there need not be a kill in model+.
  [corrected, check B] For tests, b should be dim Q_1(W) - x (a W1 larger than Q_1(W) adds only functionals with g = 0, so
  killability depends only on Q_1(W)). `closure.py` uses dim W1 - x with W1 cut out by the level-(k+1) rows, which can only be
  larger; for all examples in these notes the two agree.
- `closure3.py 43 47 6 9 3` (second family: a b = 2 space cut by one more functional, W1 = Q_1(W) completed inside Q_1(W0) to x+3;
  killed only if killed modulo both primes): largest x killed for b = 3 is 3. Weak: few of these spaces have a large closure.
- *Artifacts modulo single primes.* Three configurations are killed modulo some primes but not others: k = 8, (3,2,0),(7,2,1),
  x = 5 (killed mod 31 only, of 29-101); k = 10, (0,-1,1),(7,2,0),(11,2,2), x = 5 (mod 37 and 41 only, of 18 primes up to 113);
  k = 9, (7,0,0),(11,2,3), x = 4 (mod 37 and 101 only, of 19 primes). `nodes_used.py` shows that in each case the extra functionals
  appear for **every** node c (the first ones tried are 1, 2), so they come from an integer determinant divisible by those primes,
  not from algebraic nodes; over Q these spaces are not killed. All counts above that matter (x = 4 for b = 3, x = 6 for b = 4) were
  confirmed modulo 43, 59 and 101.
  [corrected, check A] The inference from "every node" shows a bad reduction modulo those primes, but does not by itself exclude
  algebraic nodes. The statement "over Q these spaces are not killed" is true and is now [X]: check A computed the closures
  exactly over Q-bar with all nodes (`../checks/growth14_a/exact_closure.py`, `logs/examples.log` there): 5, 5 and 4, against
  x + b = 8, 8 and 7. (Over Q with nodes 0, 3, 7, 1, 2, 5, -1, 4 the first configuration has closure 5; modulo 31 with the same
  nodes it has closure 8.) Check B reproduced the three artifacts over the 21 primes 29-113.
- *Structure of the closure in the extremal examples* (`nodes_used.py`): level 1 = Lambda (dim b, nodes 0 and the kappa chain nodes),
  level 2 = kappa more (one at each chain node xi, a "psi" as in [G10] Lemma 5), level 3 = kappa more, available at **every** node c;
  nothing after that. Total b + 2 kappa = x + b, so x = 2 kappa.
  [corrected, check B] Level 3 is reached at every node c **except 0 and the chain nodes** (for example, modulo 43 the k = 6
  example gets it at 40 of the 43 nodes; 0, 3 and 7 give nothing new in that round). [corrected, check A] This structure is
  confirmed exactly over Q-bar [X].

Limits: the two families are narrow (spaces cut out by chains of iterated integrals and derivatives); spaces of other kinds may allow a
larger x in the model. A configuration that needs algebraic nodes of high degree could be missed by tests over F_P. The model is a
relaxation of the tableau (only (a)-(c) are used), so a bound proved in the model holds for tableaux; a large x in the model would not
contradict H1 for tableaux.
[corrected, check A] For the two chain families of `closure2.py` the "no kill with x > 2 kappa" part of the evidence is now exact
[X] (check A, `exact_family.py`: 2,820 and 1,321 spaces with x > 2 kappa, none killed over Q-bar with all nodes), so for these two
families the limit about algebraic nodes no longer applies. Not rerun exactly: `closure3.py` and the coefficient-row family of
`closure.py`.
[corrected, check B] Wider families: check B (`../checks/growth14_b/search.py`, `chain_plus.py`) tested about 154,000 spaces
(about 39,600 with x > 2 kappa) in six families: chains as here, pairs of functionals, mixed tops of the type of the rows (4.3) of
[G10], sparse and random combinations, and chain spaces cut by random functionals. None with x > 2 kappa is killable in the model
of 3.1 (hence none in model+) [M]. The kills at x = 2 kappa are all of one type (every chain at a nonzero node starts at E_2). Model+
(3.1) is a tighter relaxation of the tableau than the model of 3.1.

## 4. For the next agent

1. **Prove H1 for kappa = 2** (x <= 4; even x <= 5 or 6 gives 142 or 69, Section 1). The computations suggest a proof in the model of
   3.1 alone: show dim S_infinity <= b + 2 kappa = 3b - 2. The pattern: S_1 is in Lambda (dim b); the new part of S_2 maps by
   f -> f o J injectively into r(S_1) (r = restriction to W); the third level needs some g in S_2 with g o (J + t - c) = 0 for all c in a
   family, which forces r(S_2) in r(Lambda) + ...; there is no fourth level. In [G10] Lemma 5 (b = 2) the same is done with
   L = <f_0, f_X, psi>, using [G10] Lemmas 1-2 (Sigma(W) has at most two nodes, elements of different Phi_c are independent on W);
   their analogs for b = 3 are the main work. Test each step with `closure.py` (the closure can be stopped after each round, see
   `nodes_used.py`).
   [corrected, check B] A proof may use model+ (3.1), which has more relations. In model+ the extremal examples are k = 8 (b = 3)
   and k = 12 (b = 4) of 3.2; the k = 6 and k = 9 examples are not killable there. Check B's `myclosure.py` computes the closure
   in both models.
2. Widen the tests: spaces W with dim Q_1(W) = x+3 of other kinds (e.g. the rows (4.3) of [G10], or a backward search from the last
   space as in `../growth10/tail2.cpp`), and three chains with larger k for b = 4.
   [corrected, check B] Partly done by check B (3.2, Limits): six wider families, including the (4.3) type, and three chains up
   to k = 12; no kill with x > 2 kappa [M]. A backward search was not tried.
3. If H1 is proved for kappa = 2, 3, add `caps={(2, True): 4, (3, True): 6}` to `count13.make` and rerun `bounds13.py`; the expected
   result is `logs/h1_bounds.log`.
4. (a) is not worth doing for the stage bounds; (b) gives 122 alone but 280 together with a cap of 5 (Section 1).

## 5. Programs (laptop, one thread)

    python3 -B gains.py NAME ...                 (25 s per candidate)   logs/gains1.log, gains2.log, gains3.log, h1_bounds.log
    python3 -B closure.py P k0 k1 [xmin jmax]    (< 5 min)              logs/closure_a.log (P = 31), closure_b.log (37), closure_c41.log
    python3 -B closure2.py P k0 k1 xmin nchmax [nchmin JR LR]           logs/closure2_a.log, closure2_b4.log
    python3 -B closure3.py P1 P2 k0 k1 xmin                             logs/closure3.log
    python3 -B nodes_used.py P k "[(xi, j0, L), ...]"                   the nodes that enlarge the closure, by round

[corrected, check A] Missing commands and legends:
- `logs/closure_b.log` (P = 37): the command was not recorded. The log covers k = 8..12, one or two chains at 3 and 7 with
  j0 = 0..4, and printed spaces with x >= 4; it ends with "largest killable x by b: {3: 4}". Each line of the `closure*.log`
  files gives k, the chains (xi, j0, L), the number r of coefficient rows (closure.py only), x, b, the closure dimension, and
  KILLABLE when the closure dimension is x + b.
- `logs/sharp_examples.log`: the command was not recorded. Each line is a prime P followed by a list of tuples
  (k, x, b, closure dimension); a configuration is killed when the closure dimension is x + b. The five tuples are, in order:
  the k = 6 example (3,2,0), (7,2,0); the k = 8 example (3,2,1), (7,2,1); a k = 9 configuration with x = 4, b = 3 that is killed
  modulo 101 only (consistent with the artifact k = 9, (7,0,0), (11,2,3) of 3.2, which has these x and b; not a sharp example);
  a b = 2 control at k = 6 with x = 2 (configuration not recorded); the k = 9 example (3,2,0), (7,2,0), (11,2,0). The
  identification of the third and fourth tuples was added when the corrections were applied, from x and b only.
