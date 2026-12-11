# Check A of `realization/h1/NOTES.md`

Date: 2026-12-11. Independent checker A (one AI agent). Not peer reviewed. I did not edit the checked files.

Notation as in the NOTES: W = U_k(s), W1 = U_(k+1)(s), x = dim W, b = dim W1 - x, kappa = b - 1, R, S, T, K, Lambda,
E_c, G_c, L_c, N_c as in NOTES Section 4; b' = dim Q_1(W) - x (Step 0). Q-bar = algebraic closure of Q.
"Killed" means, as in the NOTES, that the closure S_infinity is all of W1*.

## Verdict

**Holds with corrections.** The proofs labeled [P] are correct line by line: the column facts (i)-(iv) of Section 0,
Lemma M, Step 0, Step 1 (levels 1 and 2), Theorem R and Lemma P. The [M] evidence was reproduced, partly with my own
programs, and the five single-prime exceptions to Lemma I are artifacts: over Q-bar Lemma I holds for all five, and none
of them is killed [X]. The setting is exactly the one where `count13.py` applies `caps={(kappa, True): c}`.

The main correction (1) is a gap in the Corollary of Section 4: the case b' = 2 (W1 larger than Q_1(W)) is not covered by
[G10] Lemma 5, which is a statement about tableau states with b = 2. So "H1 for kappa = 2, 3 follows from Lemma I for
b = 3, 4" needs one more hypothesis (Lemma I for b = 2, or a proof of Lemma 5 in the closure model). The second
substantive correction (5): H_J is false in general for x >= 2b - 1 (counterexamples over Q and in play states), so the
suggested route "prove H_J, then S_2 cap K = 0" cannot work as stated; Lemma P remains correct as a conditional statement,
and Theorem R does not use H_J. The other corrections concern statements of the evidence: one false count (2) and some
unsupported or misattributed sentences (3, 4, 6, 7). None changes the conclusion that H1 is open. Lemma I itself held in
every space I tested, exactly over Q in the two chain families (9,533 spaces, b = 2, 3, 4).

## Corrections

1. **Corollary (Section 4), case b' = 2: the citation of [G10] Lemma 5 does not cover it.** After Step 0 one must show
   that the closure on Q_1(W) is not full for every b' <= b. For b' = 2 < b (real b = 3 or 4, W1 larger than Q_1(W)),
   [G10] Lemma 5 does not apply. Its hypothesis is b(s) = 2 for the tableau state. Its proof also uses that b = 2 for the
   real W1: no down stage can come before W is killed, so every stage cuts W, and the span S of the earlier functionals
   is injective on W. That injectivity drives the case analysis "ga != 0 gives c_i = X". With real b = 3, one down stage
   can come, and in the closure model nothing gives injectivity at all.
   What is needed, in the closure model on Q_1(W) with b' = 2: write Lambda = <f_0, f_X> ([G10] Lemma 1, which is pure
   linear algebra and holds here) and let psi be the level-2 functional at X. I checked that N_0 = L_0 = <f_0> (the
   argument "g = al f_0" of the proof of Lemma 5 is valid in the model) and that N_c = 0 for c != 0, X. So Lemma I for
   b = 2 is equivalent to **(B2): psi|_W is not in the span of f_0|_W and f_X|_W.** If (B2) fails, then
   (S + T - cR) g = 0 has solutions with a psi-component for generic c, and level 3 is not controlled. Neither [G10] nor the
   NOTES prove (B2). (Check A of growth14, correction 1, says in one sentence that Lemma 5's proof works in the model. It
   does not give an argument, and the step above does not transfer.)
   The case occurs among real states. In random distinct-node plays at k = 8, q = 31 (5,316 states,
   `logs/bprime_k8_q31.log`), W1 is larger than Q_1(W) in 626 states, among them (x, b, b') = (5, 3, 2) once and
   (4, 3, 2) 3 times.
   *Correction:* add to the Corollary the hypothesis "Lemma I for b = 2 with x >= 5" (or (B2) for x >= 5), or prove (B2).
   Status item 3 and the sentence "Hence H1 for kappa = 2 and 3 follows from Lemma I for b = 3 and b = 4" change in the
   same way. The evidence for b = 2 is good. The NOTES test 5,732 spaces with b = 2 [M]. My exact run over Q (below)
   finds Lemma I for b = 2 in all 885 + 834 chain spaces with x >= 3 of the two chain families [X]. And check A of growth14 found no killed space with
   b = 2, x >= 3 among 960 (exact).

2. **Section 2, last bullet, and Status item 1: "All 112 relaxed kills of U_j with (x, kappa) = (2, 1) have a closure
   smaller than x + b" is false.** In the replay logs `h1/logs/b_k*.log`, 7 of the 112 have a full closure (4/4):
   k = 6, q = 13: plays 61, 109, 165, 244, 296 (s 7, j 4); k = 8, q = 31: plays 52 (s 10) and 72 (s 7), j = 4. The other
   105 have closure 2/4. So "these H1'' violations are not real either [M]" holds for 105 of them. For the 7, the closure
   test does not exclude them. Lemma M excludes only the paths found (each uses one node three times with b = 2, e.g.
   7, 7, 7, 1), not every continuation. These states have x = 2 = 2 kappa, so they say nothing against H1. The (3, 2)
   relaxed kill (k = 8, play 11, s 15) does have closure < x + b (3/6), as stated.

3. **Status item 1 attributes the paths to the wrong test.** "Each of them uses one node 4 or 5 times after s" describes
   the paths found by the NOTES' own test killAB (U_j and U_(j+1) killed in the free-reuse relaxation), not the kill paths
   of [CKB] Section 4. Those kill U_j alone, in x moves; [CKB] does not log their nodes for these five states, and says of
   its other reuse paths that they reuse a node two or three times. Also, one of the five states (k = 7, play 70) has
   no killAB path at all. Section 2 states this correctly (table, column "path found"). Suggested wording for item 1:
   "For four of the five states, the free-reuse relaxation also kills U_(j+1), and each path found uses one node 4 or 5
   times with b(s) = 2, which Lemma M forbids; the fifth cannot kill U_(j+1) even in the relaxation. Independently, the
   closure test rejects all five."

4. **Lemma M, hypothesis.** The proof uses (i)-(iii), which need F_(k+1) exhausted at s. "No alpha after s" implies this
   only because, in a minimal tableau, no pivot of F_k comes after the last alpha ([CK11] = `../checks/growth11a/CHECK.md`,
   2.2: the last pivot of F_j comes before the last pivot of F_(j+1)). Cite this, or state Lemma M with "F_(k+1)
   exhausted at s". In the application to the game states of Section 2 there is no issue: there every later stage has
   order >= j+2, so F_(j+2) is exhausted directly ([GM] Lemma A(i)). The same remark applies to the first sentence of
   Section 0 ("F_(k+2) exhausted at s: ... no alpha and no beta after s").

5. **H_J is false in general for x >= 2b - 1, so "H_J itself needs a proof" (Section 4) and the first suggestion of
   Section 6 ("It splits into H_J and S_2 cap K = 0") point at a false statement.** Counterexamples over Q [X]
   (`hj_example.py`, `hj_example2.py`, `logs/hj_example*.log`): W = <p, Jp, ..., J^(x-1) p> with
   - p = t + t^2, x = 5: b = 2, dim(W + JW) = 6 < 7;
   - p = t - 2t^2 - 2t^3, x = 5, 6, 7, 8: b = 3, dim(W + JW) = x + 2 < x + 3;
   - p = t - 2t^2 - 2t^3 + t^4, x = 7, 8: b = 4.
   None of these W contains a monomial. In all of them Lemma I holds, trivially: only the node 0 has L_c != 0, and
   sum dim N_c = 1. Real play states also violate H_J. In the plays k = 9, q = 37 of `run3.sh` (same generator and seed),
   7 states with b = 2 and one with (x, b) = (5, 3) (play 285, s 20, j 7) have W + JW smaller than Q_1(W). I confirmed
   them with checker B's engine (`hj_check.py`, `logs/hj_check_k9_q37.log`). In the plays k = 10, q = 41 of `run3.sh`,
   12 states with b = 2 and one with (x, b) = (5, 3) violate H_J; the latter (play 18, s 14, j 7) has two special nodes
   (0 and 16), so H_J can fail with more than one node carrying L_c. Lemma I holds in all these states
   (`logs/own_play_k*.log`). In the chain families H_J does hold (all 9,533 spaces with x >= 2b - 1, mod 31 and mod 37;
   also over Q in all of them).
   So a proof of Lemma I along Lemma P must treat the case Lambda cap K != 0 separately. Lemma P itself is correct (it
   assumes H_J), and Theorem R does not use H_J.
   (The supervisor told me after I found this that the research agent of `../../h1b/NOTES.md`, Section 1, unchecked,
   reports the same conclusion with a different family: W cut out by Laplace functionals, exact over Q at k = 7, 8, 9.
   I did not check that note; my counterexamples above are independent of it: J-chains over Q and play states.)
   In addition, the sentence "H_J held in every tested space with x >= 2b - 1: random plays at k = 8, q = 31 (250
   spaces), and chain families k = 6..9, mod 31 (2,904 spaces) [M]" is not supported by any file in `h1/` (no script
   tests H_J, no log reports it). My run at k = 8, q = 31 (60 plays, seed 5) also found no failure, so the sample of
   the NOTES may well have none; but the general statement is false.

6. **Small inaccuracies.**
   - (a) Section 3: "(4,2) is never killable (about 160 states)". The logs `b_k*.log` and `r_k*.log` together contain
     249 states with (x, kappa) = (4, 2); about 160 (161) is the count in the `r_k*` logs alone. None is killable in
     either count.
   - (b) Status item 4: "it holds in all 14,427 spaces tested with x >= 2b - 1 ... The 5 exceptions" should read "in
     14,427 of the 14,432 spaces tested" (the table of Section 5 counts the failures in: 3,828 = 3,824 + 4 and
     3,666 = 3,665 + 1).
   - (c) Status item 1 and Section 0: the closure test is "valid for any nodes", but the [M] runs use only the nodes
     of F_q. A continuation over an extension of F_q is not tested. This is the usual limit of [M], but the sentence
     "no real continuation of these prefixes kills U_j" should say "with nodes in F_q".
   - (d) Corollary, b' = 1: "the argument uses only (i)-(iv)". It also uses that g_i is a combination of earlier f_j (in
     the model, that the history lies in the previous level): the first f with f(t^(a+1)) != 0 has history vanishing at
     t^(a+1). The conclusion (no monomial in W, hence b' != 1) is correct, and for tableaux it is [G14] 3.1.

7. **Status item 4 can be strengthened (now [X]).** "The other four were checked only modulo the other three primes" is
   superseded: all five exceptions satisfy Lemma I over Q-bar, and none is killed over Q-bar (details below).

## What I checked and how

### Proofs [P], line by line

- *Section 0, (i)-(iv).* Uniqueness of y_u: two columns with polynomial u differ by an element of F_(k+1) that vanishes
  on the stages <= s; a nonzero element of F_(k+1) is nonzero at its last pivot, which is <= s. Existence for u in W1 is
  the definition of U_(k+1)(s). A y_w, C y_w vanish on the stages <= s (A strictly lower triangular, C diagonal) and have
  polynomials Jw, tw in Q_1(W), which is in W1. (ii): U_(k+1)(i) = W1 cap ker f_(s+1) cap ... cap ker f_i follows from
  uniqueness. A stage cuts iff f_i is not in the span of the earlier f_j. The f_i of cutting stages are independent, and
  they span W1* because U_(k+1)(n) = 0 (2(k+1) <= p, [S2]). (iii) is row i of C y_w = y_(tw). (iv): row i of A y_w gives
  f_i(Jw) = g_i(w), since (y_w)_j = 0 for j <= s; row i of A^2 y_w - C A y_w + A C y_w = 0 (F_(k+2) exhausted, [G14] 3.1)
  gives g_i(Jw) - c_i g_i(w) + g_i(tw) = 0. The closure contains every f_i, by induction on i. Correct.
- *Lemma M.* (t - c)W is in W1 and has dimension x, so dim E_c = b. The cutting f_i at node c are independent elements of
  E_c. For U_k: the kernel of R on E_c is (W + (t-c)W)^perp = (W + tW)^perp, so dim R(E_c) = dim(W + tW) - x <= b, and the
  restrictions of the f_i of stages that cut U_k are independent. Correct (hypothesis: correction 4).
- *Step 0.* The conditions see f only on (t-c)W and JW, and g only on W, JW, tW. Q_1(W)^perp lies in S_1 (g = 0 works for
  every c), and the span of res^(-1)(X_c) over c is res^(-1)(span of the X_c) because res is onto. Induction gives
  S_r(W1) = res^(-1)(S_r(Q_1(W))) for r >= 1, so S_infinity(W1) = W1* iff S_infinity(Q_1(W)) = Q_1(W)*. b' <= b. Correct.
- *Step 1 (levels 1 and 2).* Level 1 (g = 0): f in Lambda cap E_c, so S_1 = sum of the L_c, and S_1 is in Lambda. For g in
  S_1, Sg = 0, so (S + T - cR)g = (T - cR)g, and S_1 cap G_c = S_1 cap E_c = L_c (since S_1 is in Lambda and L_c is in
  S_1). Level 2 at c is therefore {f in E_c: Sf in R(L_c)} = N_c, which contains L_c; so S_2 = sum of the N_c. If L_c = 0,
  then N_c = Lambda cap E_c = 0, so level 2 lives at the nodes of level 1. Correct.
- *Theorem R.* (1) Lemma I with one term: R is injective on N_c, so Theta is well defined and linear, and Theta(L_c) = 0.
  (2) For g in S_2 cap G_c, written as the sum of h_(c') in N_(c'): T h = c' R h and S h = R Theta(h) give
  0 = R(sum of [Theta(h_(c')) + (c' - c) h_(c')]), each bracket in N_(c'), so each bracket is 0. For c' != c this puts
  h_(c') in L_(c'), so Theta(h_(c')) = 0 and h_(c') = 0. For c' = c, Theta(h_c) = 0 gives S h_c = 0 and h_c in L_c.
  (If c carries no N_c, g = 0.) (3) Level 3 at c has history in S_2 cap G_c = L_c (L_c is in G_c since S l = 0 and
  T l = c R l), so it lies in N_c. Hence S_3 = S_2 and, by induction, S_infinity = S_2. (4) R is injective on S_2, so
  S_2 cap K = 0, while K != 0 (b >= 1). Correct. The two statements quoted in the task ("the closure's levels 1 and 2 are
  as stated", "Lemma I implies that the closure stops at level 2 and W cannot be killed") are correct.
- *Corollary.* b' = 1: dim Q_1(W) = x + 1 gives W = t^d P_m by [G10] (Q4), which contains a monomial; tableau states with
  F_(k+2) exhausted contain none ([G14] 3.1, checked twice). Correct. b' = 2: gap, correction 1. b' = 3 (from b = 3 or
  b = 4) and b' = 4 (from b = 4): covered by Lemma I for b = 3, x >= 5 and b = 4, x >= 7. "Lemma I needs
  sum dim N_c <= x" (R injective on the direct sum) and the sharp examples (sum dim N_c = 2b - 1 > x = 2b - 2): correct,
  and confirmed below.
- *Lemma P.* dim Q = 2x - b (kernel of (z, u, v) -> z + Ju + tv from W^3 onto Q_1(W)). The description of W1* by triples
  (rho, sigma, tau) and of N_c by pairs (rho, lambda) = (Rh, Sh) with lambda o P_c = 0, rho o P_c = lambda o pi_1 on Q:
  correct (P_c(Q) lies in W). Under H_J, K cap Lambda = (W + JW)^perp = 0, and pi_2(Q) = W (tv is in W + JW). The relation
  y o calA = c y o calB holds for each pair, y -> y o calB is injective, and the induction on the number of nodes is
  correct. A functional on W + JW = W1 is determined by (Rf, Sf). So the sum of the N_c is direct. Correct. As the NOTES
  say, it does not give S_2 cap K = 0.

### The setting and `count13.py`

`count13.make`: `best(s)` is the largest number of new stages after state s, i.e. x(s) (2k <= p). The cap
`caps[(s.kap, s.bl == 0)]` is applied when `not s.free` (no alpha still to come) and `s.bl == 0` (no beta still to come),
with s.kap = b(s) - 1 for the real W1 = U_(k+1)(s). With the flag `last` (in `ALL`), the last beta comes after the last
alpha. With [CK11] 2.2 (the last pivot of F_k comes before the last alpha), "no alpha and no beta later" is exactly
"F_(k+2) exhausted at s". The count is for minimal tableaux with 2(k+1) <= p, at both ends. The cap does not depend on X,
nor does H1. So the setting of the NOTES (one end of a minimal tableau, 2(k+1) <= p, F_(k+2) exhausted) is exactly where
the caps are applied. This agrees with check A of growth14 ("H1 is encoded faithfully").

### Evidence [M], rerun

All files are in this folder; laptop runs took under a minute each; workstation runs on two cores, one single-threaded
process each, 8 GB cap.

- *Replays of checker B's runs.* `h1_relax.py` rerun with the parameters of `run2.sh` for k = 7 and k = 8 (q = 31):
  identical to `h1/logs/b_k7_q31.log`, `b_k8_q31.log` except the timing line (`logs/rerun_b_k*.log`). These reproduce
  checker B's counts (k = 8: (2,1) 31 of 135, (3,1) 1 of 119, (3,2) 1 of 139, (4,1) 1 of 112; k = 7: (2,1) 55 of 245,
  (3,1) 3 of 215).
- *Closure column, own program.* `closure_own.py` (own closure from the definition, linear algebra of
  `../growth14_a/myclosure.py`, states regenerated with checker B's generator and the same seeds) agrees with the
  closure dimension and its rank on U_j in every state of `b_k7_q31.log` (1,189), `b_k8_q31.log` (1,029) and
  `r_k8_q41.log` (1,034): 3,252 states, no difference (`logs/closure_own_*.log`).
- *Totals.* From the eight logs: 6,946 states with x >= 2, b >= 2; 2,223 with x > 2 kappa, of types (3,1), (4,1), (5,1),
  (6,1), (5,2); none with a full closure. Killable states with kappa = 2 have x <= 3 (319 of 820 with (3,2)); (4,2): 0 of
  249 (correction 6a). The five H1-relevant states of the replay and their killAB paths are as in the table of Section 2.
- *Positive control.* `logs/control_k7_q31.log` (in h1) as stated: 58 kills, (1,1) 55 and (1,2) 3, all with full closure.
  I agree that it is weak (x = 1 only).
- *Sharp examples.* `h1_primes.py` modulo 43 gives closures 7, 7, 10 with rounds [3, 5, 7], [3, 5, 7], [4, 7, 10] and
  sum dim N_c = 5, 5, 7 > x = 4, 4, 6 (`logs/sharp_examples_h1code.log`), as stated.
- *Lemma I, own program.* `lemI_own.py` (written from the NOTES; spaces built by the independent code of
  `../growth14_a/myclosure.py`; Lemma I as "sum dim N_c = rank of the restrictions to W"; also reports directness and
  H_J):
  - mod 31, chain family k = 6..10, up to 3 chains (`logs/own_31_k6_10_n3.log`): b = 2: 885, b = 3: 3,828, b = 4: 320
    spaces with x >= 2b - 1, exactly the counts of the NOTES; Lemma I fails in exactly the same 4 spaces (b = 3, x = 5);
    the sum of the N_c is direct and H_J holds in all 5,033.
  - mod 37, k = 8..11, up to 2 chains (`logs/own_37_k8_11_n2.log`): 834 and 3,666, the same single failure
    (k = 10, (7,2,2), (11,2,1)); direct and H_J in all 4,500.
  - plays k = 9, q = 37 and k = 10, q = 41 (same generator and seeds as `run3.sh`; my program skips W containing a
    monomial, the NOTES' program does not, hence fewer spaces): 2,140 and 1,413 with b = 2, 415 and 467 with b = 3 and
    x >= 2b - 1; Lemma I holds in all; H_J fails in 8 and 13 of them (correction 5).
  - rerun of `h1_lemI.py chains 37 8 11 2` on the workstation: identical to `h1/logs/lemI_chains_37_k8_11_n2.log`.
  - **exact over Q** (special nodes from the gcd of the minors; every gcd split into linear factors, so all nodes of
    Q-bar are covered), both chain families (`logs/own_Q_k6_10_n3.log`, `logs/own_Q_k8_11_n2.log`; the two families
    overlap for k = 8..10): Lemma I holds in all 5,033 and all 4,500 spaces with x >= 2b - 1 (b = 2, 3, 4), including the
    five single-prime exceptions; the sum of the N_c is direct and H_J holds in all. For these families Lemma I (and so,
    by Theorem R, "not killed") is exact [X]; this agrees with check A of growth14 (`exact_family.py`).

### The five single-prime exceptions [X]

`lemI_own.py one` over Q and modulo 31, 37, 43, 59 (`logs/exceptions_own.log`). Over Q the special nodes (L_c != 0) are
the roots of the gcd of the b x b minors of [lambda_l((t - c) w_i)]; for all five this gcd factors into linear factors
(nodes 0 and the two chain nodes), so all special nodes over Q-bar are found, and N_c = 0 at every other node. Result:

| k | chains | x, b | over Q: sum dim N_c, rank on W | Lemma I fails modulo |
|---|---|---|---|---|
| 8 | (3,2,0), (7,2,1) | 5, 3 | 5, 5 | 31 |
| 9 | (0,-1,0), (7,2,1), (11,2,0) | 5, 3 | 5, 5 | 31 |
| 10 | (3,2,3), (11,2,0) | 5, 3 | 5, 5 | 31 |
| 10 | (0,-1,0), (3,2,0), (11,2,2) | 5, 3 | 5, 5 | 31 |
| 10 | (7,2,2), (11,2,1) | 5, 3 | 5, 5 | 37 |

So Lemma I holds over Q-bar for all five, and the failures are bad reductions modulo one prime. My program reproduces
the failure pattern of `h1/logs/primes.log` exactly (rank on W 4 instead of 5 at that prime, 5 at the other three).
Independently, `../growth14_a/exact_closure.py` (closure over Q-bar with all nodes) gives "not killed" for the four not
run before (`logs/exceptions_exact_closure.log`): closures 5, 5 (W1 = Q_1(W), b = 3) and 6, 6 for the two configurations
with the chain (0,-1,0). For those two, W1 cut out by the level-(k+1) rows is larger than Q_1(W) (b = 4); the extra
dimension is the free functional of Step 0, and 6 < 9. The fifth (k = 8) was done by check A of growth14 (closure 5).

## Files (this folder)

    CHECK.md
    lemI_own.py                  own Lemma I / H_J test (modes one, fam, play; fields Q and GF(P))
    closure_own.py               own closure on states of random plays, compared with the h1 logs
    bprime.py                    how often U_(j+1) is larger than Q_1(U_j) in play states
    hj_example.py, hj_example2.py   H_J counterexamples over Q (J-chains), with exact Lemma I test
    hj_check.py                  H_J recomputed with checker B's engine for given play states
    logs/exceptions_own.log      the five exceptions over Q and modulo 31, 37, 43, 59
    logs/exceptions_exact_closure.log   exact_closure.py on four exceptions
    logs/sharp_examples_h1code.log      h1_primes.py on the sharp examples, mod 43
    logs/rerun_b_k7_q31.log, logs/rerun_b_k8_q31.log   reruns of h1_relax.py
    logs/closure_own_*.log       own closure vs h1 logs
    logs/bprime_k8_q31.log       b vs b'
    logs/hj_example.log, logs/hj_example2.log, logs/hj_check_k9_q37.log   H_J counterexamples
    logs/own_*.log, logs/rerun_lemI_chains_37_k8_11_n2.log   workstation runs (Lemma I, H_J); the exact runs over Q
                                 took about 18 and 12 minutes, the others a few minutes each; resident memory under 100 MB
