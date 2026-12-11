# Check A of `realization/growth14/NOTES.md`

Date: 2026-12-11. Independent checker A (one AI agent). Not peer reviewed. I did not edit the checked files.

Notation as in NOTES.md: x = dim U_k(s), b = dim U_(k+1)(s) - x, kappa = b - 1; "killed" in the model of NOTES 3.1 means that
the closure S_infinity is all of W1* (then a kill sequence can be built level by level, so this is "killable in the model").
Q-bar = algebraic closure of Q.

## Verdict

**Holds with corrections.**
- Section 3.1 (the reduction to the closure model for every b) [P]: correct line by line.
- Section 1 (gains) [X]: all 20 lines of `logs/gains1-3.log` reproduced character for character, and the H1 list of
  `logs/h1_bounds.log` reproduced exactly with the second (exact backward) minimization of `bounds13.py`.
- Section 2: the conditional bounds follow from H1 as stated (the `caps` option of `count13.make` encodes exactly H1 for
  kappa = 2, 3 at the states where F_(k+2) is exhausted).
- Section 3.2 [M]: confirmed, and strengthened by an independent program that computes the closure over Q-bar with **all**
  nodes. For the two chain families of 3.2 no space with x > 2 kappa is killed (exact). The sharp examples are killed over Q
  with rational nodes. The three "artifacts modulo single primes" are not killed for any node.
- H1 itself remains unproved, as NOTES.md says. The corrections below concern how the evidence and the caution about the
  relaxed game are stated, not a result.

## Corrections

1. **The relaxed-game caution in Section 2 ("Note added 2026-12-11") draws the wrong conclusion.** The states named there,
   (x, kappa) = (3, 1) and (4, 1), have b = 2. For b = 2 H1 is [G10] Lemma 5, which is checked twice. So these states
   cannot occur for tableaux, and the sentence "Whether this affects H1 for tableaux is open" is wrong for them. They are
   also excluded in the model of 3.1: the proof of Lemma 5 uses only (a)-(c), Lemma 1 and "no monomial in W", and the exact
   runs below kill no space with b = 2 and x >= 3 (960 spaces, x = 3..8). In the relaxed game, every H1 failure found has
   kappa = 1 (`../relaxed_games_b/CHECK.md`, Section 4: the only kappa = 2 kill there has x = 3 <= 4). So those failures
   show only that the game lacks the column identities (b) and (c) of 3.1. They give no evidence for or against H1 when
   kappa >= 2.
   Suggested wording: "These states have kappa = 1, where H1 is [G10] Lemma 5; so they do not occur for tableaux, and the
   game, which lacks (b) and (c) of 3.1, is too weak to decide H1. For kappa >= 2 the game gives no information."
   The same correction applies to the caution in `FUTURE_TASKS.md` (the H1 item).
2. **The artifacts paragraph of 3.2 asserts more than it showed.** "Over Q these spaces are not killed" was inferred from
   the fact that the extra functionals modulo 31, 37, 41 and 101 appear at every node. That inference shows that the
   extra functionals come from a bad reduction modulo those primes; it does not exclude algebraic nodes. The statement is
   true. I verified it exactly over Q-bar with all nodes (`exact_closure.py`, `logs/examples.log`). The closures are
   5, 5 and 4, against x + b = 8, 8 and 7. Over Q with the nodes 0, 3, 7, 1, 2, 5, -1, 4, the configuration k = 8,
   (3,2,0), (7,2,1) has closure 5. Modulo 31 with the same nodes (as residues) it is killed (closure 8): a bad reduction.
   The label can become [X].
3. **Summary item 3 and Section 3.2: say which family supports which b.** "Over two families of spaces, the largest x that
   can be killed is 2, 4, 6 for b = 2, 3, 4" needs to be split by family. b = 4 was tested in one family only (exactly
   three chains, k = 8..10, |j0| <= 2, L <= 3, x >= 4). The second family (`closure3.py`) covers only b = 3, and there the
   largest x killed is 3. The final lines of `logs/closure_a.log` and `logs/closure2_b4.log` print "3: 5" because they
   count the artifacts of correction 2; the text should say so where it cites them.
   With the exact runs below, the "upper" part of the evidence is [X] for these two chain families: it no longer has the
   limit "nodes algebraic of high degree could be missed", but only for these families.
4. **Sharpness is exact.** "x <= 2 kappa would be sharp in this model" holds over Q with rational nodes [X]:
   - k = 6, chains (3,2,0), (7,2,0): b = 3, x = 4, killed with nodes 0, 3, 7, 1, 2;
   - k = 8, chains (3,2,1), (7,2,1): b = 3, x = 4, killed;
   - k = 9, chains (3,2,0), (7,2,0), (11,2,0): b = 4, x = 6, killed with nodes 0, 3, 7, 11, 1, 2, 5.

   The structure stated in 3.2 is also exact: level 1 has dimension b, at 0 and the chain nodes; level 2 adds kappa, one at
   each chain node; level 3 adds kappa at generic nodes; nothing comes after that.
5. **Minor points.**
   - (a) `logs/sharp_examples.log` has no command in Section 5, and its columns are not explained (they are k, x, b and the
     closure dimension). The command for `logs/closure_b.log` (P = 37) is not given either.
   - (b) 3.1: "Level 1 of the closure is the union of Phi_c" should read "the span of the union".
   - (c) H1 is used in the count at both ends (the stage bounds combine both ends). The statement should say "at either end
     (for (A, C, eta) and for the transposed and reversed form, as in [G10], Section 1)". The reduction of 3.1 applies at
     both ends for the same reason as [G10] Lemma 5.

## What I checked and how

### Section 3.1 [P], line by line

- *Columns.* Exhaustion of F_(k+2) at s means that a nonzero vector of F_(k+2) is nonzero at some stage <= s (pivots =
  last nonzero entries). F_(k+1) is contained in F_(k+2), so the column y_u of u in W1 is unique. A y_w and C y_w vanish
  at stages <= s (A is strictly lower triangular, C is diagonal) and have polynomials Jw and tw in W1, so they are
  y_(Jw) and y_(tw). (A^2 - CA + AC) y_w has polynomial J^2 w - tJw + Jtw = 0 (tJ - Jt = J^2). It is in F_(k+2) and
  vanishes at stages <= s, so it is 0.
- *Rows.* Row i of the three identities: (A y_w)_i = sum_(s<j<i) a_ij f_j(w) = g_i(w) = f_i(Jw), which is (b);
  c_i f_i(w) = f_i(tw), which is (a); g_i(Jw) - c_i g_i(w) + g_i(tw) = 0, which is (c). These need only W in W1 and
  Q_1(W) in W1.
- *Spanning.* If u in W1 is killed by every f_i, then y_u = 0, so u is in U_(k+1)(n) = 0 (2(k+1) <= p). Correct.
- *No monomial.* With y = y_(t^a) and y' = C y = (a+1) A y, the identity gives C y' = (a+2) A y'. At the first nonzero
  entry i of y', (A y')_i = 0, so c_i = 0. Then y'_i = c_i y_i = 0, a contradiction. b is not used.
- *Closure.* Each S_(r+1) is a span, and by induction f_i is in S_infinity, since g_i is in the span of the earlier f_j and
  satisfies (c) with c_i. If dim S_infinity < x + b, W cannot be killed. Conversely, if the closure is full, a kill
  sequence can be built level by level, so "killed" is the same as "killable in the model".
- *Dimensions.* dim Lambda = (x + b) - dim JW = b. D_c w = 0 gives, after differentiation, (t - c) w' = -2w. Comparing
  leading coefficients gives n = -2, so w = 0. Hence dim G_c = b.
  dim Phi_c = (x + b) - dim(JW + (t-c)W) = b - x + dim(JW ∩ (t-c)W), and
  dim(JW ∩ (t-c)W) = dim{w in W : ((t-c)w)' in W}, because (t-c)w vanishes at 0. Correct.
- *3.2 identities.* E_n o J = E_(n+1) and E_n o t = xi E_n - n E_(n+1) hold for n >= 0 (from J^n t = t J^n - n J^(n+1), by
  induction) and for n < 0 (Leibniz rule). So the chain spaces satisfy Q_1(W) in W1.
- *A reformulation used by my program [P].* For g in S and node c, an f with (a) and (b) exists iff g vanishes on
  K_c = {w in W : Jw in (t-c)W}, and f is then unique modulo Phi_c. So the new functionals at c are Phi_c + {f_g : g in S,
  g in G_c, g = 0 on K_c}.

### Section 1 gains and Section 2 [X] (workstation, one core each)

- `gains.py all`, rerun unchanged: the 20 lines of `gains1.log`, `gains2.log` and `gains3.log` are reproduced
  character for character (`logs/gains_all.log`). The rerun also has 14 candidates that are not in the original logs.
- `chk_gains.py` (own driver around `count13.make` and `bounds13.bound`) runs both minimizations of `bounds13.py`, `fwd`
  and `bwd`, for base, H1_k23, H1_all and cap2T_4. They agree at every order 18-100 (`gains.py` uses only `fwd`).
  - H1_k23 gives N(2,2), N(2,3), N(2,4), N(3,2), N(3,3), N(4,2) = 8, 12, 16, 18, 24, 31, and max N over g + h <= 6 is 31.
    So d_(k+2) >= d_k + 7 for k >= 32 follows.
  - Base: max N over g + h <= 6 is 36, the threshold 37.
- `chk_h1list.py`: the list of the 50 improved orders under H1 with `bwd` is identical to line 2 of `logs/h1_bounds.log`
  (`diff`). It also shows that a cap of 7 at kappa = 2 with no beta later changes no N (g + h <= 12), while a cap of 6
  changes N(3,2), N(4,2) and others. This confirms "in the count it is now effectively 7" (block of 5 with X != 0, a down
  stage, then 2 by Lemma 5).
- *H1 is encoded faithfully.* `caps[(kappa, True)]` caps the remaining new stages, which equal x(s), at every state with
  no alpha and no beta still to come. By the rule `last` this is exactly "F_(k+2) exhausted at s". The cap applies for
  X = 0 and X != 0, as H1 does.
- The worst sequences with H1 end with "B+ [<=4*]" at kappa = 2 (`logs/chk_gains.log`). I recounted (3,2) by hand:
  14 new stages, then 4 = 2 kappa, 18 in all.

### Section 3.2 [M], with independent programs

- `myclosure.py`: own implementation from the NOTES text, using the reformulation above (fields GF(P) or Q). On 88 random
  chain configurations modulo 23 it gives the same closure dimension as `closure.py` (`cmp_small.py`,
  `logs/examples.log`).
- `exact_closure.py`: the closure over Q-bar with all nodes. At each round, M(c) = M0 + c M1 is the system in (f, g).
  - New functionals at c exist iff rank [M(c); Pi] > rank M(c), where Pi is f modulo S.
  - Generic nodes: the span of the f-parts at n1 + 1 random rational c.
  - Special nodes: they are roots of gcd(det(U1 M V1), det(U2 M V2)) for random integer U, V. By Cauchy-Binet these
    determinants lie in the ideal of the maximal minors, so the root set is a superset of the special nodes.
  - Each irreducible factor is handled exactly in Q[c]/(q). The Q-span of the conjugates of f is the span of its
    power-basis coefficient vectors.
  - The only probabilistic steps are the generic rank and the generic span (random rational points).
- `exact_family.py`: every configuration with x > 2 kappa in the families of `closure2.py 37 6 9 2 2` (k = 6..9, one or
  two chains at 0, 3, 7, 11, j0 = -3..3, L = 0..5) and `closure2.py 37 8 10 4 3 3 2 4` (three chains, b up to 4):
  - first family: 2,820 spaces (b = 2: x = 3..8; b = 3: x = 5..7), none killed;
  - second family: 1,321 spaces (b = 3: x = 5..7; b = 4: x = 7), none killed.

  Exact over Q-bar, all nodes (`logs/exfam_c2.log`, `logs/exfam_b4.log`; 42 and 38 minutes).
- Not rerun exactly: the second family of NOTES (`closure3.py`) and the coefficient-row family of `closure.py`.

### Limits of the evidence (agreeing with NOTES, made precise)

The model of 3.1 is a relaxation, so a bound proved in it holds for tableaux. The evidence for H1 is that no space with
x > 2 kappa is killed in the model, over two narrow chain families (now exact for those families) and one family modulo
two primes. This is not a proof, and other kinds of spaces W may behave differently. The relaxed game of `../../relaxed_games/`
is a weaker relaxation than this model (correction 1).

## Files (this folder)

    myclosure.py        own closure (GF(P) or Q), reformulated system; modes "one" and "fam"
    exact_closure.py    closure over Q-bar with all nodes
    exact_family.py     exact closure over a chain family (configurations with x > 2 kappa, or all)
    cmp_small.py        myclosure.py against growth14/closure.py modulo a prime
    chk_gains.py        gains with both minimizations; worst sequences       logs/chk_gains.log
    chk_h1list.py       H1 list with bwd; cap 7 / cap 6 controls             logs/chk_h1list.log
    logs/gains_all.log  rerun of growth14/gains.py all
    logs/examples.log   exact runs of the sharp examples and the artifacts; comparison with closure.py
    logs/exfam_c2.log, logs/exfam_b4.log   exact family runs

Laptop: the examples and comparisons (each under one minute). Workstation: the gains and the exact family runs, one
single-threaded process per core, 8 GB cap.
