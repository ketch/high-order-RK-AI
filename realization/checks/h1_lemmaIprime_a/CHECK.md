# Check A of `realization/h1_lemmaIprime/NOTES.md`

Date: 2026-12-11. Independent checker A (one AI agent). Not peer reviewed, not formalized. I did not coordinate with
checker B. I did not import the author's code or earlier checkers' code; all programs here are my own (`core.py` and the
others below). The only shared code is `../../growth14/gains.py` (and through it the checked count of `../../growth13/`),
which the task asked me to use for the stage-bound table.

Labels: [P] proved by hand (here: re-derived line by line); [X] exact over Q; [M] modulo a prime (all nodes of F_p);
[Q] quoted. NOTES = `../../h1_lemmaIprime/NOTES.md`; [H1N] = `../../h1/NOTES.md`; [G10], [G14] = `../../growth10/NOTES.md`,
`../../growth14/NOTES.md`.

## Verdict: holds with corrections

**Theorem 11 [P] is correct**: in the closure model a killable W (W1 = Q_1(W), gap b >= 2) has x <= b(b - 1). I re-derived
Lemmas 3, 4, 5, 9 and Theorem 10, the induction in Theorem 11, Lemma 7, Proposition 1 and Corollary 12 line by line and found
no gap. Every step is linear algebra on (W, W1, J, t) that holds for every space, not only for the known examples; the one
place where polynomials enter (Lemma 9, through the coefficient functionals e and f_0, and o + 1 != 0) holds for every W != 0
in characteristic 0. Corollary 12(a) follows from [G14] 3.1 and [H1N] Step 0 [Q], so **x(s) <= 6 for kappa = 2 and
x(s) <= 12 for kappa = 3 under the hypotheses of H1**. The conditional stage-bound table of NOTES Section 5 is reproduced
exactly [X]. The corrections are minor (wording and one unnecessary hypothesis); no number or statement of NOTES changes.

Numerical tests of my own (Section 3) found no violation of any lemma, in 14,262 spaces of five families of my own
modulo 41 and 53, in thousands of random kill sequences, and in 100 exact kill sequences over Q. The negative controls
fail as they should.

**Corrections and remarks**

1. **"H1m(b) implies H1 for kappa = b - 1" (NOTES Section 1, last paragraph) needs H1m(b') for all 2 <= b' <= b**, because
   passing from W1 to Q_1(W) (Step 0) can lower the gap. With Theorem 6, H1 for kappa = 2 follows from H1m(3), and H1 for
   kappa = 3 from H1m(3) and H1m(4). Corollary 12(b) and Section 6 already use it this way; only the sentence in Section 1
   is too short.
2. **The hypothesis "no monomial" is not needed in Theorem 11 (and so not in Corollary 12(a))** [P]. A space W != 0 with
   gap 1 is never killable in the model: its first stage functional lies in some L_c, on which R is injective (F0), so the
   first block has n >= 1, while Theorem 10 (stated for b >= 1, no condition on monomials) gives n <= 2b - 2 = 0. So in the
   induction b'' >= 2 holds for every killable W(n) != 0, without (Q4). (The theorem stays as stated; this only removes a
   hypothesis.) Tests [M]: no t^d P_m (d <= 3, m <= 3) and none of the 112 monomial spans t^e, e in {1..7}, x >= 2 is killable
   (`logs/misc_checks.log`); none of the 5,264 survey spaces that contain a monomial is killable
   (so the tests cannot show whether the remark matters in practice).
3. **Corollary 12(c), wording.** "Four new stages, a down stage, one new stage" lists the new stages and the first down
   stage only. A kill has x new and b down stages; the other b - 1 = 2 down stages come later, interleaved with the last
   new stages. The content (n = 4 or 3 for x = 5, n = 4 for x = 6, by Theorems 6, 10 and the proof of Theorem 11) is correct.
4. **Remark on the gap between Theorem 11 and H1.** Theorem 10 gives H1 at once for every kill sequence without a down
   stage before W is killed (n = x <= 2b - 2). The loss in Theorem 11 comes only from kills where a down stage comes first.
   Such kills exist [X, M]: e.g. W = {w in V_4 : w(1) = 0, (J^2 w)(1) = 0} (x = 2, b = 3) has exact kills over Q with
   n = 1, then a down stage, then a gap-2 state of dimension 1 (`ex/gap_1_k4.txt`, `logs/exact_kill.log`); in the surveys
   such kills occur in all four families that have kills (Section 3; 350 of the tested sequences). So a proof of H1 cannot show "no down stage before W is killed"; it has
   to bound x - n after the down stage better than the induction does.

## 1. The proofs, re-derived [P]

Setting and notation as in NOTES Section 1 (I re-derived them from [H1N] Section 4). Throughout, W1 = Q_1(W), m = x + b.

- **(F0), (F1).** L_c kills W, JW and (t - c)W, which span W + JW + tW = W1 (tW is in W + (t - c)W), so L_c cap K = 0.
  E_c cap K = (W + (t - c)W)^perp = (W + tW)^perp = H. Correct.
- **Lemma 2.** (i): dim L_c = b iff JW = (t - c)W (both have dimension x); then W is invariant under w -> ((t - c)w)', which
  is diagonalizable with eigenvectors (t - c)^j and distinct eigenvalues j + 1, so W is spanned by some (t - c)^j: impossible
  for c != 0 (W vanishes at 0) and for c = 0 (no monomial). (ii): dim(JW cap tW) = x - 1 gives dim G = x - 1, G is in
  ker f_0 on W, so G = {w of order > o}; G is invariant under w -> Jw/t, which has the eigenvectors t^j with eigenvalues
  1/(j + 1); so G (nonzero since x >= 2) is spanned by monomials. Both parts use "no monomial" (the section's convention).
  Correct. (Lemma 2 is used only in Theorem 6, which Theorem 10 supersedes.)
- **Lemma 3.** S_(r+1) is spanned by S_r and stage functionals with history in S_r (for fixed c these form a subspace),
  so a basis can be built level by level from stage functionals, with g_i in M_(i-1). (K1): f_i in E_(c_i). (K2): S f_i =
  R g_i. (K3): R Z f_i = S g_i + T g_i - c_i R g_i = 0 since g_i is in G_(c_i) (R a = S and R gamma = T applied to g_i).
  Correct. All later arguments use only (K1)-(K3), gamma diagonal and a strictly triangular in the basis f_i, so they hold
  for **every** kill sequence (not only the level-by-level one); my tests use random kill sequences for this reason.
- **Lemma 4.** gamma preserves every P cap M_i, so P has a gamma-eigenbasis adapted to the flag, and a is strictly
  triangular on it. Z p_j = 0 gives (d_j - d_l) al_(jl) = sum_(l<i<j) al_(ji) al_(il); induction on j - l gives al_(jl) = 0
  unless d_j = d_l and the sum always 0, i.e. a^2 = 0 and a gamma = gamma a on P. For f in P_c: Tf = cRf, a f in P_c,
  S(af) = R a^2 f = 0, so af in L_c and f in N_c. Correct.
- **Lemma 5.** Z(M_i) is in M_i (a M_i in M_(i-1), gamma M_i in M_i) and in K, hence 0. ker(a on M_i) = M_i cap Lambda (both
  directions use R injective on M_i), im a in ker a, and R injective on M_i cap Lambda gives
  lam <= dim R(Lambda) = dim(W + JW) - x. Correct.
- **Lemma 9.** e = (o + 1) x (coefficient of t^(o+1)) has Se = R f_0 and Te = (o + 1) R f_0; chi = f - e is in Lambda with
  T chi = -(o + 1) R f_0; R injective on Lambda turns T chi = sum c R chi_c into sum c chi_c + (o + 1) f_0 = 0; the sum of the
  L_c is direct (Vandermonde, using R injective on Lambda); f_0 is in L_0; the L_0-component gives (o + 1) f_0 = 0. Correct
  (char 0 is used once, o + 1 != 0).
- **Theorem 10.** If R is injective on M_n and n >= 2b - 1: lam = b and r >= b - 1, so Lambda is in M_n, R is injective on
  Lambda, Lambda = ker(a on M_n) is gamma-invariant and spanned by eigenvectors, which lie in the L_c; Lemma 9 applies.
  f_0 has gamma f_0 = 0 (T f_0 = 0 and injectivity). f_0 in a(M_n) would give u_0 in (M_n)_0, inside E_0, with
  S u_0 = R f_0: excluded; so r = b - 1, n = 2b - 1, and a(M_n) is a hyperplane of Lambda without f_0. Stage n + 1 exists
  (n <= x < m). Its history g lies in M_n, and Z f_(n+1) = (a + gamma - c) g is in M_n cap K = 0; on the eigenspace xi this is
  (a + xi - c) g_xi = 0, and a + (xi - c) is invertible for xi != c (a nilpotent); so g is in L_c. g in a(M_n) would put
  f_(n+1) in M_n. So Lambda = a(M_n) + <g>, f_0 = a u + al g with al != 0; c != 0 gives f_0 = a u_0 (excluded), c = 0 gives
  f' = al f_(n+1) + u_0 in E_0 with S f' = R f_0 (excluded). Correct, for every b >= 1.
- **Theorem 11.** Let n be the largest index with R injective on M_n; n <= 2b - 2. If n < x, stage n + 1 does not cut W, so
  W(n + 1) = W(n) has dimension x - n and dim W1(n + 1) - dim W(n + 1) = b - 1. Restriction (checked below) shows that
  (W(n + 1), W1(n + 1)) is killed, hence, by [H1N] Step 0 [Q], (W(n), Q_1(W(n))) is killable, with gap
  2 <= b'' <= b - 1 (b'' >= 2: (Q4) and no monomial, or Remark 2). Induction: x - n <= b''(b'' - 1) <= (b - 1)(b - 2), and
  x <= 2b - 2 + (b - 1)(b - 2) = b(b - 1). Base b = 2: b'' <= 1 is impossible, so n = x <= 2. Correct.
- **Restriction step (used in Theorem 6, Lemma 7, Theorem 11).** For w in W(i) and l <= i: f_l(w) = 0, f_l(tw) = c_l f_l(w)
  = 0, f_l(Jw) = g_l(w) = 0 (g_l is a combination of f_1, ..., f_(l-1)); so Q_1(W(i)) is in W1(i). For j > i, f_j restricted
  to W1(i) is a stage functional for (W(i), W1(i)) whose history is the restriction of g_j (the terms with l <= i vanish on
  W1(i)); the restrictions span W1(i)*. So (W(i), W1(i)) is killed, and by Step 0 so is (W(i), Q_1(W(i))), with gap
  b_i <= dim W1(i) - dim W(i). Correct.
- **Lemma 7.** Before the first down stage dim W1(i) - dim W(i) = b; a down stage at a state with dim W(i) >= 2b - 1 would
  leave gap b_i <= b - 1 with dim W(i) >= 2b - 1 > 2 b_i - 2, against H1m(b_i). So the first x - (2b - 1) stages are new;
  at i = x - (2b - 1), b_i < b is excluded the same way, so b_i = b and W(i) is the required W_0. Correct.
- **Proposition 1.** (i) "=>": S_2 = sum N_xi, and by (H) each summand of an element of S_2 cap K lies in E_xi cap K = H.
  "<=": with kappa_j = sum xi^j beta_xi in S_2, R kappa_(j+1) = T kappa_j; S_2 cap K in H gives T kappa_j = 0 inductively, so
  all R kappa_j = 0 and Vandermonde gives R beta_xi = 0. (ii) With beta_xi = l_xi + (xi - c) h_xi in N_xi,
  0 = (S + T - cR) g = R sum beta_xi; (H) and (F0) give l_c = 0 and h_c in L_c, and R h_xi = -R l_xi/(xi - c) for xi != c; I
  recomputed S phi = R h_c and (T - cR) phi = 0 for phi = f + sum_(xi != c) [h_xi/(xi - c) + l_xi/(xi - c)^2], so f is in
  S_2. S_2 = W1* would force K = H, tW in W, impossible. Correct.
- **Corollary 12.** (a) follows from [G14] 3.1 (the f_i satisfy (a)-(c) and span W1*, so S_infinity = W1* by induction on
  i) and [H1N] Step 0 [Q], with x <= b'(b' - 1) <= b(s)(b(s) - 1). (b) Theorem 6 and Lemma 7. (c) Proposition 1 (a killable
  W violates (H)), Theorem 10 (n <= 4) and Theorem 6 applied to the gap-2 state (x - n <= 2). Correct; see Corrections 1, 3.
- **Section 6, the statement marked [P, not used]** (a relation sum rho_xi = 0 over n nodes forces each rho_xi to vanish on
  {w : w, tw, ..., t^(n-1) w in W} and its multiples t^j w, j < n): beta_xi(t^j w) = xi^j beta_xi(w) for such w, so
  sum_xi xi^j beta_xi(w) = 0 for j < n, and Vandermonde. Correct. The identities T e_j = R e_(j-1), S e_j = R e_(j-1)/j and
  (gamma - j a) e_j in K in a kill are correct.

## 2. Stage bounds [X, conditional only on Theorem 11 being accepted]

`gains_check.py` (my driver; it calls `table` and `bounds` of `../../growth14/gains.py`, i.e. the checked count
`count13.make` of growth13 with `caps={(kappa, no beta later): c}` and the stage bounds of `bounds13.py`, never below
`figures/lower_bounds.txt`). I checked in `count13.py` that the cap is applied at every state with no alpha and no beta still
to come and with kappa = b - 1, as the number of new stages still to come, which is x(s); this is exactly what Corollary
12(a) bounds, at every such state (X = 0 or not).

| caps | N(3,2) | N(3,3) | N(4,2) | orders improved | sum of gains | 46 | 47 | 48 | 80 | 100 |
|---|---|---|---|---|---|---|---|---|---|---|
| none (now) | 21 | 28 | 36 | | | 127 | 131 | 135 | 258 | 349 |
| (2, no beta later) <= 6 | 20 | 27 | 35 | 36 | 69 | 128 | 133 | 136 | 259 | 351 |
| (2) <= 6 and (3, no beta later) <= 12 | **20** | **27** | **34** | 37 | 73 | **128** | **133** | **136** | **259** | **351** |

All values agree with NOTES Section 5, including the full list of 37 changed orders (`logs/gains_cap23.log`,
`logs/gains_cap2.log`). Controls: caps 4 and 6 (H1) reproduce `../../growth14/logs/h1_bounds.log` (50 orders, 114 at 42,
265 at 80, 357 at 100; `logs/gains_h1.log`); adding the kappa = 1 cap 2 changes nothing (it is already in the count,
`logs/gains_cap23_k1.log`). I did not re-derive the count of growth13 itself [Q, checked twice there].

## 3. Tests [M, X]

### 3.1 Code (all my own)

- `core.py`: W from coefficient rows; W1 = Q_1(W) in reduced echelon form over Q, so a functional on W1 is its vector of
  values on that basis and R, S, T are the matrices CW, CJ, CT of coordinates of w, Jw, tw. Closure model modulo p with all
  nodes of F_p (also a variant without condition (c), for a negative control) and N_c, L_c, E_c, K, H.
  A prime is used only if x, b, rank(CW; CJ; CT) = m, dim(W + JW) and dim(W + tW) are the same as over Q.
- `kills.py`: random kill sequences modulo p in three modes: a random useful node at each step ("rand"), prefer functionals
  that cut W ("cut"), prefer functionals that do not cut W ("nocut", to provoke early down stages); then a, gamma and the
  checks: (K1)-(K3); on the first block Z = 0, a^2 = 0, a gamma = gamma a, f_i in N_(c_i) and a f_i in L_(c_i) (Lemma 4),
  n = lam + r, r <= lam <= dim(W + JW) - x (Lemma 5), n <= 2b - 2 (Theorem 10); the history of stage n + 1 lies in L_c; and the
  restriction test: for every i with W(i) != 0, Q_1(W(i)) is in W1(i), 1 <= b_i <= dim W1(i) - dim W(i), and
  (W(i), Q_1(W(i))) is killable (its closure computed directly); at i = n + 1 also 2 <= b'' <= b - 1 and x - n <= b''(b'' - 1).
- `exact_kill.py`: the same over Q (Fractions), nodes from {0, 1, 2, 3, 4, 5, 7, 11, -1, -2}; a full closure with these
  nodes is an exact kill.
- `families.py`: chain spaces (kernels of chains E_j(xi), j0..j0+L, at 1-3 nodes, sometimes one mixed functional),
  pointmix (kernels of random integer combinations of E_j(xi)), sparse spans, check B's hand family at one or two points
  ("gapfam"), monomial spans. `survey.py` runs all tests on each space; `summarize.py` makes the tables.

### 3.2 Killable examples: kill sequences [X and M]

`logs/exact_kill.log` (exact over Q, 10 random sequences each): check B's `ctrl3`, `ctrl4`, `sharp6`, `sharp8`, `sharp12`
and five spaces of the hand family of check B with small k (`ex/gap_*.txt`; b = 3 and b = 5): all ten are killed exactly
with the nodes above, and **all 100 sequences pass all checks**. 20 of them have a down stage before W is killed; for these
(and for the first sequence of each space) the exact restriction test passes at every i (26 tests). Example
(`gap_5_1_k8`, x = 4, b = 5): n = 3, then the state of dimension 1 has gap 2 and is killed.
Modulo 41 (`logs/kills_examples_41.log`, 40 sequences per mode and space): in the five sharp and control examples every
sequence has n = x (n = 2, 2, 4, 4, 6), with (lam, r) = (b, b - 2) or (b - 1, b - 1); even the "nocut" mode never finds a
down stage before W is killed there.

### 3.3 Surveys [M] (workstation, primes 41 and 53, 2,000 spaces per family and prime; `logs/s_*.log`)

14,262 distinct spaces (chain, pointmix, sparse: 2,000 per prime; gapfam: all 262 distinct spaces of the family with
k <= 13; monomial spans: 2,000 modulo 41; the gapfam run modulo 53 was stopped by me after the family was exhausted, and
the monomial run modulo 53 was not started). Spaces with b >= 2 only; nodes: all of F_p. Full counts in `logs/summary.log`.

| family | spaces | b = 2 / 3 / 4 / 5 / >= 6 | killable | largest killable x for b = 2, 3, 4, 5 | kill sequences (with an early down stage) | x >= 2b - 1, no monomial (killable) |
|---|---|---|---|---|---|---|
| chain | 4,000 | 1348 / 1505 / 1013 / 134 / 0 | 1,421 | 2, 4, 5, 5 | 4,263 (77) | 1,627 (0) |
| pointmix | 4,000 | 435 / 1461 / 1414 / 690 / 0 | 1,186 | 2, 3, 5, 5 | 3,558 (76) | 1,699 (0) |
| sparse | 4,000 | 990 / 1374 / 984 / 413 / 239 | 542 | 2, 2, 3, 4 (b = 6, 7, 8: 5, 6, 6) | 1,626 (165) | 126 (0) |
| gapfam | 262 | 18 / 95 / 20 / 129 / 0 | 88 | 1, 2, 2, 4 | 264 (32) | 75 (0) |
| monomial spans | 2,000 | 793 / 825 / 343 / 39 / 0 | 0 | - | - | - |

Results (all families together):
- **No violation of any tested statement**: Lemma 2 (i) (8,998 spaces without monomial), Lemma 2 (ii) (1,327 spaces with
  dim L_0 = b - 1, x >= 2), Lemma 9 (6,134 spaces where its hypotheses hold modulo p: never an f in E_0 with S f = R f_0),
  Proposition 1 (i) ((H) and "S_2 cap K in H" agree in all 14,262), Proposition 1 (ii) (in all 10,206 spaces with (H) the
  closure stops at S_2 and is not full), Theorem 11 (no killable space with x > b(b - 1)).
- **Kill sequences**: 9,711 random kill sequences (modes rand, cut, nocut) of the 3,237 killable spaces pass all checks of
  Lemmas 3, 4, 5, Theorem 10 and the next-stage claim; the restriction test (first two sequences of each space) passes at
  every i. 350 of the tested sequences have a down stage before W is killed; there, 2 <= b'' <= b - 1 and
  x - n <= b''(b'' - 1) always, and in fact x - n <= 2b'' - 2 (dimension of W(n) at most 3, b'' from 2 to 5).
- No killable space with x > 2b - 2 (i.e. no counterexample to H1 in the model): consistent with NOTES and the earlier checks.
  In particular none of the 3,476 spaces without monomial with x >= 2b - 1 and b <= 4 is killable, and none of them reaches
  level 3.

### 3.4 Negative controls (a hypothesis removed, the conclusion fails somewhere)

- **Theorem 10 needs the kill** (the existence of stage n + 1 and the spanning): in non-killable spaces, partial sequences
  with an independent first block of length >= 2b - 1 exist (152 spaces; e.g. b = 2 with blocks f_0, f_X, psi of
  length 3, the situation of [G10] Lemma 5).
- **Condition (c) (history in G_c, i.e. (K3)) is essential**: in the relaxed model without it, 248 spaces with
  x > b(b - 1) are killed.
- **Lemma 9 needs its hypotheses**: when R is not injective on Lambda or Lambda is not spanned by the L_c, an f in E_0 with
  S f = R f_0 exists in 3,733 of the 8,128 spaces where they fail. **Lemma 2 (ii) needs dim L_0 = b - 1**: such an f exists in 1,938 spaces with
  dim L_0 < b - 1.
- **Lemma 2 (i) needs "no monomial"**: every monomial span tested has dim L_0 = b (`logs/misc_checks.log`), and 2,599 of the 5,264
  survey spaces with a monomial have some dim L_c >= b.
- **Proposition 1 is not an equivalence**: (H) fails and level 3 occurs in the sharp examples (levels 3, 5, 7 and 4, 7, 10,
  `logs/misc_checks.log`) and in 309 survey spaces where (H) fails.
- Positive control of the closure code: the levels of check B's examples (`logs/misc_checks.log`, primes 41, 53, 59, 61; for exA
  59 is a bad prime and was skipped) agree with NOTES Section 2: exA, exF 3, 5; exB, exC, exD and the six gap spaces 3, 4; exE 4, 6; sharp6, sharp8 3, 5, 7; sharp12
  4, 7, 10; ctrl3, ctrl4 2, 3, 4.

## 4. Not checked

- The exact Q-bar computations of NOTES Section 2 (`exact_levels.py`, `fam_exact.py`) and the counts of NOTES Section 3
  were not rerun; I checked the levels of the examples modulo four primes only, and tested (H) and Proposition 1 on my own
  families.
- The remark in Proposition 1 about the form of the level-3 elements in the sharp examples (combinations of e_1, I_1(xi_i),
  I_0(xi_i)) was not checked.
- The count of growth13 (`count13.py`) and `bounds13.py` were used as they are [Q].
- NOTES Section 6 apart from the two [P] statements checked in Section 1.

## 5. Files and reproduction

| file | purpose |
|---|---|
| `core.py` | closure model over Q (setup) and modulo p |
| `kills.py` | random kill sequences, checks of Lemmas 3-5, Theorem 10, restriction step; `python3 -B kills.py P NSEQ MODE SEED [restrict] FILE ...` |
| `exact_kill.py` | the same exactly over Q; `python3 -B exact_kill.py NSEQ SEED FILE ...` |
| `families.py`, `survey.py`, `summarize.py` | families of spaces, survey, tables; `python3 -B survey.py FAMILY P KMIN KMAX N SEED NSEQ relax` |
| `misc_checks.py` | levels of check B's examples; gap-1 and monomial spaces |
| `gains_check.py` | stage bounds with the caps; `python3 -B gains_check.py cap23` (about 40 s) |
| `run_ws.sh` | workstation launch (cores 63 and 7, 16 GB cap each) |
| `ex/gap_*.txt` | killable spaces of check B's hand family with small k (kills with an early down stage) |
| `logs/` | all logs |

Laptop runs: each under one minute. Workstation: two single-threaded processes (cores 63 and 7), 16 GB virtual-memory cap,
peak resident memory about 50 MB, about 30 minutes per core. No Runge-Kutta method was computed.
