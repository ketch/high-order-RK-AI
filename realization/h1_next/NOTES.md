# H1, next step: the first down stage of a kill

**Status: Checked twice (checks/h1_next_t1_a, checks/h1_next_t1_b): holds with corrections; corrections applied
2026-12-11.** The main correction: the local statement T1(3) of the first version is false; the reduction and the
conditional table of Section 5 now use T1k(3) (the version "in a kill"), which is open.

Date: 2026-12-11. One AI agent. Not peer reviewed, not formalized.

Labels: [P] proved here by hand (proof written out); [X] exact computation over Q or Q-bar; [M] computation modulo a
prime (41 or 43, all nodes of F_p); [Q] quoted (file and place given); [H] hypothesis, not proved.
[IP] = `../h1_lemmaIprime/NOTES.md` (checked twice); [CA], [CB] = `../checks/h1_lemmaIprime_a/CHECK.md`,
`../checks/h1_lemmaIprime_b/CHECK.md`; [G14] = `../growth14/NOTES.md`; [T1] = `../h1_t1/NOTES.md`.
Check A, check B = `../checks/h1_next_t1_a/CHECK.md`, `../checks/h1_next_t1_b/CHECK.md` (the two checks of this note
and [T1]); "A HN-1" etc. name their correction items.

## Status

**H1 for kappa = 2 is still open. No new cap is proved; the proved caps stay x <= 6 (kappa = 2) and x <= 12
(kappa = 3) of [IP] Theorem 11.** What this note adds:

1. **A sufficient condition for H1 for every kappa, and data for it.** *Claim D* [H]: in a kill, if the first down
   stage comes after n new stages and leaves W(n) != 0 with gap b'' = dim Q_1(W(n)) - dim W(n), then
   n <= 2(b - b''). Claim D implies H1 (x <= 2b - 2) for all b, by induction with [IP] Theorem 10 (Section 2) [P].
   It holds in all 16,984 random kill sequences of 2,123 killable spaces (b = 3..7) [M] (Section 3), and in all 316
   exact kill sequences with an early down stage and all 428 kill prefixes (block + down stage) of check B's own
   families [X, check B Section 3.2].
2. **Claim D is not a local statement, so no proof can use only the first block and the down stage** (Section 3.2):
   a first block followed by a down stage with n > 2(b - b'') exists for b = 3 (n = 3, b'' = 2) in the space
   `ex/ex_b3x4_pm.json`, which is not killable while W(3) is killable in the restricted model [X, reproduced by
   checks A and B], and for b = 4 and 5 with W(n) killable in the restricted model [M] (whether W itself is
   killable was not logged for the b = 4, 5 instances) (wording corrected, A HN-2).
   The restriction step of Theorem 11 throws away exactly what a proof needs: the later stages satisfy their
   conditions on all of W, not only on W(n).
3. **"All new stages first" is false** [X, P]: W = <2t^4 - 3t^7 - 6t^8, 2t^5 + 6t^8, 2t^6 + 18t^8> (x = 3, b = 3) is
   killable over Q-bar, but dim S_2 = 3 with rank 2 on W, so every kill has n <= 2 < x [P], and in fact n = 2 in
   every kill [X + P, check A Section 2.5] (Section 3.3). So H1 cannot be reduced to Theorem 10 by reordering the
   stages.
4. **Proved structure at the first down stage** [P] (Section 4): the first block together with the first down stage
   is still a "Lemma 4 block" (Z = 0, a^2 = 0, a gamma = gamma a, inside S_2), so kappa (the down part) lies in
   S_2 cap K; the top coefficient e_(d+1) is never in it; and **if the gap drops by exactly one (always the case for
   b = 3), then deg W(n) = deg W** (Lemma A). For b = 3 and n = 4 (Lemma B): Lambda lies in the block, Q_1(W(4)) lies
   in JW, and in the main subcase ord W(4) = ord W + 1 and W contains D Q_1(W(4)) + t D^2 W(4) (D = d/dt).
   Lemma C: with Lambda inside the first block of length 2b - 2, the stage after a down stage must have a history
   outside every L_c, at a node different from that of the down stage.
   These proofs use only the stage functionals, not a kill, so Lemmas A and B hold for partial stage sequences in any
   space (and Lemma C given one further stage) (A HN-4). Lemmas B and C are now tested exactly (Section 4, Tests).
5. **Reduction of H1 for kappa = 2 to two statements, T1k(3) and T2** (Section 5), both open [H]:
   - **T1(3)**, as first stated here (local: for b = 3, a first block of length 4 is never followed by a down stage
     while W(4) != 0), **is false** [X; [T1] Summary item 1 and Section 4, reproduced by checks A and B with
     independent code]:
     there are exact counterexamples with x' = 2 (x = 6, e.g. `../h1_t1/ex/cc_2_8.json`) and x' = 1 (x = 5), none
     of them killable. What the cap needs is **T1k(3) [H]**: *in a kill* with b = 3, a first block of length 4 is
     never followed by a down stage while W(4) != 0. For the cap x <= 5 only its case x' = 2 is needed ([T1]
     Section 0). A proof of T1k(3) cannot be local: it must use the stages after the down stage. [T1] Section 6
     reduces T1k(3) to two statements (R1), (R2) [P]; (R1) is proved for x' = 2 in case X1, and (R2) is open.
     The general local form T1(b) (a first block of length 2b - 2 is never followed by a down stage while
     W(n) != 0) is false for b = 3 and untested for b >= 4 (A HN-1, B HN-1).
     The sample statements "no counterexample in 138 first blocks of length 4 with x >= 5 (b = 3)" and "over all b
     no down stage was ever found after a first block of length >= 2b - 2 with W(n) != 0" [M] are true of the
     samples but are **not evidence** for T1(3) or T1k(3) (A HN-1, B HN-2): in the 13 chain spaces that produced 78
     of the 138 blocks, dim S_2 = 4 < 5, so no block of 4 there can be followed by a down stage [X, check A]; the
     60 blocks in pointmix spaces were not tested (their spaces were not logged). The two checks give different
     reasons for this; see Section 3.2. The hypothesis W(n) != 0 is needed: in the sharp examples (x = 4 = n) a
     down stage after the block of 4 exists [M; X for `sharp6`, check A].
     **T1k(3) for x' = 2 alone would give x <= 5 for kappa = 2**: 38 orders improve, total gain 69, 353 at order
     100 [X, conditional on T1k(3)].
   - **T2**: for b = 3, if 3 new stages are followed by a down stage and dim W(3) = 2, then W(3) is not killable.
     In all 70 local instances found (x = 5; `logs/partial_b3_*.log`, `logs/partial_gap_loc.log`) W(3) is not
     killable [M]; likewise in all 36 local instances of check B's families [X, check B Section 3.2]. T1k(3) and
     T2 would give H1 for kappa = 2: 46 orders improve, total gain 146, 355 at order 100 (with the proved cap 12 for
     kappa = 3) [X, conditional on T1k(3) and T2].
6. No killable space with x > 2b - 2 was found (2,123 killable spaces, b = 3..7) [M]; nor in check B's 587 exact
   killable spaces (b = 2..6) [X, check B Section 3.2]. H1 is not refuted.

## 1. Setting

As in [IP] Section 1 (W, x, W1 = Q_1(W), b, J, t, R, S, T, K, Lambda, E_c, L_c, N_c, S_r, f_0, killable) and [IP]
Lemma 3 (stage basis f_1, ..., f_m of W1\*, m = x + b, nodes c_i, maps a, gamma with (K1) R gamma = T, (K2) R a = S,
(K3) Z = a^2 + gamma a - a gamma maps into K; a f_i in M_(i-1) = span(f_1..f_(i-1))). W has no monomial (the
tableau case; [CA] Correction 2 shows that gap-1 spaces are never killable, which is all that is used).
W(i) = W cap ker f_1 cap ... cap ker f_i, W1(i) likewise. Stage i is *new* if W(i) != W(i-1), *down* otherwise.
n = the length of the first block = the largest index with R injective on M_n (Theorem 10 of [IP]: n <= 2b - 2).
If n < x, stage n + 1 is the first down stage; then U := W(n) != 0, x' := dim U = x - n,
b'' := dim Q_1(U) - x' (2 <= b'' <= b - 1 by the restriction step, [IP] proof of Theorem 11), Q := Q_1(U).
d = deg W (largest degree), o = ord W (lowest order at 0), e_j = coefficient of t^j (a functional on W1);
T e_j = R e_(j-1), S e_j = R e_(j-1) / j, hence (gamma - j a) e_j lies in K in every kill ([IP] Section 6, [CB] 7).
D = d/dt, E = tD (Euler operator).

## 2. Claim D implies H1 [P]

**Proposition 1 [P].** *If Claim D holds for every killable space (closure model, every gap), then every killable W
with gap b has x <= 2b - 2.*

*Proof.* Induction on b. b = 1: not killable ([CA] Correction 2). b >= 2: if n = x, Theorem 10 of [IP] gives
x <= 2b - 2. Otherwise U = W(n) != 0, and (U, Q_1(U)) is killable with gap b'' ([IP] Lemma 7 / Theorem 11, the
restriction step), 2 <= b'' <= b - 1. By induction x - n = x' <= 2b'' - 2, and by Claim D n <= 2(b - b''). Sum:
x <= 2b - 2. QED

For b = 3 Claim D reads: the first down stage comes after at most 2 new stages.

## 3. Data [M; X where stated]

Programs: `downs.py` (random kill sequences of killable spaces, quantities at the first down stage), `partial.py`
(first blocks of random partial sequences in arbitrary spaces, and whether a down stage can follow), both modulo 41
with all nodes of F_41, on the families of check A (`families.py`; `core.py`, `kills.py`, `families.py` are copied
unchanged from `../checks/h1_lemmaIprime_a/`). Summaries: `logs/summary_downs.txt`, `logs/summary_partial.txt`.

### 3.1 Kills (`downs.py`; logs `logs/d_chain.log`, `d_pointmix.log`, `d_sparse.log`, `d_gapfam.log`)

2,123 killable spaces without monomial with b >= 3 (b = 3..7, x <= 6), 8 random kill sequences each (16,984
sequences; modes nocut/rand/nocut/cut). 6,551 sequences have an early down stage (n < x), 1,740 of them with
b'' = b - 1. In all of them:
- **Claim D holds** (n <= 2(b - b'')); in the 1,740 with b'' = b - 1, n <= 2.
- dim(P cap K) = b - b'' with P = Q^perp (Section 4, remark after Lemma A), and f_(n+1) vanishes on Q.
- The stronger bound lam <= b - b'' (lam = dim(M_n cap Lambda)) fails in 176 sequences, so Claim D does not come
  from Lemma 5 of [IP] alone.
- Every killable space with b >= 3 had x <= 2b - 2.
Lemma A (deg W(n) = deg W when b'' = b - 1) holds in all 134 such sequences of the runs that log degrees
(`logs/d_chain_lemA.log`, `d_gap_lemA.log`, `test_gap2.log`); without b'' = b - 1 it fails in 5 of 274 (negative
control: the hypothesis matters).
Check A's own tally of these logs reproduces all counts of this section (check A Section 2.7; the runs were not
repeated).

### 3.2 Partial sequences: Claim D is not local (`partial.py`; logs `logs/p_*.log`, `partial_*.log`)

12,000 spaces (b >= 3) in four runs, 4 random first blocks each ('cut' mode), and for every prefix length n < x a
test whether some stage functional with history in M_n is a down stage. 15,256 (block, down stage) pairs. Pairs with
n > 2(b - b'') (table `logs/summary_partial.txt`; key (b, x, n, x', b'', W(n) killable in the restricted model)):
- b = 3: (3, 4, 3, 1, 2, killable) 16 times, (3, 6, 3, 3, 2, not) 8; the gap family (`logs/partial_gap_loc.log`):
  n = 3, x' = 2..7, b'' = 2, W(n) never killable. The space of the first kind, W = {w in V_6: w(1) = 0,
  (J^2 w)(1) = 0} (`ex/ex_b3x4_pm.json`), is **not killable** exactly over Q-bar (closure 4 of 7, check B's
  `xclos.py`) [X]; so it does not contradict Claim D. Both checks reproduced the whole configuration exactly over Q
  with their own code (a block of 3 new stages followed by a down stage at the node 1, x' = 1, b'' = 2, U = W(3)
  killable in its own model with levels 2, 3; check A Section 2.6, check B Section 2) [X].
- b = 4: e.g. (4, 7, 5, 2, 3, killable) 4 times, (4, 6, 4, 2, 3, killable) 8 times; b = 5: (5, 8, 6, 2, 4, killable)
  4 times. So even "first block + down stage + W(n) killable in the restricted model" does not imply Claim D.
- **No pair with n >= 2b - 2** (largest n followed by a down stage: 3, 5, 6, 4, 4, 3 for b = 3..8). In the runs
  that log block lengths (`partial_b3_*.log`), b = 3 spaces with x >= 5 reached a first block of length 4 in 138
  sequences and of length 5 in 12; none was followed by a down stage.
  **These samples are not evidence for T1(3) or T1k(3)** (Section 5; T1(3) is false as a local statement, [T1]).
  The two checks give different reasons, and they disagree on one point:
  - Check A (HN-1, and HT-1 of its Section 3.8) [X]: in the 13 chain spaces of `logs/partial_b3_chain.log` that had
    blocks of length 4 (78 of the 138 blocks), dim S_2 = 4 < 5, and by Lemma A (i) a block of 4 followed by a down
    stage needs P = M_5 inside S_2; so none of those blocks could be followed by a down stage. All 156 new random
    first blocks of 4 that check A drew exactly in these spaces have D Q_1(U) inside W, so the explanation of [T1]
    Section 5 ("random spaces do not contain D Q_1(U)") does not apply to the chain family. The 60 blocks in
    pointmix spaces were not tested (spaces not logged).
  - Check B (HN-2) repeats [T1]'s explanation: such blocks need D Q_1(U) inside W (Lemma B), which the random
    families do not produce. Check B did not test this explanation on [HN]'s spaces.
  The checks agree that the samples are not evidence. The statement about blocks of length >= 2b - 2 for b >= 4 was
  not examined by either check; such a block followed by a down stage needs dim S_2 >= 2b - 1 (Lemma A (i)).
- Control: in the sharp examples `sharp6`, `sharp8` of [IP] (x = n = 4, b = 3, W(4) = 0) a down stage functional
  exists after the first block of 4 (modulo 43, 6 of 6 blocks each, nodes 0, 3, 7). So T1k(3) needs the hypothesis
  W(n) != 0, and the test can detect a down stage after a full block. Check A confirmed this exactly in `sharp6`
  (30 node sequences from {0, 3, 7} give a block of 4 followed by a down stage, W(4) = 0) [X].

### 3.3 A kill that cannot put the new stages first [X, P]

`ex/ex_b3x3_sparse.json` (format of check B: coefficients of t^1..t^(k+1)): W = <2t^4 - 3t^7 - 6t^8,
2t^5 + 6t^8, 2t^6 + 18t^8>, x = 3, b = 3. Exact closure over Q-bar (check B's `xclos.py`): levels 2, 3, 5, 6 = x + b,
special nodes 0 and 3/61, dim S_2 = 3 with rank 2 on W [X]. Every first block lies in S_2 ([IP] Lemma 4) and has R
injective, so n <= 2 < x in every kill [P]. (Modulo 41 the node 3/61 is 35; all 8 sampled kills had n = 2.)
"Every kill has n = 2" also needs n >= 2, which the first version did not show (A HN-3). Check A proved it
[X + P, `../checks/h1_next_t1_a/sparse_n.py`]: f_1 must lie in L_0 or L_(3/61), each of dimension 1; the history of
f_2 is 0, or a multiple of f_1, which forces the node of f_2 to be that of f_1; and at every possible node the
candidates for f_2 that are down lie in <f_1>. So f_2 is always new, and n = 2 in every kill. Check B's 12 exact
random kills all have the pattern NNdNdd (N = new, d = down; n = 2, x' = 1, b'' = 2) [X]. Both checks reproduced
the levels, nodes and dim S_2 of this example with their own exact code.

## 4. Proved structure at the first down stage [P]

Throughout: stage functionals f_1, ..., f_(n+1) as in Section 1, n < x, f := f_(n+1) at the node c, P := M_(n+1).
W need not be killable (A HN-4): the proofs of Lemmas A and B use only these stage functionals (with (K1)-(K3) on
their span) and [IP] Lemmas 4, 5, 9 and (F0), none of which needs a kill; Lemma C needs one further stage. So the
lemmas hold for any partial stage sequence, and [T1] applies them to non-killable spaces. Lemma A (i), (ii) and
Lemma C do not use n < x either (check B Sections 4.2, 4.4).

**Lemma A.** (i) *Z = 0 on P; P is invariant under a and gamma; so ([IP] Lemma 4) P lies in S_2, a^2 = 0 and
a gamma = gamma a on P, P is the direct sum of P_xi = {p in P: gamma p = xi p}, P_xi lies in N_xi and a P_xi in
L_xi. dim(P cap K) = 1; write P cap K = <kappa>. The history g = a f lies in L_c cap M_n.*
(ii) *e_(d+1) (restricted to W1) is not in P.*
(iii) *If b'' = b - 1, then P = Q^perp and deg U = deg W.* (For b = 3 always b'' = 2 = b - 1.)

*Proof.* (i) Z f = a g + gamma g - c g (gamma f = c f, a f = g) lies in M_n (a and gamma map M_n into M_n) and in K
(K3); R is injective on M_n, so Z f = 0, and Z = 0 on M_n by [IP] Lemma 5. a P is in M_n, gamma P in P. The rest is
[IP] Lemma 4. R(P) = R(M_n) has dimension n (f is down), so dim(P cap K) = 1. g: (a + gamma - c) g = Z f = 0; on
the gamma-eigencomponents g_xi of g in M_n, (a + xi - c) g_xi = 0, and a + xi - c is invertible for xi != c (a is
nilpotent), so g = g_c with a g = 0, i.e. g in L_c ([IP] proof of Theorem 10).
(ii) e := e_(d+1) vanishes on W (degrees <= d), so e is in K. Suppose e is in P; then P cap K = <e>.
R(gamma - (d+1) a) e = T e - (d+1) S e = R e_d - R e_d = 0, so (gamma - (d+1) a) e is in P cap K: it equals mu e for
some mu. On the components e_xi in P_xi: (xi - mu - (d+1) a) e_xi = 0; for xi != mu the operator is invertible, so
e = e_mu and a e = 0. Then S e = R a e = 0; but S e = R e_d / (d+1) != 0 (W has an element of degree d). Contradiction.
(iii) Q_1(U) lies in W1(n+1) (restriction step: f_l(tw) = c_l f_l(w) = 0, f_l(Jw) = (a f_l)(w) = 0 for w in U,
l <= n + 1). dim W1(n+1) = x + b - n - 1 = x' + b - 1 = dim Q_1(U). So W1(n+1) = Q and P = M_(n+1) = Q^perp. If
deg U < d, then deg Q <= d, e_(d+1) vanishes on Q and lies in P, against (ii). For b = 3: b'' >= 2 (U != 0 has no
monomial, [G10] (Q4)) and b'' <= b - 1 = 2. QED

Remark [P]. For any b'': with P' := Q^perp (dim n + b - b''), R(P') lies in the annihilator of U in W\*, which is
R(M_n) (dim n); so P' = M_n + (P' cap K) and dim(P' cap K) = b - b''. (Checked in all data, 3.1.)

**Lemma B (b = 3, n = 4).** *Let b = 3, n = 4 < x and f_5 a down stage. Then ker(a|P) = P cap Lambda = Lambda
(dim 3), rank(a|P) = 2, Lambda lies in P, and Q lies in JW. Hence D Q = U + DU + EU lies in W (dim x' + 2).*
*Subcase (I), kappa not in Lambda: R is injective on Lambda, W + JW = W1, Lambda is the sum of the L_c (and equal to
S_1), [IP] Lemma 9 applies, and*
- *f_0 is not in a(P); Lambda = a(P) (+) <f_0>;*
- *ord U = o + 1;*
- *R(a(P)) is the annihilator of DQ in W\*, and W cap JW = (DQ)_(>o) := {y in DQ: ord y > o};*
- *consequently W contains U + DU + EU + t D^2 U + D^2(U_(>= o+2)), and for x' = 1 (U = <u>):
  W contains <u, u', t u', t u''>, and W cap JW = <u, t u'>.*

  (Corrected, A HN-5, B HN-4. The first version said "W = <u, u', t u', t u''> + (one more element)", which needs the
  four elements to be independent; the proof does not show this. They can be dependent: if u (order r, degree d)
  satisfies k(k - r) u_k = be (k - 1 - d) u_(k-1), then t u'' = (r - 1) u' + be (t u' - d u) [X, check B,
  `t_b3.py`]. Whether such u occurs in a configuration is not settled. In all five examples of [T1] the four are
  independent [X, check A].)
*Subcase (II), kappa in Lambda: kappa spans (W + JW)^perp (codimension 1), a kappa = 0, kappa has nonzero components
in at least two of the L_xi, M_4 cap Lambda = a(M_4) = a(P) has dimension 2, and Lambda = a(P) (+) <kappa>.*

*Proof.* ker(a|P) = P cap Lambda: a p = 0 gives S p = R a p = 0; conversely p in P cap Lambda gives R(a p) = S p = 0
with a p in M_4, so a p = 0. As a^2 = 0 on P, rank <= dim ker, and their sum is dim P = 5; so dim(P cap Lambda) >= 3
= dim Lambda (dim Lambda = b). Hence Lambda lies in P, rank(a|P) = 2. Lambda = (JW)^perp and P = Q^perp (Lemma A
(iii)), so Lambda in P means Q in JW. D is injective on polynomials vanishing at 0, and J D q = q, so DQ lies in W.
(I) Lambda cap K lies in P cap K cap Lambda = <kappa> cap Lambda = 0. dim R(Lambda) = dim(W + JW) - x = 3 = b, so
W + JW = W1. Lambda = ker(a|P) is gamma-invariant, hence spanned by eigenvectors in P_xi cap Lambda, which lie in
L_xi; so Lambda is the sum of the L_c and [IP] Lemma 9 applies: no f' in E_0 with S f' = R f_0.
f_0 lies in L_0, in Lambda; its components f_xi in Lambda cap P_xi satisfy 0 = T f_0 = R sum xi f_xi, so
sum xi f_xi is in Lambda cap K = 0 and f_0 lies in P_0. If f_0 = a v (v in P), then also f_0 = a v_0 (0-components;
a preserves them), v_0 is in P_0, inside E_0, and S v_0 = R a v_0 = R f_0: against Lemma 9. So f_0 is not in a(P),
and Lambda = a(P) (+) <f_0> by dimensions.
f_0 vanishes on Q (it is in Lambda, in P), so ord U >= o + 1. If ord U >= o + 2, then every element of Q has order
>= o + 2, so e := (o+1) e_(o+1) is in P. R(a e) = S e = R f_0, and a e and f_0 are in Lambda, on which R is injective:
f_0 = a e in a(P), excluded above. So ord U = o + 1.
For p in P and y in DQ (inside W): (a p)(y) = p(J y) = 0 since J y is in Q. So R(a(P)) (dim 2, R injective on Lambda)
lies in the annihilator of DQ, which has dimension x - (x' + 2) = 2; they are equal. R(Lambda) is the annihilator of
W cap JW (both have dimension x - dim(W cap JW)). R(Lambda) = R(a(P)) + <R f_0>, so W cap JW = DQ cap ker f_0
= (DQ)_(>o) (f_0 is not zero on DQ: DU has elements of order o).
Q_(>= o+2) = U_(>= o+2) + JU + tU (JU, tU have orders >= o + 2), so (DQ)_(>o) = D Q_(>= o+2) = U + EU +
D U_(>= o+2), and these elements have derivatives in W (they are in W cap JW): D(E u) = u' + t u'' gives t D^2 U in
W, and D^2 U_(>= o+2) in W. For x' = 1, ord u = o + 1, U_(>= o+2) = 0.
(II) Lambda cap K = <kappa> = (W + JW)^perp. a kappa = 0 since kappa is in Lambda = ker(a|P). Its components lie in
the L_xi, which meet K only in 0 ([IP] (F0)), so at least two are nonzero. Lambda = (M_4 cap Lambda) (+) <kappa> since
P = M_4 (+) <kappa>; so dim(M_4 cap Lambda) = 2, and a(M_4) (rank r = 4 - 2 = 2) lies in M_4 cap Lambda: equal; and
a(P) has dimension 2 and contains a(M_4): equal. QED

**Lemma C (any b; the stage after the down stage).** *Let n = 2b - 2 and Lambda lie in M_n (lam = b), and let
f_(n+1) be a down stage at c. Then the next stage f_(n+2) (node c', history g') has Z f_(n+2) != 0, i.e. g' is not in
L_(c'), and c' != c.*

*Proof.* As in [IP] Theorem 10, R is injective on Lambda, Lambda is the sum of the L_c, and Lemma 9 applies. g (the
history of f_(n+1)) is not in a(M_n) (else f_(n+1) - u, u in (M_n)_c with a u = g, is in L_c, inside M_n), so
a(P) = a(M_n) (+) <g> has dimension (b - 2) + 1 = b - 1; f_0 is not in a(P) (as in Lemma B (I)); so
Lambda = a(P) (+) <f_0>. Z f_(n+2) = (a + gamma - c') g' lies in P (P is invariant) and in K: it is theta kappa.
If theta = 0, then g' is in L_(c') cap P (components, as in Lemma A (i)). If g' = a v (v in P_(c')), then f_(n+2) - v is
in E_(c') with S(f_(n+2) - v) = 0, so in L_(c'), in Lambda, in P: impossible. So Lambda = a(P) (+) <g'>, and
f_0 = a v + al g' with al != 0. If c' != 0, the 0-component gives f_0 = a v_0, excluded. If c' = 0,
f' = al f_(n+2) + v_0 is in E_0 with S f' = R f_0, against Lemma 9. So theta != 0. The c'-component of
(a + gamma - c') g' = theta kappa is a g'_(c') = theta kappa_(c'); if c' = c, kappa_c = f_(n+1) (minus an element of
(M_n)_c) would lie in a(P), inside Lambda, inside M_n: impossible. QED

Lemma C does not yet give a contradiction; it says that the new stage after the down stage depends on kappa.
Its proof does not use n < x (nor W(n) != 0), so it also applies to kills of the sharp examples, where
n = x = 2b - 2 (check B Section 4.4).

Tests. Lemma A (iii) is tested in 3.1 (134 sequences, with a negative control). The first version said that Lemmas
B and C could not be tested because their hypotheses never occurred in the data; this is out of date (A HN-6,
B HN-3):
- **Lemma B** [X]: its hypotheses hold in [T1]'s configurations (Section 4 there; these spaces are not killable,
  which the lemma does not need). All statements of Lemma A (iii) and Lemma B subcase (I) hold exactly in the five
  examples of [T1] (check A Section 2.3, `../checks/h1_next_t1_a/logs/struct.log`), and Lemma B's conclusions
  hold exactly in all 600 configurations of check B's own implementation of [T1]'s two families (check B Sections
  3.1, 4.3). All of these are in subcase (I); subcase (II) has not occurred.
- **Lemma C** [X]: in 43 kills of four killable sharp-type spaces with x = 2b - 2 (b = 3, 4) whose first block
  contains Lambda, the stage after the down stage has c' != c and its history is not in L_(c') cap M_(n+1), as the
  lemma says (check B Section 4.4, `t_lemmaC.py`). With n < x, as in the rest of this section, Lemma C is not
  exercised by any example (check A Section 2.4).
The proofs use only [IP] Lemmas 3, 4, 5, 9, (F0) and Lemma A.

## 5. Reduction of H1 for kappa = 2, and what each step would give

For b = 3, a kill with an early down stage has b'' = 2 and x' <= 2 ([IP] Theorem 6), and n <= 4 (Theorem 10). So:
- **T1k(3) [H]** (b = 3: *in a kill*, no down stage right after a first block of length 4 while W(4) != 0)
  excludes the forms "4 new, down, 1 new" (x = 5) and "4 new, down, 2 new" (x = 6) of [IP] Corollary 12 (c), hence
  x <= 5. For x <= 5 only its case x' = 2 is needed, since x = 6 occurs only as (n, x') = (4, 2) ([T1] Section 0).
- **T2 [H]** (b = 3: if "3 new, down" leaves dim W(3) = 2, then W(3) is not killable) excludes "3 new, down, 2 new".
- T1k(3) and T2 give H1m(3), hence H1 for kappa = 2 ([IP] Corollary 12 (b), Theorem 6).
The reduction is correct as a set of implications [P, checks A Section 2.8 and B Section 4.5].
The first version used the local statement T1(3) (the same statement for any first block and down stage, not
necessarily inside a kill) and said that T1(3) is local, so that a proof could use only the first block and the down
stage. **T1(3) is false** ([T1]; A HN-1, B HN-1): [T1] gives exact local counterexamples (e.g.
`../h1_t1/ex/cc_2_8.json`, x' = 2, x = 6, nodes 0, 1, 1, 3 then 3), reproduced by both checks with independent
code, and none of them is killable. So a proof of T1k(3) must use the stages after the down stage; [T1] Lemma K
and its Corollary reduce T1k(3) to (R1) and (R2) [P]. By the sharp-example control (3.2) a proof must also use
W(4) != 0, e.g. through Lemma A (iii) (deg U = deg W) and Lemma B (Q inside JW, ord U = o + 1).
T2 is about the restricted state and can use Theorem 6's structure of killable gap-2 planes.

Conditional stage bounds (`gains_t1.py`, `logs/gains_t1.log`, functions of `../growth14/gains.py`; base = the
proved caps 6 and 12 of Theorem 11, which reproduce 351 at order 100) [X, conditional on the [H] statements named in
each row]:

| caps (kappa = 2, kappa = 3) | N(3,2) | N(3,3) | N(4,2) | orders improved | sum of gains | p = 100 |
|---|---|---|---|---|---|---|
| 6, 12 (proved) | 20 | 27 | 34 | | | 351 |
| 5, 12 (conditional on T1k(3), case x' = 2) | 19 | 26 | 34 | 38 | 69 | 353 |
| 4, 12 (conditional on T1k(3) and T2) | 18 | 25 | 33 | 46 | 146 | 355 |

(First orders improved: 44 with T1k(3), 42 with T1k(3) and T2. H1 for kappa = 3 too would give 357 at order 100
[G14].) Both checks reproduced this table exactly with their own drivers (check A: functions of
`../growth14/gains.py`; check B: its earlier driver `../checks/h1_lemmaIprime_b/bounds_caps.py`, which does not use
`gains.py`), including the lists of improved orders [X, conditional].

## 6. Open, and suggestions

- **T1k(3)** (the local T1(3) is false, Section 5). The configuration is explicit: P = M_5 = Q^perp with Lambda
  inside it, Q = Q_1(U) inside JW, D Q inside W, deg U = deg W, and (subcase I) ord U = o + 1, H_J,
  W cap JW = (DQ)_(>o). For x' = 1 (the form "4 new, down, 1 new") W contains u, u', tu', tu'' (these four need
  not be independent: Lemma B and the remark after it; A HN-5); when they are, W = <u, u', tu', tu'', w> with
  W + JW = W1 = <u, u', tu', tu'', w, Ju, tu, Jw>, and the conditions
  t^2 u', t^2 u'', t w in W1 become three-term recurrences for the coefficients of u (u, tu', t^2 u'' have
  coefficients u_m, m u_m, m(m-1) u_m; u', tu'' shift down; Ju, tu, t^2 u' shift up). [T1] has since constructed
  such configurations (local, none killable) and reduced T1k(3) to (R1) and (R2) ([T1] Sections 4, 6); subcase (II)
  has no example. The analogous e_j argument with the functionals E_k(xi) (k-fold integral at xi,
  which satisfy (gamma + k a - xi) E_k(xi) in K in every kill) may help when they vanish on Q.
- **Claim D in general** needs the conditions of the later stages on all of W (3.2). Lemma C is the first step in
  that direction for n = 2b - 2.
- For b = 4 only 6 first blocks of length 6 were seen. A block of length 2b - 2 can be followed by a down stage
  only in a space with dim S_2 >= 2b - 1 (Lemma A (i)), so random blocks in other spaces say nothing about T1(b);
  and T1k(b) can only be tested in killable spaces with x > 2b - 2, of which none is known.

## 7. For a checker

1. Lemma A (i)-(iii), in particular that P = M_(n+1) is a- and gamma-invariant with Z = 0, and the eigencomponent
   argument in (ii).
2. Proposition 1 (Claim D implies H1): the induction uses Claim D for restricted (closure-model) kills too.
3. Lemma B: dim(P cap Lambda) >= 3 from a^2 = 0; subcase (I): ord U = o + 1, R(a(P)) = annihilator of DQ, and
   W cap JW = (DQ)_(>o).
4. Lemma C: the case theta = 0 and the component argument for c' != c.
5. The data claims of 3.2 (Claim D not local) and the exact example of 3.3.

## 8. Files and reproduction

| file | purpose |
|---|---|
| `core.py`, `kills.py`, `families.py` | copied unchanged from `../checks/h1_lemmaIprime_a/` (closure model modulo p, kill sequences, families) |
| `downs.py` | kills of killable spaces and the quantities at the first down stage: `python3 -B downs.py FAMILY 41 KMIN KMAX N SEED NSEQ BMIN` |
| `partial.py` | first blocks of partial sequences and down-stage existence: `python3 -B partial.py FAMILY 41 KMIN KMAX N SEED NSEQ BMIN` |
| `summ_downs.py`, `summ_partial.py` | summaries (`logs/summary_downs.txt`, `logs/summary_partial.txt`) |
| `inspect1.py` | nodes, L_c, N_c, levels and kill patterns of one space modulo p |
| `gains_t1.py` | conditional stage bounds (about 55 s) |
| `run_ws1.sh`, `run_ws2.sh` | workstation launches of `downs.py` and `partial.py` |
| `ex/ex_b3x3_sparse.json`, `ex/ex_b3x4_pm.json` | the spaces of 3.3 and 3.2 (check B's format) |

Exact closures: check B's `xclos.py` (`../checks/h1_lemmaIprime_b/`), called on the two `ex/` files (`analyze`).
Compute: workstation cores 63, 7, 33, 34, one single-threaded process each, 16 GB virtual-memory cap, 8 jobs of
1-10 minutes each (all finished); laptop runs under one minute each. No Runge-Kutta method was computed.
