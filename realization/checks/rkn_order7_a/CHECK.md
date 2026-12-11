# Check A of `realization/rkn/order7/NOTES.md` (Sections 2 and 4: reduction and the two hand proofs)

2026-12-11, independent checker A (reports to the realization supervisor). I did not read checker B's work and did not
edit `realization/rkn/order7/`. Laptop only; every computation below takes under 3 s. No workstation jobs.

**Verdict: holds with corrections.** The corrections are wording and precision only; none changes a result.
- The reduction (Section 2: bhat = 0, the four branches, the systems E_ij, F_i6, T_i6, the remark on G_i6) holds [P].
- The hand proofs of Section 4(f) (END only) and 4(g) (START only) hold [P + X]. I re-derived every step and recomputed
  every identity, kernel, root location and resultant with my own code.
- The proofs show that **no 6-stage method of order 7 lies in the branches END only or START only, over C**. Hence the
  15 systems E_ij and the 5 systems T_i6 have no solution over C (argument in item 6 below). Over R would be enough for
  S_RKN(7), since a method is real. The proofs never use the reality of the unknowns: every inequality they use
  compares specific real algebraic numbers (roots of K_1, K_0) to which the unknowns are forced to be equal.
- The branch "neither" (F_16 .. F_56, or G_46, G_56 for the last two) is still open, as the note says. I did not check
  Section 4(h) or Sections 5-6.

Labels: [P] proved by hand (here: re-derived by me), [X] exact computation (sympy, rationals), [N] numerical
(mpmath, 80 digits), [Q] quoted.

## 1. Section 2: reduction

1. **bhat = 0 (2(b)) [P].** Re-derived. dim E_3 = 4 + d_3 needs uniqueness of the polynomial for 2*3 <= p-1 = 6. The
   proof pairs a zero column with d C^a, a <= 3, and does not use minimality. With the cut (I) at k = l = 3 and Lemma 1
   at j = 1, d_3 = dh_3 = 1 and dh_1 = 0, and Fhat_1 = span{bhat}. The row step of Lemma 1 for j = 1,
   z A - z(I-C)^2/6 = rho_0 - rho_1, rests on p_0 - p_1 = (1-t)^3/6 [X] and (J*)^2(1-t) = (1-t)^3/6 [X]
   (`identities.py`). Lemma 1's row proof does not use minimality either, so **bhat = 0 holds for every 6-stage method
   of order 7**. d_6 != 0 then follows: if d_6 = 0, then b_6 = 0 and stage 6 can be deleted, giving 5 stages, against
   Theorem 2 (which holds for linear problems).
2. **Dropping the b-conditions [P].** With b = d(I-C), b w 1 = d w 1 - d C w 1, and
   <(1-t) Q_w> = <Q_w> - <Q_{Cw}>. For deg w <= 5, deg Cw <= 6, so every b-condition is the difference of two
   d-conditions. Counts: 20 words of degree <= 5 and 33 of degree <= 6. This agrees with the note.
3. **Branches [P].** With bhat = 0 and d_6 != 0, END (c_6 = 1, b_6 = 0) is equivalent to c_6 = 1. The four cases
   (c_1 = 0 or not) x (c_6 = 1 or not) cover every method.
   - **"Both"** means c_1 = 0 and c_6 = 1. It is impossible: Lemma 3(c) applies with 2l = p-1 = 6 and START, so
     6 >= dim E_3 + 1 + dh_3 >= 7. I re-derived Lemma 3(c): pi_3 for the weight 1-t has pi_3(0) != 0, and the first
     entry of a column is P(0) under START.
   - **END only, neither, START only:** the dimension statements, FF, ROWS, TF and the forced repeated node are all
     re-derived. The details agree with the note: v_1 = -c_1^2/2; (rho_0)_6 = -d_6(1-c_6)^2/2; and in START only,
     c_2 = 0 forces a_21 = 0 and identical stages 1, 2.
   - `../../rkn/equality_cases.py 7 6` gives the dimension vectors stated in 2(c), and none for START and END [X]
     (the author's code; run once here).
4. **G_i6 [P].** The note's corrected statement holds: G_i6 is empty if F_i6, T_i6 and all E_kl are. A point of G_i6
   satisfies all linear conditions of order 7 (item 2) and has d_6 != 0 (item 1), so it lies in one of the three
   branches. The earlier wording of `../NOTES.md` 3.9 ("G_i6 is empty iff both F_i6 and T_i6 are") is indeed not
   right as stated, because an END-only point of G_i6 (c_i = c_6 = 1) lies in E_i6, not in F_i6 or T_i6.

## 2. Section 4(d), the kernel and Legendre relations [P + X]

- K_1 = 4(35t^3 - 45t^2 + 15t - 1) and K_0 = -4(35t^3 - 60t^2 + 30t - 4) are the reproducing kernels of P_3 at 1 and
  at 0 (solved from <t^a K> = x^a, a <= 3) [X].
  - Their roots are real, simple, and in (0, 1). Isolating intervals: (0, 1/3), (1/3, 1/2), (1/2, 1) for K_1, and
    (0, 1/2), (1/2, 2/3), (2/3, 1) for K_0 [X]. R0 = 1 - R1.
  - K_1(0) = -4, K_1(3) = 2336, K_1(1) = K_0(0) = 16 [X].
  - L3 = t^3 - 3t^2/2 + 3t/5 - 1/20 and L4 = t^4 - 2t^3 + 9t^2/7 - 2t/7 + 1/70. beta = 2/7 is forced by
    (L4 + beta L3)(0) = 0, and L4 + (2/7)L3 = -t K_0/140 [X].
- END only:
  - e_6 lies in ann(Fhat_3) = E_3: the dimensions are 5 and 1, and e_6 is orthogonal to Fhat_3 by Lemma 3(c).
  - Pairing with d C^a (a <= 3) gives P = d_6 K_1. Correct.
  - Fhat_3 = span{rho_1}: rho_0 = 0 and bhat = 0. Then Fhat_4 = Fhat_3 gives rho_1 C = mu rho_1 and
    rho_2 = lambda' rho_1. Correct.
  - Ehat_4 = Ehat_3 = ann(v): uniqueness at k = 4 is not available (2k = 8 > p), but it is not needed. Ehat_4 is
    orthogonal to F_2 = span{v}, ann(v) has dimension 5, and dim Ehat_3 = 5. Correct. (This relation is not used in
    4(f).)
- START only:
  - Ehat_3 = ann(u) (dimensions 5 and 5).
  - E_4 = E_3: E_4 is orthogonal to Fhat_2 = span{rho_0}.
  - e_1^T = d K_0(C) + gamma rho_0, and (L4 + beta L3)(c_k) = alpha u_k. All correct.
- Neither: the two relations are correct (not used for 4(f), 4(g)).

## 3. Section 4(e), the column lemma [P + X]

The identity (rho_m)_j = sum_{i>j} d_i c_i^m a_ij - d_j p_m(c_j) holds because A is strictly lower triangular. With
p_1 = (1-t)^2(2+t)/6 and p_2 = (1-t)^2(t^2+2t+3)/12 [X]:
- **First form:** x p_0 - p_1 = (1-t)^2(3x - 2 - t)/6 [X], so 3x = 2 + c_j.
- **Second form:** (p_1 - p_2)/(p_0 - p_1) = (1+t)/2 [X], so 2x = 1 + c_j. If only stage 6 follows, the conclusion is
  d_j (1-c_j)^3 = 0.

`collemma.py` eliminates the a_ij by a lex Groebner basis on a generic 6-stage tableau and gets exactly these
conclusions [X]:
- first form at j = 4 and j = 5: d_j (c_j - 1)^2 (3x - 2 - c_j);
- second form at j = 4 (stage 5 with node x) and at j = 3 (stages 4, 5 with node x): d_j (c_j - 1)^3 (2x - 1 - c_j);
- second form at j = 5: d_5 (c_5 - 1)^3.

Negative control: with only (rho_0)_j = (rho_1)_j = 0 in the second form, the elimination ideal is zero. The relation
rho_2 = lambda' rho_1 (from dh_3 = dh_4) is therefore essential.

**Correction (wording).** In the second form the note sets Y = d_6 a_6j. Y should be the sum of d_i a_ij over all
later stages with node 1. In every use in 4(f), stage 6 is the only stage with node 1 (nodes in T lie in R1, and
c_1 != 1), so nothing changes. The general version holds too: `collemma.py`, case with nodes (x, 1, 1).

## 4. Section 4(f): END only is empty [P + X]

Every step re-derived:
- **c_1 = 1.** For stages k with c_k != 1: v_k = 0, so K_1(c_k) = 0. The first such stage has (Ac)_k = (A1)_k, so
  c_k^2 (c_k - 3) = 0. Since K_1(0), K_1(3) != 0, such a stage cannot exist. Then all nodes are 1, against d c = 1/2.
  Correct.
- **c_1 != 1.**
  - 16 d_6 = 1, and the nodes of T lie in R1.
  - "T empty" is impossible: a rule with at most 3 distinct nodes cannot be exact to degree 6. Over C as well: the
    monic node polynomial would be orthogonal to P_3 and hence equal L_m, but <L_m t^m> != 0.
  - k0 = min T has c_k0^2 (c_k0 - 3c_1) = 0 and c_k0 != 0, because 0 is not in R1.
  - If c_1 were in R1, then r and 3r would both lie in R1, which is impossible: res(K_1/4(t), K_1/4(3t)) = 70336000
    [X]. **Minor correction:** 70336000 is the resultant of K_1/4. For K_1 itself it is 288096256000 = 4^6 x 70336000.
    It is nonzero either way. Second view [N]: min over r, r' in R1 of |3r - r'| = 0.1437.
  - The 5 points c_1, R1, 1 are distinct, so the weights are unique (Vandermonde) and equal the Radau IIA weights
    with weight 0 at c_1.
  - **Radau weights.** The note uses positivity and checks it at 30 digits [N]; only "nonzero" is needed. I made this
    exact: the weight at a root r of K_1 is N(r)/omega'(r) with N(r) = <(omega(t) - omega(r))/(t - r)>, and
    res(K_1, N) = 73530625/1728 != 0 [X] (`weights_exact.py`). The same holds for Radau IA. The weights at the
    endpoints are 1/16, and omega is orthogonal to P_2.
  - |T| is 3 or 4.
- **|T| = 3.**
  - The support of rho_1 is S1, the only class with >= 2 stages.
  - s != 5: stage 5 is alone in its class with d_5 != 0, and only stage 6 follows, so the second form gives a
    contradiction.
  - s = 5: c_2 = 3c_1, and j = 4 gives 2c_1 = 1 + c_4, i.e. 2c_2 = 3 + 3c_4. **Minor correction:** the contradiction
    also needs c_4 > -1/3, not only c_2 < 1. Both hold because c_2, c_4 lie in R1, a subset of (0, 1); then the left
    side is < 2 and the right side is > 3.
- **|T| = 4.** Exactly one pair shares a node r; it must carry the support of rho_1.
  - If 5 is not in the pair, j = 5 gives a contradiction.
  - Pair {k, 5} with k in {2, 3}: j = 4 gives 2r = 1 + c_4.
  - Pair {4, 5}: j = 3 gives 2r = 1 + c_3.
  - Both cases are excluded: res(K_1/4(t), 8 K_1/4((1+t)/2)) = 8792000 [X] (unscaled: 137375/8), and
    min |2r - 1 - r'| = 0.166 [N].
  - The pairs are exhausted: {2,3}, {2,4}, {3,4} (5 not in the pair), {2,5}, {3,5}, {4,5}.

In each application of the column lemma, the hypotheses hold: stage j is alone in its class, so d_j equals a nonzero
Radau weight; c_j is in R1, so c_j != 1; rho_0 = 0; and (rho_1)_j = (rho_2)_j = 0 off the support of rho_1.

## 5. Section 4(g): START only is empty [P + X]

Every step re-derived:
- Stages outside S2 have nodes in Z0 = {0} + R0, with (Ac)_k = c_k^3/6 and (Ac^2)_k = c_k^4/12. The latter uses
  nu_2 1 = (c_2/2) u.
- k* gives c_2 sigma = c^3/6 and c_2^2 sigma = c^4/12, so c_k* = 2c_2 (c_k* != 0 because K_0(0) != 0).
- c_2 in R0 is impossible: Radau IA has nonzero weights, so k* exists, and res(K_0/4(t), K_0/4(2t)) = 8792000 [X].
- So c_2 is not in Z0, and the 5 distinct points carry Radau IA with weight 0 at c_2.
- Stages 3..6 carry the three R0 nodes, and the fourth of them falls into exactly one of three cases.
  - (a) It is in S2. Then S6 = {2, 6}. j = 5 gives 3c_6 = 2 + c_5 with c_6 = c_2 = c_3/2 < 1/2, which is impossible.
  - (b) It has node 0. Then S6 = {1, 6} and c_6 = 0, so c_5 = -2, which is impossible.
  - (c) It repeats an R0 node. Then S6 = {k, 6}, and j = 5 (k != 5) or j = 4 (k = 5) gives 3r = 2 + r'. This is
    excluded: res(K_0/4(t), K_0/4(3t - 2)) = -70336000 [X], and min |3r - 2 - r'| = 0.144 [N].
- The hypotheses of the column lemma hold in each case: stage j is a singleton R0 class, so d_j != 0 and c_j != 1;
  and j is outside S6, so (rho_0)_j = (rho_1)_j = 0.

## 6. What the proofs establish: E_ij and T_i6 over C [P]

- **E_ij.** Take a point of E_ij over C. It satisfies all linear conditions of order 7 (item 2 of Section 1) and has
  d_6 != 0 (item 1), so it is a 6-stage method of order 7 for linear problems. It has c_6 = 1, hence END. c_1 = 0 would
  give "both", which is impossible, so the point is in END only, which 4(f) excludes.
- **T_i6.** A point of T_i6 has c_1 = 0. c_6 = 1 would give "both", so the point is in START only. (c_2 = 0 is
  excluded by merging stages 1 and 2 and Theorem 2; T_i6 contains TF, which was derived assuming c_2 != 0, but any
  point has c_2 != 0 anyway.) Section 4(g) excludes it.
- So all 20 systems are empty over C [P + X]. Nothing in the argument depends on the field beyond characteristic 0,
  plus comparisons between explicit real algebraic numbers. The literal polynomial systems as generated by `gen7.py`
  or `gen_ms.py` were not compared with these definitions here (Section 3 of the note does that).

## 7. Tests of the lemmas on known methods (positive and negative controls) [N, 80 digits]

`dims.py` (own implementation of the spaces E_l, F_l, Ehat_k, Fhat_k, `rknlin.py`) gives the dimension vectors below.
The linear-condition residual is <= 1e-30 for every method except Hairer 1977 Table 6, whose printed digits give 6e-21.

| method | p, n | START/END | d_0.. | dh_0.. |
|---|---|---|---|---|
| Nystrom o5 | 5, 4 | both | 0 0 0 1 2 | 0 0 0 1 2 |
| `s4_p5_fulllm_11_38` | 5, 4 | END only (c_4 = 1 - 4e-16) | 0 0 1 2 3 | 0 0 0 1 2 |
| q14, q12 | 6, 5 | both | 0 0 0 1 2 3 | 0 0 0 1 2 3 |
| DEP 1987a | 6, 6 | both | 0 0 0 1 2 3 | 0 0 1 2 3 4 |
| Hairer 1977 Table 6 | 7, 7 | both | 0 0 0 1 2 4 5 | 0 0 0 1 3 4 5 |
| `s7_p7_fulllm_81_5171` | 7, 7 | START only | 0 0 0 1 2 4 5 | 0 0 1 2 4 5 6 |
| Hairer Table 7, DEP 1987b | 8, 8 | both | 0 0 0 1 1 3 5 6 | 0 0 0 1 2 4 5 6 |

(For `s4_p5` and `s7_p7` the tolerance 1e-25 classifies c_4 = 1 - 4e-16 and c_1 ~ 1e-16 as not exactly 1 and 0; the
dimensions show END only and START only respectively.)

Controls (`tests_methods.py`):
- **Positive control of the mechanism of 4(d) and 4(f) in a nearby setting** (p = 5, n = 4, END only, `s4_p5`). The
  same argument with l = 2 predicts:
  - e_4 = d_4 K^(2)_1(C)1 + alpha v, where K^(2)_1 = 30t^2 - 24t + 3 is the reproducing kernel of P_2 at 1, with
    roots (4 -+ sqrt 6)/10;
  - v supported on the class of c_1;
  - the other nodes are the Radau IIA nodes;
  - weight 0 at c_1.

  All of this is observed: v = (-0.38, ~1e-32, ~1e-33, ~1e-31); c_2, c_3 = 0.6449.., 0.1550.. (Radau IIA);
  e_4 - d_4 K(C)1 = (-0.544, 4e-16, -1e-16, -2e-15) is in span{v}; d_1 = 9e-47. The step c_k0 = 3c_1 needs
  F_3 = F_2 (d_3 = d_2 = 1), and it fails here as it should: d_3 = 2, c_2 = 0.645, 3c_1 = 2.62.
  - Here (rho_1)_3 = 0.038 != 0, which is consistent with the column lemma: (rho_0)_3 = 0, and only stage 4 (node 1)
    follows.
- **Negative controls for the cubic kernel relation.**
  - q14 (order 6): e_5 is in E_3, but e_5 - d_5 K_1(C)1 is not in F_3. At order 6, P is fixed only up to a
    multiple of the degree-3 orthogonal polynomial, so the relation must fail.
  - Hairer Table 6 (7 stages, START and END): e_7 is not in E_3, as Lemma 3(c) requires.
- **Negative controls at 7 stages.**
  - Hairer's Table 6 method lies in the branch "both", which is impossible at 6 stages; its count is tight,
    7 = 5 + 1 + 1.
  - At its column 6 (node 0.8825, alone, only stage 7 with node 1 follows): rho_0 = 8e-23 (zero), but
    rho_1 = 5e-5 and rho_2 = 1e-4. So the column lemma's hypotheses fail there, as they must for an existing method.
  - rho_2 is not in span{rho_1} (dh_4 = 3). The relation rho_2 = lambda' rho_1 that 4(f) uses is specific to
    dh_3 = dh_4 = 1.
  - The numerical 7-stage START-only method has nodes that are not Radau IA (E_4 != E_3: dims 6 vs 5), so the
    conclusion of 4(g) fails at 7 stages, as it should.

## 8. Corrections (all minor, none affects a result)

1. 4(e): in the second form, Y = sum of d_i a_ij over all later stages with node 1. As written, Y = d_6 a_6j is
   correct only when stage 6 is the only such stage, which is the case in every use.
2. 4(f), case |T| = 3, s = 5: "impossible since c_2 < 1" should read "since c_2 < 1 and c_4 > 0 (both in R1, a subset
   of (0, 1))".
3. 4 (intro and (f)): "res(K_1(t), K_1(3t)) = 70336000" is the resultant of K_1/4 (as in `check_hand.py`). For
   K_1 = 4(...) it is 288096256000. Likewise, "8792000 after scaling" is for 8 K_1/4((1+t)/2).
4. 4 (intro): the positivity of the Radau weights is labeled [N] (30 digits). Only nonzero weights are needed, and this
   is now exact [X] (`weights_exact.py`: res(K, N) = +-73530625/1728).
5. Suggested addition to 4 (or 2(c)): one sentence saying why a point of the *systems* E_ij, T_i6 lies in the
   corresponding *branch* (Section 6 above). As written, 4(f)/(g) speak of the branches, and Section 1 then says the
   systems are covered; the link is immediate but is not stated.

## 9. Files (this folder) and reproduction

All scripts are run from this folder, e.g. `python3 identities.py`. Logs are in `*.log`.
- `identities.py` / `identities.log`: L3, L4, K_1, K_0, their roots and Radau weights, p_m and the differences
  p_0 - p_1 and p_1 - p_2, the column-lemma identities, beta = 2/7, the factorization, the four resultants, numerical
  root distances, and resultant controls (expected 0).
- `weights_exact.py` / `.log`: exact nonvanishing of the Radau IIA/IA weights.
- `collemma.py` / `.log`: column lemma by elimination on a generic tableau, with a negative control.
- `rknlin.py`: own implementation of the word spaces (mpmath, 80 digits).
- `dims.py` / `.log`: dimension vectors of known methods.
- `tests_methods.py` / `.log`: controls of Section 7.

Not checked: Section 4(h) (neither), Section 5 (certificates), Section 6 (modular runs), the inputs of `gen7.py`.
