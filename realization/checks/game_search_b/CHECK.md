# Independent check B of `realization/game_search/NOTES.md`

Date: 2026-12-11. Checker B (one AI agent). Not peer reviewed. All computations on the workstation
(`~/rk_chk_game_b/`, cores 4 and 6, one single-threaded process per core, memory caps 4-12 GB; the
longest job took a few minutes). Labels: [P] proved (short argument here), [X] exact over Q or a number
field, [M] exact modulo the prime P = 2147483579 (a statement about a system over F_P, not over the reals),
[N] numerical, [H] hypothesis.

**Verdict: holds with corrections.** Every stored system that I tested satisfies the conditions it is
said to satisfy. The corrections, all minor, are listed in Section 6. The most useful one: the claim that the
joined counts improve nothing at orders up to 32 is wrong at order 32 (111 stages, against 118 for the best
known method).

## 0. What was checked, and how

The verifier `verify_b.py` was written from the definitions only (`../../growth_measure/NOTES.md`
Section 1, `../../superlinear/PROOF.md` "Setting", Lemma 1 of `../../quadratic/lower/NOTES.md`), before I read any
code in `../../game_search/`. It reads the stored (nodes c, A, eta) and nothing else. It does not use the move log, the
functionals or the claimed orders.

- *Structure:* A strictly lower triangular; A eta = C eta exactly, C = diag(c).
- *Closure:* V_j = span{(w(A,C) eta, w(J,t)1) : |w| <= j} in K^n x P_j, built as V_0 = span{(eta, 1)} and
  V_j = V_(j-1) + (A x J) V_(j-1) + (C x t) V_(j-1). Admissible at j iff rank V_j = rank of its vector part
  (no pair (0, p) with p != 0). dim E_j = rank of the vector part, d_j = dim E_j - (j+1).
- *End condition and stage count:* admissible at k (this is U_k = 0, by the Fact of `../../quadratic/lower/NOTES.md`)
  and dim E_k = n = number of stages claimed.
- *Orders (d-profile):* F_j = {x : (x, 0) in V_j}. A row has order j iff it is orthogonal to F_j, so
  dim R_j(m) = m - rank(F_j restricted to stages 1..m). The order h_m of stage m is the largest j with
  dim R_j(m) - dim R_j(m-1) = 1 (I also check that these j form an interval {0..h_m}). Then I check that the
  stored orders equal the h_m and that d_j = #{m : h_m < j} for all j.
- *Fields:* F_P with FLINT's `nmod_mat`. Over Q and over K = Q[x]/(g) I use the regular representation: every
  K-vector is written in the Q-basis 1, x, x^2, every K-linear map becomes a rational matrix, and V_j is replaced by
  its Q-span (K-stable, since it starts from x^i (eta, 1) and the maps commute with multiplication by x). All
  Q-dimensions are then 3 times the K-dimensions (asserted). Parsing of the stored number-field elements and the
  products modulo g are my own code (Python `Fraction`); only rank and rref of rational matrices use FLINT's `fmpq_mat`.
- *Negative controls* (`controls.py`, `logs/controls.log`): four perturbed systems (an entry of A changed and the
  node re-solved so that A eta = C eta still holds; mod P and over Q) are all rejected as inadmissible, and the
  17-stage system at k = 7 is (correctly) not admissible at k = 8.

## 1. The stored systems over F_P [M]

All 35 stored systems modulo P pass every test above, including the orders (`logs/verify_modp.log`):

| k | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 16 | 18 | 20 | 24 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| best stored, stages = dim E_k [M] | 8 | 11 | 14 | 17 | 21 | 25 | 29 | 34 | 39 | 46 | 50 | 61 | 73 | 87 | 114 |
| file | s4 | s5 | s6 | s7 | s8 | s9 | s10 | w11 | w12 | w13 | mac14 | mac16 | mac18 | mac20 | mac24 |

The other files agree with the notes as well: plain beam s11..s24 = 35, 40, 52, 66, 80, 96, 134; rational mode
r4..r12 = 8, 11, 14, 18, 22, 26, 31, 36, 43; mac12 = 40; seed12 = 43, seed20 = 98. The d-sequences printed in the
notes for k = 10 and k = 20 agree with the recomputed ones. `mac24.json` (114 stages at k = 24) was not in the
repository; I copied it from `~/rk_gamesearch/res/` (the run listed as still going in Section 9 of the notes).

## 2. Exact systems over Q and over the cubic fields [X]

`logs/verify_q_part1.log`, `logs/verify_q_big.log`, `logs/verify_qr11.log`:

- Over Q: q4, q5, q6 (8, 11, 14 stages at k = 4, 5, 6) and the rational-mode replays qr4..qr11 (8, 11, 14, 18,
  22, 26, 31, 36 stages at k = 4..11) are admissible at k with dim E_k = n, A eta = C eta, all nodes rational. (For
  qr9..qr11 the orders were not recomputed; heights up to 71 000 bits in A at k = 10.) The notes list the
  rational-mode results only up to k = 10 (31); qr11 (36 at k = 11) is also exact.
- **k = 7, 17 stages, over K = Q[x]/(g), g = 256483885003x^3 + 33271160180x^2 - 382165844x - 55246464**
  (`qnf7.json`; `qnf7_test.json` is the same system): admissible at 7, dim E_7 = 17, A eta = C eta, orders as stored,
  d = (0,0,1,2,3,5,7,9). Nodes: stages 10, 11 (1-based) have node x, stage 12 a node of degree 2 in x, all others rational.
- **k = 8, 21 stages, over Q[x]/(83189987195x^3 + 10823601004x^2 - 117365068x - 17762256)** (`qnf8.json`): admissible
  at 8, dim E_8 = 21, A eta = C eta, orders as stored, d = (0,0,1,2,3,5,7,9,12).
- Both cubics are irreducible over Q (FLINT factorization) and have positive discriminant, so three real roots;
  ball arithmetic gives -0.12824, -0.04173, 0.04025 and -0.12811, -0.04184, 0.03984, as stated.
- [P] A field embedding K -> R is an injective ring homomorphism, so it preserves every rank and every equation
  checked. Hence each real root gives a real system: **N(7) <= 17 and N(8) <= 21 hold over the reals.**

So exact (characteristic 0, real) upper bounds: N(k) <= 8, 11, 14, 17, 21, 26, 31, 36 for k = 4..11. Everything
else (25 at k = 9, 29 at k = 10, 34, 39, 46, 50, 61, 73, 87, 114) holds only modulo P.

## 3. The joining argument and S_lin at orders 32-50

**Statement used.** Corollary 3(a) of `../../quadratic/construct/NOTES.md`: S(e+e'+2) <= m(e) + m(e') for systems
(A, C, z, b) with Az = Cz; for ordinary tableaux also all z_s != 0 (or a repair).
Theorem 2 there is written for (A1, C1, 1) and (At, Ct, 1). [P] Its proof works unchanged for general z: part (a)
uses phi(w z1) = w^, and (1) for the second system follows from admissibility of (At, Ct, zt) by transposition,
reversal of the stages and t -> 1 - t, with b2 = the reversed zt and no condition At zt = Ct zt. So the stored
systems (whose eta is not 1) may be used, and the first system needs A eta = C eta, which holds for all of them.

**Direct test** (`join_b.py`, my implementation of the construction of Theorem 2, modulo P). It computes phi from the
first system, checks directly that the rows b2 u(A2,C2) of the reflected second system have consistent row
polynomials (J* = integral from t to 1) up to length e', solves for y(q), builds L', diagonalizes C' by
s -> s + Wx, and then tests the caterpillar conditions b w(A,C) z = <w(J,t)1> for **all** words of length <= p-1
through the closure of the pairs (w z, w^) up to length p. Then it removes zero entries of z: if z_s = 0 and an earlier
stage q has the same node and z_q != 0, the similarity I + E_sq (no extra stage; it keeps A strictly lower
triangular and C diagonal); otherwise it inserts one unused stage with that node first. In every case the conditions
hold up to length p-1 and fail at length p, and the final z has no zero entry, so after D = diag(1/z) these are
ordinary tableaux with c = A1 (all modulo P) (`logs/joins.log`, `logs/joins3.log`):

| order p | systems joined (first + second) | stages, ordinary tableau [M] | joined pipelines [Q, `check_table.log`] | best known method of order p [Q, `stage_bounds.md`] |
|---|---|---|---|---|
| 32 | mac14 + mac16 (or mac16 + mac14) | **111** | 130 | 118 (numerical) |
| 34 | mac16 + mac16 | 122 | 142 | none |
| 35 | mac20 + w13 | 133 | 149 | none |
| 36 | mac18 + mac16 | 134 | 156 | none |
| 38 | mac18 + mac18 | 146 | 170 | none |
| 40 | mac20 + mac18 | **160** | **184** | none |
| 42 | mac20 + mac20 | 175 (174 with a zero z_s) | 198 | none |
| 50 | mac24 + mac24 | 228 | 258 | none |

- The author's S_lin values (122, 134, 146, 160, 174 at orders 34-42) agree with min_(e+e'=p-2) N(e) + N(e').
- **Order of the two parts matters for ordinary tableaux.** mac18 + mac20 gives 160 stages with four zero z_s; three are
  repaired by earlier stages with the same node, but one (the reflection of mac20's second node-0 stage) is not, and my
  repair adds a stage (161). mac20 + mac18 gives 160 with no extra stage. At order 42 (mac20 + mac20) I got 175 for an
  ordinary tableau; the sharing of a node with the first part (the notes' remark) failed in my attempt because the
  other node-0 stage of mac20 is coupled to the first part. So for ordinary tableaux: 174 at order 42 is not shown; 175 is [M].
- Other orders from the same N-values (not tested by joining): 89, 95, 100, 107 at orders 28-31 (best methods: 88, 94,
  100, 107, numerical) and 119 at order 33.
- **All of this holds modulo P only.** Theorem 2 needs the two systems over a field of characteristic 0 (over R for a
  real method). The systems at k >= 9 with these counts exist modulo P; their special nodes are roots modulo P of
  polynomials whose roots over Q lie in unknown extensions, so a real lift is not guaranteed by anything shown here.
  `stage_bounds.md` (line 60: "24, 61 and 184 stages at orders 12, 20 and 40") is therefore not contradicted yet;
  160 at order 40 is a [M] result that needs the lift of mac18 and mac20 (or of other systems with these counts) to R.

## 4. The pattern N(k) = k + 1 + sum_(j<k) ceil(j/3) for k <= 12

The formula gives 8, 11, 14, 17, 21, 25, 29, 34, 39 at k = 4..12, and the stored systems reach exactly these
values (Section 1) [M]; at k = 4..7 also over Q or R [X]. So the numbers stated in the notes are confirmed as upper bounds.
The stored d-sequences at k = 4..12 have exactly the formula's numbers of stages per order, 1,1,1,2,2,2,3,3,3,4,4.

**Own search** (`search_b.py`, my implementation of the row model of Lemma A with chain moves m <= 3 at fresh,
repeated and special nodes, where special nodes are the roots in F_P of det(L E(y) R) for the chain conditions E(y);
greedy extension of the last stage of a chain; beam over the number of stages, score = sum_j u_j). It is
independent code but the same family of moves as the author's (I implemented the chain conditions from Lemma A and
found the author's X_m(y) condition to be the same). Each result was checked by `verify_b.py` (`logs/verify_mine_all.log`):

| k | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 |
|---|---|---|---|---|---|---|---|---|---|
| formula | 8 | 11 | 14 | 17 | 21 | 25 | 29 | 34 | 39 |
| my search, best [M] | 8 | 11 | 14 | 17 | 21 | 25 | 30 | 35 | 40 |
| beam widths / seeds tried | 20 | 20 | 20 | 20, 300 | 20, 60 (2 seeds), 300 | 20, 60, 200 | 20, 40, 150 | 20, 40 | 20, 40 |

**No play better than the formula was found.** My search reproduces the opening (the special chain(y, 2, 3)) and the
values at k <= 9; it is weaker at k = 10-12. Neither search is exhaustive; the true N(k) is known only where the
quoted lower bounds apply (below).

**Lower bounds.** N(k) >= k + 1 + d_k with d_k >= 3, 5, 7, 9, 11 at k = 4..8 is proved for methods of order p with
2k <= p (and k <= p - 5 for the growth by two, `lem:two` of `writeup/proof/short_proofs.tex`). Whether it holds for every
system admissible at k is not settled in the notes, and I did not settle it. A possible route, not checked: by Theorem 2
any system admissible at e, joined with any system admissible at e' >= e, is the first part of a generalized tableau of
order e+e'+2 whose spaces E_j, F_j for j <= e are those of the first system (part (a) of the proof). Then the method bounds
apply if the lemmas of `short_proofs.tex` do not use the minimality of the number of stages, which is assumed in its
setting. If that holds, N(7) = 17 over R and N(8) is 20 or 21.

## 5. Other statements of the notes

- Plain pipeline N1(k) = 25, 29, 33, 37, 46, 51, 61, 77 (k = 7, 8, 9, 10, 11, 12, 14, 16) and 89, 101 (k = 18, 20):
  recomputed from the formula of Theorem 1, correct.
- Formula values 91 (k = 20) and 175 (k = 29) against 99 and 169 for the pipeline: correct. The heuristic counts
  k^2/6, 0.943 k^(3/2) (value m held for m orders) and 0.67 k^(3/2) (held for 2m orders): correct to leading order.
- Heights: 426 bits in A at k = 8 (qr8) is correct; at k = 9 the maximum is 10 877 bits, at k = 10 71 134 bits.
- Lifting argument for the cubic fields (embedding into R): correct [P].

## 6. Problems found (corrections)

1. **Section 6, "At orders <= 32 these do not improve anything": wrong at order 32.** N(14) + N(16) = 50 + 61 = 111 < 118
   (the best known method of order 32, numerical, `stage_bounds.md`); joined pipelines give 130. I built the joined
   111-stage system modulo P and checked all caterpillar conditions of order 32 directly, with all z_s != 0 (Section 3).
   Like the other joined counts, it is [M] and needs real lifts of mac14 and mac16. At orders 28-31 the joined counts
   (89, 95, 100, 107) do not improve the known methods (88, 94, 100, 107); at order 33 (119) no method is recorded.
2. **Section 5, per-order counts at k = 20.** The notes say the numbers of stages of order j = 1..19 are
   "1,1,1,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,5"; these sum to 62, not d_20 = 66. From the stored d-sequence (which is
   correct) they are **1,1,1,2,2,3,3,3,3,4,4,4,4,5,5,5,5,5,6**. The conclusion drawn there (a value m is held for
   more than m orders) is unchanged.
3. **Section 4, "It fails in the searches from k = 13 on".** At k = 14 the macro beam gives 50, equal to the formula, and
   from k = 16 on the macro systems are **below** the formula (61 < 62, 73 < 76, 87 < 91, and 114 < 125 at k = 24,
   `mac24.json`, verified here [M]). So the formula is not a lower bound for the searches beyond k = 13 in either direction;
   only k = 13 (46 against 44) is above it.
4. **Ordinary tableaux at order 42.** S_lin(42) <= 174 holds for systems (A, C, z, b); for an ordinary tableau my
   construction needed one more stage (175), see Section 3. At order 40 the count 160 holds for an ordinary tableau
   [M] if mac20 is the first part; with mac18 first, one z_s = 0 is not removable by an earlier stage with the same node.
5. **Table of Section 3:** the rational-mode replay at k = 11 (36 stages, `qr11.json`) is exact over Q [X] but the
   row "rational mode, rebuilt and verified over Q" stops at k = 10. Not an error, an omission.
6. The status line of the notes still lists runs "still going"; `mac24.json` (114 at k = 24) has finished and is not in the
   repository or in the notes.

Nothing in the notes is wrong in a way that affects a stated count.

## 7. What is exact and what holds only modulo P

- [X] (over Q, or over a real cubic field and hence over R): N(k) <= 8, 11, 14 (k = 4, 5, 6), 17 (k = 7), 21 (k = 8),
  26 (k = 9), 31 (k = 10), 36 (k = 11).
- [M] only: N(9) <= 25, N(10) <= 29, N(11) <= 34, N(12) <= 39, N(13) <= 46, N(14) <= 50, N(16) <= 61, N(18) <= 73,
  N(20) <= 87, N(24) <= 114; the formula for k = 9..12; all joined counts at orders 32-50 (111, 122, 133, 134, 146,
  160, 175 or 174, 228), including **160 at order 40**, which beats 184 (`stage_bounds.md`) only modulo P.
- [P] (short arguments here): Theorem 2 / Corollary 3(a) hold for systems with general z (Section 3); embeddings of the
  cubic fields give real systems; the z-repair by similarity I + E_sq with c_q = c_s, q < s.

No paper was needed for this check.

## 8. Files

In this folder (copies; the workstation folder `~/rk_chk_game_b/` also holds the input data):
- `verify_b.py`: the verifier (Section 0); `python verify_b.py [--no-orders] file.json ...`.
- `controls.py`: negative controls, field polynomials, zero entries of eta (`logs/controls.log`).
- `join_b.py`: Theorem 2 modulo P, z-repair and order test; `python join_b.py first.json second.json [h2 [j]]`
  (`logs/joins.log`, `logs/joins3.log`; `logs/joins2.log` is the failed attempt to share a node with the first part).
- `search_b.py`: own beam search; `python search_b.py k B seed out.json`; results in `mine/`, logs `logs/search*.log`.
- `logs/verify_modp.log` (35 systems modulo P), `logs/verify_q_part1.log`, `logs/verify_q_big.log` (qr9, qr10; it ends with a
  parse error on qr11, whose field entry is the string "Q", fixed and rerun in `logs/verify_qr11.log`), `logs/verify_mine_all.log`.
- `pids.txt`: the jobs I launched (all finished).
