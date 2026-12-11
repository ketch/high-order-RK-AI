# Check A of `realization/rkn/bounds/NOTES.md` (Lemma G and the bound S_RKN(p) >= floor((3p-11)/2))

Checker A, 2026-12-11. Line-by-line check of the proof of Lemma G (NOTES.md, Sections 1-3, 180 lines, as of this date),
of the count (Section 4, `count_G.py`, `table_G.txt`), and tests of Lemma G on actual tableaux. Read for context:
`realization/rkn/NOTES.md` (Sections 3.1-3.6, Lemma 6), `realization/checks/rkn_a/CHECK.md`, `rkn_b/CHECK.md`,
FINDINGS 180, and `lem:min`, `lem:onestep`, `lem:two` in `writeup/proof/short_proofs.tex` (read only).
Labels: [P] proved (checked by hand here), [X] exact computation over Q, [M] modulo a prime, [N] numerical, [H] hypothesis.

Notation as in NOTES.md: A = abar (strictly lower triangular), C = diag(c), (A, C, eta, d, b) a generalized tableau,
nu_j = A C^j - C^(j+2)/((j+1)(j+2)), F_l, Fhat_l, d_l = dim F_l, dh_l = dim Fhat_l, H' = span{w eta : |w| >= 1},
j0 = [START] for columns and [END] for rows, M(r)_j = r C^j eta / j!. "Spanning" = the columns w eta span K^n and the
rows d w, b w span the row space. "Increment at k" = d_(k+2) - d_k.

## Verdict

**Holds.** Lemma G is correct as stated, for j0 + 3 <= k <= p - 4, for columns and rows [P]. The bound
S_RKN(p) >= floor((3p-11)/2) for 11 <= p <= 100 follows from Lemmas 1-3 and Lemma G; my independent recount gives the
same table for p = 3..100 [X, the count]. I found no error in the mathematics. Remarks (none affects a result):

1. *Generalized tableau, type 2 wording.* In the type-2 brackets of facts (a), (c), (d) the dual column is called "the
   original column 1" and "the original columns 1 and C1". For a generalized tableau these are eta and C eta (the
   proofs are right with eta; with eta = 1 they are literally right for methods). Also, "end at m+1", "c_(m+2)" etc.
   count *relevant* stages (under START the (m+2)-th relevant stage is stage m+3); saying so once would help.
2. *The tableau hypotheses actually used.* The proof uses minimality only through spanning (fact (a); Lemmas 2 and 3
   also need only the spanning properties: eta_1 != 0 from column spanning, and "d_n != 0" and "stage n can be deleted"
   from row spanning). So Lemma G holds for
   every generalized tableau with both spanning properties, after the normalization of Section 1 [P]. This is what my
   tests use (Section 6), and it is worth stating, because it makes the lemma testable on methods that are not known to
   be minimal.
3. *Section 5, item 1 ("Lemma G at k = j0+1 is false in general").* Confirmed in the sense of remark 2: Hairer's
   order-10 method satisfies both spanning properties (11 = dim U = dim of the row space) and START, and has d_2 = 0,
   d_4 = 1 [N]; the exact 8-stage order-8 methods of Hairer 1977 and DEP 1987b do the same (d_2 = 0, d_4 = 1, spanning,
   START) [M, two primes]. Whether a *minimal* generalized tableau can violate it at k = j0+1 is not shown, because
   none of these methods is known to have the fewest stages (S_RKN(8) in {7, 8}, S_RKN(10) in {9, 10, 11}). Suggested
   wording: "the hypotheses used in the proof do not give it at k = j0+1".
4. *Section 0, "Lemma G is larger for all p up to about 160".* Comparing my Lemma-G count (no Theorem 3) with
   `../count_superlinear.py` (Lemma 1 + Theorem 3, the checked count): the Lemma-G count is strictly larger for
   11 <= p <= 176; the first p where Theorem 3 alone reaches it is p = 177 (260 against 263) [X]. "About 160" is an
   understatement, not an error.
5. *Theorem 3 and the count.* `count_G.py` also uses Theorem 3 with the START/END extension of its range, which (as the
   notes say) is not part of Theorem 3 as checked. For p <= 107 this makes no difference: `count_G.bound(p)` with and
   without Theorem 3 agree for 3 <= p <= 107 [X]. So the stated range 11 <= p <= 100 rests on Lemmas 1-3 and Lemma G
   only. (From p = 108 on the extension matters, e.g. 157 against 156 at p = 108.)

## 1. Setting (NOTES Section 1)

- *Generalized tableau, minimal n, s >= n* [P]: as in `lem:min`; no condition A eta = C eta is needed for RKN.
- *Reduction to F_l* [P]: rightmost-A reduction w = u A C^j gives w eta = u nu_j eta + u C^(j+2) eta/((j+1)(j+2)), with
  deg(u C^(j+2)) = deg w and polynomial u(J^2, t) t^(j+2)/((j+1)(j+2)) = Q_w; induction on the number of A's. Type 2:
  w beta = w C eta + w delta, delta = bhat in Fhat_1. Only "column = Q(C) eta + element of F_l" is used, never uniqueness.
- *(M-A)* [P]: r A C^j eta = r C^(j+2) eta/((j+1)(j+2)) + r nu_j eta, and nu_j eta is in F_(j+2), contained in F_(k+2)
  for j <= k. Under START, C^j eta and A C^j eta lie in H' for j >= 1, so the identity holds for functionals on H'.
- *Row identities* r C = x r give (j+1) M(r)_(j+1) = x M(r)_j for all j (no order condition used) [P].
- *Spanning* [P]: columns: an A, C-invariant subspace U containing eta has a basis of C-eigenvectors with distinct first
  nonzero indices, in which A is strictly lower triangular; (A_m, C_m, eta_m, d P, b P) is a smaller generalized
  tableau. Rows: the same from the right (distinct last indices), d = d'L, b = b'L, eta' = L eta. Both as in `lem:min`.
- *Normalization* [P]. Columns: K^n = H' + K eta, and A H', C H' lie in H', so H' is K^n or a hyperplane. If a
  hyperplane with annihilator u0: u0 C and u0 A vanish on H' and on eta (C eta, A eta are in H'), so u0 C = u0 A = 0;
  u0 is supported on node-0 stages. T = identity with row i0 replaced by (e_i0 - sum_(i != i0) u0_i e_i)/u0_i0
  (i0 = last index of the support) is lower triangular with nonzero diagonal, and T C = C T (row i0 of both products is
  zero, since T mixes only node-0 stages). I checked u0 T = e_i0^T. (T^-1 A T, T^-1 eta, dT, bT) has the same word values,
  A' = T^-1 A T is strictly lower triangular, and e_i0^T A' = u0 A T = 0; so stage i0 has a zero row of A' and node 0
  and can be moved to the front (the permuted A' stays strictly lower triangular, because column i0 has nonzero entries
  only below row i0). Conversely, c_1 = 0 always gives H' in {x_1 = 0}, hence H' = {x_1 = 0}. So after normalization
  START (c_1 = 0) holds iff H' != K^n. Rows: some x != 0 with Ax = 0, Cx = x, bx = 0 exists iff the rows
  d w(A, I-C) (|w| >= 1) and b w do not span (they all kill such x; conversely an x killed by all of them has
  r A x = 0 and r (I-C) x = 0 for every row r, so Ax = 0, Cx = x by row spanning, and bx = 0). T = identity with column
  i0 replaced by x (i0 = first index of the support of x) is lower triangular, commutes with C, and makes column i0 of A'
  and entry i0 of b' zero; stage i0 moves to the end: c_n = 1, b_n = 0. The two normalizations touch disjoint sets of
  stages (nodes 0 and 1) and can be made together. The normalized tableau is again minimal and generalized.
  One point to note: H'hat must be defined with the letters A and I - C (the reflected C), not A and C (d C e_n = d_n
  != 0); the notes do this implicitly through the reflection C -> I - C. My test code uses I - C.

## 2. The four facts (NOTES Section 2) [P]

- (a) Columns: for y in F_k with Ay = 0, Cy = x y, every d w y and b w y is x^a d y, x^a b y or 0; d y = 0 (k <= p-1)
  and b y = 0 (k <= p-2); row spanning gives y = 0. Type 2: y in Fhat_k with yA = 0, yC = xy; y w eta is a multiple of
  y eta = 0 (k <= p-1) or 0; column spanning. Correct (with eta in place of "1", remark 1).
- (b) Correct, including the case x = 0 (u C = 0 on the relevant stages, and u(C eta) only involves relevant stages) and
  the use of nu_0 eta in F_2 to get u(A eta) = 0 although eta is not in H' under START. Type 2: delta in F_1 gives
  u(beta) = u(C eta) = 0, and every w beta is covered.
- (c) Correct: d C^l eta = 1/(l+1) != 0, d orthogonal to F_k for k <= p-1. Type 2: pairing with eta gives
  <(1-t)^l> = 1/(l+1).
- (d) Correct: d, dC are orthogonal to F_(k+2) for k + 3 <= p - 1; on H' they are independent because
  x/(j+1) + y/(j+2) = 0 for j = j0, j0+1 forces x = y = 0 ((j+2)^2 != (j+1)(j+3)); this needs d C^(j0+2) eta, i.e.
  j0 + 2 <= p - 1. Type 2 with eta, C eta: d (I-C)^j applied to them gives 1/(j+1) and 1/((j+1)(j+2)), again
  independent for two consecutive j.

## 3. Proof of Lemma G (NOTES Section 3) [P]

**Step 0.** Correct and the same as `lem:onestep` with A of degree two: Ay in F_(k+2), (C - c_tau) y in F_(k+1); (a)
at k <= p-2 gives a new pivot tau' > tau; F_k is in F_(k+2) and both have the same pivots before tau', so W (rows on
relevant stages before tau' orthogonal to F_k) is orthogonal to F_(k+2), W A and W C are orthogonal to F_k (A F_k in
F_(k+2), C F_k in F_(k+1)) and stay before tau'; the row of W with earliest end has uA = 0, u(C - c_i) = 0 and is 0 by
(b) (F_3 in F_k since k >= 3). The consequences (restriction bijective onto the first m and m+1 relevant stages;
annihilator dimensions i and i - 1) follow. (1) is right: rows orthogonal to F_k vanishing after the (m+1)-th relevant
stage form the line spanned by r_1. r_2, r_3 exist by (d) (dimension >= 2 needs k <= p-4). F_k != 0 because
d_3 >= d_1 + 1 = 1 (Lemma 1) and k >= 3.

**Step 1.** Correct. y_l = C^l eta - f_l lies in E_k, vanishes on the first m relevant stages and (l >= 1) at stage 1
under START, which is needed so that A y_l and C^2 y_l vanish on the first m+1 relevant stages. l! a_l = (r_1)_(m+1)
(y_l)_(m+1). z = (l+1)(l+2) nu_l eta - (l+1)(l+2) A f_l + C^2 f_l is in F_(k+2) for l <= k; f_(l+1) - C f_l is in
F_(k+1); at the first nonzero entry i of y_(l+1), (A y_(l+1))_i = 0 forces c_i = 0, and then (y_(l+1))_i =
c_i (y_l)_i = 0. The step A y_(l+1) = C^2 y_(l+1)/((l+2)(l+3)) uses a_(l+1) = 0 and l+1 <= k. Conclusion: no two
consecutive zeros among a_(j0), ..., a_k; Case II uses the pair (j0+1, j0+2) (needs k >= j0+2) and Case I the pair
(j0, j0+1).

**Step 2.** F_k in F_(k+1) in F_(k+2) with dimensions m, ?, m+1 gives the two cases.

*Case II* (F_(k+1) = F_k). r_1 C is orthogonal to F_k and r_1 (C - c_(m+1)) vanishes after the m-th relevant stage, so it
is 0. a_j = xi_1^j/j! up to a nonzero factor (xi_1 = 0 or a_(j0) = 0 would give a_(j0+1) = a_(j0+2) = 0). The
equations used: b_(j+2) = alpha a_j from (M-A) for j0 <= j <= k (r_2 orthogonal to F_(k+2)), and
(j+1) b_(j+1) - xi b_j = theta a_j for all j >= j0 (pure algebra). For j0+2 <= j <= k+1 both b_(j+1) (index j-1 in
[j0, k]) and b_j (index j-2 in [j0, k]) are given by (M-A): the range is right, and it includes j = k+1, where the
right-hand side a_(k+1) comes from the exact eigen-relation, not from (M-A). Multiplying by j!/xi_1^(j-2):
alpha[(xi_1 - xi) j^2 + (xi_1 + xi) j] = theta xi_1^2 at k - j0 >= 3 distinct integers, so all three coefficients vanish;
theta = 0 and alpha = 0 (else xi_1 = xi = -xi_1 = 0). Then r_2 A = 0, r_2 C = xi r_2, r_2 = 0 by (b). Correct.

*Case I* (F_(k+1) = F_(k+2)). Rows orthogonal to F_(k+2) are invariant under right multiplication by C; theta = 0;
alpha != 0 by (b); b_j = xi^j/j! with xi != 0 (else a_(j0) = b_(j0+2) = 0 and a_(j0+1) = b_(j0+3) = 0). r_3 A =
lambda r_2 + mu r_1 (rows orthogonal to F_k vanishing after the (m+2)-th relevant stage: span{r_1, r_2}); replacing r_3
by r_3 - mu r_2 keeps it orthogonal to F_(k+2) and ending at m+3, and gives r_3 A = lambda r_2. r_3 (C - chi) is
orthogonal to F_(k+2) (invariance) and ends before m+3, so it is beta r_2. With e_(j+2) = lambda b_j (j0 <= j <= k) and
(j+1) e_(j+1) - chi e_j = beta b_j (all j), for j0+2 <= j <= k+1: lambda[(xi - chi) j^2 + (xi + chi) j] = beta xi^2,
so beta = 0, lambda xi = 0, lambda = 0, and r_3 = 0 by (b). Correct.

*Ranges.* (a) needs k <= p-2, (c) k <= p-1, (d) k <= p-4, the quadratic needs k - j0 >= 3; (M-A) needs no order
condition. All as stated at the end of Section 3. The type-2 proof is the same with the facts in brackets: under the
reflection (transpose, reverse, C -> I - C) the reflected nu_j is d (I-C)^j A - d (I-C)^(j+2)/((j+1)(j+2)), a row of
polynomial (J*)^2 (1-t)^j - (1-t)^(j+2)/((j+1)(j+2)) = 0 and degree j+2, hence in Fhat_(j+2); the reflected spans
span{u nu_j eta} equal span{rho_j u} (rewrite (I-C)^j in powers of C; the leftover d S(C) has polynomial 0, hence S = 0).

Why the RKN proof is shorter than `lem:two`: the middle space F_(k+1) is either F_k or F_(k+2), and each case gives one
eigen-row (r_1 or r_2) for free; RK has no middle degree. I see nothing hidden in this.

## 4. Do Lemmas 1-3 transfer to minimal generalized tableaux with this normalization? [P]

Yes. eta_1 != 0 by column spanning (every w eta has first entry a multiple of eta_1). Lemma 1 uses z = C eta,
d z = 1/2, and for rows z = d(I-C), z eta = 1/2: unchanged. Lemma 2: first entry of nu_0 eta is -c_1^2 eta_1/2 (not
START means c_1 != 0 after normalization); for rows, d_n = 0 would make b_n = 0 and every row vanish at stage n,
against row spanning, so c_n = 1, b_n = 0 = END. Lemma 3: (a), (d) use "first entry = P(0) eta_1" (c_1 = 0) and
(b), (c) use r e_n = omega_r(1) d_n with d_n != 0 by row spanning. The branch of a minimal tableau is read off after
normalization; in each branch, START/END in Lemmas 2-3 and j0 in Lemma G refer to the same normalized tableau, and
"not START" means H' = K^n (j0 = 0), as Lemma G needs. This is the point the author asked about; it is consistent.

## 5. The count (NOTES Section 4) [X]

- `chk_count.py` (mine, written from the rules in NOTES Sections 3.1-3.3 and 4, without Theorem 3): least admissible
  sequences per branch, cuts (I) and (II) with k + l = p - 1, uniqueness ranges and the e_n / e_1^T extras of Lemma 3,
  minimum over the four branches, then nondecreasing in p. Output `count_G_check.log`: identical to the column "new" of
  `table_G.txt` for p = 3..100; floor((3p-11)/2) exactly for 11 <= p <= 100; without Lemma G exactly p - 1 for
  3 <= p <= 100.
- `count_G.py` reruns and reproduces `table_G.txt` byte for byte. With and without Theorem 3 its bound is the same for
  p <= 107 (remark 5).
- Hand check of one branch (START and END, p = 2q): d_k = k - 3 for k >= 4 (d_2 = 0, d_3 = d_4 = 1, then +2 per two
  degrees from k = 4 = j0+3), the same for dh; cut (I) at l = q-1, k = q with e_n: (q-1) + 1 + (q-4) + 1 + (q-3) = 3q-6
  = floor((3p-11)/2). Consistent with the table.
- Consistency with known methods: 9 <= 11 at p = 10, 11 and 12 at p = 11, 12 against the upper bound 17; all values
  are far below S_RK(p) upper bounds.

## 6. Tests of Lemma G on tableaux

`lemG_test.py` (independent of `../../rkn/cutspaces.py`) reduces a tableau to one with both spanning properties (the
column space U = span{w eta} modulo the common kernel of all rows; basis-free), decides START and END for the reduced
tableau (codimension of H' and of span{d w(A, I-C), |w| >= 1} + span{b w}), computes d_k, dh_k of the reduced tableau
by the recursions F_l = span{nu_j eta, j <= l-2} + C F_(l-1) + A F_(l-2) and Fhat_k = span{rho_j, j <= k-2} + span{bhat}
+ Fhat_(k-1) C + Fhat_(k-2) A, and checks the linear order conditions of order p (d orthogonal to F_(p-1), b to
F_(p-2), and the moments d C^l eta, b C^l eta), Lemmas 1, 2 and Lemma G for j0+3 <= k <= p-4. By remark 2 the lemma
applies to every such reduced tableau. Exact arithmetic modulo primes below 2^31 [M], or mpmath with absolute rank
tolerance 1e-12 and recorded singular-value gaps [N]. Positive controls: my d, dh for Hairer's order-10 method equal the
author's (Section 5, item 5); the order checks pass for every tableau tested (and fail at order p+1 for the methods printed in detail); the
reduction is exercised by DEP 1987b's 9-stage order-6 formula (reduced n = 8); START/END detection by
`s4_p5_fulllm` (not START) and `s7_p7_fulllm` (not END); the comparison does flag increments < 2 (at k = j0+1).

| family | tableaux | Lemma G cases (k in [j0+3, p-4], columns and rows; distinct tableaux) | violations | smallest increment |
|---|---|---|---|---|
| `rkn/methods_known`, `rkn/methods` (exact files mod 2 primes [M], decimal ones [N]) | 23 tableaux, 38 runs (orders 3-10) | 19 | 0 | 3 |
| exact RK methods of `nonlinear/build/methods` as RKN (abar = A^2, bbar = bA), orders 8, 10-14, mod 2 primes [M] | 8 tableaux, 16 runs | 66 | 0 | 4 |
| RK methods built modulo 2147483579 by `nonlinear/build` (3 seeds per order, orders 8-45 complete; the run was stopped during order 46 to save time), as RKN [M] | 115 | 4524 | 0 | 4 |
| random affine combinations (direct sums, then reduced) of 2-3 exact methods, orders 8, 10, 12 [M] | 26 | 140 | 0 | 5 |

Details: `known.log`, `rkq.log`, `built_8_60.log`, `combo.log`. The smallest increments in the range occur for the
tightest methods: Hairer 1977 order 8 and DEP 1987b order 8 (8 stages: d = 0,0,0,1,1,3,5,6,7, dh = 0,0,0,1,2,4,5,6,7),
Hairer 1982 order 10 (d = 0,0,0,1,1,3,4,7,8, dh = 0,0,0,1,2,4,5,7,8), Filippi-Graf order 9: increment 3 at
k = 4. No tableau has increment exactly 2 in the range, so the tests do not probe the boundary of the lemma closely;
they are consistency checks of the statement, while the proof is checked by hand above.

*Boundary cases.* k = j0+3 and k = p-4 are both in every test with p >= j0+7; no violation at either end. At
k = j0+2 (open, Section 5 item 1 of the notes) every test tableau has increment >= 2 as well (e.g. 2 for Hairer 1977/1982
and DEP order 8 under START), consistent with the conjectured extension [N, M]. At k = j0+1 see remark 3.

*Raw (9,9) and (8,8) double solutions* (`~/rk_rkn/sols/raw_s9_p9_*`, `raw_s8_p8_*` on the workstation, from the RKN
author's search): numerically ambiguous (singular-value gaps of only 10-100 at double precision), so not used as
evidence. The three (9,9) solutions have c_1 ~ 1e-7, c_9 ~ 1 - 5e-7, b_9 ~ 2e-8 and (in one) a triple node; numerically
they fail Lemma 2 (d_2 = 0 while c_1 != 0). They look like the near-confluent near-misses of `../../rkn/NOTES.md` 3.5,
not like 9-stage methods of order 9 [H]; refining them would settle it (not done here). `raw99.log`, `raw88.log`.

## 7. Files and reproduction

In this folder: `lemG_test.py` (tableau tests; `python3 lemG_test.py FILE p [mp|PRIME]`), `run_tests.py`
(`known`, `rkq`, `combo p N`, `raw p tol FILES`, `built P1 P2 SEEDS`; `built` needs NLBUILD = a private copy of
`realization/nonlinear/build` and numba), `chk_count.py` (independent count), logs `known.log`, `rkq.log`, `combo.log`,
`built_8_60.log`, `raw99.log`, `raw88.log`, `hairer1982_detail.log`, `hairer1977_o8_detail.log`, `dep_o8_detail.log`,
`count_G_check.log`. Workstation: `~/rk_chk_rknG_a/` (core 43, ulimit -v 16 GB; the job was stopped by its PID during order 46, nothing is running). No methods were found,
so `methods/` is empty.
