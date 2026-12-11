# Check of `realization/parallel/PREFIX_LEMMA.md` and `realization/parallel/DEPTH_OF_CONSTRUCTION.md`, checker B

Date: 2026-12-11. Independent checker B (checker A of `../parallel_a/CHECK.md` was read only after the work below was
done; the agreement is noted at the end). Laptop runs under 1 minute each; the random searches of item 2d ran on the
workstation (2 single-threaded jobs, 8 GB cap each, about 25 minutes).

Labels as in `realization/parallel/NOTES.md`: [P] proof by hand, [X] exact computation, [N] numerical, [H] heuristic.
Notation: SP = `writeup/proof/short_proofs.tex`; omega_a(t) = (1-t)^a/a!; L(q) = 3q/2 - 2 for even q, 3(q-1)/2 for
odd q; I_m = stages at steps (levels) <= m; s_m = |I_m|; a = p-1-m; q = m+1; beta = b A^a; mu' = (I - C) - (a+1)A;
Fhat_k = rows sum_u alpha_u beta u (|u| <= k) whose row polynomial sum_u alpha_u R_u is zero, R_u = u read from left to
right applied to omega_a (J* for A, t for C).

## Verdicts

| file | verdict |
|---|---|
| `PREFIX_LEMMA.md` | **holds** (two minor wording corrections, 1 and 2 below; no error in the mathematics) |
| `DEPTH_OF_CONSTRUCTION.md` | **holds** (one minor correction, 3 below). It contains a result (a proposition with a complete proof and a modular computation), not only a discussion |

## Corrections

1. *(PREFIX_LEMMA, last section, first item; minor.)* "With P processors, s_m <= 1 + mP" uses n_0 = 1, which the
   notation of this file does not state (it says only k(1) = 0; NOTES.md says "step 0 holds only stage 1"). Either
   state n_0 = 1 (stages with a zero row of A all equal stage 1 and can be merged with it, keeping the order and the
   schedule), or write s_m <= n_0 + mP.
2. *(PREFIX_LEMMA, Theorem 2, item 5(b); wording only.)* The claim x notin E_k is shown under beta x != 0, which the
   text verifies only for x = e_n ("beta x = beta_n != 0"). That is the only case used, so the proof is complete. For
   the general statement as written ("Let x != 0 with Ax = 0, Cx = x"), beta x != 0 follows as in SP Lemma 4: every
   word row beta u maps x to 0 or to beta x, so beta x = 0 would contradict the row-spanning part of item 1.
3. *(DEPTH_OF_CONSTRUCTION, sentence after the Proposition; minor.)* "So at depth about 2p the number of processors
   for linear problems is Theta(p^{1/2})" is right as an informal statement, but "about 2p" hides a one-sided
   condition. The upper bound 2M-1 holds at depth M^2+1 for the least M with M(M+1)/2 + 1 >= p; that depth is
   2p' - 1 - M with p' = M(M+1)/2 + 1 >= p, which can exceed 2p by up to about M - 3 ~ sqrt(2p). The lower bound
   (S_lin(p) - 1)/(d - 1) is of order p^{1/2} for every d <= c p. A precise form: for d(p) = 2p + ceil(sqrt(2p)), the
   least number of processors of a method of linear order p and depth <= d(p) is Theta(p^{1/2}). (No change to the
   proposition itself.)

## 1. PREFIX_LEMMA.md: own proofs, then comparison [P]

**Lemma 1 (prefix).** My proof before reading the given one: (A^a)_ij != 0 needs a dependency chain j -> ... -> i of
length a, so k(i) >= k(j) + a; with k(i) <= p-1 this gives k(j) <= m, so b A^a is supported on I_m. I_m is closed
under dependencies (a lower set), so the restriction of w(A,C)1 to I_m is w(A',C')1', and A'1' = c' because a stage in
I_m depends only on stages in I_m. The caterpillar condition for the word A^a w (|A^a w| <= p-1 iff |w| <= m) gives
b A^a w 1 = <J^a Q_w> = <((J*)^a 1) Q_w> = <omega_a Q_w>. The given proof is the same argument. Restricting a strictly
lower triangular A to a subset of indices keeps it strictly lower triangular, so the prefix is a weighted
generalized tableau of order m+1 with s_m stages. **Holds.**

**Theorem 2 (weighted count).** I redid SP Lemmas 1-4 and Theorem 3 with the weight omega_a and checked every place
where the weight enters:
- Row polynomials: J* maps (1-t)^a g, deg g = d, to (1-t)^(a+1) h with deg h = d, and t keeps the factor, so the row
  polynomials of length <= k are exactly omega_a P_k (spanned by beta C^i), and those of words containing A are
  divisible by (1-t)^(a+1). Fhat_k E_l = 0 for k + l <= q-1 (pairing <R Q> with R = 0); Fhat_k is invariant under
  right multiplication by A and C in the sense Fhat_j A, Fhat_j C within Fhat_(j+1).
- Uniqueness (SP Lemma 2): columns: P = tQ, pairing with beta C^i (i <= l-1, i + l <= q-1 since 2l <= q) gives
  <omega_a t^(i+1) Q> = 0, so Q = 0. Rows: zero row with polynomial omega_a R, pairing with C^i eta, i <= k (2k <= q-1),
  gives R = 0. Correct.
- Growth (SP Lemma 3): Fhat_1 = span{beta mu'}, since (1-t)^a, t(1-t)^a, (1-t)^(a+1) span a 2-dimensional space and
  the coefficient relation is (1, -(a+1), -1) for (beta, beta A, beta C). The row z = beta(I-C) has polynomial
  (a+1) omega_(a+1); z(I-C) has (a+1)(a+2) omega_(a+2) and zA has (a+1) omega_(a+2), so z(I-C) - (a+2) zA is in
  Fhat_2. z vanishes where c_i = 1, so z(I-C)B = z; (I - (a+2)AB) is invertible by a polynomial in the nilpotent AB,
  so z is in V, and z eta = <(1-t) omega_a> > 0 contradicts V eta = 0. The column part is unchanged except for
  <omega_a t> > 0. Correct.
- SP Lemma 4: (a) the last entry of beta mu' is beta_n (1 - c_n), since the last column of A is zero. (b) SP's argument
  used omega(1) = 1, which fails for a >= 1. The replacement in the file is correct: in a zero-polynomial expression the
  words C^i contribute sum_i alpha_(C^i) t^i omega_a and all other words multiples of (1-t)^(a+1), so after dividing by
  (1-t)^a, sum_i alpha_(C^i) = 0, and the row maps x to (beta x) sum_i alpha_(C^i) = 0. x notin E_k: P = tQ and
  <omega_a t^i P> = beta x for i <= k give <omega_a t^(i+1)(1-t) Q> = 0 for i <= k-1. Correct (see correction 2).
- Count: even q = 2r, cut l = r, k = r-1: n >= (r+1 + r-1) + (r-2) = 3r-2; odd q = 2r+1, l = k = r, with e_n in the
  case beta mu' = 0: n >= 3r. Correct; q >= 4 is needed for r - 1 >= 1 in the even case.

The given proof follows the same route. **Holds.**

**Corollary 3 and the excluded profiles.** For p = 7, s = 9 (n_0 = 1, n_1..n_6 >= 1, sum 8; 21 compositions):
s_4 >= 6 and s_5 >= 7 give n_5 + n_6 <= 3 and n_6 <= 2; exactly (1,1,1,1,1,3), (1,1,1,1,2,2), (1,1,1,1,3,1) are
excluded (s_3 >= 4 and s_6 >= 9 exclude nothing). For p = 8, s = 11 the three inequalities stated follow from
s_4 >= 6, s_5 >= 7, s_6 >= 9. **Holds.**

**Last section.** (L(q)-1)/(q-1) = (3/2)(q-2)/(q-1) (q even) or 3/2 - 1/(q-1) (q odd), both < 3/2, so the prefix bound
gives at most P >= 2, and (S(p)-1)/(p-1) >= 5/4 already gives P >= 2 for p >= 5. Correct (this is the corrected
reason). The [H] example: the row polynomial of b(CA - A/2 - AC/2) is (1-t^2)/2 - (1-t)/2 - t(1-t)/2 = 0, every term
ends in A or is bA times C, so the row is supported on I_(p-2); it vanishes under D(1) and D(2). Verified numerically
too (item 2c).

## 2. Tests

**2a. Lemma 1 on all stored parallel methods [N]** (`prefix_test.py`, log `prefix_test.log`, summary
`summarize_prefix.py`). 28 tableaux of `realization/parallel/methods/` with depth = p (orders 5-9, classical and
linear; p for the linear ones is their linear order). mpmath, 80 digits, levels from the exact nonzero pattern. For
every m = 0..p-1 I built the restricted A', c' on I_m and beta = b A^a and evaluated all words |w| <= m:
- b A^a outside I_m: exactly 0 in every case (it is a structural zero);
- max relative error of beta' w(A',C')1' = <omega_a t^|w|> coef(Q_w), <omega_a t^d> = d!/(d+a+1)!: 3.8e-59 (largest
  for the 25-stage order-9 tableau, entries stored with 77 digits);
- for |w| = m+1 the conditions fail (relative error 1 or more), so the prefixes have order exactly m+1.

**2b. The dimension statements of Theorem 2 on the same prefixes [N].** For all 123 cuts with q = m+1 >= 4 I computed
dim E_l (l = floor(q/2)), dim Fhat_k (k = q-1-l; Fhat_k from the exact kernel over Q of the row-polynomial map),
[beta mu' != 0], and max |Fhat_k . E_l| (ranks by SVD at 80 digits, threshold 1e-40 times the largest generating
entry). In every cut: dim E_l >= 2l, dim Fhat_k >= k-1+[beta mu' != 0], Fhat_k E_l = 0 (to 3e-60), and
dim E_l + dim Fhat_k (+1 for e_n when q is odd and beta mu' = 0) <= s_m, and >= L(q). In 93 of the 123 cuts this count
equals s_m. Prefixes with exactly L(q) stages exist among the stored methods for (q, a) = (4,1), (4,2), (4,4), (5,0),
(5,1), (5,2), (5,3), (6,0), (6,2), (7,0), so the weighted count is attained there.
(An earlier version of my rank routine used a threshold relative to the largest singular value of the set itself, so a
single row of size 1e-75 counted as rank 1; that gave 4 spurious "failures" for q = 4 with beta mu' = 0. Fixed before
the run reported here.)

**2c. Boundary of the hypotheses: no schedule in p steps [N].** `s19_p9lin_d10_w222222222_k38.txt` has linear order 9
and depth 10, so it has no schedule in 9 steps. With I_m = levels <= m and a = 8 - m, b A^a is not supported on I_m
(3.8e-7 at m = 0 up to 0.15 at m = 8), the weighted conditions fail (relative errors 0.04 to 23), and Fhat_k is not
orthogonal to E_l (up to 0.48). So the conclusion of Lemma 1 fails without the hypothesis, as it should.
The [H] row b(CA - A/2 - AC/2) (`extra_row_test.py`): on three tableaux without D(1) (s9 k68, s10 k292, s12 k85) it
is nonzero (0.02 to 0.43), zero at level p-1, and annihilates all w1 with |w| <= p-3 (to 8e-76), as stated.

**2d. Theorem 2 against random searches [N]** (`weighted_search_b.py`, `run_ws.sh`, log `weighted_search_b.log`).
Unknowns A, c, eta (free, so eta with zero entries is allowed), beta; residuals: all weighted word conditions of order
q and A eta - C eta; scipy LM in float64; success = max residual < 1e-10 with entries < 1e4.

| q | n = L(q)-1, 40 starts, a = 0, 1, 2, 3 | n = L(q), 10 starts (control), a = 0, 1, 2, 3 |
|---|---|---|
| 4 | 0, 0, 0, 0 (best residual 1.0) | 8, 5, 3, 1 |
| 5 | 0, 0, 0, 0 (best 3.7e-4 to 1.0e-3) | 1, 3, 1, 1 |
| 6 | 0, 0, 0, 0 (best 1.6e-3 to 2.0e-2) | 0, 0, 0, 0 (best 7.2e-10 at a = 0) |
| 7 | 0, 0, 0, 0 (best 3.5e-3 to 2.1e-2) | 0, 0, 0, 0 |

For q = 4, 5 the controls succeed and L(q)-1 stages never do, consistent with Theorem 2 and showing that the bound is
attained for a = 0..3. For q = 6, 7 the controls also failed in 10 starts, so the zeros there say little; existence at
n = L(q) for (6,0), (6,2), (7,0) is shown by the stored prefixes of 2b. No result contradicts the theorem.

## 3. DEPTH_OF_CONSTRUCTION.md

**Is it a result?** Yes: a proposition [P] with a complete proof (a schedule of the linear-order construction of
`realization/quadratic/lower/NOTES.md` in M^2+1 = 2p-1-M steps on 2M-1 processors), a modular computation, a table and
the consequence that at depth about 2p the processor count for linear problems is Theta(p^{1/2}); the [H] remarks
are clearly labeled. It is short and modest, but not only a discussion. `NOTES2.md` does not contain it, and
`NOTES.md` (Section 5) cites it by file name, so I see no need to merge it into `NOTES2.md`; it can be committed as is
(with correction 3), next to `NOTES.md`.

**Own proof before reading the given one.** In LOWER, Lemma 1, the new stage has row g + m A_O with m = m'(C_O - x)^-1,
so its predecessors are supp(g) and the predecessors of supp(m') = supp(m). For stage i >= 2 of layer l, m' = -r_(i-1),
whose support is stages 1..i-1 of layer l plus pre-block stages (induction: r_i = delta_i - m_i, supp m_i = supp r_(i-1));
g is built from rows r_(i') of layers l' > l (supported on stages 1..i' of those layers) and pre-block rows. For i = 1,
g and m' are pre-block rows. So stage 1 of every layer depends only on pre-block stages (step D+1), and stage i >= 2 of
layer l depends on stages of deeper layers (steps <= max(D+1, D+h-l') <= D+h-l-1, since l <= h-2 when layer l has
two stages) and on predecessors of stages 1..i-1 of the same layer (steps <= D+h-l-1 by induction). Hence step D+h-l
works; stages i >= 2 of one layer do not depend on each other. Step D+1 holds h stages and step D+h-l holds h-l-1;
block m ends at step (m-1)^2 + 2m-1 = m^2. This is the given proof. **Holds.**

**Computation** (`depth_check_b.py`, my own level computation on LOWER's `build.py`, seeds 11 and 12 instead of the
author's, M = 1..7): for all 2 x 7 matrices the level of *every* stage equals the step assigned by the proposition
(so the schedule is exactly the level structure), depth M^2+1, maximum level width 2M-1 (widths per block
2M-1, 1, 2, ..., 2M-2). The author's script `depth_of_construction.py` (M = 1..5) also reproduces its stated output.
Entries modulo 2^31-1, as stated in the file.

**Table and numbers.** n = 1 + M(M+1)(4M-1)/6 and p = M(M+1)/2 + 1 match. Counting-bound column:
S_lin(4) = 4, S_lin(7) = 9, S_lin(11) >= 17 give ceil(3/4), ceil(8/9), ceil(16/16) = 1; S_lin(16) >= 30, S_lin(22) >= 48,
S_lin(29) >= 70 (`figures/lower_bounds.txt`) give 29/25, 47/36, 69/49, i.e. >= 2. Correct. 0.236 p^{3/2}/(2p) = 0.118 p^{1/2}:
correct (0.236 = (2/3) 2^(-3/2) from the bound (2/3)(q-3)^{3/2} - q/2, q = floor(p/2), in `stage_bounds.md`).

**[H] remark.** `tradeoff_model.py 30` reproduces "max level width 29, 18, 14, 11, 9 at depths 30, 39, 46, 54, 65". In
the model, a block raising the degree by a costs h = a + r - 1 steps with r(r+1)/2 >= e + a, so h = a only for e = 0,
a = 1; depth exactly p therefore forces Euler-type steps, with final width p-1. The corrected text ("about p") is
right. It is labeled as a property of one family, not a lower bound.

## Agreement with checker A

After finishing, I read `../parallel_a/CHECK.md`, Sections 2-3: same verdicts on Lemma 1, Theorem 2, Corollary 3 and
the proposition; the two errors it found (the monotonicity reason, "about p/2") are corrected in the current files.
Corrections 1-3 above are new and minor.

## Files

`prefix_test.py` + `prefix_test.log` + `summarize_prefix.py` (2a, 2b, 2c), `extra_row_test.py` (2c),
`weighted_search_b.py` + `run_ws.sh` + `weighted_search_b.log` (2d), `depth_check_b.py` (3).
