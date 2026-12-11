# The first m+1 steps of a depth-p method form a weighted method of order m+1

Date: 2026-12-09. Research agent (parallel RK). Proof by hand, not checked by anyone else when written (corrected 2026-12-11: checked in `../checks/parallel_a/CHECK.md`, Section 2: Lemma 1, Theorem 2 and Corollary 3 correct; the reason in the last section was wrong and is corrected below). Labels: [P] proved
here, [H] heuristic, [Q] quoted with location.

**Checked three times:** `../checks/parallel_a/CHECK.md` (2026-12-09, Section 2), `../checks/parallel_prefix_a/CHECK.md`
(2026-12-11, Section 1) and `../checks/parallel_prefix_b/CHECK.md` (2026-12-11, Section 1). All three find that Lemma 1,
Theorem 2 and Corollary 3 hold; the corrections of the two later checks are minor (references, a sign, the
normalization n_0 = 1, one imprecise [H] reason, a missing citation of Butcher 1965, a wording gap in item 5(b)) and are
marked below.

**Notation** (as in `writeup/proof/short_proofs.tex`, Sections 1.2-3, which I call SP). An explicit tableau has a
strictly lower triangular s x s matrix A, weights b, c = A1, C = diag(c). A *word* w is a product of the letters A
and C; |w| its length; Q_w = w(J,t)1 its Picard polynomial (J = integration from 0, t = multiplication by t);
<f> = int_0^1 f dt; J* f(t) = int_t^1 f. The *caterpillar conditions* of order p are b w 1 = <Q_w> for |w| <= p-1
(SP eq. (1), eq:cat) [corrected while applying check parallel_prefix_a, P1: the earlier text said eq. (2)]; they are the order conditions for y' = M(t)y and a subset of the classical ones.

SP numbers its lemmas, theorems and definitions with one shared counter. [corrected, check parallel_prefix_a, P1: the
lemmas cited below as SP Lemmas 1-4, Theorem 3 and Lemma 5 were renumbered; they are now SP Lemma 2 (lem:min), Lemma 3
(lem:sep), Lemma 4 (lem:growth), Lemma 5 (lem:end), Theorem 6 (thm:count) and Lemma 7 (lem:reflection), and the
citations below use these numbers.] SP also has a lemma labeled lem:prefix (Lemma 8: rows on stages 2, ..., r
orthogonal to F_r); it is unrelated to Lemma 1 (prefix) of this file. [corrected, check parallel_prefix_a, P1]

A *schedule in p steps* assigns to each stage i a step k(i) in {0, ..., p-1} such that a_ij != 0 implies
k(j) < k(i); n_k = number of stages at step k; P = max_k n_k is the number of processors it uses. In a method with
a schedule in p steps, a stage at step k is computed in sequential step k+1, so the method runs in p sequential
f-evaluations on P processors. Without loss of generality k(1) = 0 (stage 1 has a zero row), and n_0 = 1: a stage at
step 0 has a zero row (a_ij != 0 would need k(j) < 0), so all step-0 stages evaluate f(y_n), and merging them into
stage 1 (adding their weights and their columns of A) changes no elementary weight, keeps the schedule and does not
increase any n_k [corrected, check parallel_prefix_a, P3, and check parallel_prefix_b, correction 1]. For 0 <= m <= p-1 put
I_m = {i : k(i) <= m}, s_m = |I_m| = n_0 + ... + n_m, and a = p-1-m.

## Weighted generalized tableaux

For an integer a >= 0 let omega_a(t) = (1-t)^a / a! = (J*)^a 1. A *weighted generalized tableau of order q with
weight omega_a* is (A, C, eta, beta) with A strictly lower triangular n x n, C diagonal, A eta = C eta, and a row
beta with

  beta w eta = <omega_a Q_w>   for all words w with |w| <= q-1.

For a = 0 this is a generalized tableau of SP Definition 1 (with b = beta).

## Lemma 1 (prefix) [P]

*Let an explicit method satisfy the caterpillar conditions of order p and have a schedule in p steps. Let
0 <= m <= p-1, a = p-1-m, and let A', C', 1' be the restrictions of A, C, 1 to the stages in I_m, and
beta' the restriction of the row b A^a to I_m. Then b A^a vanishes outside I_m, and (A', C', 1', beta') is a weighted
generalized tableau of order q = m+1 with weight omega_a, with s_m stages.*

Proof. (b A^a)_j = sum b_i (A^a)_ij, and (A^a)_ij != 0 needs a chain j -> ... -> i of a dependencies, so
k(i) >= k(j) + a; as k(i) <= p-1, k(j) <= m. Order the stages by step. Then A is block lower triangular with
diagonal blocks A' (stages in I_m) and A'' (the rest), and C is diagonal, so for every word w the restriction of
w(A,C)1 to I_m is w(A',C')1'. Hence b A^a w 1 = beta' w(A',C') 1'. The word A^a w has length a + |w| <= p-1 iff
|w| <= m = q-1, and then the caterpillar condition gives b A^a w 1 = <Q_{A^a w}> = <J^a Q_w> = <((J*)^a 1) Q_w>
= <omega_a Q_w>, moving J across the integral a times (SP Section 3, the identity <P JQ> = <(J*P) Q>).
Finally A' 1' = c' = C' 1': the row sums of A over I_m are the full row sums, because stages in I_m depend only on
stages in I_m. QED

*Relation to Butcher 1965 [Q]* [corrected, check parallel_prefix_a, P5: missing citation]. For a schedule with one
stage per step and a = 1, Lemma 1 is Lemma 2 of J. C. Butcher, "On the attainable order of Runge-Kutta methods",
Math. Comp. 19 (1965) 408-417 (pp. 411-412; read in the project copy `literature/Butcher-1965-nonexistence.pdf`, OCR
text): dropping the last stage and replacing b by the row with entries sum_i b_i a_ij maps his class S_n(p, v) into
S_(n+1)(p-1, v-1). His S_n(p, v) is the set of explicit v-stage methods whose elementary weights of order r <= p equal
r!/(gamma (n+r)!) (p. 410). On caterpillars this is <omega_n Q_w>, since Q_w = (r/gamma) t^(r-1) and
<omega_n (r/gamma) t^(r-1)> = r!/(gamma (n+r)!); so the weighted generalized tableaux here are the caterpillar version
of his classes S_n(p, v). Theorem 2 below is the caterpillar-only analogue of his emptiness results for these classes
(S(p, v) is the union of the S_n(p, v) over n >= 0; his Lemma 11, p. 415: S(p, v) is empty if p >= v >= 5; his Lemma 13,
p. 416: S(7, 8) is empty), extended to every q. What is new here is the schedule version (a whole step with several
stages is removed at once) and the count from the caterpillar conditions alone.

## Theorem 2 (weighted count) [P]

*Let q >= 4 and a >= 0. A weighted generalized tableau of order q with weight omega_a has at least
3q/2 - 2 stages if q is even and 3(q-1)/2 stages if q is odd: 4, 6, 7, 9 stages for q = 4, 5, 6, 7.*

These are the numbers of SP Theorem 6 ("the count"). The proof is the proof of SP, Sections 2-3 (Lemmas 2-5 and
Theorem 6) [corrected, check parallel_prefix_a, P1: the earlier text said Sections 3-4, Lemmas 1-4 and Theorem 3] with
b replaced by beta and the weight 1 by omega = omega_a. I list every place where the weight enters.

Fix a weighted generalized tableau with the fewest stages n. Define E_l, F_l (columns) as in SP Section 2
[corrected, check parallel_prefix_a, P1: was Section 3]. Define the
*row polynomial* of beta u as u read from left to right applied to omega (J* for A, multiplication by t for C), so
that beta u x = <R Q> for a row beta u with row polynomial R and a column x with polynomial Q, whenever
|u| + |x-expression| <= q-1. Define the row spaces E^_k, F^_k as in SP with beta in place of b; F^_k = the rows having
an expression of length <= k with row polynomial zero.

1. *SP Lemma 2, lem:min (minimality: word columns span K^n, rows beta w span the row space, eta_1 != 0, c_1 = 0,
   beta_n != 0).* The proof uses only that the reduction to an invariant subspace preserves all values
   beta w eta; it does not use the weight. Unchanged.
2. *Row polynomials are divisible by (1-t)^a.* omega has a zero of order a at t = 1; J* raises the order of the zero
   at 1 by one, multiplication by t keeps it. So every row polynomial of length <= k lies in (1-t)^a P_k, and
   beta C^i has row polynomial t^i omega, so the row polynomials of length <= k are exactly omega P_k. A row
   polynomial of a word containing the letter A is divisible by (1-t)^(a+1).
3. *SP Lemma 3, lem:sep (uniqueness of polynomials; dim E_l = l+1+dim F_l if 2l <= q, dim E^_k = k+1+dim F^_k if
   2k <= q-1).* Columns: a zero column with polynomial P has P(0) eta_1 = 0, so P = tQ, deg Q <= l-1; pairing with
   beta C^i, i <= l-1 (allowed: i + l <= 2l-1 <= q-1) gives <omega t^(i+1) Q> = 0, so Q = 0 because omega t > 0
   on (0,1). Rows: a zero row with row polynomial omega R, deg R <= k, pairs with C^i eta, i <= k, to
   <omega t^i R> = 0, so R = 0. Onto: by item 2 and because C^i eta has polynomial t^i.
4. *SP Lemma 4, lem:growth (growth: F_j != F_(j+1), F^_j != F^_(j+1) for 1 <= j <= q-2; F_1 = 0; F^_1 is spanned by one row).*
   Columns: the proof uses U = F_j, the column 2AC eta - C^2 eta in F_2, C^+ and nilpotence of C^+A, and finally
   beta (C eta) = <omega t> != 0 while beta annihilates F_j (j <= q-1). For j = 1 the same argument runs with U = 0
   (F_1 = F_2 means 2AC eta - C^2 eta = 0). Unchanged except for the value <omega t> > 0.
   Rows: the rows beta, beta A, beta C have row polynomials omega_a, omega_(a+1) = (1-t) omega_a / (a+1),
   t omega_a. The only relation is omega_a - t omega_a - (a+1) omega_(a+1) = 0, so
   F^_1 = span{beta mu'}, mu' = (I - C) - (a+1) A   (for a = 0, mu' = I - C - A = -mu^_1, so beta mu' is
   -b mu^_1 of SP [corrected, check parallel_prefix_a, P2: the earlier text said "this is b mu^_1"; only the span is
   used, so the proof is unaffected]).
   If F^_j = F^_(j+1) = V, then V is invariant under right multiplication by A and C. Put z = beta(I-C), with row
   polynomial (1-t) omega_a = (a+1) omega_(a+1). Then z(I-C) has row polynomial (1-t)^2 omega_a = (a+1)(a+2)
   omega_(a+2), and zA has row polynomial (a+1) omega_(a+2), so z(I-C) - (a+2) zA has row polynomial zero and
   length 2: it lies in F^_2, which is contained in V (also for j = 1, where V = F^_1 = F^_2). With B the diagonal
   matrix inverting the nonzero entries of I-C, z(I-C)B = z (z vanishes where c_i = 1), so z - (a+2) zAB is in V;
   AB is nilpotent, so z is in V. But V annihilates eta (j <= q-1) and z eta = <(1-t) omega_a> > 0.
   So dim F_j >= j-1 and dim F^_j >= j-1 + [beta mu' != 0].
5. *SP Lemma 5, lem:end (the extra column when the first row residual vanishes).* (a) If beta mu' = 0: the last entry of
   beta mu' is beta_n (1-c_n) - (a+1)(beta A)_n = beta_n (1-c_n), since the last column of A is zero; with
   beta_n != 0, c_n = 1, and x = e_n has Ax = 0, Cx = x. (b) Let x != 0 with Ax = 0, Cx = x, and 2k <= q-1.
   For a word row beta u: beta u x = beta x if u has no letter A, and 0 otherwise. A row in F^_k is
   sum alpha_u beta u with sum alpha_u R_u = 0; by item 2 the words with a letter A contribute multiples of
   (1-t)^(a+1), and the words C^i contribute t^i omega_a, so (sum_i alpha_(C^i) t^i) vanishes at t = 1, and the row
   applied to x is (beta x) sum_i alpha_(C^i) = 0. So F^_k annihilates x. (SP argues with omega(1) = 1, which fails
   for a >= 1; this is the only step that needs a new argument.) x is not in E_k: otherwise its polynomial P has
   P(0) = 0 (x_1 = c_1 x_1 = 0), P = tQ, and beta C^i x = beta x = <omega t^i P> for i <= k (i + k <= q-1), so
   <omega t^(i+1) (1-t) Q> = 0 for i <= k-1, Q = 0 and beta x = 0; but beta x = beta_n != 0 for x = e_n (and
   beta x != 0 is all that is used). For a general x as in (b), beta x != 0 holds as well, as in SP Lemma 5: every
   word row beta u maps x to 0 or to beta x, so beta x = 0 would give beta u x = 0 for all words u, and since the rows
   beta u span the row space (item 1), x = 0 [corrected, check parallel_prefix_b, correction 2: the earlier text
   verified beta x != 0 only for x = e_n, the only case used].
6. *SP Theorem 6, thm:count (the count).* Even q = 2r: the cut l = r, k = r-1 gives n >= dim E_r + dim F^_(r-1)
   >= (r+1 + r-1) + (r-2) = 3r - 2. Odd q = 2r+1: l = k = r; F^_r annihilates E_r; if beta mu' != 0 then
   dim F^_r >= r and n >= 2r + r; if beta mu' = 0 then dim F^_r >= r-1 and e_n gives one more column outside E_r
   annihilated by F^_r, so again n >= 3r. QED

## Corollary 3 (profiles) [P]

*If an explicit method of (linear or classical) order p has a schedule in p steps, then for every m with
q = m+1 >= 4 the stages at steps 0, ..., m number at least L(m+1), where L(q) = 3q/2 - 2 (q even), 3(q-1)/2
(q odd), i.e. s_3 >= 4, s_4 >= 6, s_5 >= 7, s_6 >= 9, s_7 >= 10, ...*

Proof: Lemma 1 and Theorem 2, applied to a minimal weighted tableau, which has at most s_m stages. QED

Consequences used in NOTES.md (all [P]):
- p = 7, 9 stages: s_4 >= 6 and s_5 >= 7 give n_5 + n_6 <= 3 and n_6 <= 2. This excludes the step profiles
  (n_1..n_6) = (1,1,1,1,1,3), (1,1,1,1,2,2), (1,1,1,1,3,1).
- p = 8, 11 stages: s_4 >= 6, s_5 >= 7, s_6 >= 9 give n_5+n_6+n_7 <= 5, n_6+n_7 <= 4, n_7 <= 2.

## What this does and does not give for processors [P, with the caveat in the last item]

- With P processors, s_m <= n_0 + mP = 1 + mP, using n_0 = 1 (Notation) [corrected, check parallel_prefix_a, P3,
  and check parallel_prefix_b, correction 1: the normalization was not stated]. Corollary 3 gives P >= (L(m+1) - 1)/m for each m. For the count bounds L,
  (L(q)-1)/(q-1) < 3/2 for every q, so after rounding up the prefix bound gives at most P >= 2, which the known bound
  P >= (S(p)-1)/(p-1) already gives for p >= 5 (correction after the check `../checks/parallel_a/CHECK.md`: the earlier reason "(L(q)-1)/(q-1) increases with q" is false, e.g. 5/4 at q = 5 and 6/5 at q = 6; the correct reason is that (L(q)-1)/(q-1) < 3/2 for every q, so after rounding up the prefix bound gives at most P >= 2, which (S(p)-1)/(p-1) already gives for p >= 5). **So the prefix decomposition with the count bounds gives no better lower bound on P(p); it
  only restricts how the stages can be distributed over the steps.** The same holds with any lower bound L for
  which (L(q)-1)/(q-1) is nondecreasing, e.g. the superlinear bound c q^(3/2), if it holds for weighted tableaux.
- [H] Whether the stronger bounds of the project (orders >= 8: SP Sections 6-10, `realization/superlinear/`, ...)
  hold for weighted tableaux was not checked. Several of them use the opening lemma (SP lem:opening, Lemma 9). It is a
  column-side statement: its proof uses column spanning, SP lem:prefix, the column part of SP lem:sep and nilpotence
  of C^+A, not D(1) and not the reflection. What needs D(1) is applying it at the row end through the reflection
  lemma (SP Lemma 7, lem:reflection), as in SP thm:eight. For a weighted tableau the column side is unchanged, so the
  opening lemma probably carries over at the column end (the weight enters only through pairings, as in item 3 of
  Theorem 2; not checked in detail), while the row end has no reflection when a >= 1 [corrected, check
  parallel_prefix_a, P4: the earlier text said that the opening lemma "uses D(1)-type structure and the reflection"].
- [H] The prefix of steps <= m must satisfy more conditions than the weighted tableau of Lemma 1: every row b u with
  at least a letters A is supported on I_m, not only b A^a times words. For example
  b(CA - A/2 - AC/2) has row polynomial zero, is supported on I_(p-2), and annihilates E_(p-3); it vanishes when
  D(1) and D(2) hold, but in general it is an extra residual row for the prefix. I did not find a way to turn such
  rows into a better count.
- [H, sketched only] A "suffix" analogue (the stages at steps >= a, with starting column A^a 1 of polynomial
  t^a/a!) should follow from Lemma 1 (stated for generalized tableaux) applied to the reflection SP Lemma 7 (lem:reflection) [corrected, check parallel_prefix_a, P1: was Lemma 5] with the
  reversed schedule, **when D(1) holds**; without D(1) the reflected tableau has A~ eta~ != C~ eta~ and the argument
  above does not apply. Not written out, not used below.
