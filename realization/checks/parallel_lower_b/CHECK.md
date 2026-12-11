# Check B of `realization/parallel/lower/NOTES.md` (Lemmas 1-3, Corollary 3a, Section 2 data, Section 4.2, Section 5)

Date: 2026-12-11. Checker B. Everything ran on the laptop in seconds; no workstation jobs.
Labels: [P] proved (by hand, here or in the note), [X] exact computation over Q, [N] numerical (mpmath, 90 digits),
[Q] quoted, [H] heuristic. "The note" = `../../parallel/lower/NOTES.md`; SP = `writeup/proof/short_proofs.tex`.

## Verdict: holds with corrections

| item | verdict |
|---|---|
| Lemma 1 (exact budget) | **holds** [P, line by line]; no violation in tests [X, N] |
| Lemma 2 (cut step by step) | **holds** [P] |
| Lemma 3 (quiet windows, J^2 inclusion, strict) | **holds** [P, line by line]; no violation in tests [X, N]; one ambiguous phrase in the statement |
| Corollary 3a | **proof has an off-by-one error**; the stated range is not proved. Corrected statement (range [j, 2k+3-g_k(j)]) is proved. No counterexample to the stated form found |
| Section 2, midpoint data d_k = k(k-1)/2 | **reproduced exactly over Q** for p = 8, 12, 16 (the note had it modulo a prime); the description of g_k(j) needs a correction for p = 16 |
| Section 2, "depth-8 two-processor tableaux have d_4 = 4" | **inaccurate**: two-processor tableaux with 13 and 15 stages have d_4 = 5 and 6 |
| Section 4.2 trade-off W(Delta+2) >= p-2 | **holds within the model** [P]; the model takes the count of construct Section 3 as the rule for when the front advances |
| Section 5, reduction for P(17) >= 3 | **holds with a correction**: the proof does not treat the case d_4 = 4 at the reflected end (widths 2, 2, 2 there), which the stated hypothesis does not cover. The gap closes because the reflected case cannot occur at all (Section 5 below) |
| S(17) >= 33 is the proven lower bound; two processors at depth 17 force exactly 33 stages | **correct** [Q] / [P] |

## 1. Lemma 1 [P, checked line by line]

- Q(0) = 0: stage 1 is at step 0 < j, so x_1 = 0; the first entry of w1 is 0 for nonempty w and 1 for the empty word,
  so x_1 = Q(0). Correct.
- Length count: a + i <= (D-j) + (j-k-Delta-1) = p-1-k, so (b u) x = <P_u Q> by SP eq:pair. Correct.
- Row polynomial of b A^a C^i is (1-t)^a t^i / a! (J* applied a times to 1 gives (1-t)^a/a!, then multiply by t^i). Correct.
- Support: b A^a is supported on steps <= D-1-a, since a_ik != 0 needs g(k) < g(i); multiplying by C keeps the
  support. With a = D-j it is supported on steps <= j-1, where x vanishes. Correct.
- Rank: the form (Q', r) -> <t(1-t)^a Q' r> on P_{k-1} x P_{m-1} has a positive weight, so the Gram matrix of the
  smaller space with itself (a principal block) is positive definite and the rank is min(k, m); the kernel on the Q'
  side has dimension k - min(k, m). With m = j-k-Delta this gives g_k(j) <= max(0, min(k, 2k+Delta-j)). Correct
  (for m <= 0 there is no condition and the bound is k, from Q(0) = 0).

## 2. Lemma 2 [P]

X_l (restriction of X cap V_l to step l) has dimension = pivots of X at l, since the kernel of the restriction is
X cap V_{l+1}; likewise Y_l for rows with kernel Y cap R_{<=l-1}. For x in X cap V_l, y in Y cap R_{<=l}, yx is the sum
over the stages of step l only, so X_l and Y_l are orthogonal under the (nondegenerate) dot product of K^{n_l}, and
dim X_l + dim Y_l <= n_l over any field. Summing over l gives dim X + dim Y <= s, i.e. SP eq:cut-bounds when
X = E_l, Y = Fhat_k, l + k <= p-1. Correct.

## 3. Lemma 3 [P, checked line by line]

- Statement wording: "for i = k and i = k+2, the spaces E_i and F_i have the same number of pivots in the steps
  j..j'-1" can be read as "#piv(E_i) = #piv(F_i)". The proof uses **#piv(E_k) = #piv(E_{k+2}) and
  #piv(F_k) = #piv(F_{k+2}) in the window**. Suggest rewording. (Per-step pivot counts are monotone in i, since the
  restriction of E_k cap V_l to step l lies in that of E_{k+2} cap V_l; so equality over the window is equality at each
  step, which is how I tested it.)
- R_k = R_{k+1} = R_{k+2} (nested, equal dimension) and G likewise: correct.
- (Ax)_W = A_W x_W for x in V_j: a_il != 0 with i in W needs g(l) < g(i) < j', and x_l = 0 for g(l) < j. Correct.
  Ax, Cx stay in V_j (A maps V_j into V_{j+1}). So A_W R_k is in R_{k+1} = R, and G is invariant too. Correct.
- C_T diagonalizable (restriction of a diagonal map to an invariant subspace, then the quotient), A_T nilpotent (A_W
  is a principal block of a strictly lower triangular matrix). Correct.
- tJ - Jt = J^2: (tJ f - J(tf))(t) = integral_0^t (t-s) f(s) ds = J^2 f. So (CA - AC - A^2)x has polynomial 0, lies in
  F_{k+2} (phi is defined on E_{k+2} because 2(k+2) <= p), and its restriction lies in G. Correct.
- The Lemma of `superlinear/PROOF.md` (ad diagonalizable, ad(A^{N-1}) = (N-1)A^N != 0, ad^2(A^{N-1}) = 0) gives
  A_T^2 = 0; I rechecked the identity CA^m - A^mC = m A^{m+1} by induction. Correct.
- Inclusion: y in F_{k+2} cap V_j with y_W = (A^2 x)_W exists because G = restriction of F_{k+2} cap V_j; A^2x - y is in
  E_{k+2} cap V_{j'} with polynomial J^2 phi(x). Correct.
- Strictness: T = (E_i cap V_j)/(E_i cap V_{j'} + F_i cap V_j) is U_i/V_i via phi (phi has kernel F_i cap V_j on
  E_i cap V_j), compatibly with the inclusions i -> i+1; C_T is "multiply by t" from U_i/V_i to U_{i+1}/V_{i+1}. The
  eigen-decomposition argument (lifts u_lambda in U_k with (t - lambda) u_lambda in V_{k+1}; t - lambda is a unit at
  0 for lambda != 0; V_k, V_{k+1} are in V_{k+2} = J^2 U_k, whose elements have order >= m+2) gives order(u) >= m+1,
  a contradiction. Correct. Hence g_{k+2}(j') >= g_k(j) + 1 when g_k(j) > 0. Correct.

## 4. Corollary 3a: off by one [P for the gap and for the corrected version]

With D = p, g = g_k(j) > 0, Lemma 1 at (k, j) gives g <= 2k - j, so 2k+3-g >= j+3 and the note's j' is always
j' = 2k+3-g. If the window [j, j') is quiet, Lemma 3 gives g_{k+2}(j') >= g+1, and Lemma 1 at (k+2, j') gives
g_{k+2}(j') <= max(0, min(k+2, 2k+4-j')) = min(k+2, g+1) = g+1. **No contradiction**, so the proof does not give the
stated range [j, max(j, 2k+2-g)]. Taking j' = 2k+4-g (<= p since 2k+4 <= p) instead, Lemma 1 gives
g_{k+2}(j') <= g < g+1, a contradiction. **Corrected Corollary 3a [P]: if g_k(j) > 0, some step in [j, 2k+3-g_k(j)]
carries a new pivot of E or F from degree k to k+2.** (The "max(j, ...)" is not needed, since 2k+3-g >= j+3.) The
remark after the corollary ("the noise must occur in the first 2k+3 steps") is what the corrected version gives
(steps <= 2k+2 since g >= 1); the stated version would give the first 2k+2 steps.

Tests: the stated form held in every case tested (2,326 instances, 2,098 [X] and 228 [N], see Section 6); in all of them the first
new pivot came at least 2 steps before 2k+2-g, so the tests say nothing about whether the stated (stronger) form is true.

## 5. Section 5: P(17) >= 3 up to one case

Checked [Q/P]:
- S(17) >= 33: `stage_bounds.md` (order 17: lower bound 33) and FINDINGS 166, `one_more/order17_32/NOTES.md`
  (checked twice there): no generalized tableau of linear order 17 with 32 stages, over every field of characteristic 0.
  So 33 is the proven lower bound, already for linear order. Correct.
- Two processors in 17 steps: at most 1 + 2*16 = 33 stages (two zero-row stages at step 0 have equal stage values and
  merge without changing order or schedule). With the lower bound, s = 33, every step 1..16 has two stages, and the
  tableau has the fewest stages, so SP lem:min applies to the method itself. Correct.
- Case b hat-mu_1 != 0: from Section 2.1 of the order-17 proof, 33 >= (9 + d_8) + 1 + 12 or (9 + d_8) + 13, so
  d_8 <= 11, and d_8 >= 11 from d_5 >= 5 (SP cor:surplus) and growth Lemma 2 (5 <= k <= p-5 = 12, quoted correctly).
  Then d_5, d_6, d_7 = 5, 7, 9 and 3 <= d_4 < d_5 (SP lem:growth). Correct.
- d_4 = 3 at the column end: NOTES2 Lemma 3.4 (column-minimal, grading = the schedule, stages numbered by step) gives
  stage 5 at grade >= 3, but with widths 1, 2, 2 stages 4, 5 are at step 2. Correct.
- Growth Lemma 1 for d_4 = 4, d_5 = 5 (o = 1: "first d_k stages" = stages 2..d_k+1), A^2 mu_2 1 in F_4 vanishing on
  steps 0..2 = stages 1..5, hence 0: correct. "A C mu_2 1 = alpha A mu_2 1 + beta C A mu_2 1": the three columns lie in
  the 2-dimensional F_4 cap V_2, so some relation holds; the stated form needs A mu_2 1, C A mu_2 1 independent (minor).

**The gap.** In the case D(1) (bA = b(1-C)) the note uses the reflected tableau when dim Fhat_8 = 11. There the
reversed schedule starts with widths **2, 2, 2** (the original steps 16, 15, 14), not 1, 2, 2; the note excludes
d_4 = 3 there but the d_4 = 4 case at that end is not covered by the claim's hypothesis ("widths 1, 2, 2"). So the
reduction as written is incomplete.

**Repair [P].** *If a generalized tableau of order p >= 2 has the fewest stages and satisfies D(1), then at most one
stage has a zero column of A.* Proof: let i have a zero column. Then (b u A)_i = 0 for every row b u, so (b w)_i = 0
for every word w containing A, and (b C^m)_i = b_i c_i^m. D(1) at stage i reads 0 = (bA)_i = b_i (1 - c_i), so
b_i c_i^m = b_i. Hence the restriction of span(bW) to the set Z of zero-column stages is spanned by b restricted to Z,
of dimension <= 1, while SP lem:min says bW spans all rows. So |Z| <= 1. QED.
(The same argument for columns: in a column-spanning tableau at most one stage has a zero row, since c_i eta_i = 0
there; this also gives "one stage at step 0" without merging.)
In the two-processor 33-stage tableau the two stages of step 16 have zero columns, so **D(1) is impossible**, the
reflected end never occurs, and only the column end with b hat-mu_1 != 0, d_4 = 4, d_5 = 5 and widths 1, 2, 2 remains.
With this the claim of Section 5 holds as stated [P, conditional on the open case]. I suggest replacing the
reflected-end paragraph by this argument and stating that the remaining case has b hat-mu_1 != 0.

## 6. Computations

All in this folder; own code (`plow.py`: tableaux, word columns/rows with polynomials, echelon forms by step, profiles),
written from the definitions, not from the note's `profile.py`.

1. **Midpoint extrapolation, d_k = k(k-1)/2 [X].** Gragg extrapolation with step numbers 2, 4, ..., p as one tableau
   (17, 37, 65 stages for p = 8, 12, 16). Caterpillar conditions |w| <= p-1 hold exactly; all 2^p conditions with
   |w| = p fail (p = 8, 12). d_k = 0, 1, 3, 6 (p = 8), 0, 1, 3, 6, 10, 15 (p = 12), 0, 1, ..., 28 (p = 16): k(k-1)/2 for
   every k <= p/2, independent of the schedule. With my own McNaughton wrap-around schedule on floor(p/4)+1 processors,
   the tables g_k(j), j = 0..p, agree exactly with the note's logs `logs/profile_midpoint_p{8,12,16}.log` for every k
   (`mcnaughton.py`, `mcnaughton.log`, `mcnaughton16.log`), and all pivots of E_k lie in steps <= k.
   **Correction to the note's description:** it says g_k(j) = k+1-j "except for k = p/2 and p/2 - 1". For p = 16 the
   exceptions are k = 5, 6, 7, 8 (g_5 = 6, 5, 4, 4, 2, 1, 0, ...; g_6 = 7, 6, 6, 5, 4, 2, 1, 0, ...); for p = 8 only
   k = 4 deviates. Also, the lists (e.g. "g_8 = 9, 8, 8, ...") start at j = 0; at j >= 1, g_k(j) <= k (Lemma 1), so
   this should be said.
2. **Tests of Lemmas 1, 2, 3 and Corollary 3a** (`run_checks.py` -> `run_checks.log`; `run_random.py` ->
   `rand8.log`, `rand8b.log`, `rand12.log`, `rand12b.log`) [X]: midpoint extrapolation p = 8, 12 with the level
   schedule, a wrap schedule, and about 450 random valid schedules in D = p, p+1, p+2, p+3 steps; Euler extrapolation
   p = 4..8; midpoint extrapolation with step numbers (2,4,6,10), (2,6,8,10), (4,6,8,10), (2,4,8,12) (order 8, depth
   up to 12, so Delta up to 5). Totals over these exact runs: Lemma 1 bound 24,051 (k, j) cases, Q(0) = 0 for 48,920
   basis polynomials, Lemma 2 17,109 (l, k, step) cases, Lemma 3 inclusion 24,981 quiet windows, strictness 1,064
   windows with A_j(k) != 0, Corollary 3a 2,098 cases. **No violation.**
3. **Stored methods** (`stored.py` -> `stored_1e-40.log`, `stored_1e-50.log`, `stored_1e-30_r3.log`) [N]: all 30
   files of `realization/parallel/methods/`, with their level schedules and 3 random schedules each, rank tolerances
   1e-30, 1e-40, 1e-50 (same d_k for all three). No violation (tolerance 1e-30 run: Lemma 1 3,224 cases, Lemma 2
   18,708, Lemma 3 inclusion 2,392, strictness 16, Corollary 3a 228). d_4 = 4 for the 11- and
   12-stage depth-8 tableaux, **5 for the 13-stage and 6 for the 15-stage two-processor tableaux** (so the note's
   parenthetical "the depth-8 two-processor tableaux of NOTES2 have d_4 = 4" holds only for the 11- and 12-stage ones;
   NOTES2 Section 3.7 states this correctly).
4. **Positive controls.** Lemma 1's bound with a wrongly assumed order 10 for the order-8 tableau reports 3 violations
   (`run_checks.log`, last lines). For Lemma 3, on the 100 non-quiet windows with A_j(k) != 0 (p = 12, McNaughton), the
   inclusion fails on 78 (`control_l3.py`, `control_l3.log`), so the test does detect failures.

## 7. Section 4.2 (trade-off in the joined layer model) [P in the model]

Checked against `quadratic/construct/NOTES.md`, Sections 2-4: tau_n <= n by induction (front f_{n-1} <= n-1 because a
front i needs a layer with top >= i); a layer has v - f stages and supplies v - i + 1 <= v - f functionals of order
>= i; the front reaches e only if e functionals of order >= e besides f -> f(0) exist (dimension of P_e^*); they come
from layers e..N, each with at most W stages, so W(N-e+1) >= e; joining (Theorem 2, second part after the first)
gives D = (N+1) + (N'+1) and W(Delta+2) >= e + e' = p-2. Arithmetic and the pipeline comparison (2R^2 >= R^2 + R)
are correct. Caveat (already in the note's wording, made explicit): in the model the front advances only by the count
of construct Section 3 (orders of rows as assigned by the construction); combinations of rows whose errors cancel at a
higher order are outside the model.

## 8. Not checked by me

Section 3 (Proposition 4 and its table), Section 4.1, the "level version of Theorem 1" in Section 2 (labeled [P] but
given only as a sketch; I did not check the inequality k+1 <= (delta+1)^2 + delta + (2 delta+2) P), and the
single-node-steps paragraph beyond reading (its key step, that J u = mu (t - lambda) u with lambda != 0 has no
nonzero polynomial solution u, is correct as I read it: v = J u satisfies v = mu (t - lambda) v', so v is a multiple of
(t - lambda)^n, and v(0) = 0 forces v = 0; I did not test the paragraph numerically).

## Files

`plow.py` (library), `run_checks.py`, `run_random.py`, `mcnaughton.py`, `stored.py`, `control_l3.py`; logs
`run_checks.log`, `rand8.log`, `rand8b.log`, `rand12.log`, `rand12b.log`, `mcnaughton.log`, `mcnaughton16.log`,
`stored_1e-30_r3.log`, `stored_1e-40.log`, `stored_1e-50.log`, `control_l3.log`. Reproduce:
`python3 run_checks.py; python3 run_random.py 8 300 0 3; python3 run_random.py 12 60 0 4; python3 mcnaughton.py 8 12;
python3 mcnaughton.py 16; python3 stored.py 1e-40 0; python3 control_l3.py` (each under 10 s).
