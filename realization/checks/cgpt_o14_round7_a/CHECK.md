# Check A of ChatGPT's round 7 on order 14 with 24 stages: ordinary II-beta / II-beta

Date: 2026-12-13. One checker (AI agent, "checker A": arguments and reproduction); a second checker (B) works
independently. Not peer reviewed, not formalized.

Scope: `cgpt/order14-24/bb/round7/` (README.md, degree.md, checks.log, boundary.js, boundary.json, compare.py,
controls.py, run_all.sh; a2.md is not checked), with the background `bb/round6/iib/` (README.md, lift.py, fit.py,
charfit.py), `bb/round6/degrees.md`, `bb/first-pivot-proof.md` and our pilot runs
`realization/one_more/order14_24_round6_runs/NOTES.md`. Version checked: SHA-256 of every file of `cgpt/order14-24/`
in `src_manifest.sha256` (taken 2026-12-13; the round-7 files are those dated 08:15-08:24). Nothing in `cgpt/` was
edited; all runs used copies. The pilot data in `/tmp/rk7/` pass their `SHA256SUMS`; the two `char-*.npy`/`points-*`
files for p = 1,000,003 are byte-identical to the workstation originals of the pilot.

Labels: [P] re-derived by hand; [X] exact computation (own or rerun); [M] modulo a prime; [N] numerical
(high-precision floating point, evidence only); [Q] quoted, not checked here (location given); [H] heuristic.

Notation as in the round-7 README: k, X opening parameters, D the double node, c the scale, T, s, beta from the
cofactors of rows 4-6, n_j the primitive moments, f, u = D_z f + s f, W' the opposite plane, tau = det(b I - x L)
the reflected trace, S the moving source curve (324 sheets over the k-line, birational to the degree-612 curve of
the first-pivot proof), d the degree of tau on the normalization of S (= base degree of the primitive
characteristic form). "Branch" = point of the normalization.

## 1. Verdict

| Claim | Verdict |
|---|---|
| 1. One-prime replay of the 13,829-point layer gives 13,829 distinct simple zeros of tau in characteristic 0, each excluded for both eigenline assignments | **Correct** [P, X mod p] given the quoted round-5 II-beta opening criterion (FINDINGS 213) and the first-pivot results. lift.py tests every unit the argument needs (list in Section 2). One gap in the write-up, filled here: the README does not say why the lifted points lie on S; the argument of its own boundary section applies (Section 2.3). |
| 2. Boundary contributions 467 at c = 0 and 88 at c = infinity (555 in all), all inadmissible | **Correct** [P, X, M], and every order of tau confirmed independently [N] on the original equations with an own implementation of tau (Section 3). Two wording remarks (Section 3.6). `run_all.sh quick` reproduces checks.log line for line. |
| 3a. degree.md lower bound d >= 14,757 from one prime | **Correct** [P]; its inputs are now checked rather than quoted: our own recheck of the proportionality of all 39,998 sampled characteristic polynomials to the fitted array at p = 1,000,003 [M] (Section 4). It still rests on the correctness of the round-6 sampler (sample.cpp) and the round-6 interpolation bounds [Q]. |
| 3b. Upper-bound certificate formats (pencil with row degrees; 438 fibres; dimension test; scalar fit at 106,108 fibres; Sylvester height bound) | **Correct as criteria** [P], given the quoted pole bounds (91,350 from round 6; 3,900 and 4,101 from round 4). No certificate exists yet; the upper bound d <= 14,757 is open, as the README says. |
| 4. `run_all.sh compare` and `replay` with `/tmp/rk7` | **Reproduced**, output identical to checks.log (Section 5). |

**Statement that holds** [P, X, M, N; Q as listed in Section 6]: on the normalization of the moving II-beta source
curve S, tau has at least 14,384 zeros counted with multiplicity (13,829 simple zeros with finite nonzero scale
and 555 at c = 0 or c = infinity), each excluded (the 13,829 by both eigenline assignments failing the opposite
II-beta opening; the 555 because the scale is 0 or infinite); and d >= 14,757. Hence at least 373 zero
contributions of tau are not yet accounted for, and the pair is **not yet excluded**: the missing step is an upper
bound d <= 14,757 (the fitted value at two primes) together with an account of the 373 remaining contributions,
or another route.

## 2. Claim 1: the one-prime replay of the 13,829-point layer

### 2.1 The argument [P]

Let h be the monic squarefree degree-13,829 polynomial (p = 1,000,003), R = F_p[k]/h a product of separable fields.
For each geometric root k_0 of h let O be the unramified extension of Z_p with residue field F_p(k_0). The
quantities E, P, Q (lift.evaluate) and tau (paired.quantities) are rational functions with p-integral
coefficients (all denominators in input.py, paired.py and the inverse moment matrix involve only primes <= 13)
whose denominators are units at the residue point (u, D T, the rref pivots, det H). So they are regular functions in
the local ring at the residue point, and:

1. The three columns ((F(x + h e_j) - F(x))/h mod h), F = (E, P, Q), x = (X, D, c), k fixed, are the Jacobian
   d(E,P,Q)/d(X,D,c) mod h (Taylor). Elimination with unit pivots shows it is invertible on every factor.
2. The corrected x + h delta solves F = 0 mod h^2; since h = (k - k_0) times a unit locally, this is the 1-jet of the
   curve germ {F = 0} at the residue point, parametrized by k. tau along the jet is divisible by h and tau/h is a
   unit mod h, so d tau/dk along the curve is h'(k_0) (tau/h)(k_0) != 0 (h' is tested to be a unit).
3. The 4x4 Jacobian of (E, P, Q, tau) in (k, X, D, c) has determinant det(d F/d x) * (d tau/dk along the curve)
   (Schur complement), a unit. Multivariate Hensel lifting gives a unique O-point reducing to the residue point; it
   is a simple isolated solution of a system over Q, hence algebraic. Distinct residues give distinct points.
4. At that point the curve {E = P = Q = 0} is smooth with local parameter k and tau has a simple zero.
5. Exclusion: the opposite operator has distinct eigenvalues (w - Y a unit), normalized eigenlines (unit first
   coefficient), and for both assignments the recurrence cubic has a unit leading coefficient and constant gcd with
   the compatibility minor over the residue field. A characteristic-0 opening node would be integral over O (unit
   leading coefficient) and its reduction a common root of both polynomials, which the gcd excludes. The criterion
   itself (cubic and minor decide an opposite II-beta opening) is the round-5 criterion checked in FINDINGS 213 [Q].

### 2.2 What lift.py tests, against the argument's list [X: code read; P]

Every inversion goes through `algebra_mod.E.inv`, which raises `Split` (split the algebra, retry on both factors) for
a nonzero nonunit and `ZeroDivisionError` (fatal) for zero; `verify` asserts that a split is proper. So "unit" below
means a unit on every factor. All Euclidean steps of `gcd` invert the leading coefficient, so the degree sequence is
the same on every factor.

| Required by the argument (README list) | Where lift.py / eigenlines.py tests it |
|---|---|
| opening guard | `unit(ev(opening, X))` |
| a nonzero entry of its rank vector on each factor | first nonzero entry of `nonzero_vector`, `unit(...)` (a split moves to the next entry on factors where it vanishes) |
| affine pivot (rows 4-6) | division `t/u`, `s/u`, `beta/u` |
| c, D, T, D-T, D-X, T-X | explicit `unit` loop (D, T also through `/(2 D T)` in theta) |
| first coefficients of both vectors | `unit(f[1])`, `unit(v[1])` |
| E = P = Q = 0, moments, local scalar identity | residual loop; moment assert; `dop(v,y)+v-beta f == 0` |
| four-row pivot minors of the opposite plane | `rref` in `matrices` / `quantities` (each pivot inverted; rank 4 asserted) |
| det of the derivative pairing H | `matrix_inverse2(H)` |
| tau = 0 on the layer | `assert not (B*B - B*ss*trL + detL*ss*ss)` |
| nonzero tr S (selects the eigenvalue b/x) | `z = B/ss` |
| distinct eigenvalues | `unit(op['w'] - op['Y'])` (eigenlines only asserts nonzero; lift.py adds the unit test) |
| nonzero eigenvector normalizers | `v[1].inv()` in `assignments` |
| spectral differences across the ends | `unit(1 - w - l)` for l in (z, y), both assignments |
| both eigenline assignments; scalar-compatible one identified | `len(ops) == 2`, `scalar == [True, False]` |
| recurrence cubic: unit leading coefficient, gcd with the minor = 1 | `unit(op['rec'][-1])`; `len(gcd) == 1` in `assignments` |
| h' a unit | `unit(dh)` in `verify` |
| Jacobian of (E,P,Q) in (X,D,c) mod h invertible | elimination in `jet` with `.inv()` pivots |
| corrected point solves the rows mod h^2 | `evaluate(*lifted, 'trace')` re-runs the residual and scalar checks mod h^2 |
| tau divisible by h, tau/h a unit | `quotient(tau, h)` (asserts divisibility), `unit(v)` |

Extra tests not in the README list (harmless): the chart guards `table['nonzero']` = k^7 X^2 (k-1)^3 (as printed in
systems.json, `a^10 b^2 - ...` = a^7 b^2 (a-1)^3) and k(k-1); membership of S g in W'. Nothing the argument needs is
missing. A pivot that is zero mod h but not mod h^2 in the h^2 computation would raise `Split` with gcd = h, which
fails the assertion in `verify` (fail-fast, no silent wrong pivot choice).

Positive and negative controls: the replay at both primes accepts the whole layer in one piece (Section 5); the
pilot's full-size negative control (one coefficient of the proposed X changed) was rejected (pilot NOTES [Q]; our
own perturbation control of boundary.js data is also rejected, Section 3).

### 2.3 Correction: the lifted points lie on the moving component S [P, Q]

To count the 13,829 zeros towards d one needs them on S, not only on {E = P = Q = 0}. The README's lifting paragraph
does not say this; the argument of its boundary section applies: at each lifted point the curve {E = P = Q = 0} is
smooth with parameter k (point 4 above), so its image in the opening plane is a curve germ inside {H(k, X) = 0}.
H = (seven forced factors) * C with C irreducible of degree 612, and the orders of the forced factors are exact
(first-pivot proof: the residual has total degree 612, so no boundary order can increase [Q, checked earlier]); a
solution germ with admissible node over k = 0, X = 0 or delta (excluded by the opening guards anyway), L11, L22, L25
or L3 would raise one of these orders. So the germ lies over C, where the generic node and scale are unique, hence on
S. The same holds for the boundary arcs (README) and is what the count needs.

## 3. Claim 2: the boundary contributions

### 3.1 Reproduction [X, M]

`sh run_all.sh quick` on a copy (laptop; Node.js 26.13.1, Python 3.13.9, SymPy 1.14.0, NumPy 2.3.4): output identical
to checks.log (all 16 lines of the quick target and the three controls.py lines), 19 s. Log:
`logs/rerun_laptop.log`.

### 3.2 The local equations [P, X]

From the definitions B(p, q) = int_0^1 p(t) q(1-t) dt (= `paired.pair`), J = integration from 0, D_z f =
(t - z) f' + z f'(0) K', z = 1 - cT, y = 1 - cD, `code/scaled_rows.py` verifies symbolically [X]:
r_0 = cT Jf(1) + (s-2) theta + (1-cT) f_1/56; r_j = j T n_{j-1} + (s-2-j) n_j; the j-th moment of the scalar
identity D_y u + u - beta f = 0 equals exactly jD r_{j-1} - (j+1) r_j - beta n_j (j = 1..6), so the six README rows
are equivalent to the scalar identity; the four row formulas of "Computing the order in scaled coordinates" for
a = f, u (including the j = 1 entry c(Ja(1) - a_1/56)); theta = (54, -675, 3300, -7425, 7722, -3003) . (n_1..n_6).
By hand [P]: with L = c L-hat the operator in q = t/c is S G = qG' + G - (L-hat G)' + (L-hat G)'(0) K'(cq), and
tau = c^2 det(tr(L-hat S) I - tr(S) L-hat) (2x2); the reductions at c = 0 ((6-2s-beta) n_1 = 0; beta = 6-2s,
12-3s, 20-4s for the three leading-moment patterns, with the unit factors s-6, s-7, s-8 as stated); the diagonal
coefficient (j+1)(j+2-s) - beta = (j-p)(j-q) at s = p+q+3, beta = -(p+1)(q+1); the X = 0 values s = p+9,
beta = -7(p+1) and the factor (m-p)(m-6). `code/origin_quartic.py` [X] recomputes, from the README moment formula,
the central values A_j at (k*, 0) (only A_m vanishes, with nonzero k-derivative) and the quartics in d from the
three displayed central equations: both equal the README's coefficient lists up to the factors -125/18 and -1/16,
and are squarefree.

### 3.3 Independent numerical confirmation of every order [N]

Method (`code/origeq.py`, `code/follow.py`): an own implementation of the ORIGINAL first-pivot rows E, P, Q of
lift.py (polynomial data exported from input.py by `code/export_iib.py`) and of tau from its definition (own kernel
basis and pivoting). Validation: at 43 points modulo 1009 (the three places of round6/iib/places.txt and 40 random
points) it agrees exactly with lift.evaluate and paired.quantities (`logs/validate_modp.log`) [X mod 1009]. Each
branch is followed at fixed small c (or 1/c) by Newton's method in (k, X, D) at 80-300 digits, starting from the
center (c = 0 groups), from the README leading terms (X = 0 groups) or from the truncated formal arcs computed by
a copy of boundary.js (infinite-scale groups; `code/make_dump.py` adds only an export of the series). The order of
tau, of k - k*, X - X*, D in the arc parameter is the slope of log|.| between successive parameter values.

| Group (README) | Branches tested | Parameter | Measured order of tau | Other measured orders | README |
|---|---|---|---|---|---|
| 10k^3-7k^2+7k-1, s = 7 | 3 of 3 | c | 2.000 | k-k*: 1 | 2 |
| 6k^3-9k^2-3k+1, s = 9 | 3 of 3 | c | 3.000 | k-k*: 1 | 3 |
| (3,5): 6k^2-7k-6 | 2 of 2 | z, 1/c = rho z^2 | 1.000 | k-k*, X-X*, D: 5; 1/c: 2 | 1 (ramification 5) |
| (4,5): 22k^3-23k^2-11k-13 | 3 of 3 | z | 2.000 | k-k*: 5; 1/c: 2 | 2 |
| (4,6): 18k^2-17k-17 | 4 of 4 (2 per root, distinct) | z = 1/c | 4.000 | k-k*: 3 | 4 |
| (3,6): k = 5/3 | 2 of 2 (distinct) | z = 1/c | 4.000 | k-k*: 3 | 4 |
| X = 0, k = 5/3 | 12 of 12 (distinct) | z = 1/c | 2.00 | k-k*, X, D: 2 | 2 |
| X = 0, k = 3/2 | 12 of 12 (distinct) | z = 1/c | 2.00 | k-k*, X, D: 2 | 2 |
| k = 3/2, X = 2 | 2 of 2 (distinct) | z = 1/c | 4.00 | k-k*, X-X*: 3; D: 3 | 4 |

For the X = 0 groups the first-order offset (k - k*)/X predicted from row m agrees with the computed one on all 24
branches (README: "(k - k*)/X has nonzero limit"). For the infinite-scale groups the Newton solution of the
original equations differs from the truncated boundary.js arc by O(z^N) (e.g. 1e-135, 1e-159, 1e-183 at z = 1e-3,
1e-4, 1e-5 for (3,5)), so the formal arcs are arcs of the original system. Output: `logs/arcs_numeric.txt`,
`logs/origin_numeric.log`, `logs/cubic_numeric.txt`.

Groups over large residue algebras (110, 80, 12, 24 branches): these are certified only modulo p by boundary.js
(Hensel with the six-row Jacobian; the order from a unit leading coefficient). As an independent check, a random
search in characteristic 0 (`code/zero_search.py`; Newton on the c = 0 system E = theta = 2s-6+beta = 0 or
E = theta = n_1 = 0 from random complex starts; each center then followed at c = 1e-6, 1e-7 with the original
equations; 2,000 starts, 437 converged records) found, after removing duplicates:
60 centers of type 'n_1 != 0, generic' (claimed 110), 4 with s = 0 at roots of the sextic (claimed 12), 21 with
n_1 = 0, n_2 != 0 (claimed 80), 23 with n_1 = n_2 = 0 and D != T (claimed 24: we found 8, 8, 7 over k = 1/2 and the
two roots of 3k^2 - 3k - 1), and the 3 + 3 rational-cubic centers. At every one of them the measured order of tau
in c is 2 (3 for the s = 9 cubic), and k - k* has order 1, 2 and 3 in c for the three leading-moment patterns, as
the README says (coordinates vary at order 1, 2, at least 3). The only other centers found violate a chart guard
(D = X; or k = D = u = 0) or are the D = T centers of Remark 3.5.2. This is a sample, not a count; it shows no
center type beyond the README's groups and no order different from the README's. Results:
`logs/zero_search_summary.txt`, raw records `logs/zero_search/`.

### 3.4 Lifting, distinctness, inadmissibility [P]

- Lifting: groups 0-2 and the n_1 = n_2 = 0 group by the invertible six-row Jacobian in (k, X, D, T, s, beta) at
  c = 0 modulo p on every factor of a squarefree residue algebra (`jac(v).f` is a unit) [X mod p, P]; the rational
  cubics and the infinite-scale and X = 2 arcs by invertibility over the exact number field (`R.invert(A)`) and
  Taylor solution with every residual coefficient zero [X]; the X = 0 groups by the triangular structure (units
  checked in the quartic algebras modulo one prime, which suffices since the quartics are squarefree mod p)
  [X mod p, P]. The numerical continuation of Section 3.3 confirms that each listed arc is a branch of the original
  system and that the branches within each fibre are distinct [N].
- Distinctness across groups: c = 0, c = infinity and finite nonzero c (the 13,829) are disjoint; within c = 0 the
  five base supports are pairwise coprime (checked in `execute`), the n_1 = n_2 = 0 group is separated by the
  leading moments; within c = infinity the base values differ (6k^2-7k-6, the cubic, 18k^2-17k-17, k = 5/3 with
  X -> 5/2 or 0, k = 3/2 with X -> 0 or 2); within a fibre the README separators (D + 5X + 95k, k + D, w, d/u^2,
  sign of w(0)) and our numerics agree.
- Membership in S: as in Section 2.3 (the README argues it in its scale-zero section); for the arcs the chart guards
  are nonzero on the punctured arc (README; boundary.js `checks` gives their finite orders).
- Inadmissible: every center has c = 0 or c = infinity.
- Arithmetic: 220 + 160 + 24 + 6 + 9 = 419; + 48 = 467; 2 + 6 + 16 + 8 = 32, + 48 + 8 = 88; 467 + 88 = 555;
  13,829 + 555 = 14,384 = 14,757 - 373; 373 = 36 + 140 + 104 + 9 + 2*42 [X]. In the fitted zero section modulo
  both primes the fixed factors have exactly the multiplicities these orders predict (compare.py) [M].

### 3.5 Remarks (no effect on the claim)

1. **T = X holds at the two n_1 = n_2 = 0 centers in characteristic 0, not only modulo the prime.** Our search found
   them at k = 1/2, s = 2, X = 1/2 +- sqrt(6)/4 (numerically X = -0.11237..., 1.11237...), with T - X = 0 to 80
   digits. Following both arcs: tau has order 2 and T - X has order exactly 3 in c [N], as the README's argument
   requires ("its third coefficient is a unit"). Only the README's wording ("vanishes modulo the prime") understates.
2. The c = 0 system with n_1 = n_2 = 0 also has centers with D = T over 3k^2-3k-1 at which tau does not vanish
   (measured order 0) [N]. This is consistent with the README taking only the 24 solutions with D != T.

## 4. Claim 3: degree.md

### 4.1 Lower bound d >= 14,757 [P]

Re-derived. F = primitive characteristic polynomial of multiplication by tau over Q(k) (Y-degree 324, base degree d;
d = deg (tau)_0 on the normalization by the round-6 divisor argument, which I re-derived: the local primitive
product of the sheet values v_i Y - u_i Z has order sum_P ord_P(tau)_0 at each base point). At a good residue k_0
(full degree, unit denominators, unit pivots), the local ring O = Z_(p)[k] localized at (p, k - k_0) contains the
coefficients of the moving equation C (Gauss's lemma, the forced product having nonzero reduction), O[X]/C is free
of rank 324, tau is given there by regular formulas whose generic fibre is the true tau, so the monic characteristic
chi_O in O[Y] equals F/lc_Y(F) and reduces to the sampled chi_{k_0}. Hence F-bar(k_0, .) = lc_Y(F)-bar(k_0) chi_{k_0},
proportional to A(k_0, .) (also if F-bar(k_0, .) = 0). If d < e = 14,757, every minor A_i F-bar_j - A_j F-bar_i has
degree <= 2e - 1 and vanishes at r >= 2e = 29,514 distinct points, so F-bar = B(k) A (gcd of the A_i is 1), forcing
deg F-bar >= e > d, a contradiction. Correct; it needs one prime and no primitivity of the reduction.

What it assumes and from where:
- The array hypotheses [X]: compare.py checks gcd(row 0, row 324) = k^28, row 203 has nonzero constant term (so
  the gcd of all rows is 1) and row 64 has degree exactly 14,757; rerun, identical.
- The 39,998 comparisons [Q in the README, from the pilot log]. **Now rechecked [M]**: `code/recheck_charfit.py`
  re-reads the 39,998 raw samples on the workstation (`char-1000003-*.txt` of the pilot), evaluates all 325 rows of
  `char-1000003.npy` (the same file as in /tmp/rk7) at every sampled k_0 and checks the 325 cross products with the
  top row: 39,998 samples at 39,998 distinct k_0 (> 29,514), A_324(k_0) != 0 at every one, and all 325 cross
  products agree at every one; a perturbed sample is rejected (`logs/recheck_charfit_1000003.log`; 12 minutes,
  0.7 GB). The same holds at p = 1,000,033 (`logs/recheck_charfit_1000033.log`), not needed for the bound.
- The correctness of the sampler (round-6 `sample.cpp`: degree-324 fibre algebra, the regular recovery of D, c, the
  reflected operator, and the characteristic polynomial; each sample cross-checked there against independent
  resultants at four values of Y) and the interpolation bounds 324 and 570 of the round-6 README [Q]. The
  replayed 13,829 points do not depend on this input.
- The upper bound d <= 91,350 (round-6 degrees.md) [Q]; used only for the stated range, not for the lower bound.

### 4.2 Upper-bound certificate formats [P]

- **Pencil**: from A F = tau B F with det B != 0, B^{-1}A is the matrix of multiplication by tau, so
  det(YB - ZA) = det(B) chi; by Gauss's lemma det(YB - ZA) = g(k) F with g in Q[k] nonzero, so
  d = deg_k F <= sum_j e_j. 147*45 + 177*46 = 324*45 + 177 = 14,757 [X]. The 325-value exact-degree variant is
  correct (Vandermonde: the gcd of F(k, y_l) over 325 distinct y_l is the content of F, i.e. 1).
- **Verification cost**: a residual row R_j = sum (A_ji - tau B_ji) F_i lies in L(Delta) with deg Delta <=
  35,445 + 91,350 + 324 e (pole bounds of the basis, of tau, and of degree-e polynomials in k); at an accepted fibre
  all functions are regular, so the 324 points are outside supp Delta, and vanishing at more than deg Delta points
  forces R_j = 0. 35,445 = 17*420 + 2*3,900 + 5*4,101; 420 = 1,068 - 648 with 1,068 = 57*9 + 3*185 and
  648 = 82 + 50 + 56 + 112 + 342 + 6; 35,445 + 91,350 + 324*46 = 141,699 < 438*324 = 141,912; e + 392 fibres for
  degree e (126,795/324 = 391.3) [X]. The 3,900 and 4,101 pole bounds of D and c are from round 4 [Q]. Independence
  of the 324 basis functions over K from one nonzero specialized 324x324 determinant is correct (clear denominators
  in the local ring, reduce a primitive relation).
- **Dimension test**: re-derived. With K = O^n -> W-sheaf -> 0 the kernel has no sections, so it is a sum of O(a_i),
  a_i <= -1; h^0 of its twist by 1 is 2n - dim(W + kW) = #{a_i = -1}, so dim(W + kW) >= n + m always, and equality
  forces deg = n - m; similarly deg V-sheaf >= l - m; the determinant of the pencil (inclusion, multiplication by tau)
  is a section of a line bundle of degree <= n - l divisible by the characteristic form, so d <= n - l. The "N
  generators" version (2N - n_0 - m independent constant relations, plus modular ranks n_0, l_0 and rank m of V over
  K) is correct: n_0 + m >= dim(W + kW) >= n + m >= n_0 + m. The sharpness and existence paragraphs were read, not
  rechecked in detail; they make no claim used elsewhere.
- **Scalar fit**: 14,757 + 91,350 = 106,107, so 106,108 fibres suffice [P]; the Sylvester bound
  ||C||_1^r (||A||_1 + ||B||_1)^324 and the CRT threshold 4ML are correct [P]. Cost figures [Q, H].

## 5. Claim 4: compare and replay

On the laptop, in a fresh copy, with the round-five build (`bb/round5/build.sh`, FLINT 3.6.0):
`run_all.sh compare /tmp/rk7` (2 s) and `run_all.sh replay BUILD /tmp/rk7 1000003` and `... 1000033` (9 s each):
output identical to checks.log, including "[(13829, 'simple, both assignments fail the IIb opening')]" at both
primes (`logs/rerun_laptop.log`). As the README says, the second prime adds no count (same layer size, independent
evidence only); the comparison lines labeled [M] concern residue supports only.

## 6. Inputs quoted, not checked here

- First-pivot proof (`bb/first-pivot-proof.md`): seven forced factors with exact orders, irreducible degree-612
  residual, unique generic node and scale (checked in earlier rounds, FINDINGS 208/213 context).
- The II-beta opening criterion (recurrence cubic + compatibility minor, `eigenlines.IIb`), checked in round 5
  (FINDINGS 213; caveat there: the opening-II guard k not in {0, 1}).
- Round-6 sampler and interpolation bounds; the projective degree bound 91,350 (round-6 degrees.md); round-4 pole
  bounds for D and c.

## 7. Files

- `code/`: `export_iib.py`, `run_export.sh` (export of the input.py polynomials), `iib_eqs.json` (the export),
  `origeq.py` (own rows and tau), `validate_modp.py`, `validate_modp.sh`, `follow.py` (Newton continuation),
  `readme_moments.py`, `scaled_rows.py`, `origin_quartic.py`, `origin_numeric.py`, `cubic_numeric.py`,
  `make_dump.py`, `arcs_numeric.py`, `zero_search.py`, `summarize_zero.py`, `tx_centers.py`, `recheck_charfit.py`.
- `logs/`: reruns and outputs named above.
- `src_manifest.sha256`: SHA-256 of the checked `cgpt/order14-24/` files.

Reproduction: see `NOTES.md`.
