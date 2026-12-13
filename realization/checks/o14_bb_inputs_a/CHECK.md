# Check A of the quoted inputs of the B-B part of the order-14, 24-stage proof

Date: 2026-12-13. One checker (AI agent, "checker A"); a second checker (B) works independently. Not peer reviewed,
not formalized.

Scope: the three inputs that FINDINGS 213, 229 and 230 quote without a check (lists in
`realization/checks/cgpt_o14_round6_a/CHECK.md` Section 7 and `cgpt_o14_round6_b/CHECK.md` "Not checked"):

1. the guard exclusions and the generic-rank / invertibility witnesses of `cgpt/order14-24/bb/README.md` (rank four
   of the plane and invertible pairing H at physical points, parent README Section 9), and the B-B finiteness proofs
   (`bb/README.md`, `bb/first-pivot-proof.md`) as far as rounds 5 and 6 use them;
2. the degrees deg(a, D, c) = (54, 90, 72) of the I-beta and II-alpha source coordinates on the normalization
   (`round4.md`, "Global sizes"; used for the pole bounds of round 6) and the I-alpha degrees (18, 36, 18) of round 5;
3. ChatGPT's exact verifier `bb/round5/exact.cpp` for the I-beta and II-alpha identities tau U = H C_D.

Version checked: copy of `cgpt/order14-24/` taken 2026-12-13 08:24 (+03), SHA-256 of all 315 files in
`src_manifest.sha256` (the folder was being edited while the copy was made; the files used here, `bb/*.py`,
`bb/round5/*`, are byte-identical to the copy used for the round-5 workstation runs). Nothing in `cgpt/` was edited;
ChatGPT's scripts were run on the workstation copy. The identity files and integer source tables of the round-5 runs
were read in place (read only); SHA-256 of the identities 4720eaeb... (I-beta) and 258b52c5... (II-alpha), as in the
run notes (`logs/ws/identity_sha256.txt`).

Labels: [P] re-derived by hand; [X] exact computation (own, or a rerun of ChatGPT's code, said which); [M] modulo a
prime; [Q] quoted, not checked here (location given); [H] heuristic.

Notation (as in round6/README.md): a = X (I-beta) or k (II-alpha) is the opening parameter, D the normalized double
node, T the normalized simple node, c the scale, z = 1 - cT, y = 1 - cD; C(a, D) the source curve (bidegree (90, 54)
in (a, D)), Sigma its smooth projective normalization; P(c), Q(c) the two scale polynomials (degrees 6 and 7);
f in V_6 = span(t, ..., t^6) the stage-nine polynomial, v = D_z f, u = v + s f, W = <f, v>,
W' = Ann_{V_6}(W + JW); H, T the two pairings on W' x W, L = T H^{-1}, tau = det(bI - xL) (round6/README.md);
B(f, g) = int_0^1 f(t) g(1-t) dt the pairing, K the pairing kernel, kappa = B(K, 1) = 1/56.

## 1. Verdict

| Item | Verdict |
|---|---|
| 1a. Rank four and invertible H at physical points (Section 9) | **Correct as an argument** [P, Q]: the algebraic steps re-derived and checked symbolically (four-entry formula, Cauchy determinant, T = diag(nodes) H in node bases) [P, X]; the RK-structure inputs (the annihilator identity U = Ann(U' + JU'), nonzero endpoint derivatives, spectral disjointness) are quoted from Section 9 [Q]. |
| 1b. Generic rank four, invertible H and tau not identically zero on the I-beta and II-alpha source curves | **Correct** [X, M]. ChatGPT's witnesses (1009, 3, 28, 559) and (1009, 3, 33, 440) reproduced by rerun [X rerun]; independently, on four rational fibres per source (a0 = -2, -1/2, 3, -3) an exact computation over Q[D]/C(a0, D) with checker B's code finds rank four, unit det H and tau a unit at all 54 points [X]. |
| 1c. Guard exclusions used by round 6 (opening factors, restored verticals, zero nodes, rank at most two / singular lines, D t u != 0) | **Correct, with the computational parts reproduced but not independently recomputed** [P, X rerun, M]. Hand arguments re-derived and their algebra checked [P, X]; all of ChatGPT's scripts rerun with output identical to `checks.log` / `round4.log` [X rerun]; own modular check that Res_c(P, Q) = C x (factors of a(a-1)q(a)v(a) num(T) den(T)) with C exactly once [M]. One small inaccuracy in a hand argument (remark 1, Section 6); no error affecting a conclusion. |
| 1d. First-pivot proof | **Not used** by the exclusions of FINDINGS 213, 229, 230 (it enters only the alternative 12,600 bound of `round6/degrees.md`, which is not needed, and the open II-beta/II-beta pair). Its scripts were rerun; outputs agree with the statements of `first-pivot-proof.md` (no archived log of the current version) [X rerun]; not checked further. |
| 2. deg(a, D, c) = (54, 90, 72) (I-beta, II-alpha); (18, 36, 18) (I-alpha) | **Correct** [X, M]. C irreducible over Q (FLINT, own call) and primitive, so deg a = 54, deg D = 90 [X]; deg c = 72 from the minimal polynomial of c = U/V over Q(a), reconstructed modulo 10^9+7 from 240 specializations with 20 hold-outs, c separating the fibres at all 260 specializations [M]; ChatGPT's exact projection (unique mixed factor of bidegree (72, 54)) rerun [X rerun]. The same own code gives 18 for I-alpha (positive control; also [X] in o14_round5_a). |
| 3. exact.cpp: "accepted fibre" = identity tau U = H C_D exact at 54 distinct points of Sigma with unit denominators; distinct fractions give distinct zeros | **Correct** [P, X]. Code read line by line (Section 4); FLINT's invertibility test detects zero divisors in the reducible fibre algebras [X]; corrupted identities (one coefficient of U_0, H or U_53 changed by 1) abort with "nonzero exact identity residual" for both sources [X]; tau of the verifier equals an independent exact tau (checker B's own source, scale and reflected-operator code, run over Q) coefficient by coefficient on all four tested fibres of each source (a0 = -2, -1/2, 3, -3) [X]; all eight fractions skipped in the full runs are non-squarefree fibres [X]. |

**Corrections:** none that change a conclusion. Remarks in Section 6.

## 2. Item 1: guard exclusions, rank and invertibility, first pivot

### 2.1 What rounds 5 and 6 use

Round 6 (five pairs) needs: (i) tau is a well-defined rational function on Sigma, not identically zero, with W of
rank four and H invertible generically (for the identity and the pole bound); (ii) at every physical point the four
rows f, v, Jf, Jv have rank four, H is invertible and tau = 0 (so the identity forces H(a) = 0); (iii) every physical
point lies on C, i.e. the factors of Res_c(P, Q) other than C, namely a, a - 1, the opening quadratic
(2a^2 - 6a + 5 or 6a^2 - 15a + 10), the restored vertical (2a - 5 or a - 2) and D t u, carry no physical point;
(iv) the critical-point analysis (checked in cgpt_o14_round6_a). Round 5 (I-alpha) uses the same Section-9 facts for
the I-alpha source and round 3 (quoted in FINDINGS 213, not in this scope). Neither uses finiteness of any pair, so
`first-pivot-proof.md` and the finiteness parts of bb/README ("finite physical candidates") are not inputs of
FINDINGS 213, 229, 230; `round6/degrees.md` (bound 12,600) uses the first-pivot component argument, but the 9 p0
bound of round6/README suffices for the accepted counts (cgpt_o14_round6_a, Section 2).

### 2.2 Section 9: rank four and invertible H at physical points [P, Q]

Re-derived (symbolic checks in `code/hand_checks.py`, log `logs/laptop_hand_checks.log` [X]):
- K = t - 27t^2 + 225t^3 - 825t^4 + 1485t^5 - 1287t^6 + 429t^7 from its definition, kappa = 1/56, K(1) = 1;
  B(K', g) = kappa g'(0) and B(f, t g') = B(f', g) - B(t f', g) - B(f, g) on V_6; J D_z f = (t - z) f - Jf + z f'(0) K;
  B(p', Jh) = B(p, h) for p(0) = 0 [X, random polynomials].
- Four-entry formula [P]: with E = B(a', d), F = B(t a', d), h = kappa a'(0) d'(0), the conditions B(a, d) = 0,
  B(D_lambda a, d) = 0, B(a, D_mu d) = 0 read F = lambda (E - h) and E - F = mu (E - h), hence
  (1 - lambda - mu)(E - h) = -h (checked symbolically [X]).
- In node bases (a_i with node lambda_i, d_j with node mu_j) H_ij = -kappa a_i'(0) d_j'(0) / (1 - lambda_i - mu_j), and
  det [1/(1 - lambda_i - mu_j)] = (lambda_1 - lambda_2)(mu_1 - mu_2) / prod (1 - lambda_i - mu_j) [X]. So H is
  invertible iff the four endpoint derivatives are nonzero, the nodes at each end are distinct and all
  1 - lambda - mu != 0 [P]. B(D_lambda a, d) = 0 gives T_ij = lambda_i H_ij, so L = diag(lambda) in node bases [P].
- Quoted [Q: README Section 9]: the four endpoint derivatives are nonzero (monomial argument using the RK stage
  columns), 1 - lambda - mu != 0 (spectral disjointness, six-stage bridge argument), distinct nodes, and
  U = Ann_{V_6}(U' + JU') with the four functionals independent (rank four), which rest on the RK column structure
  and the prefix ranks. These are statements about Runge-Kutta stage columns that cannot be recomputed from the
  polynomial data; I read them and found no gap, but did not re-derive the column arguments.
- Physical points have H invertible in the opposite order (W' x W) by the same Cauchy argument with the ends
  exchanged, as used in round6/README.md [P].

### 2.3 Generic witnesses [X]

- Rerun of `bb/regular_b.py` and `bb/round4_degrees.py` (Ib, IIa): "proper opposite cut ... place 1009 3 28 559
  membership nonzero False trace nonzero True" (I-beta), "1009 3 33 440" (II-alpha), and the cleared-trace check
  "agrees after multiplying by det(H)^4 and delta^3" - identical to `checks.log` lines 1658, 1667 and `round4.log`
  lines 213-219 [X rerun]. The witness code (`regular_b.witness`, `paired.quantities`) follows the definitions:
  simple root of C(k, D) mod p, unit u, t, T != D, full scale degrees with nonzero constant, linear scale gcd,
  rank four via rref (ZeroDivisionError otherwise), H inverted, membership residual zero, trace nonzero. Lifting
  (Hensel at a simple root, integral scales by the unit leading coefficient, unique residue scale) is standard [P].
- Independent: `code/tau_julia.jl` (checker B's source, scale and reflected-plane code, run exactly over
  A = Q[D]/C(a0, D)) at a0 = -2, -1/2, 3, -3 for both sources: scale gcd linear at all 54 nodes, the local scalar
  identity (D_y + 1)(D_z f + s f) = beta f holds, pivot columns (5, 6) with a unit 4 x 4 minor (rank four at all 54
  points), det H a unit, membership holds, tau a unit in A (`logs/ws/item3_julia_*.log`) [X]. Since every geometric
  component of Sigma (conjugate over Q) meets the fibre a = a0, tau, det H and the rank-four minor are nonzero on
  every component [P].

### 2.4 Guard exclusions [P, X rerun, M]

ChatGPT's scripts rerun on the workstation copy (`code/ws_item1.sh`, logs `logs/ws/item1_Ib.log`,
`item1_IIa.log`, `item1_misc.log`): `regular_b.py`, `singular_b.py`, `scales.py` (zero nodes, via `zero.py`,
`fibres.py`), `verticals.py`, `pencil_lines.py`, `round4_degrees.py` for Ib and IIa, and `export.py`,
`controls.py`, `ia_finite.py`, `round4_degrees.py Ia`. All 31 result lines are identical to lines of `checks.log`
or `round4.log` (`logs/compare_item1_reruns.txt`); each script ran in under 6 s.

Hand arguments re-derived (algebra checked in `code/hand_checks.py` [X]):
- **Pure direction** (moments n_j proportional to X^(j-2), j = 2..6): rows 4, 5, 6 of the local recurrence are
  X^(j-4) Q(j) with Q quadratic in j and j^2 coefficient (D - X)(T - X); three roots force D = X or T = X,
  excluded since both nodes differ from the beta node; at X = 0 row 4 is 12 D T n_2 != 0 [P, X]. (See remark 1.)
- **I-beta, 2a^2 - 6a + 5 = 0**: n_{j+1} = a n_j for j = 2..5 modulo this quadratic, so the pure direction [X].
  **a = 0**: the high tuple is (1, 0, 0, 0, 0), again the pure direction (X = 0) [X]. **a = 1**: n_j proportional to
  j(j-1); rows 4-6 are j(j-1) Q(j) with leading coefficient (D - 1)(T - 1), so D = 1 = X or T = 1 = X, excluded;
  `regular_b.py` also asserts t = a u (T = X) on a = 1 [X, X rerun].
- **II-alpha, 6a^2 - 15a + 10 = 0**: n_j = j a^(j-1) for j = 2..6 [X]; rows 3-6 are j a^(j-3) Q(j) with one Q, so
  Q = 0 at 4, 5, 6 forces n_1 = 1 from row 3 (DT != 0) [X]; the row is then the derivative evaluation, which
  violates the rank-three opening [Q: opening classification, `interior/README.md`]. a = 0, 1: opening guards
  k not in {0, 1} [Q].
- **Rank at most two / e = 0**: at rank three the affine solution needs e != 0 (the kernel is spanned by the
  cofactor vector) [P]; at rank at most two all cofactors vanish; `singular_b.py` finds one degree-4 base with a
  linear relative root per state and a parameter witness with coprime full-degree scale polynomials, and
  `pencil_lines.py` excludes the degree-72 orbit of the singular line (trace nonzero at a simple place) [X rerun;
  code read: necessary gcd/resultant tests, place tests as in 2.3].
- **Zero normalized node** (D = 0 or T = 0): `scales.py` with `zero.py`, `fibres.py`: base degrees 2 (D = 0) and 5
  (T = 0) per state, all residue scales fail the opposite tests ("opposite scalar"), deletion controls retain the
  root [X rerun].
- **Restored verticals** a = 5/2 (I-beta), a = 2 (II-alpha): `verticals.py` asserts scale degrees (5, 6), the
  degree-81 resultant with factors (1, 14), (1, 34), (33, 1), the linear factors in the guard D t u (t - D u), and
  a unit-trace place on the degree-33 factor [X rerun; code read].
- **Own check of the factor list** (`code/vertical_factors.jl`, log `logs/ws/item1_vertical_factors.log`): with
  checker B's source rows over F_p(a), p = 10^9 + 7, at two random D0 per state, Res_c(P, Q) = C(a, D0) (exactly
  once) times factors that all divide a(a-1)q(a)v(a) num(T) den(T); the pure-a part common to both D0 divides
  a(a-1)q(a)v(a) [M]. This independently confirms the guard list that round 6 relies on (ChatGPT's `critical.py`
  asserts the same exactly; rerun in cgpt_o14_round6_a).

Not re-derived: the exact gcd computations inside `singular_b.py`, `scales.py`, `pencil_lines.py`,
`verticals.py` (reproduced by rerun only; the logic was read and is a sequence of necessary resultant / gcd tests
followed by simple-place lifting as in 2.3).

### 2.5 First-pivot proof (not an input) [X rerun]

`round3_components.py`, `round3_first_pivot.py`, `round3_scale.py`, `late_pivots.py`, `node_collisions.py`,
`opening_lines.py` and the round-3 I-beta / II-alpha section scripts were rerun (`logs/ws/item1_firstpivot.log`).
63 of 67 result lines are identical to archived logs; the 4 others are the outputs of the current
`round3_first_pivot.py` (boundary orders [82, 82, 50, 7, 7, 19, 3], a degree-612 factor of multiplicity one, the
trace-unit place (1009, 7, 463)), which agree with `first-pivot-proof.md` but have no archived log (`round3.log`
holds an older version). The proof itself was not checked (outside the scope of rounds 5-6 conclusions).

## 3. Item 2: degrees of (a, D, c) on Sigma [X, M]

`code/item2_degrees.jl` (own code, Nemo; log `logs/ws/item2_degrees.log`), on the round-5 integer tables:
- C has bidegree (90, 54), content 1 in Q[a] and is irreducible over Q (FLINT factorization of the bivariate
  polynomial, 1.3 s) [X], both sources. Hence [Q(Sigma) : Q(a)] = 54 and [Q(Sigma) : Q(D)] = 90, so deg a = 54 and
  deg D = 90 [P].
- c = U/V (the table's global scale formula; equal to the common root of P, Q computed independently on the four
  exact fibres of 2.3 [X]): at 260 specializations a0 modulo p = 10^9 + 7 the characteristic polynomial of c in
  F_p[D]/C(a0, D) is squarefree, so c generates Q(Sigma) over Q(a) [M, with the specialization argument [P]]. Its
  minimal polynomial, written as a primitive G(a, X), reconstructed coefficientwise from 240 points (rational
  reconstruction, numerator + denominator degree at most 142 < 240) and checked on 20 hold-out points, has
  deg_X G = 54 and **deg_a G = 72** for both I-beta and II-alpha [M]. Hence deg c = [Q(a, c) : Q(c)] = 72.
- ChatGPT's exact computation (`round4_degrees.py`: the fixed-degree D-resultant of the scale polynomials has
  bidegree (219, 54) and a unique mixed irreducible factor (72, 54)) rerun with identical output [X rerun];
  together with the separation of c this gives deg c = 72 over Q [X].
- I-alpha (positive control of the method): C of bidegree (36, 18) in (D, T), irreducible [X], deg_a G = 18 for c
  over Q(D) [M]; this matches (18, 36, 18), proved exactly in `realization/checks/o14_round5_a` [X].

So (54, 90, 72) and (18, 36, 18) are correct. With the bidegrees (8, 3) of the moments and (5, 2) of t, u
(re-read in cgpt_o14_round6_a) they give d_f = 1062, d_z = 522 and the bounds used in rounds 5 and 6.

## 4. Item 3: the exact verifier `bb/round5/exact.cpp` [P, X]

### 4.1 Reading of the code

- **Input.** `forms[0..10]` = C, U/common, V/common, t, u, n_1..n_6 of `export.py` (terms a^i D^j); `I` = the
  inverse six-moment pairing; `sheets` = max D-exponent of C = 54; the identity file must have exactly
  sheets + 1 = 55 rows (`assert`, active: `build.sh` compiles with -O2 and no -DNDEBUG): row 0 = H, rows 1..54 =
  U_0..U_53 in ascending powers of a.
- **Fibre.** For a0 = u/q: base = C(a0, D); accepted only if deg base = 54 and gcd(base, base') = 1 (squarefree).
  Then A = Q[D]/C(a0, D) is the product of the residue fields at the 54 distinct points (a0, D_i), all smooth points
  of C = 0 (C_D != 0), hence 54 distinct points of Sigma.
- **Units.** Every division is `inverse()`, which calls `_nf_elem_invertible_check` and throws (fibre skipped) on
  a non-unit. For a reducible squarefree modulus this test detects zero divisors: `code/test_nf_inv.c` on two
  reducible moduli (degrees 5 and 8, FLINT 3.6.0 as used) returns 0 on every zero divisor and 1 on units, with
  a * inv(a) = 1 [X]. Divisions: V (for c = U/V), u (for T), the four RREF pivots, det H. The free columns must be
  {5, 6}, so the 4 x 4 minor of columns 1-4 is a unit (product of the unit pivots). A membership failure also
  skips the fibre. Hence on an accepted fibre all denominators of the formula for tau are units at all 54 points,
  tau is regular there and the computed element is its value.
- **Operators.** `operators.hpp`: `dop` is D_z f = (t - z) f' + z f'(0) K' with K' = (1, -54, 675, -3300, 7425,
  -7722, 3003) [X, hand_checks.py]; rows B(f, t^j), B(v, t^j), B(Jf, t^j), B(Jv, t^j) with gram[i][j] =
  i! j!/(i+j+1)!; kernel basis N with identity on columns 5, 6; H(g, h) = B(g', h) - g'(0) h'(0)/56,
  T(g, h) = B(t g', h); L = T adj(H)/det H; S + I with S g = t g' - (Lg)' + (Lg)'(0) K' (coefficient j:
  (j+1) g_j + K'_j (Lg)_1 - (j+1)(Lg)_{j+1}); trace = (b - x L_00)(b - x L_11) - x^2 L_01 L_10 = det(bI - xL) with
  x = tr(S + I), b = tr(L(S + I)). This is tau of round6/README.md.
- **Identity.** H(a0) and U_j(a0) are evaluated exactly (`evaluate` returns sum f_j u^j q^(n-j) / q^n = F(u/q));
  U = sum_j U_j(a0) D^j; the test `out.trace*U - scale(ct,H)` with ct = d/dD C(a0, D) is equality in A, i.e. at all
  54 points; a nonzero residual throws `std::runtime_error`, which is not caught (abort, exit 134); only a fibre
  that reaches the end of the try block is counted.
- **Enumeration.** m = 1, 2, ...; v = 1..m with gcd(m, v) = 1; the pairs (m, v), (v, m) (m = v = 1 skipped); signs
  +, -: fractions u/q with q > 0, gcd(|u|, q) = 1, each value once. `code/enum_check.py`: indices 0..3879 give
  3,880 distinct reduced fractions (|u|, q <= 57) [X]. Distinct a0 give disjoint sets of points of Sigma. `mpq_class(u,
  q)` is canonical since gcd = 1 and q > 0.

So "accepted fibre" means exactly: C(a0, .) of full degree 54 and squarefree, every denominator a unit, and
tau U = H C_D at all 54 points [P]. This is what round6/README.md ("A smaller global pole bound") and the pole-bound
count require.

### 4.2 Negative controls [X]

`code/corrupt.py` writes copies with one integer changed; `exact` (built from the copy with the flags of
`build.sh`) on fibre index 1 (a0 = -2) (`logs/ws/item3_negctl_{Ib,IIa}.log`):

| Input | I-beta | II-alpha |
|---|---|---|
| Original identity | accepted (good 1, 54 zeros), 21 s | accepted, 37 s |
| U_0: coefficient of a^100 + 1 | abort, "nonzero exact identity residual" (exit 134) | abort (134) |
| H: coefficient of a^50 + 1 | abort (134) | abort (134) |
| U_53: last nonzero coefficient - 1 | abort (134) | abort (134) |
| Table: one numerator of n_3 + 1 (identity unchanged) | fibre skipped (not accepted) | fibre skipped |

A corrupted source table is rejected (it no longer satisfies the unit/membership tests), not accepted.

### 4.3 Comparison with an independent exact tau [X]

`code/exact_dump.cpp` is exact.cpp with one added block that prints tau, c and T (reduced representatives modulo
C(a0, D)) for each fibre that passed the unit tests; run on indices 0-7 it accepts the same 6 fibres as exact.cpp
(skipping 2/1 and 1/2). `code/tau_julia.jl` computes tau independently over A = Q[D]/C(a0, D): checker B's own
derivation of the local rows (T, s, beta, n_1, n_0 from rows 2-6), the scale c as the common root of P and Q by
Euclid in A[c] (all leading coefficients units, the gcd linear at all 54 nodes), f from its own six-moment inverse,
and its own reflected-plane code (rows f, u, Jf, Ju). Results (`logs/ws/item3_julia_{Ib,IIa}.log`,
`logs/ws/item3_compare_{Ib,IIa}.log`; Julia tau in `data/julia_tau_*.txt.gz`):

| a0 | I-beta: table c, T, moments agree; identity; tau equal to verifier's | II-alpha: same |
|---|---|---|
| -2 | yes; holds; **equal** (54 coefficients up to 7,923 bits) | yes; holds; **equal** (11,433 bits) |
| -1/2 | yes; holds; **equal** (8,577 bits) | yes; holds; **equal** (10,298 bits) |
| 3 | yes; holds; **equal** (7,748 bits) | yes; holds; **equal** (10,421 bits) |
| -3 | yes; holds; **equal** (13,672 bits) | yes; holds; **equal** (13,331 bits) |
| 2 | C(2, D) not squarefree (skipped, as by exact.cpp) | same |

So on these fibres the verifier's tau is the tau of the definitions, the table's c = U/V, T = t/u and moments are
the source functions, and the identity holds with an independently computed tau [X].

### 4.4 Skipped fibres [X]

The full runs skipped 2/1, 1/2, 5/2, 7/4 (I-beta) and 2/1, 1/2, 3/2, 5/3 (II-alpha) (cgpt_o14_round6_a/b).
`code/skip_reasons.py`: at all eight, C(a0, D) has full degree 54 and is not squarefree (gcd degrees 11, 6, 19, 11
and 19, 6, 11, 11) [X]. So in the verified index ranges no full-degree squarefree fibre was skipped for a non-unit or
a membership failure: the verifier accepted every fibre it could test.

**Reproduction of late verified ranges [X].** `exact` (own build) on indices 3870-3872 (I-beta: 7/57, -7/57,
57/8) and 3800-3802 (II-alpha: 56/27, -56/27, 27/56) accepted 3 of 3 fibres each (9 min 5 s and 8 min 23 s),
consistent with the run files `Ib-3870-3880.out` and `IIa-3800-3810.out` (10 of 10 accepted)
(`logs/ws/item3_rerun_*.log`).

## 5. Reproduction

Workstation (copy of `cgpt/order14-24/` checked against `src_manifest.sha256`; FLINT 3.6.0, GMP, gcc 13.3, Python 3
with SymPy 1.12, Julia 1.10 with Nemo from checker B's environment (read only); one thread per job, `ulimit -v`
1-16 GiB; no cap was reached):

| Job | Script | Time | Peak RSS |
|---|---|---:|---:|
| bb reruns (Ib, IIa, misc, first pivot) | `code/ws_item1.sh build / chain / misc`; first-pivot chain inline | < 6 s per script | < 1 GB |
| own factor list | `code/vertical_factors.jl` | 6 s per state | 0.6 GB |
| degrees | `code/item2_degrees.jl TABLE 1000000007 240 20 factor` | 7-20 s per state | 1.0 GB |
| negative controls | `code/ws_item3.sh negctl STATE` | 21-38 s per run (I-beta, II-alpha) | 0.15 GB |
| verifier with tau dump | `code/exact_dump.cpp` (copy of exact.cpp plus a print block), indices 0-7 | 173 s (Ib), 195 s (IIa) | 0.16 GB |
| independent exact tau | `code/tau_julia.jl` (with checker B's `src6.jl`, `core.jl`, `iibtest.jl`) | 180-350 s per fibre | 1.9 GB |
| comparison | `code/compare_tau.py dump_STATE.txt julia_tau_STATE.txt` | < 1 s | small |

Laptop: `code/hand_checks.py` (2 s), `code/enum_check.py 3880`, `code/test_nf_inv.c` (built on the workstation).

## 6. Remarks

1. bb/README "Moments of the scalar identity", pure direction: the text uses rows j = 3, 4, 5 and, at X = 0, the
   j = 3 row "DT n_1 = 0". Section 3 constrains only the five high moments n_2..n_6 (n_j proportional to X^(j-2));
   n_1 is not fixed by the opening. The argument goes through with rows 4, 5, 6, which involve only n_2..n_6: they
   are X^(j-4) Q(j) with the same leading coefficient (D - X)(T - X), and at X = 0 row 4 gives 12 D T n_2 = 0 with
   n_2 != 0 [X, hand_checks.py]. Not an error in the conclusion; the row indices should be 4, 5, 6.
2. exact.cpp treats a non-unit or a membership failure as "skip", not as an error. This is sound for the count (only
   fully tested fibres are counted), and in the actual runs no such skip occurred (4.4).
3. The identity check needs the table's c = U/V, T = t/u and moments to be the source functions; this was checked
   exactly on four fibres per source against checker B's own derivation (4.3) and modulo p by checker B
   (cgpt_o14_round6_b), and the degree computation of item 2 uses the same function c.
4. Quoted and not checked here: the RK-structure statements of README Section 9 listed in 2.2; the opening
   classification (opening guards k not in {0, 1}, rank-three opening; `interior/README.md`); README Section 3
   (opening formulas; I-beta tuple and II-alpha tuple used as given); the exact gcd internals of the zero-node,
   singular-line and vertical scripts beyond rerun and reading.
