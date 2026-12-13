# Check A of ChatGPT's round 8 on order 14 with 24 stages: ordinary II-beta / II-beta

Date: 2026-12-13. One checker (AI agent, "checker A": arguments and reproduction); a second checker (B) works
independently. Not peer reviewed, not formalized.

Scope: `cgpt/order14-24/bb/round8/` (README.md, checks.log, run_all.sh, build.sh, checks.sh, crt.cpp, bound.py,
exact.cpp, tree.hpp, series.hpp, field.hpp, origin.py, pencil.cpp, lift.cpp; pencil.md only for its sample rank
bound), with the background `bb/round7/` (checked in FINDINGS 232), `bb/first-pivot-proof.md`, `bb/round6/iib/`
(sample.cpp). Version checked: SHA-256 of the files of `bb/round5-8` and the first-pivot proof in
`src_manifest.sha256` (taken 2026-12-13; round-8 files dated 09:06-09:39). Nothing in `cgpt/` was edited; all runs
used copies.

Labels: [P] re-derived by hand; [X] exact computation (own or rerun); [M] modulo a prime; [N] numerical
(high-precision floating point, evidence only); [Q] quoted, not checked here (location given); [H] heuristic.

Notation as in the round-8 README: k, X opening parameters; C(k, X) the moving curve (quotient of the raw norm
Res_D(E, Res_c(P, Q)) by the seven forced factors of the first-pivot proof); S its normalization; D, T, c the double
node, simple node and scale; tau the reflected trace; d = deg tau on S; q = 6k^2 - 15k + 10; "branch" = point of S;
e = ramification index over the k-line; vD, vT, vc, vtau orders in the branch parameter.

## 1. Verdict

| Claim | Verdict |
|---|---|
| 1. Exact equation of the moving curve (crt.cpp) | **Correct** [P, X]. Degree bounds re-derived from the input degrees; height bound re-derived; CRT rerun on Linux with identical curve digest; **own exact evaluation** of the raw norm at three rational points agrees with the CRT curve up to one constant; own check that C is irreducible over Q (total degree 612, irreducible on k = 2X + 3). One wording remark on the uniqueness of D, c (Section 2.4). |
| 2. Local table (22 rows, 373) | **Correct** [P, X]: rerun identical to checks.log; code read against the README (Section 3.1-3.2); the 32 branches at zero re-derived symbolically (Section 3.4). **Independent numerical confirmation** [N] (Section 3.3): 17 of the 22 rows, 261 of the 373, with converged sums (all of k = 2, k = 1, both roots of q, k = 0 at X -> 5/4, k = infinity at X -> 1); the other 112 (k = 0 at X -> 0, k = infinity at X/k -> 3/2) only qualitatively (expected groups visible, sums not converged). |
| 3. Disjointness, inadmissibility, lower bound on d | **Correct** [P, X mod p]. Hence d >= 14,384 + 373 = 14,757 with zero contributions only at inadmissible points. |
| 4. pencil.md: the round-7 monomial basis gives row-degree sum >= 17,465 | **Correct** [P] given the modular interpolation run (nullity 31 through degree 53 at p = 1,000,003, rerun identically, also at 1,000,033) [X mod p]. |

**Statement that holds** [P, X, M for the round-7 residue certificates; N only as confirmation; Q as in
Section 6]: on the normalization S of the moving II-beta source curve, tau has, in characteristic 0, at least
14,757 zeros counted with multiplicity at points where the scale c is zero or infinite or where (13,829 simple
zeros) both opposite II-beta eigenline assignments fail; none is an admissible solution. In particular
d >= 14,757, now proved without the characteristic fits. The pair II-beta / II-beta closes as soon as
d <= 14,757 is proved (the upper bound remains open; the best known is 91,350, and the round-7 monomial pencil
cannot give less than 17,465 without cancellation).

## 2. Claim 1: the exact equation of the moving curve

### 2.1 Degree bounds [P, X]

The input degrees printed by `round6/iib/input.py` in the rerun (`logs/rerun_build_workstation.log`): E coefficients
(k, X) degrees (9, 7); the four cofactor groups t, s, beta, u (7, 7); the moments (4, 4); the seven forced factors
k (1, 0), X (0, 1), delta (1, 3), L11 (8, 6), L22 (16, 12), L25 (18, 14), L3 (2, 2). From the row formulas
(`rows()` in the sampler, the first-pivot proof): P is of degree 1 in the cofactors and 1 in the moments, Q of degree
2 and 1; hence the coefficients of P, Q have degrees (11, 11) and (18, 18); deg_D P <= 3 (D u, beta), deg_D Q <= 6.
Sylvester bounds: R = Res_c(P, Q) (degrees 6, 7 in c) has D-degree <= 7*3 + 6*6 = 57 and k- and X-degree
<= 7*11 + 6*18 = 185; Res_D(E, R) (degrees 3, 57) has k-degree <= 57*9 + 3*185 = 1068 and X-degree
<= 57*7 + 3*185 = 954. The forced product has k-degree 82 + 50 + 7*8 + 7*16 + 19*18 + 3*2 = 648 and X-degree
82 + 50*3 + 7*6 + 7*12 + 19*14 + 3*2 = 630. So C has bidegree <= (324, 420): 325 and 421 interpolation values
suffice, and crt.cpp uses 4 more in each direction as checks [P, X].

### 2.2 The grid values, scaling and height bound [P]

Read against the sampler (`round6/iib/sample.cpp`, `grid`): in the algebra Q[D]/E (modulo p) the scale resultant is
computed by the Euclidean chain of degrees 7, 6, ..., 0; when every leading coefficient is a unit (else the grid
point is rejected) Res(Q, P) = (product of the six leading coefficients)^2 times the last constant, and
Res(Q, P) = Res(P, Q) since 6*7 is even. Then e3^57 Norm(R mod E) = Res_D(E, R) (formula
Res(f, g) = lc(f)^{deg g} prod g(roots of f) with the formal degree 57), divided by the forced product at the point.
The constant 28800^57 8640^{3*19} 120^{39} is right: Res_D(E, R) is homogeneous of degree 57 in the coefficients of
E and of degree 3 in those of R, and R of degree 7*1 + 6*2 = 19 in the cofactors and 13 in the moments; bound.py
checks that these scalings make every input integral and every forced factor primitive, so the scaled quotient is
in Z[k, X] (Gauss). The height bound: the l1 norm of a Sylvester determinant is at most the product of the row norms,
so ||Res_D(E, R)||_1 <= E_*^57 (P_*^7 Q_*^6)^3; the expressions for P_*, Q_* in bound.py bound every term of
`rows()` (checked term by term). M(raw) <= ||raw||_1, M(raw) = M(C) prod M(L_i)^{m_i} >= M(C), and
|coeff of C| <= binom(324, i) binom(420, j) M(C) <= 2^744 M(C). 4,252 + 1 bits < 4,944 bits of modulus [P, X].
Rerun: `run_all.sh curve` gives the same bits, the same digest of the input and the same CRT log (max 1,437 bits,
content 304 bits) and `check` confirms the curve digest 46ae311d... (`logs/rerun_curve_check_workstation.log`,
Linux/GCC, 81 + 76 s).

### 2.3 Own checks of the curve [X]

- `code/curve_point.py` (own code; `logs/curve_point.log`): at (k, X) = (7/3, 11/5), (-5/2, 13/7), (17/4, -3/11) it
  computes Res_D(E, Res_c(P, Q)) exactly over Q, with P = V row1 and Q = u V row2 built from the two original scalar
  rows (as in the round-7 check A implementation; V = 2Dt) and with its own inverse moment matrix (equal to the
  input's; the row vectors A = (54, ..., -3003), B, G recomputed). R has D-degree 57 at all three points. The ratio
  raw / (forced product * C) is the same nonzero rational at all three points. This is an independent check of the
  CRT output, not a proof of it (the proof is Section 2.2).
- `code/line_irred.py` (`logs/line_irred.log`): C is primitive, of total degree 612 and bidegree exactly
  (324, 420); restricted to the line k = 2X + 3 of the first-pivot proof it has degree 612 and is irreducible over
  Q (FLINT factorization). Since the total degree is 612, any factorization of C would restrict to one of the same
  degrees, so **C is irreducible over Q** [X]; this confirms directly the README's identification with the
  irreducible degree-612 component of the first-pivot proof.

### 2.4 Uniqueness of D and c; normalization [P]

The argument holds in this form: along C the norm Res_D(E, R) = e3^57 prod_i R(D_i) has order 1 (C has
multiplicity one, first-pivot proof [Q]); two distinct roots D_i with R(D_i) = 0 on C, or, for the common D, two
distinct common roots c of P, Q, would each contribute at least 1. So the common (D, c) is a single point
generically, Galois-invariant, hence D, c lie in Q(C) (characteristic 0). Remark (wording only): the README's
"or a generically multiple common root ... would give multiplicity at least two" is not needed and is not true in
general (a root that is double for P and simple for Q can give resultant order 1); uniqueness as a set suffices.
Since D, c are rational functions on C, they have Laurent expansions at every branch of the normalization, which is
what the local computation uses.

## 3. Claim 2: the local table

### 3.1 Reproduction [X]

`run_all.sh check` on a copy (workstation, Linux): all lines identical to checks.log apart from times (the nine
`exact.cpp` runs, `origin.py` and the `lift8` control; `logs/rerun_curve_check_workstation.log`). Arithmetic of the
log against the table: for every record tau = num - 4h, num < mod (leading term visible), count = (absolute degree
of the final field) * tau; per fibre 4+4+1 = 9; 8+0+12+44+24+16 = 104; 16+12+8 = 36; 12+8+4+4+24+24+64 = 140;
16+24+20+24 = 84 = 2*42 (both roots of q in one quadratic base field); total 373 [X].

### 3.2 The code read against the README [P]

- `tree.hpp`: initial variables (k - k*)/k* (columns scaled by k*^j, Taylor shift), 1/k at infinity (columns
  reversed), X/X* - 1 for nonzero finite X*; lower Newton polygon of (X-power, least t-power); edge
  (n/e, m) with weights n, e; substitution t = z^-j v^e, W = z^((1-jn)/e) v^n (1 + W1) with jn = 1 mod e (exact
  integer exponents also for n < 0); new table truncated at the exclusive precision
  M = min(eS + min(0, n(R-1)) - m, cap), rows dropped only when n i - m >= M; root and simplicity asserted
  (b[0][0] = 0, b[1][0] != 0 for multiplicity 1); the arc data (k = k0 + scale t^ram, X = X0(t) + fac t^off W)
  updated consistently. Each root z of an edge factor of absolute degree delta gives delta branches of ramification
  e (a primitive parametrization: v is a Laurent monomial in t and W since gcd(n, e) = 1, and the e choices of
  t^(1/e) are absorbed by v -> zeta v); `field.hpp` factors over the current number field by a primitive element
  of the algebra, asserts squarefreeness of its minimal polynomial and checks the old generator and the edge
  polynomial on each factor. The subtree filters (`key` conditions) only discard branches, which is safe for a lower
  bound. One observation: deeper tables are truncated, and a row whose known coefficients all vanish is treated as
  absent (`explore` has no "vertex known" assertion, unlike `roots` in series.hpp; at levels 0 and 1 the table is
  the exact polynomial, so this concerns only the deeper levels). The README's sentence "Discarding higher rows is
  allowed only when their entire contribution is beyond that precision" is implemented for rows beyond the cut, but
  the code does not assert that the hull vertices it uses at deep levels lie inside the known precision. I did not
  re-derive this by hand for each deep path; the independent numerical check of Section 3.3 confirms every recorded
  row (branch counts, ramification, orders).
- `series.hpp` / `exact.cpp`: Laurent jets with an exclusive precision; sums and products keep the smaller
  precision; inversion needs a known leading term. D: all roots of E with integral order and leading coefficient in
  the current field (Newton polygon of E, vertices required known, initial coefficients required known); c: common
  roots of P, Q (gcd of the two initial polynomials). The P, Q of exact.cpp are the original rows 1, 2 with
  theta = A.U substituted, equivalent to the sampler's rows divided by V and u V (checked by expansion). A candidate
  is rejected only by a visible nonzero residual, so the true (D, c), which exists, is never rejected; `hits == 1`
  then identifies it. All six scalar rows are checked as jets (they match the row form verified symbolically in
  round-7 check A). `assert(c.o != 0)`: every recorded branch has c zero or infinite.
- Trace: kernel of the four first/second-constraint rows by Gaussian elimination with least-order pivots;
  H, T rows with the entries j(j-1) V_{j-2} (j >= 2), G.V (j = 1), j^2 V_{j-1}; L0 = T adj H, S0 with entries
  (J+1)(b Z_iJ - V_{i,J+1}) - A_J V_{i1}, where -A_J = (J+1) K_{J+1} for K = (0, 1, -27, 225, -825, 1485, -1287, 429)
  is the K' correction (checked); N = det(tr(L0 S0) I - tr(S0) L0) = b^4 tau since tr(L0 S0) = b^2 tr(LS) and
  tr(S0) = b tr(S). tau is invariant under the change of kernel basis and of the basis {f, u} (similarity), so its
  order does not depend on the normalization. Membership of S W' in W' is not rechecked in the jets; it is a
  generic identity on C (checked at every sample of the round-6 sampler and in lift.py) [Q, P].

### 3.3 Independent numerical confirmation of the table [N]

Method (own code, `code/sheets.py`, `code/cpolyroots.c`, `code/analyze_sheets.py`; it shares with ChatGPT's code only
the curve C, which is checked in Section 2.3). For each special fibre k*:
1. The exact special fibre C(k*, X) (`code/fibre_sqf.py`, `logs/fibre_sqf.log`, exact squarefree decomposition over
   Q; for q the norm C(k1, X) C(k2, X)): k = 2: 267 simple points, X = 0 with multiplicity 38, X = 4 with 19;
   k = 1: 167 simple, X = 0 (54), X = 1 (100), 3 sheets to X = infinity; k = 0: X = 0 (174), X = 5/4 (132), the
   three roots of 36X^3 - 73X^2 - 62X + 99 (6 each); k = infinity (top row in k): 185 simple, X = 1 (6), 133 sheets
   to infinity; each root of q: 226 simple, X = k* (98) [X].
2. All 324 roots X of C(k, X) at k = k* + eps exp(0.37 i) (k = 1/(eps exp(0.37 i)) at infinity): simple points by
   continuation from k*; each cluster of multiplicity m by the m smallest roots of the Taylor polynomial
   C(k, X0 + Y) truncated at degree m + 60 (validated Arb root isolation), refined by Ehrlich-Aberth iteration on
   the full polynomial and safeguarded Newton steps. Checks: 324 distinct roots, every root a Newton fixed point to
   about a third of the working precision, the first two power sums equal to those of the coefficients.
3. On every sheet: D = the root of E with a common root c of the two scalar rows (exact.cpp form; candidates from
   all roots of E and of P; the selected pair has relative residual below 10^-150 and the next candidate is far
   larger), then T, s, beta, the moments and tau with the round-7 check A implementation `origeq.py` (tau from the
   definitions; the six rows and the membership of S W' in W' are evaluated as further controls).
4. Local exponents e_q = d log|q| / d log|eps| on each sheet by a relative step 2^-100 in eps along the same
   sheet. On a branch of ramification e all e sheets give v(q)/e; their sum is v(q) up to O(eps), since the
   Puiseux corrections of non-integral order cancel over the conjugate sheets.

Results (sums of e_tau over the sheets with c -> 0 or infinity, by limit point; per-sheet histograms in the logs):

| Fibre (eps, digits) | Limit | Sheets with c -> 0 / inf | Sum of e_tau | Per-sheet (e_D, e_T, e_c, e_tau) of the sheets with e_tau > 0 | Table |
|---|---|---:|---:|---|---|
| k = 2 (2^-40, 500) | X -> 0 | 38 (c -> inf) | 8.0000 | (1, 5/3, -1, 4/3) x3; (3/2, 1, -1, 1) x4 | e3 (3,5,-3) tau 4; 2 x e2 (3,2,-2) tau 2: 4 + 4 |
| | X -> 4 | 19 (c -> inf) | 1.0000 | (0, 4/3, -1/3, 1/3) x3 | e3 (0,4,-1) tau 1 |
| | total | | **9.0000** | no zero of tau on the 267 sheets with finite c | 9 |
| k = 1 (2^-20, 1500) | X -> 1 | 36 of 100 (c -> 0) | 96.0000 | (-3/2, 0, 3/2, 3) x4; (0, 0, 3/2, 11/2) x8; (0,0,1,3) x8; (0,0,1,2) x8; and (0,0,1,0) x8 | 2 x e2 (-3,0,3) tau 6; 2 x e4 (0,0,6) tau 22; 8 x (0,0,1) tau 3; 8 x tau 2; 8 x tau 0: 12+44+24+16 |
| | X(k-1)^2 -> 1/2 | 3 (c -> 0) | 8.0000 | (0, 0, 2, 4) x2 (third sheet: tau order 0) | 2 x e1 (0,0,2) tau 4 |
| | total | | **104.0000** | none of the 285 other sheets (finite c, including the 54 at X -> 0) has e_tau > 0 | 104 |
| k = 0 (2^-20, 1500) | X -> 5/4 | 126 of 132 (c -> inf) | 56.006 (sheets with e_tau > 1/4) | (1, 1, -1/2, 1) x48; (3/5, 1, -3/5, 4/5) x5; (1, 2/3, -2/3, 2/3) x6 | 2 x 12 x e2 (2,2,-1) tau 2; e5 (3,5,-3) tau 4; 2 x e3 (3,2,-2) tau 2: 48+4+4 = 56 |
| | X -> 0 | 172 of 174 (c -> inf) | 85.6 (sheets with e_tau > 1/4; not converged) | (1, 1, -2/3, 2/3) about 81-95 sheets (origin group, 96 expected); (0, 1, -2/3, 2/3) x12; about 30 sheets near (1, 1, -5/6, 1/3) | 32 x e3 (3,3,-2) tau 2; 4 x e3 (0,3,-2) tau 2; 6 x e6 (6,6,-5) tau 2: 64+8+12 = 84 |
| root k1 = (15 + i sqrt 15)/12 of q (2^-20, 1500) | X -> k1 | 18 of 98 (c -> 0) | 41.9903 | (0, 0, 1, 2) x10; (0, 0, 1, 5/2) x4; (0, 0, 1, 3) x4 | 5 x e2 (0,0,2) tau 4; 2 x tau 5; 2 x tau 6: 20+10+12 = 42 |
| k = infinity (2^-20, 1500) | X -> 1 | 6 of 13 (c -> 0) | 7.9989 | (0, 0, 1, 2) x4 | 2 x e2 (0,0,2) tau 4: 8 |
| | X -> inf (X/k -> 3/2) | 77 (c -> 0) | 14.88 (not converged) | about 23 sheets near (0, 0, 1/3, 2/3); many near (0, 0, 1/6, 1/3) but scattered | 8 x e3 (0,0,1) tau 2; 6 x e6 (0,0,1) tau 2: 16+12 = 28 |

Summary [N]: the groups at k = 2 (9), k = 1 (104), both roots of q (42 each, identical at the two conjugate
fibres), k = 0 at X -> 5/4 (56) and k = infinity at X -> 1 (8) are confirmed with converged sums: 261 of the 373,
including every branch count, ramification index and order (vD, vT, vc, vtau) of those 17 rows, and in each case
c -> 0 or infinity on every sheet with a zero of tau. For the remaining 112 (k = 0, X -> 0: 84, which includes the 64
of the origin group; k = infinity, X/k -> 3/2: 28) the per-sheet exponents show the expected groups but the sums are
not converged at the offsets I could afford (k = 0: positive part 85.6 for 84; k = infinity: 14.9 for 28); these
fibres are the most degenerate (clusters of 174 and 133 sheets). For the 64 at the origin the symbolic rederivation
of Section 3.4 is the check. No sheet with finite nonzero c has a zero of tau at k = 2 or k = 1.

Caveats of the numerical check: at the q fibres and at infinity the completeness test of the 324 roots (first two
power sums) failed (relative errors 1.0 and 4e-9) after a few far-away simple sheets had to be recomputed by
deflation; the cluster sheets used above are separately complete (m distinct Newton fixed points of the truncated
and the full polynomial). At both q fibres two such far sheets (|X| about 200, local exponent of X about -1/3, finite
c) show non-integral tau exponents (1.7-2.4); [H] most likely sheets passing near another special fibre close to
k* at this offset, not branches over k*; not resolved. They do not bear on the lower bound (which needs no
completeness), but they are not evidence either way about zeros with finite c over q. The fibre-2 run used an earlier version
of `sheets.py` (simple sheets by Newton from a first-order predictor instead of continuation); its root checks
(distinctness, Newton fixed points, power sums to 1e-673) passed.

### 3.4 The 32 branches at zero [P, X]

`code/origin_derive.py` (`logs/origin_derive.log`), own symbolic computation:
- The moments of input.py are 1/120 times those of the round-7 README formula (F_j, a_j, b_j, L), for all six j
  [X]. At X = kY: n_j = 5 k^(j+1-max(0,j-4)) a_j(k, Y) with exactly the README's a_j(0, Y) [X].
- The six rows j cD M_{j-1} - (j+1) M_j - beta U_j = 0 under z = ck, k = r z^3, X = kY, D = kd, T = kt, divided by
  5k and by z^j (j <= 4) or z^j/k^(j-4) (j = 5, 6) are polynomials in z (denominators 5 r^2 only) [X]. At z = 0:
  rows 5 and 6 give 10Y^2(Y-2)(beta + 6s - 42) and 10Y^2(Y-2)(beta + 7s - 56), so s = 14, beta = -42; rows 1-4
  equal the README's four central equations with H = -3003 a_6/r^2 [X]. Resultant
  9216 Y^12 (11Y^2 - 21Y + 9)^2 phi16(Y), phi16 irreducible over Q, phi16(2) = 21751, phi16(1) = -13628 [X].
- delta(k, kY) = 5k(2 - Y) + O(k^2) [X]; the rows 4-6 pivot (T, s, beta) at the centre is
  -(12 d a_2 - 20 a_3) a_5 a_6 to leading order [X], as the README says.
- By hand [P]: the 2x2 block of rows 5, 6 in (s, beta) has determinant -a_5 a_6 (up to the factor 1/r^2), the
  derivatives of the central rows 5, 6 in the other unknowns vanish at s = 14, beta = -42, so the 6x6 Jacobian in
  (Y, d, t, r, s, beta) is block triangular with determinant (unit) * det J(Y, d, t, H) * (-2H/r), invertible by
  the checks of origin.py (all in F_p[Y]/phi16, phi16 squarefree mod p; a unit there is nonzero at every root in
  characteristic 0). Each of the 16 x 2 centres (r^2 = -3003 a_6/H) gives a unique analytic arc in z. The arc is a
  primitive parametrization: k = r z^3 and c = 1/(r z^2) (gcd(3, 2) = 1); e = 3; the two signs of r are distinct
  branches (c^3 k^2 -> 1/r). Orders: D = kd, T = kt order 3, c order -2, as in the table.
- Limiting trace [P]: in the basis k^max(0,j-4) (t/z)^j the first constraints restricted to columns 5, 6 are
  [[a_5, a_6], [7 a_5, 6 a_6]] (determinant -a_5 a_6); columns 5, 6 vanish in the second constraints and in the H, T
  rows (factors k); the H entry at monomial 1 is z G.N -> 0; the shift 5 -> 4 has factor k; the K' correction has
  coefficients z^j/k^max(0,j-4), zero in the limit for j <= 4. So the limiting kernel and operator are those of
  origin.py on columns 1-4 with V = (H, a_1..a_4), W_0 = (s-8)H = 6H (from R_0 -> (s-2)H + 18018 a_6/r^2),
  W_j = (12-j) a_j + j t a_{j-1}. With L = z L-hat, tau = z^2 det(...) and the limiting determinant is a unit
  (origin.py), so tau has order 2 on each of the 32 arcs: 64.
- Membership in S: on the punctured arcs the opening guard (delta ~ 5k(2-Y)), the first opening rank entry, the
  rows 4-6 pivot, D, T, D - T, D - X, T - X and n_6 are nonzero (unit checks of origin.py); by the first-pivot proof
  (exact forced orders, round-7 check A Section 2.3 for the same argument) the image germ lies over C, i.e. the arcs
  are branches of S [P, Q]. The rerun of origin.py prints the same line as checks.log [X mod p].

## 4. Claim 3: disjointness, inadmissibility, lower bound [P, X mod p]

- Disjointness from round 7: origin.py checks gcd(Y(Y-1)(Y-2)q(Y), h) = 1 modulo 1,000,003 for the two large
  residue supports of round 7 (110 and 80 points) and for every exact round-7 base polynomial (sextic, the three
  cubics, (2k-1)(3k^2-3k-1), 6k^2-7k-6, 22k^3-23k^2-11k-13, 18k^2-17k-17, 3k-5, 2k-3); I checked the list against
  the round-7 README (all ten exact supports present). For the modular supports this suffices: a lifted root equal
  to 0, 1, 2 or a root of q would reduce to a common root. No round-7 group lies over k = infinity. The 13,829 simple
  points have c a unit. Rerun: same line.
- Distinctness within round 8: different fibres, or within a fibre different limits of X (X/k), different edge
  factors or different orders; the 32 origin branches differ from the k = 0 groups by Y != 2 and vD = 3 (group
  "quadratic X/k" has vD = 0) and from zeroX by X -> 0.
- Inadmissibility: every recorded branch has vc != 0 (assert in exact.cpp; vc = -2 for the origin group); an
  admissible point needs c finite and nonzero on every branch through it.
- Lower bound: tau is a nonzero rational function on S (unit at the 1009 place, first-pivot proof), so
  d = deg tau >= sum of the orders of tau at distinct zeros = 13,829 + 555 + 373 = 14,757 [P]. This uses no
  characteristic fit: the 13,829 and the 555 rest on the round-7 residue certificates and Hensel lifting (checked
  twice, FINDINGS 232), the 373 on this round's exact computation.

## 5. Claim 4: the sample rank bound of pencil.md [P, X mod p]

Re-derived: the interpolation module M_n = {v in F_p[k]^648 : v(k_i) V_i = 0 at the n sample fibres} is
generated by the rows of pencil.cpp (each step: the N rows of least degree with independent residuals are pivots,
the other rows are corrected by constant combinations of pivots of lower or equal sort position, the pivots are
multiplied by k - k_i; a solution's coefficients on the pivot rows must vanish at k_i), and the audit asserts unit
leading positions, so the predictable-degree property gives dim(M_n)_{<= u} = sum max(0, u+1-a_i). A rational
identity A F = tau B F reduces at every good sample fibre to an element of M_n (the specialization argument of
round 7, degree.md, checked in round-7 check A), and a saturated Q-basis of the identities of degree <= u stays
independent mod p; so their dimension is at most nu_u. 324 identities independent over Q(k) of degrees b_j give
the independent multiples k^l r_j, so sum_j max(0, u+1-b_j) <= nu_u and sum b_j >= 324(u+1) - nu_u. At u = 53,
nu_53 = 31: sum b_j >= 17,496 - 31 = 17,465 (u = 54 gives the same) [P]. Rerun (`logs/rerun_pencil_workstation.log`,
`logs/rerun_prime1000033_workstation.log`): the two-layer runs at 1,000,003 and 1,000,033 and the three-layer run
at 1,000,003 give exactly the histograms of checks.log (112 samples: 53:31 54:293 58:293 59:31; 163 samples:
50:38 51:610 61:286 62:38, sum 33,010), controls pass [X mod p]. The bound needs one prime and rests on the
correctness of the round-6 sampler as in degree.md [Q]. The rest of pencil.md (content table, lifting plan) is a
plan and was not checked; its content target was not rerun.

## 6. Inputs quoted, not checked here

- First-pivot proof: the seven forced factors with exact orders and the multiplicity one of C (the irreducibility
  of C is now also checked directly, Section 2.3), the moving-component argument used for the origin arcs.
- The input polynomials of `round6/iib/input.py` (E, cofactors, moments, forced factors), checked in earlier rounds.
- The round-6 sampler as the source of the modular grid values (read in Section 2.2) and of the pencil samples.
- Round 7 (FINDINGS 232): the 13,829 simple zeros and the 555 boundary contributions.
- Membership of the reflected operator (generic identity).

## 7. Files

- `code/`: `curve_point.py`, `line_irred.py`, `origin_derive.py`, `fibre_sqf.py`, `sheets.py`, `cpolyroots.c`, `analyze_sheets.py`;
  copies of round-7 check A's `origeq.py` and `iib_eqs.json`.
- `logs/`: reruns (`rerun_build_workstation.log`, `rerun_curve_check_workstation.log`, `rerun_pencil_workstation.log`,
  `rerun_prime1000033_workstation.log`), `curve_point.log`, `line_irred.log`, `origin_derive.log`, `sheets_*`.
- `src_manifest.sha256`. Reproduction: `NOTES.md`.
