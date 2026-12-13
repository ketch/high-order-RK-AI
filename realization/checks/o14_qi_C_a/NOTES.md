# Notes: Task C (Q13-Q17) of the order-14 / 24-stage quoted-input inventory, checker A

Checker A, 2026-12-13. Verdicts: `CHECK.md`. This file: notation, method, results with labels, reproduction, what is
open. Scope: items Q13-Q17 of `realization/checks/o14_quoted_inputs/INVENTORY.md` (Section 2) and its Section 4
items 2 and 3, for ChatGPT's case split `cgpt/order14-24/` (read only). The parallel check
`realization/checks/o14_qi_C_b/` was not read.

Labels: [P] proved (re-derived here by hand), [X] exact computation over Q or a number field, [M] modulo a prime,
[Q] quoted (location given), [R] rerun of someone else's code (none here).

## Notation

As in `cgpt/order14-24/README.md` Sections 3, 9 and `bb/README.md`. B(t^i, t^j) = i! j!/(i+j+1)!; J = integration
from 0; V_6 = span(t, ..., t^6); K = t - 27t^2 + 225t^3 - 825t^4 + 1485t^5 - 1287t^6 + 429t^7 (the pairing kernel,
K'(0) = 1); kappa = B(K, 1) = 1/56; D_z v = (t - z) v' + z v'(0) K'; m_j(g) = B(Jg, t^j). At one end (the
"source") the plane polynomial f in V_6 represents the opposite stage-nine row: m_j(f) = c^j n_j (j = 1..6) with c the
physical opening scale and n_j the normalized moments; theta = n_0 = m_0(f). y, z are the double and simple bridge
nodes, D = (1 - y)/c and T = (1 - z)/c their normalized values; u = D_z f + s f; the local scalar condition is
(D_y + 1) u = beta f. P(c), Q(c): the two scale polynomials (degrees 6 and 7; theta reconstructed from the moments,
and moment row 1). C: the source curve (I-alpha: C(D, T), bidegree (36, 18); I-beta, II-alpha: C(a, D), bidegree
(90, 54), a = X in I-beta and a = k in II-alpha). Sigma: the smooth projective model (normalization) of C.
W = <f, v>, v = D_z f; W' = Ann_{V_6}(f, u, Jf, Ju) (the reflected plane); on W' x W:
H(g, h) = B(g', h) - kappa g'(0) h'(0), T0(g, h) = B(t g', h); L = T0 H^{-1} (row-basis convention);
S g = t g' - (Lg)' + (Lg)'(0) K'; tau = det(tr(L(S+I)) I - tr(S+I) L) (the reflected trace).
For a divisor E, deg E is its degree; (x)_inf is the pole divisor of a function x on Sigma; deg x = deg (x)_inf.
A "place (p, x0, ...)" is a residue point modulo the prime p with x0 a simple root of the base polynomial.

## Code (own; `code/`)

No code of ChatGPT was run or imported, and the team codes named in the task were not used either (only read for
orientation: `o14_round5_b/CHECK.md`, `o14_bb_inputs_b/NOTES.md`, `cgpt_o14_round6_a/CHECK.md`). ChatGPT data were used
only for comparison after my own results existed: the curve string of `bb/ia.json`, the first form of the round-5
integer source tables (`~/rk_o14_round5_runs/work/Ib`, `IIa` on the workstation), the coefficient counts of
`bb/round5/ia-inverse.txt.gz`, and residues printed in ChatGPT's notes (for positive controls).

| File | Purpose |
|---|---|
| `derive_rows.py` (SymPy, laptop) | K, kappa; m_j(D_z f); the moment rows j = 1..6 of (D_y+1)u - beta f; the six-moment inverse and the weights of theta, Jf(1), f_1; the I-alpha guard argument (Q13) |
| `src.jl` (Julia/Nemo) | own source equations (I-alpha; I-beta and II-alpha on the backward chart), scale polynomials, reconstruction of f, the reflected plane, H, T0, L, S, membership and tau, over any field |
| `places.jl` | simple roots modulo p, residue fibres, and the scale/trace test at a residue point (all common scale roots, including roots in extension fields F_{p^k}) |
| `controls_trace.jl` | positive and negative controls of the trace code at four points recorded by ChatGPT |
| `ia_curve.jl` | I-alpha: Res_c(P, Q) and its factorization over Q, comparison with `bb/ia.json`, the global scale c = U/V |
| `ia_crit.jl` | I-alpha: exact Res_T(C, C_T), Res_T(C, C_D), factorization, exact number-field analysis of the small base factors, residue places on the large ones |
| `ia_sections.jl` | I-alpha: the five node sections; the (D, c) model (deg c = 18) |
| `bwd_curve.jl` | I-beta / II-alpha: own source curve C(a, D), comparison with ChatGPT's table, degree data (moments, T) |
| `disc_crt.jl` | I-beta / II-alpha: exact Res_D(C, C_D) by evaluation/interpolation modulo 31-bit primes and CRT with a proved bound |
| `disc_factor.jl` | factorization of that resultant over Z (FLINT), product check, degree-pattern irreducibility certificates |
| `bwd_crit.jl` | I-beta / II-alpha: classification of every factor class of Res_D(C, C_D) |
| `run.sh` | workstation launcher (memory cap, single thread, pinned core, nohup setsid) |

## Q13. I-alpha source normalization and guards (`bb/README.md`, "I-alpha")

**Inputs used [Q].** (i) README Section 3 and `interior/README.md` ("The opening equations"): in opening I the
stage-seven row acts as F(h) = h'(1) + d h'(0) with d != 0; in alpha the stage-nine row N satisfies N(Jh) = lambda F(h)
for h in V_5 = span(t, ..., t^5), with lambda != 0 ("normalize the nonzero integration coefficient"); the normalized
moments are n_j = N(t^j). (ii) README Section 9 / `bb/README.md` "Moments of the scalar identity": the plane
polynomial f represents the row, m_j(f) = c^j n_j with c != 0; y != z (hence D != T), from the B-block normal form
(Section 9: (y - z)(W_z)_15 = M_21 (AW_y)_15 != 0). (iii) The local scalar condition (D_y + 1) u = beta f, u = D_z f + s f
(README Section 9, checked twice).

**Normalization [P].** For h = t^(j-1), j = 2..6, Jh = t^j / j, so n_j = N(t^j) = j lambda F(t^(j-1)) =
lambda j ((j - 1) + d [j = 2]). Dividing by lambda != 0: n_j = j(j-1) for j = 3..6 and n_2 = 2(1 + d), d != 0. The
values n_1 = N(t) and theta = n_0 are not constrained by this identity (t = J1 and 1 is not in V_5). This is exactly
the normalization of `bb/README.md`.

**Moment rows [P, X].** Re-derived by hand and checked symbolically (`code/derive_rows.py`, log
`logs/derive_rows.log`, 1.4 s on the laptop): K is the unique element of V_7 with K'(0) = 1 and B(K, t^j) = 0
(j = 1..6), K(1) = 1, kappa = 1/56. For f in V_6 and j >= 1, m_j(D_z f) = j(1 - z) m_{j-1}(f) - (j + 2) m_j(f) (from
J D_z f = (t - z) f - Jf + z f'(0) K and integration by parts); for j = 0 the endpoint gives
(1 - z) Jf(1) - 2 m_0(f) + z kappa f_1. Applying this twice to E = (D_y + 1) u - beta f (which lies in V_6) and
substituting 1 - y = cD, 1 - z = cT, m_k = c^k n_k gives m_j(E) = c^j [j(j-1) DT n_{j-2} + j(Ds - (j+1)(D+T)) n_{j-1}
+ ((j+1)(j+2-s) - beta) n_j] for j = 2..6 and m_1(E) = c (D[cT Jf(1) + (s-2) theta + (1-cT) kappa f_1] - 2T theta
- [2(s-3) + beta] n_1), exactly as in `bb/README.md`. Since f -> (m_1, ..., m_6) is invertible on V_6 (Gram matrix
i! j!/(i+j+2)!), the six rows are equivalent to the local condition. The weights of theta on m_1..m_6 are
54, -675, 3300, -7425, 7722, -3003 (as stated); those of Jf(1) and f_1 are in `logs/moment_weights.txt`.

**Guards [P] (symbolic steps checked in `derive_rows.py`).** With the normalization, rows 5 and 6 equal
j(j-1) Q(j), where Q(j) = DT(j-2)(j-3) - (D+T)(j+1)(j-2) + Ds(j-2) - (j+1)s - beta + (j+1)(j+2), and row 4 equals
12 (Q(4) + 2 d D T). The j^2-coefficient of Q is (D - 1)(T - 1).
- DT = 0: then row 4 is 12 Q(4), so the quadratic Q vanishes at 4, 5, 6, hence identically; its leading coefficient
  gives (D - 1)(T - 1) = 0. With D != T this leaves (D, T) = (0, 1) or (1, 0). For (0, 1), Q = (j + 1)(4 - s) - beta,
  so s = 4, beta = 0, and row 3 becomes -24 d = 0, contradicting d != 0. For (1, 0), Q = 4j + 4 - 3s - beta has
  j-coefficient 4, so Q is not zero, a contradiction.
- DT != 0 and D = 1 or T = 1: Q is affine in j with zeros 5 and 6, hence zero; row 4 becomes 24 d D T = 0, a
  contradiction. (For D = 1 the j-coefficient of Q is 4(1 - T), so this case even forces T = 1 = D.)
- Hence D T (D - 1)(T - 1)(D - T) != 0. Conversely, with these guards rows 5, 6 determine s, beta (the s-coefficients
  differ by D - 1), row 4 determines d (divisor 2DT), row 3 determines n_1 (divisor 6DT) and row 2 determines theta
  (divisor 2DT). Own result: s = (-6DT + 10D + 10T - 14)/(D - 1) etc. (`logs/ws/ia_curve.log`), identical to
  `bb/ia.json`.

**Verdict Q13:** confirmed [P], given the quoted inputs (i)-(iii). No gap found.

## Q14. Round 3 on the I-alpha source (exact)

### The source curve and the scale resultant [X]

`code/ia_curve.jl` (workstation, 6.7 s, 0.6 GB; log `logs/ws/ia_curve.log`). From the own source equations, P has
c-degree 6 with leading coefficient -90090 D^3 T^3 (D - 1) after clearing the denominators T^3 D^3 (D - 1), and Q has
c-degree 7 with leading coefficient -4864860 D^4 T^4 (D - 1)^2. Exactly over Q,
Res_c(P, Q) = const * C(D, T) * D^21 T^21 (D - 1)^7 (T - 1)^6 with C irreducible of bidegree (36, 18) (532 terms,
coefficients up to 104 bits). C equals the curve of `bb/ia.json` up to a rational factor.

### Critical fibres of both projections [X, P]

`code/ia_crit.jl` (29 s, 1.0 GB; log `logs/ws/ia_crit.log`). Exactly over Z[D] (AbstractAlgebra subresultants):
deg Res_T(C, C_T) = 1260, deg Res_T(C, C_D) = 1259. After removing only D^336 (D - 1)^224, resp. D^336 (D - 1)^220,
and integer content, the exact factorizations (FLINT) are

| Resultant | linear bases (multiplicity) | quadratic bases | large bases |
|---|---|---|---|
| Res_T(C, C_T) | 2D-1 (10), D-3 (12), 7D-11 (18), 3D-5 (48) | 2D^2+3D+2 (3), 3D^2-3D-2 (8) | 36 (1), 162 (1), 196 (2) |
| Res_T(C, C_D) | 2D-1 (10), D-3 (15), 7D-11 (20), 3D-5 (48) | 2D^2+3D+2 (3), 3D^2-3D-2 (8) | 196 (1), 196 (2) |

The degree-196 factor of multiplicity two is the same polynomial in both; the degree-36 factor is the leading
coefficient C_18(D) of C in T (whose factorization is an integer times this factor). This is round 3's list
(four linear, two quadratic, 196 once, 196 twice, 162, 36).

- **Small bases, exact over Q or Q[D]/(quadratic) [X].** The gcd of C(D, T) and the partial derivative in K[T] has
  degree 2, 2, 3, 5, 1, 2 (C_T) and 2, 3, 4, 5, 1, 2 (C_D). Removing every root of T (T - 1)(T - D) leaves nothing,
  except over 3D^2 - 3D - 2 = 0, where a quadratic T^2 + (2D - 2)T - D + 5/3 remains for both partials; its roots
  satisfy T = 1 - D exactly (both nodes lie on the section D + T = 1). C_18(D) has full degree 18 at all these bases.
- **Section D + T = 1 [X].** See below: over 3X^2 - 3X - 2 = 0 (multiplicity three in C(X, 1 - X)) both scale rows
  have the factor c^3 exactly, and the reduced rows (degrees 3 and 4) are coprime over Q[X]/(3X^2 - 3X - 2). So the
  only common scale is c = 0, excluded by c != 0.
- **Degree 36 (C_18 = 0) [X at a place, P].** At (p, D) = (100003, 1827) and (100019, 39319) (simple roots), C
  has exact degree 17 (unit coefficient of T^17) and gcd(C, C_T) = 1. Since the leading coefficient is a unit, every
  finite T over the number field is integral, and a common root would reduce to a common residue root. So no affine
  critical point lies over this factor.
- **Large bases [X at places, P].** Own primes, two simple places per factor, no overlap with ChatGPT's 1009:

| Partial | Base (multiplicity) | Place (p, D, T) | Residue scales | tau at each scale |
|---|---|---|---|---|
| C_D | 196 (1) | (100019, 86535, 69588), (100049, 84311, 38462) | one | 18176, 61856 (units) |
| both | 196 (2) | (100003, 59369, 36982) | two, conjugate in F_(p^2) | 39919w + 93350, 60084w + 93350 (units) |
| both | 196 (2) | (100019, 34985, 91548) | two, in F_p | 70791, 23524 (units) |
| C_T | 162 (1) | (100043, 87494, 64786), (100057, 31336, 7124) | one | 39311, 84292 (units) |

  At each place C(D0, T) keeps degree 18, gcd(C, partial) is linear (unique residue node), the guards
  D T (D-1)(T-1)(D-T) and every divisor of the source solve are nonzero, P keeps degree 6 with nonzero constant
  coefficient, the common residue scales are all roots of gcd(P, Q) (squarefree), the four-row rank is 4, det H != 0,
  plane membership holds and tau != 0 at every one of them.
- **Lifting [P].** Let A be a large base factor and (p, D0) a place with D0 a simple root of A modulo p. A
  characteristic-zero critical point (D*, T*, c*) over A generates a number field with a place above (A, p, D0). T*
  is integral (unit leading coefficient of C(D0, .)) and reduces to a common residue root of C and the partial, i.e.
  to T0; c* is integral (P has unit leading coefficient) and reduces to a root of gcd(P, Q) at (D0, T0). Every
  divisor used in computing tau is a unit there, so tau(D*, T*, c*) reduces to the computed nonzero residue and is
  nonzero. Hence no point over A passes the trace. Conjugacy covers all roots of A.

**Conclusion [X, P]:** at every admissible I-alpha source point with tau = 0 (guards, c != 0, four-row rank four,
det H != 0) both C_D and C_T are nonzero. This reproduces round 3's table with my own code and places.

### The five node sections [X, P]

`code/ia_sections.jl` (12 s, 0.6 GB; log `logs/ws/ia_sections.log`). Substituting the section into C and factoring
over Q; guard-supported factors set aside (X = 0 on D+T=0, T=2D, D=2T; 2X - 1 on D + T = 1, where D = T):

| Section | Off-boundary orbit degrees | Test |
|---|---|---|
| D = 2 | 18 | place (200003, D, T) = (2, 76681): one residue scale, tau = 22306 |
| D + T = 0 | 36 | place (200003, 16923, 183080): one scale, tau = 108364 |
| T = 2D | 36 | place (200003, 88425, 176850): one scale, tau = 151392 |
| D = 2T | 36 | place (200017, 47539, 123778): one scale, tau = 51447 |
| D + T = 1 | 45; 2 (multiplicity 3) | 45: place (200003, 177697, 22307), one scale, tau = 111809; 2: exact over Q[X]/(3X^2-3X-2), see above |

These are round 3's orbit degrees (18; 36; 36; 36; 45, 2). Low scale coefficients identically zero on an orbit
would be removed exactly before the place test (only the quadratic orbit has them). The lifting is as above.

### The global scale c = U/V [X, P]

`ia_curve.jl`: the two first signed maximal minors of the 11 x 12 matrix of c^i P (i = 0..5) and c^i Q (i = 0..4) have
common content (T - 1)^5 T^21 D^22 (D - 1)^8 (supported on D T (D-1)(T-1) = 0, as stated); after removing it U and V
have bidegree (24, 12), and at (1009, 2, 802) V = 314 != 0 and U/V = 320 (ChatGPT's control scale) [X].
Argument [P], re-derived: at a surviving point the guards hold, so Res_c(P, Q) = (unit) * C locally; C is smooth
there (previous subsection), so the gradient of Res_c(P, Q) is nonzero. If the 13 x 13 Sylvester matrix had corank at
least 2, its adjugate would vanish and every first derivative of its determinant (tr(adj(S) dS)) would be zero. So the
corank is 1 and, since the leading coefficient of P is nonzero, gcd(P, Q) = c - c0 with c0 finite. The 11 rows are
independent: a relation a P = -b Q with deg a <= 5, deg b <= 4 gives, after removing the common factor c - c0, P1 | b
with deg P1 = 5, so b = 0 and a = 0. The kernel is therefore spanned by (1, c0, ..., c0^11) and also by the vector of
signed maximal minors; its first coordinate V is nonzero, and c0 = U/V. Removing the content keeps V != 0 off the
guards.

### (D, c) model and deg c [X, P]

`ia_sections.jl`: the T-resultant of the scale rows (T-degrees 3 and 4) has bidegree (34, 24) in (D, c) and one
mixed irreducible factor G, of bidegree (18, 18); the other factors are in D or c alone. At a source point
(p, D, T, c) = (1000003, 3, 647656, 156122) G vanishes and all other factors are units, so the image of Sigma lies on G.
With e = [Q(Sigma) : Q(D, c)], 18 = [Q(Sigma) : Q(D)] = e deg_c G = 18 e gives e = 1, so
deg c = [Q(Sigma) : Q(c)] = deg_D G = 18. Together with deg D = deg_T C = 18 and deg T = deg_D C = 36:
deg(D, T, c) = (18, 36, 18) on Sigma [X, P].

### Does round 3 cover every opposite state? [P]

Yes. My computations above use only the source equations of the I-alpha end, the source guards, the scale
equations and the reflected trace tau (four-row rank, det H, membership). None uses the opposite opening state.
tau = 0 is necessary for every B-B pair: it is the integrated scalar identity of the opposite B block at its double
eigenline (README Section 9, last part; it needs only that the opposite end is of type B), and the four-row rank and
det H != 0 come from Section 9 as well. ChatGPT's verifier (`bb/round3_singular_ia.py`, `bb/round3_node_sections.py`)
calls only `test_scale` (`bb/exceptional_elim.py`, lines 44-65: membership and trace), never an opposite opening test.
So the round-3 sentence "On every surviving I-alpha/II-beta point ..." is narrower than what is proved; its content
holds for every opposite state, as used in FINDINGS 213 and 230. This agrees with `o14_ialpha_pairs_a` Section 1
(read after my computation).

## Q15. The round-5 pole bound 20,898 [P]

Claim (`round5.md`): R = tau U - H C_T, as a rational function on Sigma, has pole degree at most
11,700 + 18 max(477, 439 + 36) + 36 * 17 = 20,898.

- **Degrees of the certificate [X].** `bb/round5/ia-inverse.txt.gz` has one line of 440 coefficients (H, degree <= 439)
  and 18 lines of 478 coefficients (U_j, j = 0..17, degree <= 477 in D).
- **deg(D, T, c) = (18, 36, 18)** on Sigma: Q14 above [X, P].
- **d_f <= 198 [P, X].** f is a fixed rational linear image of (c n_1, ..., c^6 n_6); dividing by c and clearing
  D^2 T^2, every component is a polynomial of degree <= 2 in D, <= 2 in T and <= 5 in c (own n_j: D^2 T^2 n_1 and
  D^2 T^2 n_2 = 2DT(D + T - 1) have bidegree (2, 2), n_3..n_6 are constants). These components are sections of
  O(2(D)_inf + 2(T)_inf + 5(c)_inf), so the degree of [f]: Sigma -> P^5 is at most 2*18 + 2*36 + 5*18 = 198.
- **d_z <= 54 [P].** [1 : z] = [1 : 1 - cT]: degree <= deg T + deg c = 54. Since v = D_z f = t f' + z (f'(0) K' - f')
  is bilinear in f and (1, z), deg [v] <= d_f + d_z.
- **(tau)_inf <= 11,700 [P].** With a nonzero 4 x 4 pivot Delta of the rows of f, v, Jf, Jv (bidegree (2, 2) in
  (f, v)), the cofactor kernel vectors (2, 2), d = det H (5, 5), L* = T0 adj H (5, 5), S* (7, 7) with
  S + I = S*/(d Delta), one gets tau = T/(d^4 Delta^3) with T = Delta det(tr(L* S*) I - tr(S*) L*), and both T and
  d^4 Delta^3 have bidegree (26, 26) (I re-derived every bidegree in this list). So the poles of tau lie in the zero
  divisor of the nonzero section d^4 Delta^3 of a line bundle of degree <= 26 d_f + 26 (d_f + d_z) = 26 (2*198 + 54)
  = 11,700. (d^4 Delta^3 is nonzero on Sigma: Delta and det H are units at the trace places of Q14.)
- **Residual [P].** (U)_inf <= 477 (D)_inf + 17 (T)_inf and (H C_T)_inf <= (439 + 36)(D)_inf + 17 (T)_inf (C_T has
  degrees 36 in D and 17 in T); pole divisors are bounded pointwise by the larger coefficient. So
  deg (R)_inf <= 11,700 + 477 * 18 + 17 * 36 = 11,700 + 8,586 + 612 = 20,898.

**Verdict Q15:** the bound is correct [P], with its inputs computed here [X]. (The count of 1,196 accepted fibres,
21,528 > 20,898 zeros, is ChatGPT's computation, checked by `o14_round5_a` with 1,336 fibres; not redone here.)

## Q16. The round-6 global bound deg(tau)_inf <= 9 p0 = 23,814 [P]

Claim (`bb/round6/README.md`, "A smaller global pole bound"), for the I-beta and II-alpha sources.

- **Inputs [Q, X].** deg(a, D, c) = (54, 90, 72) on Sigma [Q: FINDINGS 236, `o14_bb_inputs_a`, `_b`; deg c also in
  `cgpt_o14_round10_a`, `_b`]; deg a = 54 = deg_D C and deg D = 90 = deg_a C agree with my own curves (bidegree
  (90, 54)) [X]. Own degree data (`code/bwd_curve.jl`, logs `logs/ws/bwd_curve_{Ib,IIa}.log`) [X]: in both states the
  moments n_1..n_6, over a common denominator with common content removed, have bidegree exactly (8, 3) in (a, D);
  T = t/u with primitive numerator and denominator of bidegree (5, 2).
- **d_f <= 1062, d_z <= 522 [P].** As in Q15: the components of f/c are in O(8(a)_inf + 3(D)_inf + 5(c)_inf), degree
  8*54 + 3*90 + 5*72 = 1062; [1 : z] = [u : u - c t] is in O(5(a)_inf + 2(D)_inf + (c)_inf), degree
  5*54 + 2*90 + 72 = 522.
- **p0 <= 2 d_f + d_z = 2646 [P].** The Pluecker coordinates of W = <f, v> are those of f ^ v = f ^ (t f') +
  z f ^ (f'(0) K' - f'), forms of degree 2 in f and 1 in (1, z).
- **Pluecker degree of W' <= 2 p0 [P].** The four rows of f, v, Jf, Jv span the image of W + JW; their 4 x 4 minors
  are (f ^ v) ^ (Jf ^ Jv) composed with fixed linear maps, and Jf ^ Jv = (wedge^2 J)(f ^ v) is linear in the Pluecker
  coordinates of W, so the minors are quadratic in them. W' = Ann_{V_6}(W + JW) has as Pluecker coordinates the
  complementary minors (the pairing on V_6 is nondegenerate against the rows, rank four at the generic point).
- **Zeros of det H <= 3 p0 [P].** H is bilinear on W' x W, so det H is a section of (det W')^* (x) (det W)^*, of degree
  <= 2 p0 + p0, and it is not identically zero (generic invertibility, FINDINGS 236; units at my places in Q17).
- **Local pole order <= 3r [P].** On the smooth curve Sigma, W and W' extend to subbundles with local frames; H and T0
  are regular in these frames. At a zero of det H of order r: entries of L = T0 adj(H)/det H, of adj L and
  det L = det T0/det H have poles of order <= r. With a regular projection onto W', S + I = E - L F with E, F regular,
  so x = tr(S + I) has pole order <= r and b = tr(L(S + I)) <= 2r. For 2 x 2 matrices adj(L) = tr(L) I - L, so
  b - tr(L) x = -tr(adj(L)(S + I)) = -tr(adj(L) E - det(L) F), pole order <= r. Hence
  tau = det(b I - x L) = b (b - x tr L) + x^2 det L has pole order <= 3r. Away from the zeros of det H, tau is
  regular (frames, projection and inverse regular).
- **Total [P].** deg(tau)_inf <= 3 * (3 p0) = 9 p0 <= 9 * 2646 = 23,814. Residual R = tau U - H(a) C_D:
  (R)_inf <= (tau)_inf + max(deg_a U, deg H + 90)(a)_inf + 53 (D)_inf (C_D has degrees 90 in a and 53 in D;
  deg_D U <= 53), giving 23,814 + 54 * 2501 + 90 * 53 = 163,638 (I-beta, deg H = 2409, deg_a U <= 2501 [Q]) and
  23,814 + 54 * 2433 + 4770 = 159,966 (II-alpha, deg H = 2341, deg_a U <= 2433 [Q]); accepted fibres give 54 zeros
  each, so 3,031 and 2,963 fibres suffice (163,638 / 54 = 3030.3; 159,966 / 54 = 2962.3).

**Verdict Q16:** correct [P], including the geometric inputs that `cgpt_o14_round6_b` did not check; the moment and
node bidegrees (8, 3), (5, 2) are confirmed exactly [X]; deg(a, D, c) is quoted. (The alternative 12,600 bound of
`degrees.md` was not checked; it is not needed.)

## Q17. Every physical I-beta / II-alpha source has C_D != 0 (round 6)

### Own source curves [X]

`code/bwd_curve.jl` (14 s and 23 s; logs `logs/ws/bwd_curve_{Ib,IIa}.log`). High moments from README Section 3
(I-beta: v_{j+1} = x v_j + j H with 2v_6 - 6v_5 + 5v_4 = 0, giving n_j = P_j L(W) - W_j L(P); II-alpha:
n_j = j(k^(j-1) - k^3(6k^2 - 15k + 10))), rows 4, 5, 6 solved by cofactors for (T, s, beta), rows 3, 2 for n_1, theta,
then P, Q. Res_c(P, Q) has bidegree (199, 96) (I-beta) and (212, 96) (II-alpha). Its factors are one irreducible C of
bidegree (90, 54) with multiplicity one, and guard factors: a, a - 1, the opening quadratic, the vertical (2a - 5,
resp. a - 2), D, and the (4, 2) factor of t (`bwd_crit.jl` checks that every other factor divides
a(a-1)(quadratic)(vertical) D t u). C has 4168 terms (coefficients up to 245, resp. 257 bits) and equals the first form
of ChatGPT's round-5 source table up to a rational factor.

### Exact Res_D(C, C_D) [X]

`code/disc_crt.jl`. Fixed degrees 54 and 53; R(a) = Res_D(C, C_D) has degree <= 107 * 90 = 9630. Modulo each prime
p < 2^31 (the 1000 largest), R is evaluated at a = 1000003, ..., 1000003 + 9630 (univariate Euclidean resultants;
the prime is skipped if a leading coefficient vanishes at a point, which did not happen) and interpolated (Newton
form). Coefficient bound: on |a| = 1, Hadamard's inequality for the 107 x 107 Sylvester matrix gives
|R(a)| <= ||C(a, .)||_2^53 ||C_D(a, .)||_2^54 <= ||C||_1^53 ||C_D||_1^54, and Cauchy's estimate bounds every
coefficient by the maximum on the unit circle [P]. 2 x bound: 27,080 bits (I-beta), 28,339 bits (II-alpha); the CRT
used 874 and 915 primes (27,094 and 28,365 bits), with symmetric lifting. Validation: the residues at the remaining
126 and 85 primes all agree with the reconstructed polynomial. Result in both states: deg R = 9305 (as stated).
Cost: about 1 s per prime and state (about 8 minutes on four cores for both states); CRT 18 s, 3.5 GB.

### Factorization [X]

`code/disc_factor.jl` (FLINT `fmpz_poly_factor` on the primitive part, 23 s and 28 s; product of the factors equals the
primitive part). 17 factor classes in each state, total degree 9305, same degrees and multiplicities as ChatGPT's
`checks.log`:

| I-beta: factor (multiplicity) | II-alpha: factor (multiplicity) | Class (own computation, below) |
|---|---|---|
| a (1391), a - 1 (1114), 2a^2 - 6a + 5 (516), 2a - 5 (285) | a (1391), a - 1 (1098), 6a^2 - 15a + 10 (520), a - 2 (285) | opening or vertical guard [Q] |
| 4a - 7 (162), a - 2 (162) | 3a - 5 (162), 2a - 3 (162) | repeated roots only at D = 0 or t = 0 |
| 14a^2 - 30a + 19 (90) | 42a^2 - 79a + 39 (90) | only at D = 0 |
| quartic 7a^4 - 36a^3 + ... (306) | quartic 378a^4 - 1593a^3 + ... (306) | only at t = 0 or u = 0 |
| quintic (60), quartic (24), quartic (6) | same degrees | only at t = 0 |
| 2a - 1 (26), 2a^2 - 2a - 1 (24) | 2a - 1 (26), 3a^2 - 3a - 1 (24) | cubic node over K0 with c^3 dividing P and Q; reduced rows coprime: only c = 0 |
| degree 12 (3) | degree 12 (3) | linear node with c^2 dividing P and Q; reduced rows coprime: only c = 0 |
| degree 70 (1) | degree 70 (1) | divides the leading coefficient C_54(a) |
| degree 1089 (1), 1033 (2) | degree 1081 (1), 1041 (2) | large: unique node, unit traces |

Irreducibility of the four large factors and of the degree-70 factor is also certified independently by modular
degree patterns (3-7 primes above 10^6 leave no proper factor degree) [X].

### Classification [X, P]

`code/bwd_crit.jl` (30 s each; logs `logs/ws/bwd_crit_{Ib,IIa}.log`); own primes from 50021 on.
- **Guard factors** divide a(a-1)(opening quadratic)(vertical) [Q: excluded in `bb/README.md` (I-beta and II-alpha
  sections) and checked in FINDINGS 236].
- **Small factors (degree <= 12), exactly over K0 = Q[a]/A** (no large number-field gcd): candidate repeated nodes are
  the common roots of C(alpha, D) with D, with t(alpha, D), with u(alpha, D), and with gcd(P_0, Q_0) (zero scale). Let
  E be the number of roots of C(alpha, .) with multiplicity at the candidates and N the number of distinct ones
  (exact). At a simple place where C keeps degree 54 the residue gcd of C and C_D has degree exactly E - N in every
  class. Since the characteristic-zero gcd has degree >= E - N and at most the residue degree (unit leading
  coefficient), every repeated root of C(alpha, .) is a candidate [P]. Candidates with D t u = 0 violate the chart
  guards (D = 0, T = 0, or u = 0 outside the rank-three chart: excluded separately [Q, FINDINGS 236]). The remaining
  candidates (classes 2a - 1, the quadratic of multiplicity 24, and the degree-12 factor) are zero-scale nodes:
  exactly over K0[D]/(G), the first k = 3, 3, 2 coefficients of both scale rows vanish, the clearing factors and D, t,
  u are units, the reduced P keeps a unit leading coefficient and the Sylvester resultant of the reduced rows is a
  unit. So the only common scale is c = 0, excluded by c != 0.
- **Degree 70**: divides C_54(a); at a place C keeps degree 53 (unit coefficient) and is squarefree, so no affine
  critical node.
- **Large factors**, two places each: (50021, 7317, 13239) and (50033, 29137, 5464) for I-beta 1033 (two scales in
  F_(p^2) at both); (50023, 30871, 48451), (50047, 4188, 22050) for I-beta 1089 (one scale); (50021, 8109, 9946) (two
  scales in F_p) and (50023, 15734, 9208) (two in F_(p^2)) for II-alpha 1041; (50023, 19951, 33558),
  (50033, 5837, 4130) for II-alpha 1081 (one scale). At each: C has degree 54, gcd(C, C_D) is linear (unique residue
  node), opening factors, D and T nonzero, P of degree 6 with nonzero constant coefficient, and at every common
  residue scale the four-row rank is 4, det H != 0, membership holds and tau is a unit. Lifting as in Q14.
- **Conclusion [X, P]:** at every physical I-beta / II-alpha source point C_D != 0. Then (as for I-alpha in Q14) the
  scale resultant is a unit times C there, its D-derivative is nonzero, the Sylvester matrix has corank one, the scale
  gcd is linear, the 11 x 12 kernel vector has nonzero first coordinate and c = U/V at physical points [P].
- **Negative control:** rerunning the small classes without the zero-scale candidates (`DROP_ZERO=1`,
  `logs/ws/bwd_crit_Ib_negcontrol.log`) makes the coverage test fail exactly in the three zero-scale classes
  (E - N = 0 against residue degrees 6, 6, 1).

## Controls

- **Trace code** (`controls_trace.jl`, `logs/ws/controls_trace.log`) [M]: tau = 0 (status ok, P(c) = Q(c) = 0) at
  ChatGPT's recorded trace zeros: I-alpha (p, D, T, c) = (1000003, 522782, 50292, 667878) (round 5), I-beta
  (1000033, a = 717269, D = 923649, c = 499181) and II-alpha (1000033, 180004, 48245, 388280) (round 6). tau = 262 != 0
  at (1009, 2, 802, 320) (round 3: nonzero trace). The own source equations reproduce ChatGPT's scale residues there.
- **Curves**: own I-alpha, I-beta and II-alpha curves equal ChatGPT's up to a rational factor [X].
- **CRT**: 126 / 85 validation primes [X]; FLINT factorization multiplied back [X].
- **Places**: at every large-factor place the residue point satisfies both scale equations (gcd(P, Q) of degree 1 or
  2), so deleting the trace test would leave these points; the trace is the decisive test (deletion control).
- **Coverage test**: negative control above.

## Reproduction

Laptop: `cd code && python3 derive_rows.py` (writes `../logs/derive_rows.log`, `../logs/moment_weights.txt`).
Workstation (Julia 1.10, Nemo 0.57.2; the env/ Project.toml and Manifest.toml were copied from another check's environment; folder ~/rk_o14_qi_C_a with `code/`, `data/`,
`logs/`), each line through `sh code/run.sh CORE NAME MEMGB ~/.juliaup/bin/julia --project=env ...`:

```
code/controls_trace.jl
code/ia_curve.jl data/ia_curve_chatgpt.txt data     # curve string of bb/ia.json, for comparison only
code/ia_crit.jl data/C_ia.txt 100000
code/ia_sections.jl data/C_ia.txt 200000
code/bwd_curve.jl Ib ~/rk_o14_round5_runs/work/Ib data      # table used for comparison only
code/bwd_curve.jl IIa ~/rk_o14_round5_runs/work/IIa data
code/disc_crt.jl residues Ib data/C_Ib.txt w/disc 0 1000     # and IIa; ranges can be split across cores
code/disc_crt.jl crt Ib data/C_Ib.txt w/disc 0               # and IIa
code/disc_factor.jl Ib w/disc/disc_Ib.txt data/disc_factors_Ib.txt     # and IIa
code/bwd_crit.jl Ib data/C_Ib.txt data/disc_factors_Ib.txt 50000       # and IIa
```

Run times: every job under 31 s except the residues (about 1 s per prime and state); peak memory 3.5 GB (CRT), all
others under 1.1 GB. `data/C_ia.txt` and `data/UV_ia.txt` are in this folder; the larger files (C_Ib, C_IIa,
the discriminants and their factors) stay on the workstation and are regenerated by the commands above; SHA-256 in
`logs/ws/data_sha256.txt`.

## Not checked / open

- Quoted inputs: the opening classification (d != 0, lambda != 0 in alpha; README Section 3, `interior/README.md`), the
  B-block normal form and the trace condition (README Section 9), deg(a, D, c) = (54, 90, 72) for I-beta / II-alpha,
  and the exclusions of the guard loci (opening factors, verticals, rank <= 2, D = 0, T = 0, u = 0) of `bb/README.md`
  (FINDINGS 236).
- The round-5 and round-6 fibre counts (1,196 / 3,876 / 3,806 accepted fibres) and the identity files themselves were
  not recomputed; only the degree counts of the I-alpha certificate were read.
- The alternative bound 12,600 of `bb/round6/degrees.md` was not checked (not needed).
