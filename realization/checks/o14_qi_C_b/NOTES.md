# Notes: check C-b of the quoted inputs Q13-Q14 (order 14 with 24 stages, I-alpha source)

Checker C-b, 2026-12-13. Items Q13 and Q14 of `realization/checks/o14_quoted_inputs/INVENTORY.md` (Section 2;
Task C in Section 3; Section 4 item 3). Independent check: own derivation and own code (sympy on the laptop,
python-flint 0.9.0 on the workstation). ChatGPT's code was read (to compare the statement of the test), never run
or imported. Check folder `o14_qi_C_a/` was not looked at. ChatGPT's data files were used only for comparisons and
as a positive control, after my own results were computed (`bb/ia.json`: the curve string; `bb/round5/ia-eliminant.txt`:
the degree-422 eliminant F).

Labels: [P] proved by hand, [X] exact computation over Q (or exact at a residue point, see the lifting argument),
[M] modulo a prime only, [Q] quoted, with location.

## Notation

- B(f,g) = int_0^1 f(t) g(1-t) dt, J = integration from 0, V_k = t P_{k-1} (polynomials of degree <= k vanishing at 0),
  K = t - 27t^2 + 225t^3 - 825t^4 + 1485t^5 - 1287t^6 + 429t^7, kappa = B(K,1) = 1/56,
  D_z v = (t-z) v' + z v'(0) K' (README Sections 1, 9) [Q].
- f in V_6: polynomial of the B block; its opposite stage-nine functional N gives m_j(f) = B(Jf, t^j) = c^j n_j
  (j = 1..6) with c the physical opening scale and n_j the normalized moments; theta = n_0 = m_0(f).
- y, z: physical double and simple node of the block; D = (1-y)/c, T = (1-z)/c (normalized).
- Local scalar identity: E := (D_y + 1) u - beta f = 0 with u = D_z f + s f (bb/README "Moments of the scalar
  identity"; README Section 9) [Q].
- P(c), Q(c): the two scale polynomials (degrees 6, 7 in c) after rows 3-6 are solved; C(D,T): the moving factor
  of Res_c(P,Q); C_D, C_T its partial derivatives; R_X = Res_T(C, C_X) for X in {D, T}.
- tau: the reflected trace determinant det(tr(L T') I - tr(T') L) of README Section 9 / bb/README "The opposite
  test", with the opposite plane Ann_{V_6}(f, u, Jf, Ju), H_ij = B(v_i', a_j) - kappa v_i'(0) a_j'(0),
  T0_ij = B(t v_i', a_j) (a = f, u), L = T0 H^{-1}, S v = t v' - (L v)' + (L v)'(0) K', T' = S + I.

## Q13: I-alpha normalization and guards [P, X]

1. **Normalization [P].** Opening I at stage seven: the row acts as F(h) = h'(1) + d h'(0) on V_5 (units of the opening
   node), with d = -(1/c_6 - 1)(1/c_7 - 1) and c_6, c_7 not 0 or 1, hence **d != 0**
   (`realization/checks/order16_end/CHECK.md` Section 3, "Stage 7", opening I) [Q, checked twice per INVENTORY
   Section 1]. In alpha the stage-nine row rho has rho A = a r_7 with a != 0 (same section, Corollary: rho A != 0,
   and b = 0 is the definition of alpha) [Q]. Hence N(Jh) = a F(h) for h in V_5. Since t^j = J(j t^{j-1}) and
   t^{j-1} is in V_5 for 2 <= j <= 6: N(t^j) = a j F(t^{j-1}) = a j(j-1) for j >= 3 and a(2 + 2d) for j = 2. Dividing
   by a: **n_j = j(j-1) (j = 3..6), n_2 = 2(1+d), d != 0**; n_1 = N(t) is free (t = J1 and 1 is not in V_5), and
   theta is determined by f. Physical moments gain c^j (README Section 3), and N(u) = B(Jf, u) up to a common nonzero
   factor (README Section 9), which gives m_j(f) = c^j n_j up to a scalar absorbed in f. Symbolic check of the
   moment computation: `code/q13.py` (`logs/q13.log`) [X].
2. **Recurrence [X].** `code/derive.py` (`logs/derive.log`) computes m_j(E) for j = 1..6 from the polynomial identity
   and confirms the three-term recurrence of bb/README for j = 2..6 and its row 1 (physical form), the weights
   54, -675, 3300, -7425, 7722, -3003 of theta, K(1) = K'(0) = 1, B(K, t^j) = 0 (j = 1..6), kappa = 1/56.
   Since E is in V_6 and the moment matrix (i! j!/(i+j+2)!) is invertible, the six rows are the full identity.
3. **Guards [P, X].** With n_j = j(j-1) for j >= 3, row j divided by j(j-1) equals the quadratic
   Q(j) = DT(j-2)(j-3) - (D+T)(j+1)(j-2) + Ds(j-2) - (j+1)s - beta + (j+1)(j+2) for j = 5, 6, and
   row 4 = 12 Q(4) + 12 DT (n_2 - 2) (`q13.py` [X]). The leading coefficient of Q in j is (1-D)(1-T).
   - DT = 0: row 4 is 12 Q(4), so the quadratic Q vanishes at 4, 5, 6, hence identically, so (1-D)(1-T) = 0, i.e.
     (D,T) = (0,1) or (1,0). At (0,1), Q = (j+1)(4-s) - beta, so s = 4, beta = 0, and row 3 gives n_2 = 2, i.e. d = 0.
     At (1,0), Q = 4j + 4 - 3s - beta has linear coefficient 4, a contradiction.
   - DT != 0, D = 1 or T = 1: Q is affine in j (and Q(4) = 2Q(5) - Q(6) identically), so rows 5, 6 force Q(4) = 0, and
     row 4 gives 12 DT (n_2 - 2) = 0, so n_2 = 2, d = 0.
   Hence **DT(D-1)(T-1) != 0** [P]. The factor D - T is **not** a consequence of this argument: D != T is y != z,
   the double and simple nodes of the block differ (README Sections 2, 5; bb/README "They differ") [Q, checked twice].
   Consistency: on the source, n_2 = 2(D+T-1)/(DT), i.e. d = -(D-1)(T-1)/(DT) (`derive.log`), nonzero exactly off
   (D-1)(T-1) = 0.
4. **Comparison with bb/README "I-alpha":** the normalization and the case analysis agree line by line. One wording
   point: "This proves DT(D-1)(T-1)(D-T) != 0" proves only the first four factors; D != T is the earlier quoted
   fact. No error.

## Q14: the (36,18) curve, its critical fibres, the five sections, and c = U/V

### Curve [X]
`code/derive.py`: rows 6, 5 give s = -2(3DT-5D-5T+7)/(D-1), beta = -6(T-1)(2D^2-7D+7)/(D-1); row 4 gives
n_2 = 2(D+T-1)/(DT); row 3 gives n_1; row 2 gives theta (all in `data/params.txt`). P = (sum_k w_k c^k n_k - theta)
and Q = row 1 / c, denominators cleared (`data/PQ.txt`; LC_c P = -45045 D^3 T^3 (D-1), LC_c Q = -1216215 D^3 T^3 (D-1)).
Off DT(D-1) = 0, rows 3-6 determine s, beta, d, n_1 uniquely, so the source is exactly {P = Q = 0}.
`code/curve.py` (python-flint): Res_c(P,Q) = const * (D-1) * C * D^15 * T^15 * (T-1)^6 with C irreducible over Q,
bidegree (36,18) (degree 36 in D, 18 in T), 532 terms. C equals the curve of `o14_round5_b` and ChatGPT's `bb/ia.json`
curve up to a scalar.

### Critical fibres [X, P]
`code/critical.py`: exact R_D, R_T in Z[D] (degrees 1259 and 1260; 40 s each), D and D-1 removed (D^336 (D-1)^220 and
D^336 (D-1)^224), the rest factored over Q:

| factor | mult. in R_D | mult. in R_T | treatment | result |
|---|---|---|---|---|
| 2D-1 | 10 | 10 | exact gcd_T(C, C_X) over Q | all common nodes T = D (guard) |
| D-3 | 15 | 12 | same | all T = 0 |
| 7D-11 | 20 | 18 | same | all T = 0 |
| 3D-5 | 48 | 48 | same | all T = 0 |
| 2D^2+3D+2 | 3 | 3 | exact over Q[D]/(g) | all T = 1 |
| 3D^2-3D-2 | 8 | 8 | exact over Q[D]/(g) | gcd = (T+D-1)^2: on the section D+T = 1 (excluded below) |
| degree 196 (a) | 1 | - | two simple places | unique residue node, one scale, tau unit |
| degree 196 (b) | 2 | 2 | two simple places, both derivatives | unique residue node, two scales, tau unit at both |
| degree 162 | - | 1 | two simple places | unique residue node, one scale, tau unit |
| degree 36 = lc_T(C) | - | 1 | two simple places | C keeps degree 17, gcd(C, C_T) = 1: no affine critical point |

Places (p, D0) used (`logs/ws/crit_places.log`): 196a: (100019, 86535), (100049, 84311); 196b: (100003, 50685),
(100019, 81552); 162: (100043, 87494), (100057, 31336); 36: (100003, 1827), (100019, 39319). Membership in the
opposite plane holds at every residue point; tau is a unit at every residue scale; the source identity E = 0 holds
at every residue point.

**Lifting argument [P].** Let h be an irreducible base factor and D0 a simple root of h mod p. Every root of h is
Galois-conjugate over Q to the Hensel lift of D0 in Z_p; extend the embedding to an algebraic closure of Q_p. At a
characteristic-zero point (D, T, c) with h(D) = 0, C = C_X = 0 and P(c) = Q(c) = 0: T is a common root of C(D, .) and
C_X(D, .); since the T^18 coefficient of C is a unit (residue degree 18), T is integral and reduces to a common
residue root, i.e. to T0 (linear residue gcd). D0, T0, D0-1, T0-1, D0-T0 are units, so the parameter denominators and
LC_c P are units; c is integral and reduces to a root of the residue gcd of P, Q, all of which lie in F_p and are
nonzero. f, u, the 4 x 6 annihilator matrix, the kernel basis (chosen through a unit 4 x 4 minor), H, T0, L and the
coordinates of S are p-integral and reduce to the residue quantities; residue rank 4 and det H != 0 lift. If
membership fails at the lifted point the point is excluded; otherwise tau reduces to the residue tau, which is a unit,
so tau != 0. tau is invariant under the choice of plane bases, so the residue basis chosen by the program does not
matter. For the factor lc_T(C) the T^17 coefficient is a unit, the 17 affine roots are integral, and a common root
would reduce to a root of the residue gcd, which is 1. Hence **no admissible I-alpha point has C_D = 0 or C_T = 0**
[P, X]. One simple place per factor suffices; two are given.

### Sections [X, P]
`code/places.py sections` (`logs/ws/sections.log`): C restricted to each line, factored over Q.

| section | restriction | factors off the guards | result |
|---|---|---|---|
| D = 2 | degree 18 in T | one of degree 18 | places (100003, T0 = 69590), (100049, 72137): one scale, tau unit |
| D + T = 0 | degree 54 in D | D^18 (guard), degree 36 | two places, one scale, tau unit |
| T = 2D | degree 54 | D^18 (guard), degree 36 | two places, one scale, tau unit |
| D = 2T | degree 54 | T^18 (guard), degree 36 | two places, one scale, tau unit |
| D + T = 1 | degree 54 | (2D-1)^3 (D = T, guard), degree 45, (3D^2-3D-2)^3 | 45: two places, one scale, tau unit; quadratic: exactly over Q[D]/(3D^2-3D-2), P = c^3 P1, Q = c^3 Q1 with deg 3, 4 and gcd(P1, Q1) = 1, so no common scale c != 0 |

The orbit degrees agree with round 3 (18; 36; 36; 36; 45, 2). The physical scale is nonzero (c = c'_4 != 0) [Q].

### Global scale c = U/V [X, P]
`code/scale.py` (`logs/ws/scale.log`): the 11 x 12 matrix of c^i P (i = 0..5) and c^i Q (i = 0..4); V = det without
column 0, U = -det without column 1 (Bareiss in Z[D,T]). Common content 3887124130871559703125 D^17 T^16 (D-1)^3 (T-1)^5,
supported on DT(D-1)(T-1) = 0; after removal U and V have bidegree (24,12) [X]. C divides V^6 P(U/V) and V^7 Q(U/V)
exactly in Z[D,T] [X]; C does not divide V [X]. Residue control: U/V equals the unique common scale at 101 of 101
random points of C mod 100003 [M].
Proof that V != 0 at every admissible point [P]: off the guards Res_c(P,Q) = (unit) * C locally; at an admissible point
C_D != 0 (above), so the gradient of the 13 x 13 Sylvester determinant is nonzero; corank >= 2 would make the adjugate
zero and every first derivative of the determinant zero; so the corank is 1 and, since LC_c P != 0, the gcd of P and Q
is linear and affine. Then the 11 rows are independent (a relation a P + b Q = 0 with deg a <= 5, deg b <= 4 forces
Q/gcd (degree 6) to divide a, so a = b = 0), the kernel is spanned by (1, c, ..., c^11), and the signed minors are
proportional to it with V != 0; dividing by the content keeps V != 0 off the guards. This is round 3's argument; I
found no gap.
Also: Res_T(P,Q) has exactly one factor involving both c and D, of bidegree (18,18) in (c, D), as round 3 states [X].

### ChatGPT's places at 1009 (cross-check with my code)
`code/cgpt_places.py` (`logs/ws/cgpt_places.log`): (1009, 526, 236), (1009, 845, 986) for both derivatives,
(1009, 285, 107): D0 is a simple root of the stated factor, C keeps degree 18, the residue node equals the stated one,
one (two for 845) residue scales, tau nonzero; (1009, 474): C has degree 17 and gcd(C, C_T) = 1; curve control
(1009, 2, 802): unique scale 320 as stated [X at the residue points].

### Controls
- Positive control (`logs/ws/controls.log`): above 7 simple roots of the round-5 eliminant F modulo five primes,
  exactly one point of C has tau = 0 (with membership), as round 5 states; so the trace code does detect zeros.
- Negative control: 200 random points of C mod 100003: source identity holds at all, tau != 0 at all.
- The exact small-factor routine finds the non-guard nodes T = 1 - D over 3D^2-3D-2, so it can detect them.

## Does round 3 cover every opposite state? [P]

Yes. Round 3's sentence is written for "I-alpha/II-beta points", but neither its verifier nor this check uses the
opposite opening: the exclusion uses only the I-alpha source equations (the I-alpha stage-nine moments and the
local scalar identity of the block whose plane they determine: README Sections 3, 9 and bb/README), the guards of
Q13, c != 0, and the reflected-plane test (four-row rank, det H, membership, tau) of
README Section 9, which is a necessary condition for every B-B pair since both ends are B ends and Section 9 holds at
each end ("All conclusions apply after reflection"); no opening state of the other end enters (README Section 9:
"This control does not prescribe an opening state"). ChatGPT's verifier (`bb/round3_singular_ia.py` ->
`exceptional_elim.test_scale` -> `paired.quantities`) computes only membership and tau (read, not run). So the
statements quoted in FINDINGS 213 (I-alpha / II-beta) and FINDINGS 230 (I-alpha / I-alpha, I-beta, II-alpha) hold
for every opposite state.

## Remarks (no effect on the results)

1. FINDINGS 213 writes "bidegree (36,18) in (T, D)"; the degrees are 36 in D and 18 in T (as bb/README says,
   "(36,18) in (D,T)").
2. bb/README "I-alpha": the recurrence argument proves DT(D-1)(T-1) != 0; the factor D - T comes from the block
   structure (quoted earlier in the same file).
3. ChatGPT's residue test returns no verdict when membership fails, which is more conservative than needed (a
   membership failure also excludes a point). Membership held at every residue point here, so this did not matter.
4. Not checked here: anything after round 3 (round 5's identity tau U = H C_T and pole bound, Q15-Q17).

## Reproduce

Laptop (sympy 1.14; under 5 seconds each):

    python3 code/derive.py data/PQ.txt     > logs/derive.log   # also writes data/params.txt
    python3 code/q13.py                     > logs/q13.log

Workstation, in a work folder with `code/`, `data/PQ.txt`, `data/params.txt`, and for the comparisons
`data/curve_round5b.txt` (= `o14_round5_b/data/curve_QQ.txt`), `data/ia.json`, `data/ia-eliminant.txt`
(ChatGPT's data files), Python 3.12 with python-flint 0.9.0 and sympy 1.14, one core, memory capped
(`code/launch.sh CORE NAME cmd...`):

    python code/curve.py .                # writes data/C.txt                      (0.1 s)
    python code/critical.py .             # writes data/crit_factors.txt           (75 s)
    python code/places.py . critical      # critical fibres                        (3 s)
    python code/places.py . sections      # five sections                          (0.5 s)
    python code/places.py . controls      # positive and negative controls         (1 s)
    python code/scale.py .                # U/V, divisibility, (18,18) factor      (2 s)
    python code/cgpt_places.py .          # ChatGPT's places at 1009               (0.3 s)

Peak resident memory of every run under 90 MB. `data/C.txt` and `data/crit_factors.txt` (154 KB) are regenerated by
the first two commands.
