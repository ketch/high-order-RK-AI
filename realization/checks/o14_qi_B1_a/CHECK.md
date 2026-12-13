# Check A of task B1: every admissible II-beta/II-beta source point lies on the moving degree-612 curve S

Date: 2026-12-13. Checker A of two (I did not look at `realization/checks/o14_qi_B1_b/`). Items Q7, Q8, Q9 of
`realization/checks/o14_quoted_inputs/INVENTORY.md` (Section 2), task B1 of its Section 3.

Sources (read only): `cgpt/order14-24/bb/README.md` (sections "Moments of the scalar identity", "II-beta and the
remaining tests" through "The first-pivot test"), `bb/first-pivot-proof.md`, `round3.md` ("The component list for
ordinary II-beta / II-beta"), `round4.md` ("B-B exclusions on whole fibres", ordinary II-beta line, and "Global sizes
for the outstanding B-B systems"), `interior/README.md` (opening classification), `bb/systems.json`, and the scripts
named in Q7, Q8. A copy of `cgpt/order14-24` was made on the workstation and checked against a SHA-256 manifest of
all 391 files before any run.

Labels: [P] re-derived by hand; [X] exact computation (own code unless said "rerun"); [X rerun] ChatGPT's code run
again here; [M] modulo a prime only; [Q] quoted, not checked here (location given); [R] rerun with identical output.

**Notation.** (k, X): II-beta opening coordinates (X = c_9/c). n_1..n_6: normalized stage-nine moments of the
opening, n_0 = theta. D, T: normalized double and simple nodes; s, beta: the scalar-identity parameters; c: the
physical scale. Rows j = 2..6 and row 1: the six scalar rows of bb/README.md. E(D): the determinant of rows 3..6 in
the columns (T, s, beta, 1) (a cubic in D), made primitive; (t, s0, b0, u): the signed cofactors of rows 4, 5, 6,
made primitive, with (T, s, beta) = (t, s0, b0)/u ("first pivot" u). P(c), Q(c): the theta-reconstruction and row-1
scale polynomials (degrees 6, 7). R = Res_c(P, Q), H = Res_D(E, R) (formal degrees). delta = 6kX^2 - 15kX + 10k -
4X^3 + 9X^2 - 5X (pure direction; e = -X^2 delta/120). L_11, L_22, L_25, L_3: the forced divisors of
first-pivot-proof.md. S: the source curve over the degree-612 factor of H. q: the quartic opening vector (signed
3 x 3 minors of the first four columns of the rows F, N, NJ on V_5, content removed); q = 0 is a rank-deficient,
inadmissible opening. "Place" (p, ...): a residue point modulo the prime p used for a lifting argument.

## 1. Verdict

| Item | Verdict |
|---|---|
| **Q8** first-pivot factorization: seven forced divisors with orders (82, 82, 50, 7, 7, 19, 3), residual of degree 612, irreducible, multiplicity one | **Correct** [P, X]. Own code (Julia/Nemo, formulas re-derived from the definitions) computes H on k = 2X + 3 exactly: H restricted has degree 1641 and factors as k^82 X^82 delta^50 L_11^7 L_22^7 L_25^19 L_3^3 F_612 with F_612 irreducible of degree 612, each restricted divisor irreducible of full degree and coprime to F_612 [X]. Same structure on a second line k = 3X + 7 [X]. All polynomial facts behind the seven lower bounds recomputed [X]; the valuation arguments re-derived [P] (Section 4.1). Global degree bound 1641 recomputed from the actual degrees (13; 18, 29; 3, 6) [X, P]. Place (1009, X = 7, D = 463): X = 7 a simple root of F_612 mod 1009, gcd(E, R) mod 1009 = D - 463, unique scale c = 259, own opposite test: membership holds, trace determinant 865 != 0 [X]. |
| **Q9** cover: every physical II-beta/II-beta source point lies on S (or in an excluded finite set) | **Correct** [P, X], given the quoted inputs listed in Section 7. The argument of round4.md (dimension count on a rank-three pivot chart, late pivots, forced divisors, generic node and scale gcds of degree one) is complete once the exactness of the forced orders (Q8) and the exclusions below are in place; I re-derived it in Section 2. |
| Q7a. Cubic E nonzero at every admissible ordinary shape | **Correct** [X], own method (Groebner basis of the four coefficients, saturated by k(k-1)X delta): the only common zeros are the two shapes X = 1/2 over 18k^3-39k^2+25k-3 and X = k over 6k^2-15k+10, where q = 0 (radical-membership test, with positive controls). |
| Q7b. Rank <= 1 and rank two excluded on the ordinary chart | **Correct** [X], own method: the ideal of all sixteen 3 x 3 minors of rows 3..6, saturated by the opening guards, vanishes only at the same two shapes, where q = 0. This covers rank <= 1 as well; the hand argument for rank <= 1 was also read [P]. ChatGPT's intermediate factor degrees (1, 1, 2, 2, 3, 79, 133) are not reproduced, since the method differs; only its conclusion is checked. |
| Q7c. Zero normalized node: bases of degrees 21 (D = 0) and 52 (T = 0) | **Correct** [X, P]. Own Groebner bases give base polynomials in k with factors (3, 21, 2) and (3, 52, 2); q = 0 above the small factors; relative coordinate X linear. At ChatGPT's places (1009, 88, 234) and (1009, 645, 390): simple root of the base factor, unique X, rank-one kernel, row-1 scale polynomial of degree six with factor degrees (1, 1, 4) and nonzero constant; at all six scale roots (in GF(1009) and GF(1009^4)) the own opposite test passes membership and fails the trace [X]. Lifting argument re-derived [P]. Zero nodes on the six exceptional charts: no point at all [X]. |
| Q7d. Exceptional pencils k = 5/6 (54), k = 3/2 (126, 1, 6, 1), quadratic field ((264,1),(2,3),(6,7),(12,7),(14,19)); later pivots | **Correct** [X, P]. Own projections r(a) = Res_D(E, Res_c(P, Q)) (exact evaluation and interpolation over Q and over Q(k)): 5/6 gives one irreducible factor of degree 54; 3/2 gives 126 and the linear 1024a - 1005 as the only factors off the guard loci; the quadratic field gives exactly (264,1),(2,3),(6,7),(12,7),(14,19); later pivots give none (5/6), one linear guard base (3/2), (12,14), (12), (12) (quadratic) [X]. High orbits fail the own opposite trace at a place: 5/6 (1013, 863, 188), 3/2 (1013, 763, 90), quadratic (1013, a = 790; k = 25 empty fibre, k = 878 unique node, trace != 0) [X, P]. Small orbits excluded exactly: 3/2 a = 1005/1024 (node cubic irreducible, exact scale gcd one over its field); 3/2 pivot 1 a = 39/32 (only the node D = 0); quadratic small orbits of degrees 2, 6, 12, 14 (pivot 0) and all orbits of pivots 1-3, and all 3/2 pivot-0 orbits other than 126 (including the guard-tagged ones): no admissible node carries a nonzero common scale (unit ideals, Section 4.4.1) [X]. Rank three and nonzero cubic on all six exceptional charts [X]. |
| Q7e. Later pivots (two curves of bidegree (18,14)), node coincidences D, T in {1, k}, opening lines X = k, 1, 1/2, k = 1/2 | **Correct** [X, P]: own resultants give the same curves ((18,14) twice; (9,7), (10,6), (18,14) twice, (18,14) + (18,13)); on the first later-pivot curve all four affine pivots vanish at the common node over the function field; all places of `pivot-checks.log` reproduced with own code (full cubic, linear node gcd, unit pivot, DT != 0, scale degrees (6,7), scale gcd one). The coincidence and opening-line results are not needed by the cover argument of Q9 (Section 2). |
| (ii) Reruns | **[R]** All 21 runs (16 scripts plus quadratic.py in 5 steps) completed; every output line agrees with `checks.log`, `bb/pivot-checks.log`, `round3.log`, `round4.log`, except the four lines of `bb/round3_first_pivot.py`, which have **no archived log** (round3.log predates the script); its output agrees with the statements of first-pivot-proof.md and with my own computation. |

**Problems found** (none changes a conclusion):

1. *Stale text* (low): `bb/first-pivot-proof.md` line 3 "Exclusion of every isolated candidate is still open";
   `bb/README.md`, "The first-pivot test", "The resulting isolated candidates remain to be excluded";
   `round4.md`, "None of the seven full pairs has an emptiness certificate" and the "Finite, open" column of its last
   table. These were superseded by rounds 5-10 (FINDINGS 213, 229, 230, 232, 237, 240).
2. *Missing archived log* (low): no log of the current `bb/round3_first_pivot.py` exists in the folder (also noted by
   `o14_bb_inputs_a`). My rerun log is `logs/ws/rerun_A.log`.
3. *Text does not state which results the cover uses* (low): the node-coincidence and opening-line sections of
   bb/README.md belong to the older "both ends meet the first-pivot chart" finiteness argument; the round-4 cover
   (Q9) does not need them. Nothing is wrong, but a reader may take them for necessary inputs.
4. *Implicit step* (low): round4.md says a curve over a fixed opening is impossible "by the nonzero cubic, rank and
   nonzero scale polynomial". The nonzero scale polynomial needs D t != 0 (row 2 gives theta only then); points with
   D = 0 or T = 0 are not on a first-pivot chart at all and are handled by the separate zero-node exclusion. The text
   does not say so explicitly.

## 2. Part (i): the cover, re-derived

All statements below are [P] unless labelled; computational inputs are the [X] items of Section 1.

**Charts.** A II-beta opening is N = uA + vP with [u:v] in P^1 and ue + vp = 0 (interior/README.md, checked twice).
Where (e, p) != (0, 0) this fixes [u:v] = [p:-e] (ordinary chart, moments n_j = pA_j - eP_j, derived here from the
definitions and equal to systems.json up to a constant [X], `logs/derive.log`). Own computation of Res_X(e, p) and
the fibre gcds gives the common zeros exactly (3/2, 2), (5/6, 0), (k, 5-3k) with 9k^2-23k+15 = 0, plus k = 0, 1
(guards) [X]; there the whole pencil is allowed, covered by the chart n = aA + P and the pure direction [1:0].
The pure direction (and the ordinary chart on delta = 0, where [p:-e] = [1:0]) is excluded by the hand argument of
bb/README.md, "Moments", paragraph 3 (re-derived: the quadratic in j with leading coefficient (D-X)(T-X) cannot
vanish at j = 4, 5, 6; at X = 0 row 4 gives 12 D T n_2 = 0) [P]. The six scalar rows and the scale rows P, Q were
re-derived from the definitions (B pairing, D_z, K with kappa = 1/56, theta weights 54, ..., -3003) [X].

**Exceptional charts.** On each of the three pencils: E never vanishes identically and the 4 x 4 matrix never has rank
<= 2 [X], so every affine solution is unique and given by the first nonzero of the four pivots; zero nodes do not
occur [X]; the pivot-0 and later-pivot projections are finite and every orbit is excluded (Section 1, Q7d). Hence no
physical source point lies on an exceptional chart.

**Ordinary chart, points off the first-pivot dimension argument.** D = 0 or T = 0: excluded (Q7c). Rank <= 2 of rows
3..6: impossible at admissible points (Q7b), so the affine solution is unique and some pivot is nonzero.

**Dimension argument (round4.md).** Let x be a physical point with D T != 0 on the chart of a nonzero pivot i. There
(T, s, beta) are rational in (k, X, D), row 2 gives theta, and the remaining conditions are E = P_i = Q_i = 0 in the
four unknowns (k, X, D, c). Every irreducible component through x has dimension >= 1 (Krull), and its generic point
satisfies every open condition that holds at x (guards, D T != 0, pivot i != 0, rank three). A component cannot lie
over a single opening (finitely many D by Q7a, unique affine solution by Q7b, finitely many c since P_i is a nonzero
polynomial when D t != 0 and the n_j are not all zero). So it is a curve C dominating a plane curve Gamma.
 - If the first pivot u vanishes identically on C, Gamma is one of the two (18,14) curves of Res_D(E, U) off the
   guards [X]. On the first, the common node of E and U is rational over the function field and all four affine
   pivots vanish there [X], contradicting rank three at the generic point of C. On the second, the specialization at
   (1009, 6, 52) has a full cubic, the unique common residue node 889, unit pivot 1 and DT, scale degrees (6, 7) and
   scale gcd one [X]; since the cubic has unit leading coefficient and the node gcd is linear, every node of a
   dominating component reduces to 889 and no common scale exists there, so no component dominates it.
 - Otherwise u != 0 at the generic point of C, the first-pivot P, Q vanish there with a finite common scale, hence
   R = 0 and H = 0 on Gamma. By Q8 the irreducible factors of H are the seven forced divisors and F_612.
   k, X: opening guards. delta: pure direction. L_11 (zero node, simple), L_22 (common node with t = 0 and u != 0
   over its function field [X], so T = 0 there), L_25 (all four cofactors vanish at the common node [X], so u = 0
   there): the node of C is different from the forced node, and a common scale at it would add at least one to the
   order of H along the divisor beyond the forced lower bound, which equals the exact order [X]. L_3: a finite common
   scale at a generic node forces order >= 2 at that node (divided-column argument, re-derived), while the exact
   order 3 is already forced by the scale at infinity. So Gamma = {F_612 = 0}.
 - At the simple place (1009, X = 7) of F_612 on k = 2X + 3 the cubic has full degree and gcd(E, R) is linear, and the
   scale gcd at that node is linear with full scale degree [X]. So the generic node and scale gcds over Gamma have
   degree one: C is the unique component S over Gamma and is birational to it.

Hence every physical point of the source on a rank-three pivot chart lies on S, and every other physical candidate
(exceptional charts, pure direction, zero nodes, rank <= 2) is excluded. This is the statement used by rounds 6-10
(the pullback of an opening line has degree 612). The node-coincidence and opening-line finiteness results are not
used.

## 3. Part (ii): reruns

On a manifest-verified copy, with FLINT 3.6.0 and the python-flint 0.9 environment of an earlier check (read only),
each script single-threaded under a 16 GB cap: export, controls, iib_shape, exceptional_rank, iib_zero D and T,
exceptional_elim (6a - 5, 2a - 3; both assert their stored JSON coefficient files), ordinary_rank,
singular_ordinary, late_pivots, node_collisions, opening_lines, round3_components, round3_first_pivot, round4_line;
quadratic.py prepare, 0, 1, 2, 3 (asserts the stored exceptional-quadratic.json). All exited with status 0; the
longest step was quadratic.py prepare (2 min 7 s, 163 MB); the others took 0.4-10 s and at most 108 MB. Every printed
result line was found verbatim in the archived logs, except the four lines of round3_first_pivot.py (no archived
log). Logs: `logs/ws/rerun_A.log`, `logs/ws/rerun_B.log`.

## 4. Part (iii): own computations

Code: `code/derive.py` (sympy; definitions to formulas), `code/iib_common.jl` (rows, cofactors, N vector, P, Q,
Sylvester resultants), `code/place_tools.jl` (local solution; own implementation of the opposite-plane test from
the bb/README.md definitions). Everything else is in `code/` (one file per item); logs in `logs/ws/`. The own code
uses Nemo/FLINT through Julia and Groebner.jl, not python-flint or ChatGPT's C code; it does not call any of
ChatGPT's scripts.

### 4.1 Q8: forced divisors and the residual factor

- Construction [X]: n_j has content k(k-1) (removed); the raw determinant has content X^6 k^6 delta/6 (removed); the
  cofactor vector of the primitive moments has content X^5 k^5 (removed). Total degrees: E 13, cofactors 11, n_j 7,
  P 18, Q 29; D-degrees 3, (2, 2, 3, 2), P 3, Q 6. Hence deg R <= 7*18 + 6*29 = 300, D-degree <= 57, and
  deg H <= 3*300 + 57*13 = 1641.
- Divisors [X]: E(D = 0) has factors of degrees (1, 1, 11); Res_D(E, t) has (1, 1, 25, 22, 3); n_6 has (3, 1, 1); each
  of L_11, L_22, L_25, L_3 is the unique factor of its degree. Sum of degree x order = 1029.
- Line k = 2X + 3 [X]: H evaluated exactly at 1642 integers (R(X0, .) from 58 exact 13 x 13 Sylvester determinants,
  formal D-resultant), interpolated over Z: degree 1641. Full factorization of the restriction: (1, 82), (1, 82),
  (3, 50), (3, 3), (11, 7), (22, 7), (25, 19), (612, 1), the factors being the restrictions of k, X, delta, L_3, L_11,
  L_22, L_25 (each irreducible, squarefree, full degree) and one irreducible F_612. Run time 47 s, 1.9 GB.
- Second line k = 3X + 7 [X]: identical structure. (A first choice, k = 5X - 4, passes through (k, X) = (1, 1); there
  three restricted divisors are not squarefree and the residual is (X - 1)^100 times an irreducible of degree 512,
  consistent with S having a point of multiplicity at most 100 at the guard point (1, 1). Log kept as a record.)
- Lower bounds [P, X]: the facts used were recomputed (`logs/ws/forced_facts.log`): on k = 0 and X = 0 the orders of
  n_1..n_6 are (0, 1, 2, 2, 2, 2), E_0 vanishes, E_1 and E_3 do not, all coefficients of t and the constant terms of
  all four cofactors vanish; modulo delta, n_j = n_1 X^(j-1), cofactors = u (X, 2, 0, 1), E and all cofactors vanish to
  order two at D = X with nonzero second Taylor coefficients of E and u, and the two identities Q = 54 D X u c P
  (separate root; and D = X with t = Xu, b0 = 2u - s, s free) hold; E_3 is nonzero on all seven divisors; L_11 has a
  simple zero node; on L_22 the common node of E and t is rational over the function field with u != 0; on L_25 all
  of E, t, s0, b0, u vanish at a common rational node; P_6 and Q_7 are multiples of n_6. The valuation counts were
  re-derived: on k or X, 21 + 21 + (21 + 7 + 12) = 82 (scaling c = pi^(-1/2) z multiplies the 6 x 7 resultant by
  pi^(-21)); on delta 6 + 2 x (7m + 12m + 3) >= 50 with m >= 1 (v(D - X) >= 1/2 in both the split and the ramified
  case); 7 v0 for D t of valuation v0 (substitution c = (Dt)^(-1/6) z); 19 for a common zero of the four cofactors;
  one per node from the divided last Sylvester column for n_6. Together with the exact restricted orders these give
  m_i = e_i for all seven divisors, so the global quotient has total degree <= 612, restricts to the irreducible
  F_612 of degree 612, and is irreducible over Q with multiplicity one.
- Place [X]: X = 7 is a simple root of F_612 modulo 1009 (derivative 855); E has full degree, gcd(E, R) = D - 463,
  T = 707, scale gcd linear with P of degree 6 and P(0) != 0, c = 259; own opposite test: rank four, det H != 0,
  membership holds, trace determinant 865.

### 4.2 Q7a, Q7b: cubic and rank on the ordinary chart

Groebner bases over Q (Groebner.jl, DegRevLex, Rabinowitsch variable for k(k-1)X delta), then for each component
q_i of the opening vector the test "1 in I + (w q_i - 1)" (q_i vanishes on V(I)). Results [X]: the four
coefficients of E: remaining zero set is {k^5 - (14/3)k^4 + ... = 0, ...} = the two shapes above, q = 0 there.
The sixteen 3 x 3 minors (content X^4 k^4 removed): same two shapes (with a node condition), q = 0 there.
Positive controls: k does not vanish on the remaining points (test returns false), the product of the two shape
polynomials does (returns true).

### 4.3 Q7c: zero nodes

D = 0: the five 4 x 4 minors of rows 2..6 in (T, s, beta, 1). T = 0: the 5 x 5 determinant in (D, R, s, beta, 1)
and v_R v_1 - v_D v_s for each four-row cofactor vector. After saturation by the guards, lex bases give univariate
polynomials in k with factors (3, 21, 2) and (3, 52, 2) (multiplicities (1, 1, 1) and (2, 1, 2)) and X linear over
k; q vanishes above the factors of degrees 3 and 2 and not above 21, 52 [X]. Places: see Section 1. The lifting
argument (unit leading coefficients; squarefree residue scale polynomial; nonzero trace at every residue root) was
re-derived [P].

### 4.4 Q7d: exceptional pencils

r(a) for pivot 0 by exact evaluation at integer a (Sylvester determinants at 58 integer D per a, interpolation in
D, formal D-resultant with the cubic, interpolation in a), over Q or Q(k); the rational norm for the quadratic field
is 9 r0^2 + 23 r0 r1 + 15 r1^2 for r = r0 + k r1 [X]. I do not strip guard factors before the resultant, so guard
multiplicities differ from ChatGPT's; each factor was tagged by the guard loci over it (D = 0, T = 0, u = 0, D = T,
D = x, T = x, cofactor content).
- 5/6: r = one irreducible of degree 54, no guard tags. Later pivots: no base.
- 3/2: (126, 1) and (1024a - 1005, 3) untagged; (6, 19), (4, 7), (2, 7), (32a - 39, 46) carry guard nodes. The
  exact test of Section 4.4.1 gives no admissible solution over any of them (and over 1024a - 1005 again). Later
  pivots: pivot 1 gives a = 39/32, where the only common node is D = 0 [X]; pivots 2, 3 no base.
- Quadratic: pivot 0 (264, 1), (14, 19), (12, 7), (6, 7), (2, 3) = ChatGPT's list; pivot 1 (14, 1), (12, 1); pivots 2, 3
  (12, 1) [X].
- High orbits [X]: unique residue node and scale and nonzero own trace at (1013, 863, 188) (5/6), (1013, 763, 90)
  (3/2), and for the quadratic orbit at (1013, a = 790) with k = 25 (empty node fibre) and k = 878 (unique node,
  trace nonzero). Membership holds at each (deletion control).
- Small orbits [X]: 3/2, a = 1005/1024: gcd(E, H) is an irreducible cubic; over its field the exact scale
  polynomials have degrees 5 and 6 and gcd one. Quadratic pivots 1, 2, 3: for every orbit the ideal (relation,
  orbit, E_i, P_i, Q_i, earlier raw pivots, y c D u_i t_i (t_i - D u_i)(D - x)(t_i - x u_i) - 1) is the unit ideal.

#### 4.4.1 Exact unit-ideal tests for the small orbits

`code/quad_small_exact3.jl PIVOT quad|3/2`: for an orbit f(a) = 0, G0 = Groebner basis of (relation for k, f(a),
E_i, earlier raw pivots) (zero-dimensional); the node guard D u_i t_i (t_i - D u_i)(D - x)(t_i - x u_i) and the
c-coefficients of P_i, Q_i are reduced to normal forms modulo G0; then stage 1 adds y * guard - 1 (admissible
nodes) and stage 2 adds P_i, Q_i and w c - 1. A unit ideal means: no admissible node of the orbit carries a nonzero
common scale (degree drops included, since c is a variable and no resultant is used) [X].
- Quadratic, pivot 0: orbits of degrees 2, 6, 12, 14: unit ideal (stage 1 is not the unit ideal, so admissible nodes
  exist; stage 2 is). Pivots 1, 2, 3: unit ideal for every orbit (first, one-stage version).
- 3/2, pivot 0: orbits 1024a - 1005, 32a - 39 (no admissible node at all), degrees 2, 4, 6: unit ideal.
- Positive control (`logs/ws/small_exact_dropQ_control.log`): deleting Q, the same test reports solutions on every
  orbit that has admissible nodes (3/2: 1005/1024, degrees 2, 4, 6; quadratic: degrees 2, 6), and still none on
  32a - 39, which has no admissible node. The direct control on the high orbits (degrees 126 and 264, which do carry
  common scales) did not finish in 23 minutes and was stopped; those orbits are excluded by the trace at a place.
(A first one-stage version without normal forms reached 17 GB in two minutes on the quadratic pivot-0 orbits and was
stopped.)

### 4.5 Q7e: later pivots, coincidences, opening lines

See Section 1 and `logs/ws/ordinary_special.log`.

## 5. Positive controls

- Q8: the computation recovers the forced orders, which are independent lower bounds; a second line gives the same
  structure; the deliberately bad line through (1, 1) shows that the restriction test detects non-generic lines.
- Opposite test: at every place where the trace fails, membership holds (deletion of the trace leaves a local
  solution); the own trace values agree with ChatGPT's verdicts at all nine places tested.
- Groebner radical-membership test: known non-vanishing (k) and known vanishing (shape product) polynomials
  give false and true.
- Unit-ideal orbit test: with the scale row Q deleted it reports solutions on every orbit with admissible nodes.
- Zero-node bases: the same test reports q != 0 above the degree-21 and degree-52 factors (so it can return false).
- Exceptional projections: for 5/6 the interpolated r has degree 54 against an a-priori bound of 267, so the
  interpolation is consistent.

## 6. What is quoted

- [Q] interior/README.md opening classification and the stage identities behind the rows F, N, NJ (inventory
  Section 1: checked twice); README Section 9 (rank four, invertible H, spectral disjointness: the opposite test is a
  necessary condition) and Section 3 (checked twice).
- [Q] that a II-beta end has D != T, D, T != X and the guard list of systems.json (read, consistent with the README).
- Not checked: rounds 6-10 themselves (the zero count on S); items Q10-Q12.
