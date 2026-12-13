# Notes: task B1 (inventory items Q7-Q9), check B of two

Checker B (independent), 2026-12-13. Verdicts: `CHECK.md`. This file: notation, method, results with labels,
reproduction, what is open. I did not look at `realization/checks/o14_qi_B1_a/`. No code of ChatGPT (`cgpt/`) was run
or imported; its text was read, and three of its witness points were used only as comparison values (stated where
used). Team code reused: `realization/checks/cgpt_o14_round8_b/code/core.jl` (copied to the workstation as
`work/team_core.jl`), only as a control for my own reflected-plane code.

Labels: [P] argument re-derived here, [X] exact computation (over Q, a number field, or an exact argument at a place
with the lifting conditions checked), [M] modulo a prime only, [Q] quoted (location given), [R] rerun of someone
else's code (none here).

## Notation

- B(f, g) = int_0^1 f(t) g(1-t) dt, so B(t^i, t^j) = i! j!/(i+j+1)!; J = integration from 0;
  K = t - 27t^2 + 225t^3 - 825t^4 + 1485t^5 - 1287t^6 + 429t^7; kappa = B(K, 1) = 1/56;
  D_z v = (t - z) v' + z v'(0) K' (README Sec. 9).
- One B end (the "source"): f in V_6 = tP_5 with B(Jf, t^j) = c^j n_j (j = 1..6), where c != 0 is the physical
  opening scale and n_1..n_6 the normalized stage-nine moments of the opposite opening; y, z the double and simple
  block nodes, D = (1-y)/c, T = (1-z)/c their normalized values; s, beta the scalars of the local identity
  (D_y + 1)(D_z f + s f) = beta f; theta = n_0 = B(Jf, 1).
- II-beta opening (interior/README.md, "The opening equations"): k = c_6'/c_4', X = c_9'/c_4' (normalized node),
  F_j = k^j - k^3(6k^2 - 15k + 10), A_1 = 1, P_1 = 0, A_{j+1} = X A_j, P_{j+1} = X P_j + F_j,
  q = t(t-1)(t-1/2)(t-k), e = A(J^2 q), p = P(J^2 q); N = uA + vP with ue + vp = 0. Ordinary chart:
  n = pA - eP divided by its content k(k-1) (the "primitive moments"). Exceptional shapes: e = p = 0 (pencils,
  n = aA + P with the pencil coordinate a). Pure direction: v = 0, i.e. n proportional to A; e = -X^2 delta/120 with
  delta = 6kX^2 - 15kX + 10k - 4X^3 + 9X^2 - 5X.
- Rows of the local identity (bb/README.md): row_j, j = 1..6 (formulas in `code/setup.jl`). M = the 4 x 4 matrix of
  rows 3..6 in the columns (T, s, beta, 1). Pivots: the 3 x 3 coefficient minors of rows (4,5,6), (3,5,6),
  (3,4,6), (3,4,5) (pivot 0 = rows 4,5,6 = "first pivot"). (t, s0, b0, u): primitive signed cofactor vector of rows
  4,5,6, so T = t/u, s = s0/u, beta = b0/u on the first-pivot chart. E: u row_3 divided by its D-content; V = 2Dt,
  N_0 = 2[3(Du + t) - D s0] n_1 + [b0 - 3(4u - s0)] n_2, N_j = V n_j; P(c) = sum_j w0_j c^j N_j - N_0 (row 2,
  degree 6 in c), Q(c) = row 1 times u with theta -> N_0, n -> N (degree 7 in c); w0 = (54, -675, 3300, -7425,
  7722, -3003) (the coefficients of theta in the six moments). R(D) = Res^c_{6,7}(P, Q), H(k, X) = Res^D_{3,57}(E, R)
  (fixed-degree Sylvester determinants; superscripts give the eliminated variable, subscripts the formal degrees).
- Reflected-plane test (bb/README.md, last paragraph of "Moments of the scalar identity"): W' = Ann_{V_6}(f, u, Jf,
  Ju) with u = D_z f + s f; H(g, a) = B(g', a) - kappa g'(0) a'(0), T0(g, a) = B(t g', a), L = T0 H^{-1};
  S g = t g' - (Lg)' + (Lg)'(0) K', membership S W' in W', S' = S + I, tau = det(tr(L S') I - tr(S') L). A source
  point is excluded if the four rows have rank < 4, det H = 0, membership fails, or tau != 0.
- Guards on the ordinary chart: k(k-1) != 0, e != 0 (X delta != 0), opening rank three (the ideal Jrc of the 3 x 3
  minors of the first four columns of [F; N; NJ], (NJ)_j = n_{j+1}/(j+1), does not vanish), n != 0; DT != 0 on the
  charts (zero nodes treated separately); D != T, D != X, T != X; c != 0.
- L11, L22, L25, L3: the forced divisors of bb/first-pivot-proof.md (factor of E(D=0) of total degree 11; factors of
  Res_D(E, t) of total degrees 22 and 25; the cubic factor of n_6). G_612: the residual factor of H.
- "Place": a prime p and a simple root of the relevant irreducible base polynomial modulo p (a degree-one prime of
  its number field). Lifting conditions checked at a place: the node polynomial keeps its degree (so every
  characteristic-zero node is integral and reduces to a root of the residue gcd), pivots and guards are units, the
  scale polynomial keeps its degree, the four-row rank is 4 and det H is a unit; then a nonzero residue tau (or a
  failed residue membership) proves the same failure at every characteristic-zero point over that place, hence over
  the whole Galois orbit.

## 1. The source equations [X]

`code/derive.py` (SymPy, log `logs/derive.log`): K'(0) = K(1) = 1, B(K, t^j) = 0 (j = 1..6), kappa = 1/56; the
six-moment matrix i!j!/(i+j+2)! is nonsingular; theta, Jf(1), f_1 in terms of m_1..m_6 (theta coefficients
54, -675, 3300, -7425, 7722, -3003, as in bb/README.md). For symbolic f, y, z, s, beta the polynomial
Eid = (D_y + 1)(D_z f + s f) - beta f lies in tP_5 and m_j(Eid) = c^j row_j exactly for j = 1..6, with y = 1 - cD,
z = 1 - cT, n_j = m_j(f)/c^j. Hence rows 1..6 are equivalent to the local identity (c != 0). The II-beta opening
moments n = pA - eP satisfy n_{i+1} - X n_i = -e F_i (i = 1..5) and N(J^2 q) = 0 identically; content k(k-1);
e = -X^2 delta/120; Res_X(e/X^2, p) = const k^10 (k-1)^3 (2k-3)(9k^2-23k+15), and e = p = 0 at (3/2, 2),
(5/6, 0) and (k, 5-3k) with 9k^2-23k+15 = 0. This reproduces the exceptional list of interior/README.md
(the factor k = 5/6 appears through X = 0, where e vanishes to order two).

`code/setup.jl` (Nemo) builds n, (t, s0, b0, u), E, P, Q over Q[k, X, D, c]; `logs/inspect_source.log`:
- contents: raw cofactors of rows 4,5,6 (computed from the primitive moments) k^5 X^5, D-content of u row_3
  k X delta/6; det M = E k^6 X^6 delta/6 (so E is, up to these guard factors, the 4 x 4 determinant).
- total (k, X) degrees: n_j 7; t, s0, b0, u 11; E 13 (D-degree 3), P 18 (D 3, c 6), Q 29 (D 6, c 7). These are
  the bounds of round3.md's table (13, 18, 29; D-degrees 3, 3, 6; c-degrees 6, 7). Hence deg_D R <= 57,
  totdeg R <= 7*18 + 6*29 = 300 and totdeg H <= 57*13 + 3*300 = 1641, from the Sylvester structure.
- n_6 = k^2 X^2 L3 / 24 with L3 = 3k^2X - 10k^2 - 3kX^2 - 5kX + 20k + 8X^2 - 10X; E(0) = const k X L11.

Positive controls: at every place on G_612 tested (Section 3) the recovered point (k, X, D, T, s, beta, c) satisfies
the polynomial local identity Eid = 0 exactly (residue field), i.e. E, P, Q encode the local identity correctly.
My reflected-plane code `code/opp.jl` agrees with the team's earlier `core.jl` (tau equal) at all 6 source points
where membership holds (`logs/place612_l1.log`); at random non-source points both codes report failed membership
(`logs/test_opp.log`; tau is not comparable there, since the projection onto W' is then basis dependent).

## 2. The first-pivot factorization (Q8)

### 2.1 Exact factorization on two lines [X]

`code/hline.jl` computes H(mX0 + b, X0) exactly over Q at integer nodes X0 = -860..860, X0 != 0 (fixed-degree
Sylvester determinants, so restriction commutes with the resultants); `code/hline_combine.jl` divides by
prod L_i^{e_i} with (e_i) = (82, 82, 50, 7, 7, 19, 3) for (k, X, delta, L11, L22, L25, L3), interpolates the quotient
G from 613 nodes and checks it at the other 1,107 nodes. Since both sides have degree <= 1641 and agree at 1,720
points, H|line = prod L_i|line^{e_i} G exactly. Then gcd(G, L_i|line) = 1 for all i, G is squarefree, and G is
irreducible over Q by degree patterns modulo primes (factor degrees of G mod p have no common subset sum other than
0 and 612).

| Line | deg G | gcd with forced factors | irreducibility certificate | log |
|---|---|---|---|---|
| k = 2X + 3 (ChatGPT's line) | 612 | all 1 | 5 primes | `logs/hl1_combine.log` |
| k = -3X + 5 (own) | 612 | all 1 | 8 primes | `logs/hl2_combine.log` |

On both lines each forced divisor keeps its full degree and stays irreducible, and they are pairwise coprime. So on
each line the orders of H along the restricted forced divisors are exactly (82, 82, 50, 7, 7, 19, 3), the residual
has degree exactly 612 and multiplicity one, and deg H|line = 1641.

### 2.2 Lower bounds for the forced orders [P] + [X]

I re-derived each hand argument of bb/first-pivot-proof.md ("Seven forced factors") and checked every polynomial
fact it uses exactly (`code/forced_facts.jl`, `logs/forced_facts.log`):
- lc_D(E) is divisible by none of the seven divisors, so the product formula H = +-lc(E)^57 prod_i R(D_i) holds at
  the generic point of each, with integral nodes D_i.
- k and X: v(n_j) >= (0,1,2,2,2,2), n_1 not divisible; all coefficients of t divisible; the D-constant terms of
  t, s0, b0, u divisible; E_0 divisible, E_1 and E_3 not (one simple zero node, two nonzero nodes). From these:
  v(N_j) >= (0,1,2,3,3,3,3) at a nonzero node and (1,2,3,4,4,4,4) at the small node; v(P_j), v(Q_j) >= j/2
  (nonzero node), >= 1 + j/2 and >= 2 + j/2 (small node), which I checked term by term from the coefficient
  structure of P and Q. Rescaling c = pi^{-1/2} z multiplies Res_{6,7} by pi^{-21}; the contents give 7 + 12 more
  at the small node: 21 + 21 + 40 = 82. [P]
- delta: n_j = n_1 X^{j-1}, (t, s0, b0, u) = u (X, 2, 0, 1), all divisible by (D - X)^2, E = (D - X)^2 (linear)
  with the third root != X, Q = 54 D X u c P, all modulo delta; the normalized identity Q = 54 D X u c P at D = X with
  geometric moments, t = Xu, b0 = 2u - s; rows j = 3..6 at D = X equal X^{j-3} [2jX(Xu - t) + (2u - s - b0)X^2].
  The count 6 + 2(7 + 12 + 3) = 50 follows as in the source. [P, X]
- L11 divides E(0), E_1 not divisible (simple zero node); L22 divides Res_D(E, t); on L25 the node from the linear
  pseudoremainder of E by u kills t, s0, b0, u and E (exact substitution); L3 divides n_6, hence P_6 and Q_7. The
  rescaling c = (Dt)^{-1/6} z gives order >= 7 v(Dt) (L11, L22); all cofactors of order >= 1 give 7 + 12 = 19 (L25);
  the divided last Sylvester column gives one per node, 3 (L3). [P, X]
- 82 + 82 + 3*50 + 11*7 + 22*7 + 25*19 + 3*3 = 1029 = 1641 - 612.

Conclusion [P, X]: H = k^82 X^82 delta^50 L11^7 L22^7 L25^19 L3^3 G_612 with G_612 irreducible over Q of total degree
612 (the global quotient has degree <= 612 and restricts to an irreducible polynomial of degree 612 on k = 2X + 3, so
it is irreducible; the orders cannot exceed those on the line). This is exactly the table of first-pivot-proof.md.

### 2.3 The degree-612 component: trace witness and generic gcds [X]

`code/place612.jl` (`logs/place612_l1.log`), on k = 2X + 3 at every simple root of G mod 1009, 1013, 10007: E keeps
degree 3, gcd_D(E, R) is linear, P and Q keep degrees 6 and 7 at the node and their gcd is linear, the guards are
nonzero (one point at 1013 has c = 0 mod p and is skipped), Eid = 0, rank 4, det H != 0, membership holds and
tau != 0. ChatGPT's witness (p, X, D, c) = (1009, 7, 463, 259) is reproduced exactly (node 463, scale 259, tau a
unit). Consequences [P]: (i) the first subresultant of (E, R) and of (P, Q) at the node are nonzero at a point of
G_612, so over the function field of G_612 the node gcd and the scale gcd have degree <= 1 (and = 1 since the curve
lies in H = 0 with lc(E) a unit): the source curve over G_612 on the first-pivot chart is unique and birational to
G_612; (ii) tau is not identically zero on it.

## 3. The cover (Q9) [P]

Let p be an admissible physical II-beta source point (guards above). Cases:
1. Exceptional shape (e = p = 0): one of the six pencil charts; Section 4.6, all excluded.
2. Pure direction (e = 0, p != 0, n proportional to A): impossible. If X != 0, rows 4..6 divided by n_2 X^{j-4}
   give a quadratic in j with leading coefficient (D - X)(T - X) != 0 vanishing at 4, 5, 6 (DT != 0); with D = 0
   rows 2..6 give a quadratic in j with leading coefficient X - T, with T = 0 one with X - D; if X = 0 then
   n = (1, 0, ..., 0), so NJ = 0 and the opening rank is < 3. [P] (bb/README.md states the DT != 0 case; the
   zero-node and X = 0 cases are my additions.)
3. DT = 0: zero node, Section 4.4, all excluded.
4. DT != 0 and rank M <= 2: Section 4.3, excluded.
5. DT != 0, rank 3: some pivot j is nonzero. On that chart (T, s, beta) are rational, theta = (row 2)/(2DT), and the
   source is locally {E = 0, P_j = 0, Q_j = 0} in (k, X, D, c): three equations in four unknowns, so every
   irreducible component C through p has dimension >= 1 (Krull). Admissibility is open, so the generic point of C
   is admissible and of rank 3 on chart j.
   - C over one shape: impossible (E is a nonzero cubic at every admissible shape, Section 4.1; the theta equation
     is a nonzero polynomial in c since n != 0).
   - C meets u != 0: then its projection lies in H = 0, so it is one of the eight curves of Section 2. k, X, delta are
     guards. Over L11, L22, L25, L3 the forced order is carried by forbidden nodes (zero node, T = 0, all cofactors
     zero) or by the scale at infinity; an admissible solution over the generic point would add at least one to
     the exact order, a contradiction (first-pivot-proof.md, "No valid curve ..."; re-derived). So the projection
     is G_612 and C is the unique curve S of Section 2.3.
   - C inside u = 0: the projection lies in Res_D(E, u) = 0, whose non-guard factors are two curves of bidegree
     (18, 14) (total degrees 26 and 25; the second is L25), each with a unique generic common node. On the first,
     all four pivots vanish at that node identically (exact substitution), contradicting rank 3 on chart j; on the
     second, places (1009, k, X) = (6, 52) and (10, 990) give node 889 resp. 1000, a nonzero later pivot, DT a unit,
     full scale degrees 6 and 7 and scale gcd 1, so the generic point carries no scale. Section 4.5.
   Hence every admissible rank-three point lies on S.

So every admissible II-beta/II-beta source point lies on the degree-612 moving curve S; all other loci are empty of
admissible points. Reflection applies the same at either end. The coincidence loci D, T in {1, k} and the opening
lines X = k, 1, 1/2, k = 1/2 are not needed in this argument: a component inside them would project into a
component of H = 0, and S is not contained in any of them (at the witness (1009; k, X, D, T) = (17, 7, 463, 707),
D, T are not in {1, k}, and G_612 is not a line). They contain at most finitely many points of S, which the round
6-10 count on S treats with everything else.

## 4. The finite exceptional sets (Q7)

All Singular runs: Singular 4.4.1 over Q (exact), `minAssGTZ` for minimal associated primes, saturation `sat`.
Scripts generated by `code/gen_sing.py` (ordinary chart) and `code/gen_pencil_sing.py` (pencils).

4.1 Cubic E nonzero at admissible shapes [X] (`logs/sing_Ecoef.log`): the common zeros of E_0..E_3 off
k(k-1)X delta are two shapes, X = k over 6k^2 - 15k + 10 = 0 and X = 1/2 over 18k^3 - 39k^2 + 25k - 3 = 0; Jrc
vanishes on both (opening rank < 3). So E is a nonzero cubic at every admissible ordinary shape.

4.2 Rank <= 1 [P, X]: the hand argument of bb/README.md re-derived (all steps hold; at rank one the beta column forces
M_j = mu n_j, the constant column gives mu = 1, the recurrence jDn_{j-1} = (j+2)n_j, then D = 2n_2/n_1). The four
resulting equations 2j n_2 n_{j-1} = (j+2) n_j n_1 (j = 3..6) have no common zero off the guards and n_1...n_6 = 0
(`logs/sing_rank1.log`: ideal = 1).

4.3 Rank <= 2 on the ordinary chart [X] (`logs/sing_rank2.log`): the 3 x 3 minors of M, saturated by
k(k-1)X delta D: a zero-dimensional set (length 14) whose minimal primes are exactly the two shapes of 4.1 with
their nodes; Jrc vanishes on both. Same two shapes as bb/README.md ("X = 1/2 above 18k^3-39k^2+25k-3, or X = k
above 6k^2-15k+10 ... the entire required quartic opening row vanishes"). Excluded.

4.4 Zero nodes on the ordinary chart:
- D = 0 [X] (`logs/sing_zeroD.log`, `logs/zero_place_D.log`): the 4 x 4 minors of rows 2..6 in (T, s, beta, 1)
  vanish on three primes: the two shapes of 4.1 (Jrc vanishes) and one admissible prime of degree 21 with lex basis
  {g_21(k), X - r(k)} (`data/zeroD_prime1_lex.txt`). At five places (p = 1009 twice, 1019, 1021, 1031) the rows have
  rank 3 with a unit homogenizing coordinate, T is a unit, the theta equation has degree 6 with nonzero constant, and
  at every one of its roots over F_p-bar: rank 4, det H a unit, membership holds, tau != 0. Excluded. ChatGPT's
  place (1009, 88, 234) lies on this prime (checked).
- T = 0 [X] (`logs/sing_zeroT2.log`, `logs/zero_place_T.log`): the 3 x 3 minors of rows 2..6 in (s, beta, 1),
  saturated by k(k-1) X delta D, form a zero-dimensional ideal of length 66 = 8 + 6 + 52, split by the irreducible
  factors of its k-eliminant: the two shapes of 4.1 (Jrc vanishes) and one admissible part of degree 52 in shape
  position, lex basis {g_52(k), X - r1(k), D - r2(k)} (`data/zeroT2_k4_lex.txt`). At 11 places the rows have rank 2
  with a unit homogenizing coordinate, D is a unit, the row-1 scale polynomial
  D(s-2) theta(c) + D kappa f_1(c) - (2(s-3) + beta) n_1 has degree 6 with nonzero constant, and every root over
  F_p-bar has rank 4, det H a unit, membership and tau != 0. Excluded. The first place found is ChatGPT's
  (1009, 645, 390), with residual scale factors of degrees 1, 1, 4 as in bb/README.md. (A first run decomposing
  with `minAssGTZ`, `logs/sing_zeroT.log`, was stopped after 1 h 45 min in the decomposition; the second run
  splits by the factors of the k-eliminant instead.)

4.5 Later pivots [X] (`logs/late_pivot.log`): Res_D(E, u) = (guards k, X, delta^2) x two irreducible factors of
bidegree (18, 14) (total degrees 26, 25). Total-26 curve: the common node (linear pseudoremainder) kills all four
pivots identically, while M keeps rank 3 (so no affine solution). Total-25 curve (= L25): only the first pivot
vanishes; at (1009, 6, 52) the node is 889 (ChatGPT's value), pivot 2 is a unit, the unused row is satisfied, DT is a
unit, the unnormalized scale polynomials have degrees 6, 7 and gcd 1; same at (1009, 10, 990). Finite, as claimed.

4.6 Pencils (all six charts; the chart [1:b] with b = 0 is the pure direction, so n = aA + P covers the rest):
- k = 5/6, X = 0 [X]: first pivot: Lambda(a) = Res^D(E, R) has degree 54 and is irreducible (`logs/pencil_5_6.log`;
  bound 96, 105 nodes, 8 checks). At 3 places (1013, 1019 twice) one residue node, one residue scale, all guards
  units, tau != 0 (`logs/pplace_5_6.log`). Pivots 1, 2, 3 with the scale equations, rank <= 2, zero nodes,
  E vanishing: all empty (ideal = 1) after the guard saturations (`logs/pen_5_6_*.log`).
- k = 3/2, X = 2 [X]: Lambda has degree 331 = 126 + 3*1 + 46*1 + 7*2 + 7*4 + 19*6 (`logs/pencil_3_2.log`). The
  degree-126 orbit: tau != 0 at the residue candidate at 8 places (`logs/pplace_3_2.log`). The five small factors:
  the first-pivot system restricted to each, with guards saturated, is empty (`logs/pen_3_2_piv0g*.log`). Pivots
  1-3, rank <= 2, zero nodes, E vanishing: empty.
- 9k^2 - 23k + 15 = 0, X = 5 - 3k [X]: Lambda = r0 + r1 k computed in Q(k) (two rational components of degree 331
  interpolated and checked); its rational norm has factor degrees and multiplicities (264, 1), (2, 3), (6, 7),
  (12, 7), (14, 19), exactly ChatGPT's list (`logs/pencil_quad.log`). The degree-264 orbit: at 12 places (p, k_i)
  with p split, only the embedding k_i with r0 + r1 k_i = 0 occurs, one residue node and scale, tau != 0
  (`logs/pplace_quad.log`). Small orbits: the first-pivot system with g(a) = 0 and r1(a) k + r0(a) = 0 (which every
  first-pivot point satisfies; gcd(g, r1) = 1 checked) and guards saturated: degrees 2 and 6 empty
  (`logs/pen_quad_piv0h0.log`, `piv0h1.log`). Degrees 6, 12, 14 also by a second exact method (`code/quad_small.jl`,
  `logs/quad_small_{1,2,3}.log`): over L = Q(alpha) with k = -r0/r1 (the quadratic relation checked in L), remove
  from E(alpha, D) every root at which a first-pivot guard vanishes (repeated gcds; one root removed in each case),
  then gcd(E_red, Res_c^{6,7}(P, Q)) = 1: no first-pivot candidate. (For degree 6 both methods agree. The Singular
  runs for degrees 12 and 14 were stopped unfinished after this.) The residue tests at places on these orbits are
  inconclusive by design (the forced node lies on a guard), which is why the exact method was used. Pivots 1-3, rank <= 2, zero nodes,
  E vanishing: all empty (`logs/pen_quad_*.log`).
- Positive controls: for k = 5/6 the same Singular code with the degree-54 factor in place of a small factor gives
  a nonempty zero-dimensional ideal of length 54 (`logs/pen_5_6_control.log`; its prime decomposition was stopped
  after this line); without the scale equations (an earlier run with a variable-redefinition bug that zeroed P and
  Q) the k = 3/2 small factors and pivot-1 chart did carry (a, D) points, so the emptiness comes from the scale
  equations and guards; N(J^2 q) = 0 holds identically for the pencil moments of all three shapes
  (`logs/pen_3_2_control.log`, `logs/pen_quad_control.log`; for k = 5/6 by `pencil.jl`'s e = p = 0 check).

## 5. Comparison with ChatGPT's text

- Confirmed numbers: forced divisors and orders, the degree-612 residual (irreducible, multiplicity one), the trace
  witness (1009, 7, 463, 259), the late-pivot curves and witness (1009, 6, 52; node 889), the two rank-two shapes,
  the zero-node base of degree 21 (and ChatGPT's place on it), the degree-54 (k = 5/6) and degree-126 (k = 3/2)
  orbits, the exceptional list.
- Different but compatible: for k = 3/2 ChatGPT lists first-pivot projection degrees 126, 1, 6, 1 with
  multiplicities 1, 3, 12, 18; my unreduced Lambda has 126 (1), 1 (3), 1 (46), 2 (7), 4 (7), 6 (19). Its
  normalization of the scale rows and the removed contents differ, so the extraneous factors and multiplicities
  differ; every small factor is empty of admissible first-pivot points by the saturated Singular computation, so the
  conclusion is the same. ChatGPT's "second pivot gives one possible linear base" depends on its order of the four
  pivots; with my order the later-pivot systems are empty after the scale equations.
- round3.md says the common content of the cofactors is k^8 (k-1)^3 X^5: true for cofactors built from the raw
  moments (content (k(k-1))^3 times k^5 X^5); with primitive moments it is k^5 X^5. Harmless (the primitive
  cofactors are the same).
- Stale text: bb/first-pivot-proof.md line 3 ("Exclusion of every isolated candidate is still open"), round3.md
  line 3 ("Exclusion of the isolated B-B candidates remains open"), bb/README.md "The first-pivot test" ("The
  resulting isolated candidates remain to be excluded"), round4.md "Global sizes" ("None of the seven full pairs
  has an emptiness certificate") and its table ("Finite, open"): all superseded by rounds 5-10 (already listed in
  the inventory, Section 4 item 6, except the bb/README.md sentence).

## 6. Reproduction

Workstation folder `~/rk_o14_qi_B1_b` (Julia 1.10, Nemo 0.57.2 environment copied from `o14_bb_inputs_b`;
Singular 4.4.1). Laptop: `python3 code/derive.py` (SymPy). Workstation, in order:
`code/launch.sh CPU MEM LOG script args` for `inspect_source.jl`, `forced.jl` (writes `work/forced.txt`),
`forced_facts.jl`, `hline.jl exact m b first last out` (four ranges per line) then `hline_combine.jl m b files`,
`place612.jl 2 3 1009 1013 10007`, `test_opp.jl`, `late_pivot.jl`, `export_sing.jl` (writes `work/defs.sing`),
`code/launch_sing.sh` with `code/sing_*.sing`, `zero_place.jl zeroD work/zeroD_prime1_lex.txt primes`,
`pencil.jl 5/6|3/2|quad`, `python3 code/gen_pencil_sing.py`, `python3 code/make_controls.py`, `python3 code/gen_quad_small.py`, `quad_small.jl 1|2|3`, `sing_zeroT2.sing` then `zero_place.jl zeroT work/zeroT2_k4_lex.txt primes`,
`code/run_sing_batch.sh CPU MEM pen_*.sing`, `pencil_place.jl case index primes`. Run times: every job took
seconds to a few minutes except those noted in the logs; peak memory below 1 GB except where the log says otherwise.
Large intermediate files (exact values of H on the lines, about 25 MB) stay in `~/rk_o14_qi_B1_b/work/`.

## 7. Not checked / open

- The quoted inputs of the source equations: README Secs. 3, 9 and the opening classification (rank-three opening,
  stage identities) [Q]; they are listed as checked twice in the inventory.
- Inventory item Q9's "round-4 coverage" as stated by ChatGPT uses a slightly different route (generic line over
  Q(m, b)); I replaced it by the cover of Section 3 and did not check the generic-line wording separately.
- Runs stopped by me after they had become unnecessary (logs kept): `sing_zeroT` (prime decomposition),
  `sing_zeroTb` (a modStd variant, not exact for inhomogeneous input in any case), `pen_5_6_control` after its
  NONEMPTY line, `pen_quad_piv0g*` and `pen_quad_piv0h2/h3` (superseded by `quad_small.jl`).

Note on the scripts: `code/sing_zeroD.sing` and `code/sing_zeroT.sing` were generated by `gen_sing.py` and then
extended by hand with the lex-basis export (the versions in `code/` are the ones run); `sing_zeroT2.sing` is
`sing_zeroT.sing` with the decomposition replaced by a split along the factors of the k-eliminant.
