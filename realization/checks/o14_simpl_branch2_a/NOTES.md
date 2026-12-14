# Check A of the shortened branch-2 argument (order 14, 24 stages): notes

Date: 2026-12-14. One checker (AI agent). Not peer reviewed. Verdicts: `CHECK.md`.

Source checked: `cgpt/order14-24/simplifications/README.md`, section "A1 with neither endpoint (branch 2)"
(ChatGPT, read only). Background read: `interior/README.md` (Branch 2, opening equations), `interior/last_pair/README.md`
(A1 sections), `interior/end_checks/README.md` ("One univariate opposite-prefix test"), FINDINGS 231, 234, 244,
248, 251, 252, the notes of `o14_branch2_b` and `o14_qi_Q19_b`, `o14_quoted_inputs/INVENTORY.md`.
Independence: no code from `cgpt/` was run or imported (including `simplifications/check.py`). Data read:
`interior/end_checks/remaining.json` (regular chart: curve, shape, guards) and the per-base logs
`realization/checks/o14_qi_Q19_b/logs/bases/*.log` (recorded jets). The folder of check B was not read.

Labels: [P] proved here by hand; [X] exact computation (over Q, or in a finite field when the statement is about
that field); [M] modulo a prime; [Q] quoted (location given); [R] read and re-derived from records.

## Notation

- C(k, x) = 0: the regular II-beta F2 curve, bidegree (48, 29); v = (v_1, ..., v_5): the shape (normalized quintic
  sum v_i t^i), bidegree (14, 8). Q_2(v) = [v, tv, t^2 v, Jv, tJv, J^2 v] (7 x 6, coefficient rows t^1..t^7).
  m_i = (-1)^i det(Q_2 without row i+1), i = 0..6 (raw signed cofactors). K = (1, -27, 225, -825, 1485, -1287, 429).
  Phi(c) = sum_i K_{i+1} m_i c^i. D = binary discriminant of Phi (degree 10 in the m_i, 60 in v);
  D_* = D / (v_1^10 v_5^5) (degree 45). nu = valuation at a place of the normalized curve, normalized by a
  uniformizer.
- h_0..h_6: heights of the lower convex hull of the points (j, nu(m_j)); r_1 <= ... <= r_6 the root valuations.
- Dbin = Res_{5,5}(dF/dc, dF/dd) for F(c, d) = sum a_i c^i d^(6-i): equals +-6^4 times the binary discriminant
  (checked, `logs/controls1.log`); used in all computations.
- H(k) = Res_x(C, Dbin(K_1 m_0(v), ..., K_7 m_6(v))) at fixed x-degrees 29 and 480 (raw cofactors), degree <= 47,400.
- Groups of places (ChatGPT's table): 1 outer coordinate of the primitive shape vanishes; 2 all cofactors vanish,
  outer coordinates units; 3 remaining positive orders at k = 1; 4 the degree-48 rank-loss orbit; 5 the simple layer.

## Claim 1: the local bound [P]

Statement. At a place P, with v a primitive local representative and a_i = K_{i+1} m_i,
nu(disc Phi) >= 10 h_6 + 2 sum_{j=1}^5 (6-j) r_j = 2 sum_{i=1}^5 h_i, where r_j = h_{6-j} - h_{7-j}.

Proof (complete version).
1. The K_{i+1} are nonzero rationals, so nu(a_i) = nu(m_i) (the valuation is trivial on constants: the places
   are those of a curve over a field of characteristic 0).
2. Case a_6 != 0 in the function field (true at every place used: all recorded cofactor orders are finite, and m_6
   is a unit at the 48 + 1,728 points). Work in an algebraic closure of the completion at P (Puiseux series over
   Q-bar); the valuation extends uniquely, with values in Q. Disc Phi = a_6^10 prod_{i<j} (alpha_i - alpha_j)^2.
   By the Newton polygon theorem the multiset of root valuations is {r_j}, with r_j = -(slope of the hull on
   [6-j, 7-j]); slopes increase from left to right, so r_1 <= ... <= r_6 (the formula in the source is right).
   The ultrametric inequality nu(alpha_i - alpha_j) >= min(r_i, r_j) holds for the extended valuation, so ramified
   roots cause no problem. Then sum_{i<j} min(r_i, r_j) = sum_j (6-j) r_j and nu(a_6) = h_6 (an end point of the
   support is a hull vertex). Summation by parts gives 10 h_6 + 2 sum_{j=1}^5 (6-j) r_j = 2 sum_{i=1}^5 h_i.
3. Zero cofactors. If a_0 = 0 (root c = 0, valuation +oo), put h_i = +oo below the first nonzero index. If only
   a_0 = 0, r_6 = +oo has coefficient 6 - 6 = 0 and the bound is finite and valid. If a_0 = a_1 = 0, c = 0 is a
   double root, Disc = 0, and h_1 = +oo: both sides are +oo. The source does not state this convention.
4. Leading coefficient zero (a root at infinity, "valuation -oo"): not needed here (point 2), but the bound still
   holds. The binary discriminant is invariant under c <-> d (a_i <-> a_{6-i}; the swap has determinant -1 and
   enters to the power n(n-1) = 30), and so is 2 sum_{i=1}^5 h_i; so a_6 = 0, a_0 != 0 reduces to point 3. If
   a_0 = a_6 = 0, Disc F = +-a_1^2 a_5^2 Disc_4(G) with F = c d G, and nu(a_1) = h_1, nu(a_5) = h_5, while the
   degree-4 case of point 2 gives nu(Disc_4 G) >= 2(h_2 + h_3 + h_4).
5. With v primitive, nu(D_*) = nu(D) - 10 nu(v_1) - 5 nu(v_5); so nu(D_*) >= 2 sum h_i - 10 nu(v_1) - 5 nu(v_5).
   The bound only needs lower bounds for the nu(m_j) (the hull is monotone in the data) and exact nu(v_1), nu(v_5).

Controls (`code/control_hull.py`, `logs/control_hull.log`) [X]: the hull routine against hand values; sextics with
known root valuations (p = 7: equality 40, 16, 60, 22); a planted strict case; 720 random sextics over Q with
p-adic valuations (p = 2, 3, 7), including a_0 = 0, a_0 = a_1 = 0, a_6 = 0 and a_0 = a_6 = 0: the bound holds in
every case (equality in 68, 125, 194 of the finite cases; strict cases come from repeated residue roots).

The form D_*. [X] here (`logs/controls1.log`): the seven symbolic cofactors have v_1-orders >= 0,1,2,2,2,2,2 and
v_5-orders >= 1 for m_0..m_5; Dbin is isobaric (every monomial has sum e_i = 10, sum i e_i = 30). With the weight
argument of `last_pair/README.md` [P, re-derived: i/3 <= (0,1,2,2,2,2,2)_i and (6-i)/6 <= (1,...,1,0)_i] D is
divisible by v_1^10 v_5^5, so D_* is a form of degree 45. Its degree on the normalization is 45 * 123 = 5,535:
the hyperplane degree 123 is in `last_pair/README.md` "A1. Degree on the curve of shapes" and was checked twice
(FINDINGS 231: `o14_branch2_a` (F1) [P, M] and rerun; `o14_branch2_b` exact d_12345 = 123 over Q [X]). D_* does not
vanish on the whole curve: H mod 65537 is nonzero (below) [M, which suffices: C | D over Q would give C | D mod p
since C has integer coefficients and nonzero reduction], and many places of `o14_qi_Q19_b` have ord D_* = 0 [X].

## Claim 2: the table of contributions [X, P]

Code `code/hull_table.py` (log `logs/hull_table.log`), `code/root_count.py`, `code/wpositive.py`.

- The 15 base logs of `o14_qi_Q19_b` (13 full bases, k = oo, and the targeted runs at factors 12 and 14) contain
  66 leaves (Galois orbits of places). For each leaf the recorded numbers are consistent (ord D_* = ord D - 10 w'_1
  - 5 w'_5; extra = ord D_* - b(w')), and **the hull bound 2 sum h_i computed from the recorded cofactor orders
  equals the recorded ord D at all 66 leaves** [X given the recorded jets]. The identity of claim 1 and the
  monotonicity of the r_j are asserted at every leaf.
- Root count control: at each full base, leaves (weight x ramification) plus skipped simple centres account for
  29 deg L roots; the targeted runs are partial, as documented (`logs/root_count.log`) [X].
- Sums (weight x ord D_*, weight = number of geometric places = degree of the residue field of the leaf; orders in
  a uniformizer, so ramification needs no further factor): group 1, **100 places, 2,711**; group 2, **26 places,
  600**; group 3, **8 places, 16**; total **3,327**, equal to the per-base totals T of `o14_qi_Q19_b` (and to
  2,066 + 1,261). No place with positive order falls outside the three groups. Six places with an outer
  coordinate zero have order 0 (four at k = 0, two at k = oo) and are not counted.
- Groups 4 and 5: 48 places with ord D_* >= 10 (exact certificate in Q[k]/(L48), FINDINGS 251, and
  `o14_branch2_a`); 1,728 places with ord >= 1 (claim 3). Total >= 2,711 + 600 + 16 + 480 + 1,728 = 5,535 [X].
- Disjointness [P]: groups 1-3 are distinct leaves over the 16 bases and k = oo, assigned by the first applicable
  reason; group 4 lies over an irreducible opening polynomial of degree 48 (not a base, not oo); group 5 has
  v_1, v_5, m_0, m_6, k - 1 units (so it is in none of groups 1-4) and distinct k for distinct points.
- **What the reasons mean** [X, P]: `logs/wpositive.log` shows that all 26 group-2 places, all 8 group-3 places
  and 40 of the 100 group-1 places lie over points of C where the whole shape vector v vanishes (common order
  w > 0); only 60 group-1 places (order 1,763) are at points with v != 0 (and there v_1 v_5 = 0). Since v_5 = n
  identically (`remaining.json`: guard 5 = flag-pair entry n = shape coordinate 5), an actual end on C with
  n != 0 has f proportional to v(k, x) != 0, its place has w = 0 and primitive shape v itself. Ends at points with
  n = 0 have no finite pencil parameter unless m = n = 0 (isolated pencil bases) or q = 0; those are excluded by
  the one-end results (Q18, FINDINGS 244 and 248; q = 0, FINDINGS 234), as item 252 already noted for the old
  fixed-fibre paragraph. So the operative reason for the 74 places with w > 0 is "the shape vector vanishes there,
  so no admissible end with n != 0 sits there", not "rank loss" or "outer coordinate zero" of the limiting shape
  (except that k = 1 is forbidden anyway). The conclusion is unaffected; the text should say this.

## Claim 3: the 1,728 simple points [X in residue fields, M for producing them, P for lifting]

Code `code/common.jl`, `hvals.jl`, `hlayers.jl`, `simple.jl`, `controls1.jl`, `controls2.jl` (Julia 1.10, Nemo),
own implementations from the definitions; chart exported from `remaining.json` by `code/export_regular.py` (exact
re-evaluation of every string at a rational point) and compared with the team's independent rebuild
(`o14_qi_Q19_b/data/regular_polys.txt`, from `o14_branch2_b`): C identical, v equal up to the common factor -5/12
(`logs/compare_regular.log`). All denominators are products of 2, 3, 5 (chart) and of 2, 3, 5, 7 (cofactors);
the moments i! j!/(i+j+2)! (i + j + 2 <= 14) and the K_j are p-integral for p = 65537.

1. [M] H(k0) mod p = 65537 at all k0 (4 skipped where the x-leading coefficient of C vanishes): for each k0, Dbin at
   x = 0..480 (Gaussian-elimination kernel), Newton interpolation in x, H = lc^(480 - deg) Res(C, D). The interpolant
   through all 65,533 values has degree 42,490 <= 47,400 (so it is H mod p). Squarefree layers (multiplicity:
   degree): 1:1728, 10:80, 240:2, 260:10, 288:3, 370:1, 424:1, 1360:3, 1680:1, 2655:2, 3360:2, 3700:1, 5686:1,
   8048:1 (the last is k). The raw H is k^580 times the primitive one: 42,490 - 580 = 41,910, the README's degree.
   **Multiplicity-one layer: degree 1,728, irreducible factors of degrees 1,1,1,2,3,19,26,29,380,1,266**
   (`logs/hlayers_65537.log`; factors in `logs/simple_layer_factors_65537.txt`). These numbers are only used to
   produce residues; the logic below does not depend on them.
2. [X in F_q] For each factor g (field F_q = F_p[k]/g, kappa = class of k): C(kappa, x) has degree 29;
   gcd(C(kappa, x), Dbin(kappa, x)) has degree 1, root xi; Phi(c) at (kappa, xi) has degree 6, a_0 != 0, and
   gcd(Phi, Phi') of degree 1, root gamma != 0; C = Phi = Phi_c = 0; the full 3 x 3 Jacobian determinant of
   (C, Phi, Phi_c) in (k, x, c) equals (C_k Phi_x - C_x Phi_k) Phi_cc and is nonzero; Phi_cc != 0; C_x != 0;
   units: k, k - 1, x, the chart guard k^7 x^2 (k-1)^3, v_1, v_5, the three stage-nine Hankel faces (and, for
   information, x - 1, x - k, 2k - 1, 2x - 1); opposite prefix with S'_j = sum_i v_i gamma^(5-i) i! j!/(i+j+2)!:
   P7 = DV - EU and P12 = P^h(D, E) have degrees 7 and 12 and gcd 1 (P15 has degree 15). **All ten factors pass:
   1,728 geometric points** (`logs/simple_65537_*.log`, about 35 s for the largest factor).
3. Controls (`logs/controls2.log`): (a) with the end's own normal (S_j = M_j, opening units) at 30 random F_p points
   of C, P7 and P12 always have a common root G, and P_G at G is proportional to (t-1)(t-k)(t-x) (30 of 30);
   with S_7 perturbed, gcd 1 (30 of 30); at 30 random points off C, gcd 1 (30 of 30) [M]. (b) A non-root x of C
   gives no double root; a planted triple root makes Phi_cc vanish (the Jacobian test would fail) [X]. (c) Hensel:
   at the three F_p-rational points, Newton iteration modulo p^16 on the exact rational system converges with
   residual orders 1, 2, 4, 8, 16 and reduces to the residue point; a start with x + 1 has residual order 0 [X].
   (`controls1.jl`: the integer kernel agrees with the symbolic cofactors and Dbin at 200 random points; Dbin
   vanishes exactly on planted repeated roots, also with a root at infinity.)

Lifting argument [P]. Let O be the unramified extension of Z_p with residue field F_q. C, Phi, Phi_c have
coefficients in Z_(p). At a residue point a in F_q^3 with F(a) = 0 and det J(a) != 0, Newton's method (Hensel's
lemma in several variables) gives a unique alpha in O^3 with alpha = a mod p and F(alpha) = 0. Since det J(alpha) is
a unit, alpha is an isolated point of V(C, Phi, Phi_c) over an algebraic closure of Q_p; the isolated points of this
variety, defined over Q, are base changes of points over Q-bar (irreducible components are preserved by extension
of algebraically closed fields), so alpha is algebraic. Distinct residues (here even distinct k-residues, since the
1,728 values of kappa are the roots of a squarefree polynomial) give distinct lifts, hence 1,728 distinct points of
C; C_x(alpha) is a unit, so each is a smooth point and one place. Every quantity with p-integral coefficients that
is nonzero at a is a unit at alpha: so v_1, v_5, m_0, m_6, gamma, k, k - 1, the guards and the Hankel faces are
nonzero at the lift (unit outer coordinates make v primitive, nonzero extreme coefficients give rank six). Phi has
a unit leading coefficient, so all its roots are integral and reduce to roots of the reduced Phi; two distinct
repeated roots, or a triple root, would give gcd(Phi-bar, Phi-bar') of degree >= 2: so gamma is the unique repeated
root and it is double. The prefix polynomials have p-integral coefficients and unit leading coefficients, so their
resultant at degrees (7, 12) reduces to the residue resultant, which is nonzero (gcd 1, full degrees): no common
root over Q_p-bar, hence none over Q-bar, and no partner exists (necessity of the two equations: [Q] Q20, checked
twice, FINDINGS 231 and 244). Finally D_*(v(alpha)) = 0 because Phi has a repeated root and v_1 v_5 != 0: order >= 1
at each of the 1,728 places. The argument does not use any upper bound on the characteristic-zero degree of H.

## Claim 4: completeness [P]

Let an actual left end in branch 2 lie on the regular component. If n = v_5 = 0 at its point, it is excluded by the
one-end results (above). Otherwise f is proportional to v(k, x) != 0, the place has w = 0, v_1 v_5 != 0, rank six,
and Phi has a repeated root, so ord D_* >= 1 there. The groups give at least 5,535 = deg D_*, so every other place
has order 0, and the place lies in a group. It is not in groups 1-3 (each of those places has w > 0, or v_1 v_5 = 0
at its point, or k = 1), not in group 4 (rank loss), and if it is in group 5 the opposite prefix fails. So branch 2
has no 24-stage pair (given the quoted inputs listed in `CHECK.md`). The 26 subset projections, the flag charges and
their Moebius inversion, the separate additional-order sum and the fixed-fibre exclusion are not used.

## Reproduction

Laptop (seconds): `python3 code/export_regular.py <remaining.json> logs/regular_chart.txt`;
`python3 code/compare_regular.py logs/regular_chart.txt ../o14_qi_Q19_b/data/regular_polys.txt`;
`python3 code/hull_table.py ../o14_qi_Q19_b/logs/bases`; `python3 code/root_count.py ...`;
`python3 code/wpositive.py ...`; `python3 code/control_hull.py`.
Workstation (Julia 1.10, Nemo; a copy of the Julia environment of `o14_qi_Q19_b`), files of `code/` and
`regular_chart.txt` in one folder, one core per job:
`julia controls1.jl regular_chart.txt`; `julia hvals.jl regular_chart.txt 65537 r 6 hv_65537_r.txt` for r = 0..5
(about 41 s each); `julia hlayers.jl 65537 factors_65537.txt hv_65537_*.txt` (seconds);
`julia simple.jl regular_chart.txt 65537 factors_65537.txt 1 10` (under 1.5 minutes in total; split by factor
index if wanted); `julia controls2.jl regular_chart.txt 65537 factors_65537.txt`. Peak memory was not measured
(jobs ran under a 16 GB virtual-memory cap).

## Open

- The per-place orders and classes at the 134 counted base places rest on one exact computation
  (`o14_qi_Q19_b`, FINDINGS 251); see `CHECK.md`, claim 4.
- Only one prime was used for the simple layer (enough for the lifting argument; `o14_branch2_a`/`_b` used two).
