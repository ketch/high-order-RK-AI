# Check B of the shortened branch-2 argument (order 14, 24 stages): notes

Source checked: `cgpt/order14-24/simplifications/README.md`, section "A1 with neither endpoint (branch 2)"
(ChatGPT, 14 December 2026). Verdicts: `CHECK.md`. Code: `code/`. Logs: `logs/`.

**Independence.** No code from `cgpt/` was run or imported (`check.py` was not read). Data read from `cgpt/`:
`interior/end_checks/remaining.json` (the curve C and the shape v of the regular II-beta F2 chart, its
`nonzero` guards) and the list of sixteen base polynomials of `interior/last_pair/boundary-bases.json` (typed
into the launch commands). The jets and logs of `realization/checks/o14_qi_Q19_b/` were **not** used: every
local order below was recomputed with my own exact Newton-Puiseux code. Earlier check folders were read only for
their stated results, which are compared at the end of each section. The folder of check A was not read.

**Notation.** C(k, x) = 0: the regular curve of bidegree (48, 29) in the opening ratio k and x = c_9/c;
v = (v_1, ..., v_5): its five shape coordinates (bidegree (14, 8)), f = sum v_i t^i. Q_2(v) = [f, tf, t^2 f, Jf,
tJf, J^2 f] (7 x 6, coefficient rows t^1..t^7, J = integration from 0). m_0, ..., m_6: the signed maximal minors
(row i+1 deleted, sign (-1)^i). K = (1, -27, 225, -825, 1485, -1287, 429). Phi(c) = sum_i K_{i+1} m_i c^i.
disc: the binary sextic discriminant (homogeneous of degree 10 in the seven coefficients).
D = disc(Phi) as a form in v; D_* = D/(v_1^10 v_5^5). A *place* is a point of the normalization of the projective
closure of C over Q-bar; nu_P its normalized valuation; at P, v is replaced by a primitive local representative
(min_i nu_P(v_i) = 0); w(P) = (nu_P(v_i)) for that representative. h_0, ..., h_6: heights of the lower convex hull
of the points (j, nu_P(m_j)); the *hull bound* is B(P) = 2(h_1 + ... + h_5) - 10 w_1 - 5 w_5. A *base* is one of
the sixteen irreducible polynomials L(k) of `boundary-bases.json`, or k = oo. H_raw(k) = Res_x(C, D(v(k,x))) with
formal x-degrees 29 and 480 (the raw, not the primitive, cofactors). p = 65537, p' = 167772161 = 5 * 2^25 + 1.

## Claim 1. The local bound and the degree 5535

### Statement and proof [P]

Let O be the completed local ring of the normalization at P, after base change to an algebraic closure of the
residue field: O = k[[s]], k algebraically closed of characteristic zero, nu = ord_s. Let a_i = K_{i+1} m_i in O;
nu(a_i) = nu(m_i) since K_{i+1} is a nonzero rational. Suppose a_6 != 0 in O (that is, m_6 is not identically zero
on C). Over the algebraic closure of k((s)) (Puiseux series; nu extends uniquely, with values in Q),
Phi = a_6 prod (c - alpha_i) and disc = a_6^10 prod_{i<j} (alpha_i - alpha_j)^2 (up to a nonzero constant that
depends on the convention). The Newton polygon theorem gives the valuations of the six roots: the number of roots
of valuation r is the horizontal length of the hull segment of slope -r; so, in increasing order,
r_j = h_{6-j} - h_{7-j} (the rightmost segment has the largest slope, hence the smallest r). With
nu(alpha_i - alpha_j) >= min(r_i, r_j) (ultrametric inequality) and h_6 = nu(a_6) (right endpoint of the hull):

nu(disc) >= 10 h_6 + 2 sum_{i<j} min(r_i, r_j) = 10 h_6 + 2 sum_{j=1}^5 (6-j) r_j,

and sum_{j=1}^5 (6-j)(h_{6-j} - h_{7-j}) = sum_{i=1}^5 i (h_i - h_{i+1}) = h_1 + ... + h_5 - 5 h_6, so the bound
is 2(h_1 + ... + h_5). Checked points:

- *Roots of valuation +oo* (a_0 = 0 in O): the hull starts at the first finite point; h_i = +oo for smaller i;
  the inequality still holds term by term, and h_0 does not enter the bound. If a_0 = a_1 = 0 then h_1 = +oo and
  disc = 0 (double root at 0), consistent.
- *Roots of valuation -oo* (leading coefficient zero): the argument needs a_6 != 0 in O. **If m_6 were
  identically zero on C the stated bound would be false** (it would read nu(disc) = +oo, while the binary
  discriminant is then a_5^2 times the quintic discriminant, generally nonzero). By the symmetry c -> 1/c
  (disc is invariant up to sign, and the bound 2(h_1 + ... + h_5) is symmetric under i -> 6 - i) it suffices that
  m_0 or m_6 is not identically zero on C. Here **all seven m_j are nonzero on C** [X]: at every place expanded
  in Claim 2 all seven orders nu_P(m_j) are finite (for example the simple centre at k = 5/6 with all orders 0),
  and m_0 m_6 != 0 at the 1728 points of Claim 3. The README should state this hypothesis (minor gap, no error).
- *Zero cofactors* at P (nu(m_j) > 0) only raise the hull; a cofactor identically zero on C would simply be
  omitted from the hull (does not occur).
- *Ramified roots*: valuations are rational; the ultrametric inequality holds in the algebraic closure. The bound
  may be a rational number; nu(disc) is an integer at least as large.
- *Leading coefficient*: h_6 = nu(a_6) exactly, as used.

Then nu_P(D_*) = nu_P(disc) - 10 nu_P(v_1) - 5 nu_P(v_5) at the primitive representative, since
D = v_1^10 v_5^5 D_* is a polynomial identity. So nu_P(D_*) >= B(P) [P].

### Degree bookkeeping [X, P, Q]

`code/t_universal.jl` (log `logs/t_universal.log`) [X]: C has bidegree (48, 29) and each v_i (14, 8); K is the end
polynomial (B(K, t^j) = 0 for j = 1..6); the w_1-orders of m_0..m_6 are (0,1,2,2,2,2,2) and the w_5-orders
(1,1,1,1,1,1,0), as the README says; every monomial of the sextic discriminant has sum e_i = 10 and
sum i e_i = 30; D is homogeneous of degree 60 with exactly ord_{w_1} D = 10 and ord_{w_5} D = 5, and D_* is
homogeneous of degree 45 (1,834 terms). The hand argument of `last_pair/README.md` (orders dominating i/3 and
(6-i)/6) is correct [P].

The degree 123 of the shape map on the normalization is proved in `last_pair/README.md`, "A1. Degree on the curve
of shapes" (exact norms at 117 values, interpolation, generic-valuation argument), and was checked twice
(FINDINGS 231: `o14_branch2_b` computed all 26 hyperplane degrees exactly over Q, d_12345 = 123 [X];
`o14_branch2_a` re-derived and reran) [Q]. Hence the zero divisor of D_* on the normalization has degree
45 * 123 = 5535, provided D_* does not vanish identically on C. It does not: H_raw is nonzero modulo p (Claim 3),
so H_raw != 0 over Q (the Sylvester determinant with formal degrees specializes), so D is not divisible by C [P, M
computation]. (The README's sentence "the simple points also witness that the discriminant is not identically
zero" is right in this sense: they are simple roots of a nonzero reduction of H.)

**Admissible points are zeros of D_*.** At a point of C with v(k, x) != 0, v_1 v_5 != 0, rank six (some m_j != 0,
so Phi is a nonzero form) and a repeated root c of Phi, disc vanishes, so nu_P(D_*) >= 1 at every place P above
the point [P].

## Claim 2. The table (local orders at the boundary places)

### Method: exact rational Newton-Puiseux expansions (own code) [X, P]

Code: `code/puiseux.jl` (field extensions, squarefree decomposition, Newton polygon, Duval substitution, power
series, Newton iteration) and `code/places.jl` (driver for one base); summary `code/summarize.py`; logs
`logs/bases/*.log`, table `logs/summary.txt`. Julia 1.10 with Nemo 0.58 (FLINT); everything over Q or number
fields, no floating point and no reduction modulo a prime.

1. *Base and centres.* For a base L with root alpha, K0 = Q(alpha) (for k = oo: t = 1/k and C, v homogenized in k
   to degrees 48 and 14). Centres: the roots of C(alpha, X) (mode `all`) or only the roots of
   gcd(C(alpha, X), v_1(alpha, X) v_5(alpha, X)) (mode `target1`, used at the bases of degrees 8, 8, 10, 16 and
   for a rerun at factor 9), and X = oo (chart y = 1/x, homogenized to degrees 29 and 8) with multiplicity
   29 - deg C(alpha, X).
2. *Adjoining roots* (my own construction, not Trager's algorithm as written and not a factorization over K): for
   phi squarefree over K = Q(theta), the Q-algebra B = K[Y]/(phi) is built as a Q-vector space; for c = 1, 2, ...
   the element z = Y + c theta is tried until the Krylov matrix of z on 1 is invertible and its characteristic
   polynomial N is squarefree; then B = Q[z]/(N), the irreducible factors N_i of N over Q (FLINT) are the fields
   K[Y]/(phi_i), and theta, Y are expressed in powers of z by solving the Krylov system. Asserted at each
   adjunction: theta maps to a root of its minimal polynomial and Y to a root of phi.
3. *Expansion.* At a cluster of m roots y = 0 of F(s, y): lower convex hull of (j, ord_s a_j), j <= m; for each
   edge with coprime (p, q) (y ~ s^(p/q)) and edge polynomial Psi(T), the squarefree decomposition of Psi over the
   current field (Yun), then for each root xi of a squarefree factor of multiplicity mult the substitution
   s = xi^v S^q, y = xi^u S^p (1 + Y), uq - vp = 1, division by S^l; the new cluster at Y = 0 has exactly mult
   roots (asserted). A cluster with m = 1 is a leaf: the root Y(S) is computed by Newton iteration with doubling
   precision and verified (G(S, Y(S)) = 0 mod S^P exactly).
4. *At a leaf* the composite map is s = lambda S^e, y = series in S, over the leaf field K'. Asserted: C vanishes
   identically on the expansion modulo the known precision; the parametrization is primitive (gcd of e and the
   exponents of the nonzero terms of y is 1), so S is a uniformizer and e the ramification index.
5. *Orders.* v_i(S) are evaluated as series; mu = min ord v_i; v' = v / S^mu; w = (ord v'_i); the seven cofactors
   m_j(v') and their orders; the hull bound B; and the exact ord D_* = ord disc(K m(v')) - 10 w_1 - 5 w_5 from the
   universal 246-term discriminant evaluated on the series. Precision P is doubled (from 40) until every order is
   read below the known precision (v_i known modulo S^P, v' modulo S^(P - mu)); so every reported order is exact.
6. *Counting.* Each leaf over K' stands for [K':Q] geometric places, each with ramification e. Asserted per
   centre: sum over its leaves of [K':Q] e = (multiplicity of the centre) [K1:Q]; in mode `all` the total over
   all centres (including the simple centres skipped below) equals 29 deg L.
   *Distinct places*: the Newton polygon steps partition the 29 deg L roots (over Q-bar, as Puiseux series in
   s^(1/e)) among the (leaf, embedding) pairs, each pair taking e roots that form one place because the
   parametrization is primitive; so different pairs are different places, and the count assertion shows that
   nothing is counted twice or missed (Duval, Compositio Math. 70 (1989) 119-154, is the reference for rational
   Puiseux expansions; the argument here only needs the partition and the primitivity check).
7. *Skipped simple centres*: a centre of multiplicity 1 where v_1 v_5 != 0 and D_* != 0 (exact evaluation in the
   centre field) is a smooth point transverse to the fibre with all orders 0; recorded without expansion.

Why these are characteristic-zero values [P]: all arithmetic is exact in number fields; a coefficient is zero
only if it is exactly zero; precision is tracked as above and only orders below the known precision are used.
Hence every nu_P(v_i), nu_P(m_j), B(P) and ord_P D_* reported is the exact value at an actual place of the
normalization.

### Results [X]

Per base: geometric places with positive order in each group, and the sum of their orders. In every one of these
places (and every other place computed) the hull bound B(P) **equals** the exact ord_P D_*. Mode: `all` = every
centre of the fibre expanded (place count 29 deg L asserted); `target1` = only the centres with v_1 v_5 = 0.
Last column: the per-base total T = sum of ord_P D_* found by `o14_branch2_b` modulo two primes (per-fibre
accounting, FINDINGS 231) and by `o14_qi_Q19_b` exactly (FINDINGS 251), for comparison only.

| Base | Mode | Group 1: outer coordinate vanishes | Group 2: all cofactors vanish, outer units | Group 3: k = 1 | T here | T earlier |
|---|---|---|---|---|---:|---:|
| k = 0 | all | 24 places / 728 | | | 728 | 728 |
| k = 1 | all | 1 / 10 | 4 / 120 | 8 / 16 | 146 | 146 |
| k = 1/2 | all | 9 / 243 | | | 243 | 243 |
| k = 3/2 | all | 5 / 195 | | | 195 | 195 |
| k = 5/6 | all | | | | 0 | 0 |
| k = 5/3 | all | 5 / 210 | | | 210 | 210 |
| k = 2 | all | 5 / 304 | | | 304 | 304 |
| k = oo | all | 7 / 65 | | | 65 | 65 |
| 3k^2-3k-1 | all | 18 / 486 | | | 486 | 486 |
| 6k^2-15k+10 (factor 8) | all | 10 / 110 | 6 / 160 | | 270 | 270 |
| 6k^2-9k+1 (factor 9) | all, target1 | 8 / 320 | | | 320 | 320 |
| 9k^2-23k+15 | all | | | | 0 | 0 |
| 18k^3-39k^2+25k-3 (factor 11) | all | | 6 / 120 | | 120 | 120 |
| degree 8 (factor 12) | target1 | 8 / 40 | | | >= 40 | 40 |
| degree 8 (factor 13) | target1 | (8 places, order 0) | | | >= 0 | 0 |
| degree 10 (factor 14) | target1 | | 10 / 200 | | >= 200 | 200 |
| degree 16 (factor 15) | not done (stopped) | | | | | 0 |
| **Total** | | **100 / 2711** | **26 / 600** | **8 / 16** | **3327** | 3327 |

(At factor 13 the eight places with v_1 = 0 have w = (1,0,0,0,0) and order 0; they are in group 1 but contribute
nothing, so they are not among the "places contributing".)

So the README table's first three rows are confirmed exactly: 100 places with total order 2711, 26 places with
600, 8 places with 16 [X]. Every listed place has exact order equal to its hull bound, so "the bound agrees with
every recorded order" holds for my own expansions as well.

Place types (weights = numbers of geometric places; e = ramification index; w = normalized coordinate orders;
nu = (nu(m_0), ..., nu(m_6)); value = ord D_* per place), from the logs:

- k = 0: 24 places at the centres x = 5/4 (multiplicity 13) and x = 0 (multiplicity 16), orders 20 to 56,
  all with w_1 >= 2 (one ramified place, e = 2, w = (4,2,0,0,0), order 40); four further places with
  w = (1,0,0,0,0) and order 0.
- k = 1: 8 places with w = 0, nu = (2,2,0,0,0,0,0), order 2 (the quartic touch, group 3); 4 rank-loss places of
  order 30 (nu = (6,3,3,3,3,3,3) and (3,3,4,3,3,3,3)); one place at x = oo with w = (0,0,0,0,4), order 10.
- k = oo: e = 2 places with w = (0,0,0,0,4) [10], places at x = oo with w = (0,0,0,0,3) [5], (0,0,0,1,2) [10].
- factor 8: one pair with v_1 = 0 at a simple centre [20]; at the multiplicity-16 centre a slope-1/2 pair of
  rank-loss places (e = 2) [20 each] and a slope-1/3 group of 4 rank-loss places (e = 3) [30 each]; places
  with w_5 > 0 at x = oo and at the centre [10, 5, 10].
- factor 9: 8 places, w = (1,0,2,2,2), order 40. 3k^2-3k-1: 18 places, w = (0,1,1,1,1), order 27.
- factor 11 (cubic): 6 rank-loss places, e = 2, order 20. factor 14 (degree 10): 10 rank-loss places, e = 2,
  w = 0, all seven cofactors of order 2, order 20 (at a centre where all five raw coordinates vanish).
- factor 12 (degree 8): 8 places at a simple centre, w = (0,0,0,0,1), order 5.

These agree with the place structure that `o14_qi_Q19_b` describes in its NOTES (I compared only after my runs).

### Inadmissibility, disjointness, bookkeeping [P]

- Group 1 places have normalized f_1 = 0 or f_5 = 0; group 2 places have rank below six (all seven minors vanish
  on the normalized shape); group 3 places lie over the forbidden opening k = 1. The groups are disjoint by the
  "first applicable reason" rule (each place is classified once, in this order).
- The degree-48 orbit lies over an irreducible polynomial of degree 48 (FINDINGS 251, exact), so over no base;
  its 48 places are distinct from all places above. Here [M]: the multiplicity-10 layer of H_raw contains a
  degree-48 part at both primes (factors 1+1+2+3+41 at p, one irreducible factor of degree 48 at p') where the
  unique common x is simple on C, all seven cofactors vanish and v_1 v_5 != 0; the other factors of that layer
  (degree 32) lie on boundary bases (v_1 v_5 = 0 there). Each orbit place has ord D_* >= 10 since D is
  homogeneous of degree 10 in the cofactors, all of which vanish there, and v_1 v_5 is a unit [P].
- The 1728 lifts have unit outer coordinates, rank six and k != 1, so they are in none of the groups; they are
  distinct from the orbit (rank six) (Claim 3).
- Residue degree and uniformizer: each place is counted once as a geometric place (weight [K':Q]), with its order
  measured in a uniformizer S (primitive parametrization). The README's "count the residue degree of each place
  once" means exactly this.
- Places at k = oo and x = oo are included (they are places of the projective normalization and carry part of the
  degree 5535); they are inadmissible anyway.

### Coverage and limits

- All places of the thirteen bases k = 0, 1, 1/2, 3/2, 5/6, 5/3, 2, oo, the four quadratics and the cubic were
  expanded (mode `all`, place counts asserted). At the four bases of degrees 8, 8, 10, 16 only the centres with
  v_1 v_5 = 0 were expanded; this is enough for the claims, which are lower bounds on listed places (places not
  expanded can only add order). The rank-loss places of factor 14 lie at such a centre (all five coordinates
  vanish there), so they were found.
- At the degree-16 base (factor 15) the run was stopped after 33 minutes, still in the gcd of C(alpha, X) with
  v_1 v_5 over the degree-16 field (generic Euclid over a number field is slow; `o14_qi_Q19_b` met the same
  problem). The README assigns no listed place to this base, so the claims do not depend on it.
- At factor 14 the whole multiplicity-4 centre was expanded: 10 rank-loss places (e = 2) and 20 places of order 0.
- At factor 9 the mode-`all` run gave the 8 places but stopped refining their exact ord D_* at the initial
  precision; the `target1` rerun computed it (40 each, equal to the bound). `logs/summary.txt` uses the rerun.
- The earlier runs in which the target gcd with all seven cofactors was attempted (too slow at degrees 8-16)
  were stopped and are not used.



## Claim 3. The 1728 simple points

Code: `code/modcommon.jl`, `code/hvals.jl`, `code/hsolve.jl`; logs `logs/hsolve_65537.log`,
`logs/hsolve_167772161.log`. Built from the definitions above and `remaining.json` only.

### Finding the residue points [M] (used only to produce candidates)

1. For k0 in the multiplicative group of 2^16-th roots of unity (all of F_p^* at p; a subgroup at p') and at
   k0 = 0: C(k0, x), the seven m_j(v(k0, x)) and D(k0, x) = disc_c Phi as polynomials in x (universal
   discriminant evaluated with polynomial arithmetic), and the formal resultant Res_{29,480} (with the
   leading-coefficient powers at the 8, respectively 2, points where a degree drops).
2. Inverse number-theoretic transform of length 65536: the interpolant must have all coefficients of degree
   > 47,400 = 29 * 840 + 480 * 48 equal to zero (about 18,000 checks) and must agree with the value at k = 0.
   Both hold at both primes. deg H_raw = 42,490 and ord_k H_raw at 0 is 8,048 at both primes.
3. Squarefree layers (multiplicity: degree), identical at both primes: 1: 1728, 10: 80, 240: 2, 260: 10,
   288: 3, 370: 1, 424: 1, 1360: 3, 1680: 1, 2655: 2, 3360: 2, 3700: 1, 5686: 1, 8048: 1 (sum 42,490).
   These agree with `o14_branch2_b` (which used a different interpolation and the prime 1000003).
   Raw versus primitive: the raw cofactors are k^2 times the chart-specific primitive ones, so
   H_raw = k^(2*10*29) H_prim = k^580 H_prim, and deg H_prim = 41,910 as in the README.
4. The simple layer (degree 1728) factors into irreducibles of degrees 1,1,1,2,3,19,26,29,380,1266 at p and
   3,3,4,9,12,12,16,72,86,144,210,1157 at p'.

### Checks at every point [X in the residue fields]

For each irreducible factor h of the simple layer, in F = F_p[k]/(h) with kappa the class of k:
C(kappa, x) has full degree 29; gcd_x(C(kappa, x), D(kappa, x) mod C) is **linear**, with root x0;
C = 0 and C_x != 0 at (kappa, x0); v_1 v_5 != 0; m_0 != 0 and m_6 != 0 (extreme scale coefficients; rank six);
gcd(Phi, Phi') is **linear** in F[c], with root c0 != 0; Phi(c0) = Phi'(c0) = 0; the full 3 x 3 Jacobian
determinant of (C, Phi, Phi_c) in (k, x, c) is nonzero and equals (C_k Phi_x - C_x Phi_k) Phi_cc (identity
checked at every point); all six `nonzero` guards of the regular chart in `remaining.json` (k, k - 1,
k^7 x^2 (k - 1)^3 and three polynomials of bidegree (14, 8), the outer shape
coefficients), the three stage-nine Hankel-face factors of `end_checks/README.md`, k, k - 1
and x are nonzero; with physical coefficients f_i = v_i c0^(5-i) and S'_j = B(Jf, t'^j) (j = 1..7), the two
opposite-prefix polynomials P7 = DV - EU and P12 = P_G^h(D, E) of `end_checks/README.md` have degrees exactly 7
and 12 and gcd 1. **All 1728 points pass every check, at both primes** (p: 10 factors; p': 12 factors).

Positive and negative controls (`code/prefix_control.jl`, `logs/prefix_control_*.log`), 12 random points of C
with a root c of Phi in F_p, at each prime: with the end's **own** normal (the signed maximal minors of the
physical Q(f)) in place of S', P7 and P12 have degrees 7 and 12 and a common root, and that root G is the end's
own F2 double node (rank [(t - G/c) h, f, tf, Jf] = 3 with h = (t - x) t (t - 1)(t - 1/2)(t - k)) in 12 of 12
cases; adding 1 to S_7 gives gcd 1 in 12 of 12 cases. So the implementation of P7, P12 detects a true double
node and is not trivially coprime.

### The lifting argument [P]

Let W be the ring of integers of the unramified extension of Q_p of degree d = deg h, so W/pW = F. The
polynomials C, Phi = sum K_{i+1} m_i(v(k, x)) c^i and Phi_c have p-integral rational coefficients (the
denominators of C and v and the pairing denominators 1/(i+1), 1/((i+1)(i+2)) are prime to p; asserted by the
code when reducing). At the residue point (kappa, x0, c0) in F^3 the three polynomials vanish and their Jacobian
determinant is a unit, so by the multivariate Hensel lemma there is exactly one point (k, x, c) in W^3 reducing
to it with C = Phi = Phi_c = 0. Its Jacobian is nonsingular, so it is an isolated point (multiplicity one) of
the variety of (C, Phi, Phi_c) over Q_p-bar; that variety is defined over Q, so its isolated points are
algebraic over Q (they are among the finitely many points of a zero-dimensional component of a Q-variety).
The d conjugates of a factor's residue point (Frobenius orbit) are distinct points of F-bar^3 with distinct k
(they are the d distinct roots of h), and points from different factors have different k; so the 1728 lifts
are distinct and have distinct k. Transfer of the conditions: each checked nonvanishing quantity (v_1, v_5,
m_0, m_6, C_x, the guards, the leading coefficients of P7 and P12, c0) is a p-integral polynomial value with
nonzero reduction, hence nonzero in characteristic zero. For the gcd: Phi has unit leading coefficient m_6 at
the lift, so its roots are integral over W; the monic gcd G of Phi and Phi' in characteristic zero has
integral coefficients and its reduction divides gcd(Phi-bar, Phi-bar') = (c - c0), so deg G <= 1, and c is a
root of G; hence the lift has exactly one repeated scale, the double root c (and none at infinity, the leading
coefficient being a unit). For the prefix: P7 and P12 have unit leading coefficients and coprime reductions, so
their resultant is a unit and they have no common root in characteristic zero; by the necessity of the two
prefix equations (quoted, Q20) no partner exists. Each lift is a point of C with C_x != 0, so a smooth point
and a single place, with v(k, x) != 0 (v_1 a unit): the normalized shape is v(k, x), rank six, outer
coefficients nonzero, a repeated nonzero scale; so disc(Phi) = 0 there and nu(D_*) >= 1. Distinct lifts are
distinct points of C (distinct k), hence 1728 distinct places, each an inadmissible pair candidate (it fails the
opposite prefix) and a zero of D_* [P].

Nothing here uses an upper bound on the degree of H or a factorization of H over Q: the projection only
supplies residues, and every condition is then checked at the point itself, as the README says.

Remark on the README text: "The primitive chart normal differs from the raw one by a unit at these points" is
right and is not even needed when the raw Phi is used, as here (Phi_raw = k^2 Phi_prim and k is a unit, so the
Jacobians differ by the unit k^4 at points where Phi_prim = Phi_prim,c = 0).

Comparison: `o14_branch2_b` found the same layers and the same 1728 failures at 65537 and 1000003, with
different code (FINDINGS 231).


## Claim 4. Completeness of the shortened argument

### The argument, as I reconstruct it [P]

Suppose a regular/regular A1 pair exists. Its left end is a point (k, x) of C with k != 0, 1, x != 0, a shape
f in the pencil with f_1 f_5 != 0, rank six, and a repeated nonzero scale c. Two cases:

(a) v(k, x) = 0 (all five coordinates vanish at the point; then n = m = 0 or q = 0 in the chart's notation, and
the shape is not determined by the point). These are the isolated pencil bases and the q = 0 points. They are
**not** covered by the divisor count; they are excluded by the separate one-end results (Q18, isolated pencil
bases: FINDINGS 244 and 248, checked twice; q = 0: FINDINGS 234 and the note on item 252). The shortened README
text does not mention them; the old text did not either (item 252 recorded this documentation gap). It should.

(b) v(k, x) != 0. Then at every place P above (k, x) the primitive representative is v(k, x) itself (mu_P = 0)
and nu_P(D_*) >= 1 (Claim 1). No such P is in the listed sets: not group 1 (v_1(k, x) v_5(k, x) != 0), not
group 2 or the degree-48 orbit (rank six), not group 3 (k != 1), and not one of the 1728 lifts (at a lift the
only repeated scale is c0 and the opposite prefix has no common root, so no pair). The listed places carry at
least 2711 + 600 + 16 + 480 + 1728 = 5535 = deg D_*, so P would add at least one more zero: contradiction.

Hence branch 2 is excluded given the inputs below. The argument indeed needs **none** of: the 26 subset
projections d_I, the coordinate flags and their Moebius inversion (m_I), the weight bounds e_I and the flag charge
2,066, the bookkeeping of the 1,261 additional orders, the per-fibre accounting, the Sylvester corank bound, and
the fixed-fibre exclusion of the sixteen bases (item 252), apart from case (a) above. It also needs no upper
bound on deg H and no factorization of H. (The groups are lower bounds; disjointness is by construction, so
places outside the list can be ignored.)

### Inputs still used, and their check status

| Input | Source | Checked twice? |
|---|---|---|
| Branch-2 setup: scale equations Phi = Phi' = 0, rank six, the guards, the join and the A1 opposite line (README Secs. 1-9, `interior/README.md` Branch 2) | FINDINGS 231 (quoted: README Secs. 1-9) | yes: `o14_casesplit_a`, `_b`; `o14_branch2_a`, `_b` |
| One-end exclusions leaving only the regular (48,29) curve in branch 2 (Q18) | `interior/end_checks/` | yes: FINDINGS 244 (`o14_qi_D_b`), 248 (`o14_qi_Q18_c` with `o14_qi_D_a`) |
| Case (a): isolated pencil bases, q = 0 | Q18; FINDINGS 234 | yes (FINDINGS 244, 248; 234) |
| Hyperplane degree 123 of the shape map | `last_pair/README.md`, A1 degree | yes: FINDINGS 231 (`o14_branch2_b` exact d_12345 = 123; `o14_branch2_a`) |
| D divisible by v_1^10 v_5^5, deg D_* = 45 | `last_pair/README.md` | yes (FINDINGS 231) and again here [X] |
| Local orders at the 134 boundary places (groups 1-3) | Q19 | yes: FINDINGS 251 (`o14_qi_Q19_b`) and `o14_branch2_a`; recomputed independently here [X] |
| Degree-48 rank-loss orbit (48 places, order >= 10) | Q19 | yes: FINDINGS 251 (exact certificate, `o14_qi_Q19_b`) and `o14_branch2_a` (rerun); here only [M] at two primes |
| 1728 simple points failing the prefix | FINDINGS 231 | yes: `o14_branch2_a`, `_b`; and here at two primes with the lifting argument |
| Necessity of the two opposite-prefix equations, S'_j = B(Jf, t'^j), nonzero Hankel faces | Q20, `end_checks/README.md` | yes: FINDINGS 244 (`o14_qi_D_a`), `o14_branch2_a` |
| Newton polygon theorem, Hensel's lemma, Duval's rational Puiseux expansions | literature | standard |


## Controls (summary)

- Expansions: per-centre and per-base place counts (sum of [K':Q] e = multiplicity times field degree; 29 deg L
  over the whole fibre in mode `all`) asserted at every base; C vanishes on every expansion to the working
  precision; every parametrization primitive; per-base totals T equal the independent modular per-fibre
  accounting of `o14_branch2_b` (computed from global resultants, not from places) at all thirteen fully expanded
  bases, and the exact totals of `o14_qi_Q19_b`.
- Hull bound against exact order: equal at every place computed (69 expanded place records, standing for several
  hundred geometric places; skipped simple centres excluded).
- Projection: about 18,000 coefficients above the degree bound vanish at each prime; value at k = 0 agrees;
  identical layer structure at two primes and with `o14_branch2_b` (another prime and method).
- Prefix test: own-end normal gives a common root equal to the end's F2 double node (positive, 12/12 at each
  prime); perturbed S_7 gives gcd 1 (negative, 12/12); the reflected normal of the same shape gives gcd 1 (12/12).
- Universal polynomials: K is the end polynomial; cofactor orders and discriminant weights as stated.

## Reproduction

Workstation, Julia 1.10, Nemo 0.58 (environment copied from an earlier check), one core per job, memory caps
16-30 GB (peak resident about 1-1.6 GB). In a folder with `remaining.json` (copied from
`cgpt/order14-24/interior/end_checks/`) and the files of `code/`:

- `julia --project=env t_universal.jl remaining.json` (1 minute).
- `julia --project=env places.jl remaining.json BASE MODE 40` for BASE in `k`, `k-1`, `2*k-1`, `2*k-3`, `6*k-5`,
  `3*k-5`, `k-2`, `inf`, `3*k^2-3*k-1`, `6*k^2-15*k+10`, `6*k^2-9*k+1`, `9*k^2-23*k+15`, `18*k^3-39*k^2+25*k-3`
  with MODE `all`, and the four large bases of `boundary-bases.json` with MODE `target1` (`run_chain.sh` runs a
  list). 1 to 25 minutes per base; `python3 summarize.py LOGS...` gives `logs/summary.txt`.
- `julia --project=env hvals.jl remaining.json p omega lo hi out` for p = 65537 (omega = 3) and
  p = 167772161 (omega = 48967582), index ranges covering -1..65535 (about 1 core-hour per prime), then
  `julia --project=env hsolve.jl remaining.json p out1 out2 ...` (3-4 minutes).
- `julia --project=env prefix_control.jl remaining.json p 12`.
