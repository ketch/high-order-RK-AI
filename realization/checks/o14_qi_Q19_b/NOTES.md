# Q19, independent exact check (b): notes

Task: inventory item Q19 (`realization/checks/o14_quoted_inputs/INVENTORY.md`, Section 2 and Section 4 item 5).
Branch 2 of ChatGPT's order-14 / 24-stage case split (FINDINGS 231) needs, on the regular II-beta F2 curve,
characteristic-zero **lower bounds** for (a) the 1,261 additional local orders of `interior/last_pair/README.md`
("A1" sections) and (b) the degree-48 rank-loss orbit with order >= 10 (480). Verdicts: `CHECK.md`.

Independence: no code from `cgpt/` was run or imported. I read `last_pair/README.md` and `interior/checks.log`
(only to compare per-place values afterwards). Reused team material: the exact curve C and shape v of
`realization/checks/o14_branch2_b/jl/regular.jl` (rebuilt there from the README definitions over Q; I used its
output file `regular_polys.txt`, copied to `data/`), and the per-fibre modular table of that check (for comparison
only). Everything else (cofactors, discriminant, end polynomial, Puiseux engine, number-field factorization,
rank-loss certificate, norm control) is my own code in `code/`.

## Notation

- C(k, x) = 0: the regular curve, irreducible, bidegree (48, 29); v = (v_1, ..., v_5): the five shape coordinates,
  bidegree (14, 8) (file `data/regular_polys.txt`, line 1 and lines 2-6).
- Q_2(v) = [v, tv, t^2 v, Jv, tJv, J^2 v] (7 x 6, coefficient rows t^1..t^7, v = sum v_i t^i, J = integration from
  0); m_0, ..., m_6 its signed maximal minors (row j+1 deleted, sign (-1)^j); K = t - 27t^2 + 225t^3 - 825t^4 +
  1485t^5 - 1287t^6 + 429t^7 the end polynomial (checked: B(K, t^j) = 0 for j = 1..6 with B(t^i, t^j) =
  i! j!/(i+j+1)!, K(1) = 1, K'(0) = 1); D(v) = disc_c(sum_i K_{i+1} m_i c^i) (degree 60);
  D_* = D/(v_1^10 v_5^5) (degree 45). Code: `code/universal.jl`.
- A *base* is one of the sixteen irreducible opening polynomials L(k) of `boundary-bases.json` (list in
  `o14_branch2_b/jl/bases.txt`) or k = oo. "Factor n" = index n (from 0) in that list: factor 8 = 6k^2-15k+10,
  9 = 6k^2-9k+1, 11 = 18k^3-39k^2+25k-3, 12 = the first degree-8 polynomial, 14 = the degree-10 polynomial.
- For a place P of the normalization of C: w(P) = (w_1..w_5) the orders of v_i after subtracting their common
  minimum; b(w) = sum over levels h >= 1 with 1 or 5 in I_h = {i : w_i >= h} of e_{I_h} (README e_I table; flag
  charge); ord_P D_* = order of D_* at the normalized shape. For a base, T_L = sum over the geometric places above
  the deg(L) roots of L of ord_P D_*, flag(L) = sum of b(w(P)) over the same places, A_L = T_L - flag(L)
  ("additional order").

## Part 1. The degree-48 rank-loss orbit (480)

Code `code/rank48.jl`, log `logs/rank48.log` (workstation, one core, a few minutes).

1. [X] The second differences of r_i = i(i+1) v_{i+1}/((5-i) v_i) are, after clearing denominators,
   SD1 = n^2 o - 8 m o^2 + 12 m n h and SD2 = o^2 h - 6 n h^2 + 10 n o v ((m,n,o,h,v) = (v_1..v_5)); identity
   checked in the function field Q(v_1..v_5).
2. [M, used only to find candidates] G(k) = gcd(Res_x(C, SD1), Res_x(C, SD2)) modulo 60-bit primes (exact
   univariate resultants at 2,376 values of k, interpolation), CRT and rational reconstruction until stable.
   G has degree 2,004. [X] Its factorization over Q: the base polynomials 3k-5, 6k-5, 2k-3, k-2, k-1, 2k-1, k,
   3k^2-3k-1, 6k^2-9k+1, 6k^2-15k+10, 9k^2-23k+15, the cubic and the degree-10 base, with multiplicities, and one
   **irreducible factor L48 of degree 48, multiplicity one** (coefficients up to 249 bits).
3. [M, used only to find candidates] x = R(k) mod L48 from the linear gcd of C, SD1, SD2 over each residue field
   of L48 modulo p, CRT over the factors, then over primes, rational reconstruction (coefficients up to 5,639 bits).
4. [X] **Certificate** in the number field Q(kappa) = Q[k]/(L48) with r = R(kappa): C(kappa, r) = 0;
   SD1 = SD2 = 0; all seven signed cofactors m_j(v(kappa, r)) = 0; v_1, ..., v_5 all nonzero; dC/dx and dC/dk
   nonzero (smooth point). A wrong reconstruction could only make this step fail.

Why this gives 480 in characteristic zero [P]: L48 is irreducible of degree 48, so the 48 conjugate embeddings
give 48 distinct points (kappa_i, r_i) of C over Q-bar; each is a smooth point, hence one place P_i of the
normalization. At P_i the v_i are units (nonzero values), so the shape needs no normalization and w = 0; every m_j
vanishes at P_i, so ord_{P_i} m_j >= 1 for all j; D is homogeneous of degree 10 in (m_0..m_6), so
ord_{P_i} D >= 10; v_1 v_5 is a unit, so ord_{P_i} D_* >= 10. Total >= 480. The opening value kappa_i is a root of
an irreducible polynomial of degree 48, so it differs from every base (degrees <= 16) and from k = oo: the 48 places
are disjoint from the places counted in Part 2. (Rank <= 5 at these points: all maximal minors vanish.)

## Part 2. Local orders on the sixteen bases and at k = oo

### Method: exact rational Newton-Puiseux expansions

Code: `code/nf.jl` (factorization over a number field: Yun squarefree decomposition and Trager's norm method;
adjoining a root by a primitive element), `code/puiseux.jl` (expansion and leaf evaluation), `code/kseries.jl`
(power series over a number field packed into one rational polynomial), `code/run_base.jl` (driver).

For a base L with root alpha (field K0 = Q(alpha), or K0 = Q and t = 1/k at infinity, with C and v homogenized
to degrees 48 and 14 in k):

1. Centres: the irreducible factors g of C(alpha, X) over K0 with multiplicities mu, and X = oo with multiplicity
   29 - deg C(alpha, X) (chart y = 1/x, C and v homogenized to degrees 29 and 8 in x).
2. A simple centre (mu = 1) at which, in the field K0[X]/(g), the shape is not zero, v_1 v_5 != 0 and D != 0
   contributes order 0 and flag charge 0 (smooth point, one place per root, normalized shape = value there). It is
   recorded and skipped.
3. Every other centre r (adjoined: K1 = K0(r)) is expanded with Duval's rational substitution. At a cluster of
   mu roots y -> 0 of f(s, y): lower Newton hull of the points (ord_s f_j, j), j <= mu; for each edge (weights
   q for s, p for y, coprime) the edge polynomial Phi is factored over the current field; for each irreducible
   factor psi (multiplicity m) with root xi in K' = K(xi) put s = xi^v s'^q, y = xi^u s'^p (1 + y'),
   u q - v p = 1, divide by the edge power of s'; the new cluster at y' = 0 has exactly m roots (asserted). A leaf
   is a cluster with m = 1; there y(s) is the unique power-series root (implicit function theorem), computed by
   Newton iteration and verified: f(s, y(s)) = 0 modulo s^P.
4. At a leaf the composite map is t = lambda s^N, x = X(s) over K'. Since every step has gcd(p, q) = 1 and
   xi != 0, the parametrization is primitive, s is a uniformizer of the place, N is its ramification index, and
   the [K':Q] embeddings of K' give [K':Q] distinct geometric places (different roots xi give different limits
   y^q/s^p). Each leaf therefore stands for weight = [K':Q] geometric places, each carrying N of the
   29 deg(L) roots. **Check (asserted for every base): sum over leaves of weight * N, plus deg(g) * deg(L) for the
   skipped simple centres, equals 29 deg(L).**
5. Orders at a leaf: V_i(s) = v_i(t(s), X(s)) as series; w = min ord V_i (exact: every V_i must be nonzero below
   the precision); v' = V / s^w; the cofactors m_j(v'), the sextic coefficients K_{i+1} m_i and D(v') as series;
   ord_P D_* = ord D(v') - 10 ord v'_1 - 5 ord v'_5; w(P) = (ord v'_i); b(w(P)) from the README table.
   Precision is doubled (32, 64, ... up to 300) until every order is determined; every reported leaf order is
   exact (no leaf ended at the precision limit; the logs say "all orders exact at working precision").

Why these are characteristic-zero lower bounds (in fact exact values) [P]:
- All arithmetic is exact over Q or a number field; no reduction modulo a prime and no floating point.
- Precision bookkeeping: if f is known modulo s^B, after a step it is known modulo s'^(qB - c) (c = edge
  value); the edge data only use coefficients below the order of f(s, 0), which is checked to be < B; the leaf root
  is determined modulo s^P for P <= B (Hensel); X is then known modulo s^(P + ord of the y-coefficient), and every
  polynomial in v' modulo s^(that - w). An order read below the known precision is exact; an order >= the
  precision would only be a lower bound (did not occur).
- ord_P D_* is computed on the normalized shape at a uniformizer, which is the definition used in the count.
  Since each value is exact, both T_L >= (value) and A_L = T_L - flag(L) >= (value) hold, with flag(L) computed
  from the exact w(P).

### Results (`logs/summary.txt`, built by `code/summarize.py` from `logs/bases/*.log`)

All orders below are exact (read below the known precision). T = sum of ord_P D_* over the geometric places above
the base, flag = sum of b(w(P)), add = T - flag. README = `last_pair/README.md` table; [M] = `o14_branch2_b` per-fibre
table at 65537 and 1000003.

| Base | T | flag | add | README | [M] | places with v_1 v_5 units (geometric) |
|---|---:|---:|---:|---:|---:|---|
| k = 0 | 728 | 480 | 248 | 248 | 728/480/248 | none |
| k = 1 | 146 | 0 | 146 | 146 | 146/0/146 | 4 rank loss, 8 repeated scale only at c = 0, 9 no repeated scale (+ skipped simple centre) |
| k = 1/2 | 243 | 243 | 0 | 0 | same | none (+ skipped simple centre) |
| k = 3/2 | 195 | 139 | 56 | 56 | same | 12 no repeated scale (+ skipped) |
| k = 5/6 | 0 | 0 | 0 | 0 | same | 7 no repeated scale (+ two skipped centres) |
| k = 5/3 | 210 | 130 | 80 | 80 | same | none (+ skipped) |
| k = 2 | 304 | 210 | 94 | 94 | same | none (+ skipped) |
| k = oo | 65 | 36 | 29 | 29 | same | 5 no repeated scale (+ skipped) |
| 3k^2-3k-1 | 486 | 486 | 0 | 0 | same | none (+ skipped) |
| 6k^2-15k+10 (factor 8) | 270 | 38 | 232 | 232 | same | 6 rank loss, 12 no repeated scale (+ skipped) |
| 6k^2-9k+1 (factor 9) | 320 | 304 | 16 | 16 | same | none (+ skipped) |
| 9k^2-23k+15 | 0 | 0 | 0 | 0 | same | 28 no repeated scale (+ skipped) |
| cubic (factor 11) | 120 | 0 | 120 | 120 | same | 6 rank loss, 21 no repeated scale (+ two skipped centres) |
| factor 12 (degree 8), targeted | >= 40 | 0 | >= 40 | 40 | 40/0/40 | (targeted) |
| factor 14 (degree 10), targeted | >= 200 | 0 | >= 200 | 200 | 200/0/200 | (targeted; the 10 charged places are rank loss) |
| **sum** | **3,327** | **2,066** | **1,261** | 1,261 | | |

"Skipped" = simple centres where the shape is nonzero, v_1 v_5 != 0 and D != 0 (order 0, charge 0, no repeated
scale). Places with an outer coordinate zero are not admissible ends. No base has a place with v_1, v_5 units, rank
six and a repeated nonzero scale; at k = 1 (an excluded opening anyway) eight places have the repeated scale 0
(the README's quartic-touch places).

Per-place structure (from the logs), for comparison with the README's description:

- k = 0: centre x = 5/4 (multiplicity 13): extras 10, 10, 8 at three rational places and 3 x (2 conjugates x 10);
  a degree-4 direction with extra 0. Centre x = 0 (multiplicity 16): a ramified place (e = 2, w = (4,2,0,0,0))
  with extra 20, three conjugate pairs with 10 each, eight conjugates with 10 each. Total 248.
- k = 1: two conjugate places with ord D_* = 30 at x = 1, two with 30 at x = 0, eight places with 2 (the quartic
  touch), one place at x = oo with 10 (w = (0,0,0,0,4)). Total 60 + 60 + 16 + 10 = 146.
- k = 3/2: 10 + 16 + 10 + 2 x 10 = 56. k = 5/3: 40 + 10 + 10 + 2 x 10 = 80. k = 2: 8 + 58 + 8 + 2 x 10 = 94.
- k = oo: 10 (e = 2) + 1 + 10 (e = 2) + 5 + 3 x 1 = 29.
- factor 8: 2 x 10 (x simple centre with v_1 = 0), 4 x 30 (slope 1/3, e = 3), 2 x 20 and 2 x 10 (slope 1/2, e = 2),
  2 x 1, 2 x 5, 2 x 10 at x = oo. Total 232.
- factor 9: 8 places with w = (1,0,2,2,2), ord D_* = 40, flag 38, extra 2: total 16 (the README's quadratic contact).
- factor 11: 6 places (e = 2), rank loss, ord D_* = 20: total 120 (the README's Newton cluster).
- factor 12: 8 places (simple centre with v_5 = 0, w = (0,0,0,0,1)), ord D_* = 5: total 40.
- factor 14: 10 places (e = 2, rank loss, all cofactors of order 2), ord D_* = 20: total 200 (the README's tangent
  gcd).

### Why the targeted runs suffice

At factors 12 and 14 only the centres where v_1 = 0 or v_5 = 0 (computed as gcd(C(alpha,X), v_1(alpha,X)) and
gcd(C(alpha,X), v_5(alpha,X)) over Q(alpha)) were expanded, and at factor 14 the quadratic tangent direction of the
multiplicity-4 centre was not expanded (its 20 geometric roots are recorded as skipped). This gives a lower bound for
A_L because ord_P D_* - b(w(P)) >= 0 at every place [Q: README "A1. Orders on the coordinate boundary", the e_I
superadditivity argument; re-derived in `o14_branch2_a` (F4) and checked in `o14_branch2_b`].

## Controls

See CHECK.md. The strongest one is the norm control (`code/norms.jl`, `logs/bases/norms2.log`): the exact norms
R_i(k) = Res_x(C, v_i) (formal x-degrees 29 and 8; binary k-degree 790) over Q; for every fully enumerated base
and every i, the place sum of ord_P v_i equals deg(L) times the L-adic order of R_i (k = oo: 790 - deg R_i). This
tests the centres, the Newton-Puiseux tree, the weights, the charts at x = oo and k = oo, and the series evaluation
against an independent global exact object.

## Reproduction

Workstation, Julia 1.10 with Nemo (environment copied from `o14_branch2_b`), one core per job, memory cap 32 GB.
In a work folder containing `regular_polys.txt` and the files of `code/`:

- `julia --project=env rank48.jl regular_polys.txt` (a few minutes; log `logs/rank48.log`).
- `julia --project=env norms.jl regular_polys.txt` (30 s, 1.4 GB).
- `julia --project=env run_base.jl regular_polys.txt BASE 300 300` for BASE in 0, 1, 1/2, 3/2, 5/6, 5/3, 2, inf,
  3*k^2-3*k-1, 6*k^2-15*k+10, 6*k^2-9*k+1, 9*k^2-23*k+15, 18*k^3-39*k^2+25*k-3 (15 s to 35 min each, < 1.1 GB;
  `chain.sh` runs several in sequence).
- `julia --project=env targeted.jl regular_polys.txt POLY 300 300` for factor 12, and
  `PUISEUX_MAXFIELD=10 julia --project=env targeted.jl regular_polys.txt POLY 60 60` for factor 14 (30 s and
  2.5 min).
- `python3 code/summarize.py logs/bases/norms2.log logs/bases/*.log` gives `logs/summary.txt`.

Code versions: the runs in `logs/bases/` used `puiseux.jl` and `nf.jl` as in `code/` up to two later additions that
do not change results (optional progress output and the optional `PUISEUX_MAXFIELD` skip, used only for factor 14)
and, for the earlier runs, the primitive-element step of `extend` by a gcd instead of linear algebra; the factor-9
base was rerun with the final code with identical output (`logs/run1/regress_factor9_new_extend.log`).

`launch.sh` is the detached, pinned, memory-capped launcher used on the workstation. Total CPU time of the
successful runs: about 1.5 core-hours; about 12 further core-hours went into full runs at the degree-8, 10 and 16
bases that were stopped (generic gcds over number fields too slow).

## Open

- Bases 13 and 15 (A_L = 0) and the non-v_1 v_5 centres of bases 12 and 14 were not expanded; hence the README's
  fixed-fibre exclusion is checked here only at the other twelve finite bases (and at k = oo). Doing it at 12-15
  needs a faster gcd/factorization of C(alpha, X) over fields of degree 8-16 (for example a modular gcd verified by
  exact division) or a modular nonvanishing certificate for the simple centres.
