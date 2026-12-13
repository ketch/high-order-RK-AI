# Check D_a: quoted inputs Q18-Q22 of the order-14 / 24-stage exclusion (branch 2 and the A2 central curve)

Task: `realization/checks/o14_quoted_inputs/INVENTORY.md`, Section 2 items Q18-Q22, Section 3 "Task D". Sources
(read-only): `cgpt/order14-24/interior/README.md`, `interior/end_checks/README.md`, `interior/last_pair/README.md`,
parent `README.md` Section 6. No code from `cgpt/` was run or imported (ChatGPT's `prefix.py` was read once to see
which extra row the A1 F2 opening test uses; my implementation is my own). Reused as data (the chart
decompositions confirmed in FINDINGS 234): `realization/checks/o14_a2_endcharts_b/data/chart*_F*.json` (openings h, q
and flag minors A_i + lam B_i of all 20 charts), `.../specs/*.json` (rational families and chart curves),
`.../exact_sets.json` (finite base sets); `realization/checks/o14_a2_endcharts_b2/specs/chart{1,2,3}.json`
(compact coordinates of the three compact curves) and its point/pencil specs. `realization/checks/o14_qi_D_b/` was
not read.

Labels: [P] argument written here, [X] exact computation (over Q or a number field; a place argument counts as [X]
when every step is exact or a residue computation justified by the lifting argument of Section 2.2), [M] modulo a
prime, [N] numerical, [Q] quoted (location given), [R] rerun of someone else's code (none here).

Workstation code in `code/jl/` (Julia 1.10, Nemo; environment copied from the A2 checks), small Python helpers in
`code/`. Logs in `logs/`. Home paths in logs are written as `~/`.

## 1. Q21: the A2 hyperplane degrees d_f = d_g <= 125

### 1.1 Construction [X]
`code/central.py` builds the eight central forms from the definitions (interior/README.md, Branch 3): pair
L f, L x f, L J f, L x^2 f, L x J f, J^2 f, x J^2 f, J^3 f with g, L = x - w, B(x^i, x'^j) = i! j!/(i+j+1)!.
Control: for f = x^j (j = 1..5) the 8 x 5 matrix in g has a one-dimensional kernel independent of w, e.g.
(1, -14, 56, -84, 42) for j = 1 (the constant sections; same vectors as `o14_a2_quartic_b2`).

`code/q21_hyper.py` builds M(w, h) = sum_j h_j M_j(w) (70 x 70): row S (4 of the 8 forms) is
det[A_S(f); h] = sum_j h_j (-1)^j det(A_S without g-column j), a quartic in f, written in the 70 quartic monomials.
A central pair on the hyperplane h.g = 0 (g != 0) makes [A_S(f); h] g = 0, so every row vanishes on the quartic
evaluation vector of f [P].

### 1.2 Degree bound 175 [P, X]
Each of the five w-dependent forms (degree 1 in w) occurs in C(7,3) = 35 of the 70 row subsets, the other three
forms have degree 0; the row degree is at most the number of w-dependent forms in the subset, so
deg_w det M(w, h) <= 5 * 35 = 175. The program confirms the row-degree sum 175.

### 1.3 Kernel chains at w = 0, 1 [X] (`logs/q21.log`)
Expand the five coefficient matrices M_j(w) in powers of (w - w0), stack the constant terms (350 x 70), take the
exact rational kernel (verified against all 350 rows), replace the columns at the kernel's free coordinates by the
kernel vectors (a constant change of columns of determinant 1), divide those columns by (w - w0), repeat.
Results: w0 = 0: kernel dimensions (9, 8, 6, 4, 2, 1), total 30; w0 = 1: (7, 6, 4, 2, 1), total 20; identical to the
README. Because the column operations are constant and common to all h, w^30 (w-1)^20 divides det M(w, h) in
Q[h][w] [P]. Nondegeneracy: M(2, h) has rank 70 over Q for two random integer h, so det M(w, h) is not identically
zero [X].

### 1.4 The bound d_g <= 175 - 30 - 20 = 125 [P]
Re-derived: for a general h the hyperplane {h.g = 0} meets the residual central curve (its closure over the w-line)
in d_g distinct points, none above w in {0, 1, oo} (finitely many points to avoid) and none on the ten constant
sections (h.g = h_j != 0 at (f_d, x'^j); h.f_d-type conditions at the interchanged pairs are proper conditions on h).
Distinct points have distinct w: pairs of distinct points over one w form at most a one-dimensional family, and
containing two given distinct g imposes two independent linear conditions on h; pairs with the same (w, g) and
different f are finitely many because on every generic sheet the f-matrix at fixed (w, g) has rank four (README
argument via the corank-one degree-40 place; consistent with Section 2.3 below, where the residual factor is
irreducible of degree 40 over Q(w)). Each such point is a root of det M(w, h) other than 0, 1, so
d_g <= 175 - 30 - 20 = 125. Reflection (interchanging the roles of f and g, w <-> 1 - w) gives d_f <= 125.
Not redone: the equality d_f = d_g = 125 (uses the degree-250 sections); only the upper bound is quoted downstream.

## 2. Q22: the A2 central curve

`code/jl/central.jl` builds D(w, s) (126 x 126 over Q[w, s]) from the eight central forms and a ninth form L + s N
with my own random integer 5 x 5 arrays (seed 20261213; printed in `logs/q22.log`): rows are the 126 5 x 5 minors
(in g) of the 9 x 5 matrix, written as quintics in f. 56 rows do not involve s; w-degrees <= 5; row-degree sums 350.

### 2.1 Finite fibres over w != 0, 1 [X] (`code/jl/q22.jl`, `logs/q22.log`)
D_L(w) = D(w, 0) (ninth form L) and D_N(w) (ninth form N).
- Lower bound: constant kernel chains (as in 1.3) give dimensions (16, 14, 10, 6, 3, 1) at w0 = 0 and at w0 = 1, for
  both matrices: w^50 (w-1)^50 divides det D_L and det D_N exactly.
- Upper bound: modulo p = 1,000,003 and p = 2^31 - 1 (351 evaluations, interpolation) both determinants have full
  degree 350 and their gcd is exactly x^50 (x-1)^50.
- [P] Let G be the primitive gcd over Z of det D_L, det D_N. Since det D_L keeps degree 350 modulo p, p does not
  divide lc(G) and G mod p divides the modular gcd, so deg G <= 100; with the exact lower bound,
  G = w^50 (w-1)^50. So for every w0 != 0, 1 one of the two ninth forms has nonzero determinant, the fibre of the
  eight central forms misses an ample divisor, and is finite.
This is a different computation from `o14_a2_quartic_b2` (exact interpolation over Z with random forms); the
README's (L, N) are not used.

### 2.2 The ten constant sections and their multiplicities [X]
- Lower bounds over Q(w) (`code/q22_jets.py`, `logs/q22_jets.log`): at each of the ten constant pairs
  (x^j, g_j) and (f'_j, x'^j) (j = 1..5; all w-independent, checked symbolically) put
  s0 = -L(f0,g0)/N(f0,g0) and solve the nine bilinear equations order by order in e = s - s0 over Q(w), every
  order checked exactly. They hold modulo e^j at the j-th pair of each orientation (and fail at the next order).
  [P] By the adjugate argument (a nonzero g(e) makes every 5 x 5 minor vanish mod e^j; the quintic monomial vector
  of f(e) has a unit entry), det D(w, s0 + e) = 0 mod e^j, so s0 is a root of multiplicity >= j over Q(w).
- Upper bounds and the residual factor (`logs/q22.log`): P(w0, s) = det D(w0, s) computed exactly at w0 = 3/7 and
  w0 = 2/3 (72 rational determinants, interpolation, one check value): degree 70 in s, ten rational roots with
  multiplicities 1,1,2,2,3,3,4,4,5,5 (exactly the ten s0 above) and one irreducible factor of degree 40.
- [P] Multiplicity at a specialization bounds the generic multiplicity from above, so the generic multiplicities
  are exactly 1, 1, 2, 2, ..., 5, 5 (total 30). The s-degree is 70 at w0 (so generically, the degree-70 coefficient
  being det D_N); hence the residual (moving) factor has degree exactly 40 over Q(w), and it is irreducible over
  Q(w) because its specialization at w0 = 3/7 has full degree 40 and is irreducible over Q (Gauss).

### 2.3 Consequences [P]
With Poisson's product formula (the resultant of the eight central forms and L + s N is, up to a factor, the
product of (L + s N) over the 70 fibre points with multiplicity, when the fibre is finite), the generic fibre of the
eight central forms consists of the ten constant points with local lengths 1..5 (each orientation) and 40 further
points (moving degree 40). The README's argument for "at most 40 admissible geometric central pairs over every
w0 != 0, 1" (closure over Q[w, 1/(w(w-1))] proper and quasi-finite by 2.1, hence finite; the reduced residual
component torsion-free, hence finite free of rank <= 40 over the principal ideal domain; constant sections carry an
inadmissible outer coefficient) was read and is correct as stated.

## 3. Q20 (by hand)

See `q20_hand.md`: necessity of the degree-7 and degree-12 prefix polynomials and their degree bounds; the A1 join
row; the generic-valuation identity for d_I with the m_I inversion; the Sylvester corank argument; the identity
u_1 = -56 (6 Phi - c Phi') (first row of the inverse pairing confirmed exactly, `logs/pinv_row1.log`).

## 4. Q18: branch-2 one-end exclusions with my own branch-2 test

### 4.1 The branch-2 test (`code/jl/branch2.jl`) [P, X]
For a shape f: Q(f) = [f, tf, t^2 f, 60 Jf, 60 tJf, 420 J^2 f] (7 x 6; constant column scalings),
M_j = (-1)^(j-1) det(Q without row j), Phi(c) = sum K_j M_j c^(j-1). A1 requires a repeated scale (Q20, item 5).
The homogeneous scale discriminant is computed as Res_{5,5}(dPhi/dc, dPhi/dc0) of the two partial derivatives of
the binary sextic (a nonzero constant times the discriminant; no division). At a repeated scale c:
psi_j = M_j c^(j-1), u = PAIR^{-1} psi (6 x 6 pairing B(x^j, x'^i)), u_1 = 0 is asserted, and the partner is
g = du/dx' (coefficients 2u_2, ..., 6u_6). The eight opening tests on v = g (parent README Section 6), written as
rank conditions that do not need a pivot choice: base: rank[v, tv, Jv, h, th, Jh (, J^2 q in beta)] <= 5 (all
6 x 6 minors); F4: rank[v, tv, Jv, Jh] <= 3 (4 x 4 minors); F2: rank[v, tv, Jv, h, th] <= 4 (5 x 5 minors) and
B(J^2 h, J f_phys) = 0 (the A1 opposite generator J f; f_phys,i = f_i c^(5-i)); II: the stage-seven equation
(c0^2 c^5 v(Y) - Y^3(6Y^2c0^2 - 15YY0cc0 + 10c^2Y0^2) v(c)) / (c Y (Y c0 - c Y0)) (exact division). All nodes are
binary projective coordinates, so the equations are multihomogeneous; an opening is excluded when its Macaulay
matrix at some multidegree D has full column rank (then no common zero in P^1 x P^1 x P^1 over the algebraic
closure). These rank conditions are equivalent to the README's projected-vector conditions when v, tv, Jv are
independent and are necessary in general.

Controls (`code/jl/test_prefix.jl`, `logs/test_prefix.log`) [M]: for planted nodes (three trials modulo 1009) and
v = h of the planted opening, the planted opening is never excluded (I-alpha, I-beta, II-beta, F2 with an "other"
polynomial adjusted to satisfy the extra row, and F4); random v are excluded by all eight, also over F_(p^2).

### 4.2 Lifting [P]
Let L be an irreducible factor over Q of a projection R(k) whose roots contain the base coordinate of every
candidate on the component. Take p not dividing lc(L), a simple root k0 of L mod p and (for curves) lc_u C(k0) != 0
mod p. By Galois conjugation (all equations are rational) a candidate over L may be assumed to have k = kappa in
Z_p reducing to k0; then u is integral and reduces to a root u0 of C(k0, .) (every root is tested, one per
F_p-irreducible factor). If f(k0,u0) != 0 it is the reduction of the projective shape; if moreover the reduced
M_j are not all zero, Phi reduces to a nonzero sextic and a characteristic-zero repeated root reduces to a residue
root of multiplicity >= 2 (multiplicities only merge), which is finite and nonzero unless the residue sextic has a
repeated root at 0 or infinity (then the point is reported as degenerate). The partner computed from the residue
repeated root is the reduction of the characteristic-zero partner (PAIR^{-1} is p-integral for p > 13, and the
reduced psi is nonzero), and the reduced opening systems, homogenized with fixed multidegrees, vanish at the
reduction of any characteristic-zero node point. Hence: no residue repeated scale, or all eight openings excluded
at every residue repeated scale, excludes the whole orbit over L. Degenerate residue points (zero shape, rank
loss, repeated root at 0 or infinity) are resolved exactly (4.3) or by another place.

Exact resolution of degenerate residue points [P, X]: over K = Q[k]/L compute E = lcm(gcd(C, f_1..f_5),
gcd(C, M_1..M_7), gcd(C, f_1 f_5)) in K[u]; if the residue factor of C(k0, .) at u0 (multiplicity m) occurs in the
reduction of E with the same multiplicity m, then every characteristic-zero root of C over k = kappa reducing to u0
is a root of E (E divides C; multiplicities of roots reducing to u0 add up), i.e. a zero shape (base point, treated
in the original chart coordinates), a rank-loss point or a point with f_1 f_5 = 0 (chart guard).

### 4.3 The three compact curves (`code/jl/r2eval.jl`, `r2factor.jl`, `place2.jl`) [X]
Compact coordinates (k, u) of `o14_a2_endcharts_b2` (birational to the chart curves, checked there): shape f(k,u)
of bidegree (4,2), curve C(k,u) of bidegree (11,7). Projection R2(k) = Res_u^(7,120)(C, Disc), Disc the homogeneous
scale discriminant (bidegree <= (240,120): M_j <= (24,12), Disc of degree 10 in them). Degree bound
7*240 + 11*120 = 3000. Exact integer values at k0 = -1500..1506 (3007 values), exact interpolation over Q from the
first 3001, checked at the other six (`logs/r2factor{1,2,3}.log`), FLINT factorization over Q.

| Chart | deg R2 | irreducible factors (multiplicity) |
|---|---:|---|
| 1 I-beta F2 | 2,585 | 4k-7 (90), k-2 (90), 2k-5 (96), 2k-1 (306), k (328), k-1 (808), 2k^2-6k+5 (10), 14k^2-30k+19 (10), 6k^2-10k+1 (70), 2k^2-2k-1 (96), degree 15 (10), **degree 345 (1)** |
| 2 II-alpha F2 | 2,585 | k-1 (28), 3k-5 (90), 2k-3 (90), k-2 (96), 2k-1 (96), k (328), 42k^2-79k+39 (10), 6k^2-9k+1 (70), 3k^2-3k-1 (96), 6k^2-15k+10 (220), 18k^3-39k^2+25k-3 (200), degree 12 (10), **degree 345 (1)** |
| 3 II-beta F4 | 2,765 | 6k-5 (10), 3k-5 (90), 2k-3 (90), k-2 (96), 2k-1 (96), 2k+1 (180), k (328), k-1 (480), 6k^2-15k+10 (10), 6k^2-9k+1 (70), 3k^2-3k-1 (96), 18k^3-39k^2+25k-3 (200), degree 10 (10), **degree 343 (1)** |

The README's degree-345 (I-beta F2, with a degree-15 factor of multiplicity ten), 345 and 343 (with intermediate
degrees 12 and 10) are reproduced.

Place tests (`logs/place2_chart*.log` for the main factors, `logs/place2b_chart*.log` with exact degenerate
resolution): the three main factors are excluded at a degree-one place (p > 10^5): every residue point either has
no repeated residue scale or its partner fails all eight openings. Every other factor is settled at a degree-one
place where each residue point either has no repeated scale or is exactly degenerate (NOTES 4.2: rank loss, zero
shape, or f_1 f_5 = 0, with matching multiplicities), except chart 2's k - 1 (repeated residue scale at c = 0 at
every place tried), which is the II chart guard k != 1 [Q, interior/README.md "k != 0, 1 in II"].
Zero-shape (base) points are treated in chart coordinates (4.4).

### 4.4 Base points of the compact shapes and the remaining points (`code/jl/pt2.jl`, `cpts2.jl`) [X]
Specs of `o14_a2_endcharts_b2` (minimal polynomial, a(theta), b(theta), h, q) and of `o14_a2_endcharts_b`.
- chart 1 (I-beta F2): k = 1: only the point (1, 0) (multiplicity 7 at the residue), chart guard d = 0 [Q];
  k = 1/2: (1/2, 0) guard; (1/2, -1): all B_i = 0 and some A_i != 0 exactly, so only q (lam = oo, q_5 = 0)
  satisfies the flag: excluded.
- chart 2 (II-alpha F2): 6k^2-15k+10: h_1 = 0 identically and q_1 = -24 a^2 (a-1)^3 (6a^2-15a+10) (sympy, exact),
  so f_1 = 0 on it: excluded. 18k^3-39k^2+25k-3: at a degree-one place every residue point of the chart curve is
  simple, has a consistent flag with a nonzero residue B_i, and has no repeated residue scale: excluded.
- chart 3 (II-beta F4): the cubic's double points: x = 1/2 is a free F4 pencil whose scale discriminant in lam is a
  nonzero constant (exact over the cubic field; lam = oo gives q with q_5 = 0); x = (36k^2-63k+45)/17: the flag
  determines lam and the shape has rank below six (exact). k = -1/2 and the cubic's simple points: the run was
  stopped unfinished (**open**).
- Leftover rational points of the families: (-1/2, -3/5) (chart 1 F4) and (-1/3, -320/1701) (chart 2 F4): lam from
  the flag, gcd(Phi, Phi') = 1 over Q.

### 4.5 Rational families (`code/jl/fam2.jl`, `logs/fam2_*.log`) [X]
Shape on the family exactly over Q[x] (x the free coordinate after substituting the linear curve), exact scale
discriminant, factorization, each factor: exact rank loss (divides all M_j), exact f_1 f_5 = 0, chart guard, or a
place test. Main factors: I-alpha F4 b = 0: degree 7; I-alpha F2 (7,4) (parametrized by s as in the A2 check):
degree 42; I-beta F4 x = 1/2: degree 8; I-beta F4 (3,1): degree 34; II-alpha F4 (7,1): degree 40; all excluded at a
degree-one place (all eight openings fail at the unique residue repeated scale). Factors with a repeated residue
root at c = 0 are the guard values: s = 12 in the (7,4) family maps to a = 0 (numerator of a(s) vanishes), x = 0 in
the b = 0 family is a = 0, x = 1 in the (7,1) family is k = 1. Factors with a repeated residue root at infinity
divide f_1 f_5 exactly.

### 4.6 Exceptional charts 4-9 (`code/jl/exc2x.jl`, `logs/exc2x.log`) [X]
All 34 prime components of the finite base sets (flag and pencil sets of `exact_sets.json`), exactly over their
number fields (absolute primitive element; degrees 1 to 28): flag sets with a nonzero B_i: gcd(Phi, Phi') = 1 (no
repeated scale) or f_1 f_5 = 0; flag sets with all B_i = 0 and some A_i != 0: only q (q_5 = 0); pencil points: the
candidates gcd(Disc(lam), tail(lam)) (degree 2) consist exactly of f_1 f_5 = 0 roots. A residue-field version
(`exc2.jl`, `logs/exc2.log`) agrees where it applies.

### 4.7 Pencils of the ordinary charts (`code/jl/pt2.jl`, `logs/pt2.log`) [X]
II-alpha F2 cubic point set (free pencil), II-beta F2 isolated bases of degrees 3 and 10 (free pencils) and 2
(tail of degree 5): exact over the base field, every root of Disc(lam) (resp. of gcd(Disc, tail)) is a rank-loss
root (common factor of degree 5 of the M_j) or a root of f_1 f_5; lam = oo gives q with q_5 = 0.

### 4.8 Common-quartic component of ordinary II-beta F2 in A1 (`code/jl/cq2a.jl`, `cq2b.jl`, `cq2c.jl`, `cq2d.jl`)
[X] Set-up (`logs/cq2a.log`): E(k,x) (the (3,3) cubic of end_checks/README.md) is irreducible; all 3 x 3 minors of
[h, q, q_*] are divisible by E (q_* = t(t-1)(t-k)(t-x) lies in the opening plane on E), so every quintic of the
component is (t - z) q_*; f_1 = kxz, f_5 = 1. The tail det[Q(f), J^2 q] (q the chart quartic) factors as
k^2 x^2 z^2 T3 with T3 irreducible of degrees (10, 8, 3) in (k, x, z).
[X] Projection: R(k) = Res_x^(3,565)(E, G), G = Res_z^(3,50)(T3, Disc/z^10); degree bound 3,690 (Disc <= 55 in each
variable, see the header of `cq2b.jl`). Exact values at 3,699 integers, each as lc^565 times a norm from
Q[x]/e(x) over the factors e of E(k0, .), with Disc(z) interpolated over the number field at 56 points (two
independent inner implementations agree at k0 = 2, 3, 4); interpolation from 3,691 values, checked at 8 more
(`logs/cq_factor.log`): degree 3,150 =
(2k-3)^100 k^590 (k-1)^822 (k^2-3k+1)^10 (18k^2-37k+20)^50 (6k^2-15k+10)^100 (9k^2-23k+15)^100
(18k^3-39k^2+25k-3)^60 L_42^10 L_518. The README's L_518, L_42^10, k^2-3k+1 and the cubic are reproduced (my
projection keeps the factors from x = 0, z = 0 and the chart quartic, hence the other powers).
[X] Place tests (`logs/cq2c_main.log`): L_518 excluded at (p, k0) = (100043, 26841): exactly one residue triple
(x, z, c) has a repeated scale, and its partner fails all eight openings (the README reports one residual triple
at its own place). L_42: at six places every residue point has no repeated scale except exactly one simple residue
point with rank loss. The exact identification of that point over Q[k]/L_42 (`cq2d.jl`) was started and stopped
unfinished, so L_42 is **not settled** here.
[X] Small factors (`logs/cq2c_*_*.log`, exact special points `logs/cq2e.log`): at every place tried, all residue
points have no repeated scale except special x-points, which `cq2e.jl` identifies exactly over the base field:
- k^2 - 3k + 1: at x = kappa + 1 the leading z-coefficient of the tail vanishes; the remaining quadratic tail and
  the scale discriminant are coprime over the field: **excluded**.
- 18k^2 - 37k + 20 = 0 (with E(k, 0) = k(18k^2 - 37k + 20)): the repeated-at-infinity residue points are at x = 0
  (f_1 = kxz = 0, guard); one further residue point has rank loss; its exact identification (as for L_42) was
  **not completed**.
- 2k - 3 (x = 2), 9k^2 - 23k + 15 (x = 5 - 3k) and 18k^3 - 39k^2 + 25k - 3 (x = 1/2): the tail vanishes identically in z
  at these (k, x); the scale discriminant in z (degree 45, 45, 40) has no rank-loss or f_1 f_5 part. The first two
  are exactly the exceptional II-beta openings e = p = 0 of interior/README.md ((3/2, 2) and (k, 5 - 3k)), which the
  ordinary beta chart excludes by its cofactor-rank condition and which are treated in charts 4-9 (excluded in 4.6);
  x = 1/2 is the coincidence X = c/2 of the beta node with the node c/2 of q (a slice of the chart). These three
  rest on the quoted chart guards [Q]; my computation does not exclude them by the branch-2 test.
- k, k - 1, 6k^2 - 15k + 10: II opening guards [Q].
- L_42: the exact rank-loss identification (`cq2d.jl`, resultants over the degree-42 field) did not finish in this
  session; see CHECK.md.

## 5. Q19

Not completed. `code/jl/rank48.jl` (exact Res_x of the two second differences on the regular curve, then exact
verification of rank loss over Q[k]/L_48) ran about 50 minutes without output and was stopped. The local lower
bounds behind the 1,261 were not attempted (an exact characteristic-zero method would need either per-branch
Puiseux/blow-up computations over the number fields or the base-adic orders of the full projected discriminant over
Q; neither fit this session).
