# Checker B2: A2 one-end charts, order 14 with 24 stages (linear problems): the three compact curves and the pencils

Claim checked (`cgpt/order14-24/README.md` Section 10.3; `interior/end_checks/README.md`, "Compact curves" and
"Ordinary II-beta F2"; checklist `bb/round7/a2.md`): in case A2 the one-end systems on

- ordinary I-beta F2 (chart 1), main curve of bidegree (27,7) in the chart coordinates (a,b) = (x,d),
- ordinary II-alpha F2 (chart 2), main curve (48,7) in (a,b) = (k,b), and the free pencil over the cubic point set,
- ordinary II-beta F4 (chart 3), main curve (11,7) in (a,b) = (k,x),

have no admissible solution over a field of characteristic zero, and the isolated pencil bases of ordinary II-beta F2
(degrees 2, 10, 3) are excluded.

This completes the previous check B (`realization/checks/o14_a2_endcharts_b/`, "previous checker" below), which
left these items with modular evidence only. Labels: [P] argument written here, [X] exact computation (over Q or a
number field, or a place argument whose every step is exact or a residue computation justified in Section 4),
[M] modulo a prime only, [N] numerical, [Q] quoted (location given).

**Independence.** No code from `cgpt/` was run or imported, and the README's scripts were not read. I used the
previous checker's `a2lib.py` (opening construction, definitions only), its modular engine `jl/engine.jl` (copied
unchanged to `jl/engine.jl` here: shape level `Qmat`, `signedM`, `cramerE`, `fres`, and `fiber_check`), its chart
curves (`specs/chart*_..json`, term lists) and the point sets of its Singular decompositions (pencil bases). The
compact coordinates were derived from the README's description of the flag identity (README "Three further
exclusions for branch 2", "The three compact curves in branch 3"); the bidegrees and main degrees quoted there were
compared only after my computations. Checker A's folder was not read.

## 1. The one-end system (as in the previous check)

Unknowns: chart point (a,b), pencil coordinate lam (f = h + lam q), physical scale c, physical common node w.
Equations: flag (F2: 5x5 minors of [h, q, t h, t q, J f]; F4: 3x3 minors of [h, q, t f']), tail det[Q(f), J^2 q] = 0
with Q(f) = [f, t f, t^2 f, J f, t J f, J^2 f], scale Phi(c) = sum_j K_j M_j c^(j-1) = 0 (M_j signed maximal minors),
the 21 node minors of [(ct-w) f, t (ct-w) f, (ct-w) J f, J^2 f, K(ct)/c], and the division D'(c,w) = 0 (monic
division of the opposite sextic by x' - (1-w)). Open conditions: guards, q != 0, f_1 f_5 c != 0, rank six,
w(1-w) != 0. [Q] The reduction itself (README Sections 6-7, 10.3) is used as stated.

## 2. Compact coordinates (`compact.py`, `birational.py`, `contents.py`, logs `logs/compact.log`, `logs/birational.log`, `logs/contents.log`)

[P] F2 in charts 1 and 2. Here the distinguished member h of the opening plane P has h_1 = 0 (chart 1:
h = t^2 (t-1)^2 (t-x); chart 2: h = J[t (t-1)(t-1/2)(t-k)]). The F2 minors say J f lies in span(h, q, t h, t q) =
span(f, h, t f, t h) (f in P, f not a multiple of h), so J f = al f + be h + ga t f + de t h. If de != 0 this is
(t - G) h = B t f + D J f with D != 0 (the t^1 coefficient gives al f_1 = 0, f_1 != 0). For B != 0 normalize B = 1,
u = D/B:

    (j + 1 + u) f_j = (j + 1)(h_j - G h_{j+1}),   j = 1..5.

B = 0 is u = oo; de = 0 is the limit G = oo, u = -6. I do not need this case analysis below: the compact curve is
shown to be birational to the chart curve, and every point of the chart curve is reached through its normalization
(Section 2.3).

[P] F4 in chart 3. The F4 minors say t f' = theta f is in P = span(f, h) (h = (t - x) t (t-1)(t-1/2)(t-k)), i.e.
h = (theta + u) f up to scaling: (j + u) f_j = h_j.

[X] Elimination of the remaining node: in charts 1, 2 the opening rows applied to f are linear in G (chart 1 after
solving the row F for d, F_1 = 1 + d); the second row is then identically zero; in chart 3 the row F is linear in x.
Clearing denominators and removing the polynomial content gives an integer shape vector f(k,u) of bidegree (4,2)
((3,2) for f_5) in all three charts. All three opening rows kill f(k,u) with the chart coordinate b = phi(k,u)
identically (charts 1, 2); in chart 3 the row F kills f identically and the other two rows vanish on the curve below.

[X] Curves: in charts 1, 2 the tail det[Q(f), J^2 h] factors into k-only and u-only factors, a (2,1) factor (on which
f_1 = 0: it divides the G numerator, which is proportional to f_1) and one irreducible factor C(k,u) of bidegree
(11,7). (det[Q(f), J^2 q] = beta det[Q(f), J^2 h] with q = alpha f + beta h, beta != 0 because q_5 = 0 != f_5.) In
chart 3 the gcd of the two remaining rows has one (11,7) factor C, and the tail det[Q(f), J^2 h] vanishes identically
(J^2 h = J(J(theta f)) + u J^2 f = t J f - 2 J^2 f + u J^2 f lies in Q(f)).
These agree with the README ("one dominant irreducible curve of bidegree (11,7) in each case" [Q]).

### 2.3 Birational correspondence and the shape [P, X]

[X] `birational.py`: for each chart, C_ab(k, phi(k,u)) is divisible by C(k,u); C and the previous checker's chart
curve C_ab are irreducible over Q and both have degree 7 in the fibre variable. The map psi(k,u) = (k, phi(k,u)) is
dominant from C to C_ab and commutes with the projections to k, both of degree 7, so it has degree one (birational).

[P] Let N be the normalization of C (equal to that of C_ab). The shape is a morphism N -> P^4. At a generic point the
shape of the chart point psi(k,u) is f(k,u) (f(k,u) lies in the opening plane, satisfies the flag identity, and the
flag determines the shape uniquely off the pencil points); two morphisms that agree generically agree everywhere. So
at every point of N over (k0,u0) in the closure of C in A^1 x P^1 (k finite: k is a chart coordinate) where the
bihomogeneous f(k0,u0) != 0, the shape is [f(k0,u0)]; at a chart point P that is not a pencil point the flag
determines the shape uniquely, so it is this limit. Every chart point of C_ab is the image of some point of N.
Hence: every A2 one-end solution on C_ab is either (i) over a point (k0,u0) of the closure of C with f(k0,u0) != 0,
with shape f(k0,u0), or (ii) a pencil point of the chart, or (iii) over a base point of f on C.

[X] `contents.py`: base points: gcd_j Res_u(C, f_j) (formal u-degree 2, so u = oo is included) is
chart 1: k^2 (k-1)^12 (2k-1)^3; chart 2: k^2 (6k^2-15k+10)^3 (18k^3-39k^2+25k-3)^3;
chart 3: k^2 (k-1)^6 (2k+1)^3 (18k^3-39k^2+25k-3)^3 (up to constants). Treated in Section 5.

[N] `shape_compare.py`: at 21 points of each curve, f(k,u) is proportional to the previous checker's chart shape
f*(k, phi(k,u)) (relative 2x2 minors below 2e-16).

## 3. The projection R(k) (`jl/sval.jl`, `jl/rmod.jl`, `bound.py`, `jl/crt.jl`)

Definitions: M~ = M / contM (contM = k^2 (k-1)^2 in chart 1, k^2 in charts 2, 3: the exact polynomial content of the
seven minors), E~ = E / k^2 (E the Cramer numerators of K(ct)/c with coefficient row 7 deleted; k^2 is the common
content of the 36 cofactors), Phi~ = sum_j K_j M~_j c^(j-1), H~ = E~_0 E~_4^2 - E~_1 E~_3 E~_4 + E~_2 E~_3^2,

    S(k,u) = Res_c^(6,15)(Phi~, H~),    R(k) = Res_u^(7,360)(C, S)   (formal degrees).

[P] S vanishes at the shape of every solution (k != 0, and k != 1 in chart 1, are chart guards or boundary values,
so contM != 0 and the division is harmless): Phi~ = 0 at the physical scale; with a nonzero pivot, E_3 + E_4 W = 0 and
E_0 + E_1 W + E_2 W^2 = 0 give H = 0 (no division by E_4); with a zero pivot all Cramer numerators vanish (K(ct)/c is
in the column space of the rank-six Q(f), which the singular 6x6 block cannot separate), so H = 0. Formal degrees make
the resultant vanish at a common root even when leading coefficients drop (including c = oo). Hence R vanishes at the
k-coordinate of every solution of type (i) (u = oo included by the formal u-degree).

[X] Formal degrees of S (from the exact bidegrees of M~ and of the cofactors / k^2): (k,u) = (609,360), (639,360),
(654,360); degree bounds for R: 8223, 8433, 8538. Integer scaling: R_int = Delta R with
Delta = (c^33 / 3600^6)^7, c = 60^2 * 420 (scaling the columns J f, t J f, J^2 f by 60, 60, 420 makes everything
integral; this multiplies the minors by c and H by c^3/3600). Proven coefficient bound (`bound.py`, Hadamard on the
torus |k| = |u| = 1 for both Sylvester matrices): log2 |coefficients of R| <= 21815, 32069, 20714; plus log2 Delta =
4246. Primes of 61 bits used: 429, 597, 411.

[X] Results (`jl/crt.jl`, `jl/factorR.jl`, logs `logs/runs/crt*.log`, `factor*.log`). Each prime's interpolant agreed
with 20 further values. CRT moduli 26169, 36417, 25071 bits against bounds 26062, 36316, 24961 bits; the
reconstructed coefficients have at most 18962, 29335, 19687 bits. R_int mod p agrees with separate runs at two
unused primes per chart (`crtcheck13.log`, `crtcheck2.log`). Degrees 7164, 7374, 7914. FLINT
factorization over Q (verified: unit times the product of the factors equals R_int):

| Chart | irreducible factors (multiplicity) |
|---|---|
| 1 I-beta F2 | k (632), k-1 (2088), 2k-1 (855), k-2 (273), 4k-7 (273), 2k-5 (331), 2k^2-2k-1 (270), 6k^2-10k+1 (192), 2k^2-6k+5 (15), 14k^2-30k+19 (30), degree 14 (15), degree 15 (15), **degree 1263 (1)** |
| 2 II-alpha F2 | k (632), k-1 (36), 2k-1 (270), k-2 (331), 2k-3 (273), 3k-5 (273), 3k^2-3k-1 (270), 6k^2-9k+1 (192), 6k^2-15k+10 (600), 42k^2-79k+39 (30), 18k^3-39k^2+25k-3 (570), degree 12 (15), degree 14 (15), **degree 1275 (1)** |
| 3 II-beta F4 | k (632), k-1 (1284), 2k-1 (270), 2k+1 (540), k-2 (331), 2k-3 (273), 3k-5 (273), 6k-5 (30), 3k^2-3k-1 (270), 6k^2-9k+1 (192), 6k^2-15k+10 (15), 18k^3-39k^2+25k-3 (570), degree 10 (15), degree 14 (15), **degree 1257 (1)** |

(plus integer content). The main degrees 1263, 1275, 1257 equal the README's ([Q] "Compact curves" table).


## 4. Place tests (`jl/factorR.jl`, `jl/place.jl`)

[P] Argument. Let g be an irreducible factor of R over Q. If some solution of type (i) has k-coordinate a root of g,
then by conjugation (the system has rational coefficients) there is one whose k-coordinate is any prescribed root of
g. Take a prime p not dividing lc(g) and a simple root k0 in F_p of g mod p; Hensel's lemma gives a root kappa in Z_p
reducing to k0; embed so that the solution has k = kappa. If lc_u C(k0) != 0, every u over kappa is integral and
reduces to a root u0 of C(k0, .) in the algebraic closure of F_p. The shape f(kappa,u) is integral with reduction
f(k0,u0); if that is nonzero, it is the residue of the projective shape; if moreover M(f(k0,u0)) != 0, it is the
residue of the normal. The scale c and node w reduce to points of P^1 satisfying the homogenized Phi, the 21
homogenized node minors and D' with their formal degrees. The residue fiber check (`engine.jl`, `fiber_check`)
lists all such (c,w) in P^1 x P^1; if none satisfies D' = 0, no solution reduces to (k0,u0). If this holds at every
root u0 of C(k0, .) (one per F_p-irreducible factor suffices, the residue data being defined over F_p), no solution
has its k-coordinate a root of g. Residue points with zero shape or rank below six give no information; then another
place is tried.

[X] Results (`logs/runs/place1.log`, `place2.log`, `place3.log`, `place3_f17.log`). Every irreducible factor of
positive degree is excluded at a degree-one place, except chart 2's k - 1, which is a chart guard of II-alpha
(cofactor content a^5 (a-1)^2 [Q] previous checker's `data/`). Residue points that are not excluded by the fiber
check are classified exactly: for a factor g of degree <= 40 the program computes over K = Q(k)/g the polynomials
gcd(C(kappa,.), M_1..M_7) (rank loss or base point), gcd(C, f_1..f_5) (base point), gcd(C, f_1 f_5) and
gcd(C, M_1); a residue root u0 of multiplicity m in C(k0,.) whose multiplicity in the reduction of one of these
polynomials D is also m has all its lifts among the roots of D (the lifts of u0 have multiplicities adding to m,
and D divides C). Such lifts are inadmissible (f_1 f_5 = 0 or rank < 6 with f != 0) or are base points (Section 5).
One more exact case: at chart 3's factor 6k^2 - 15k + 10 the lifts of two double residue roots have M_1 = 0 exactly
(gcd with M_1); there Phi = c Phi_1 and c != 0, and with Phi_1 in place of Phi (M_2 != 0 at the residue, so c = 0 is
not a residue root of Phi_1) the fiber check excludes them.

Main factors: chart 1 (degree 1263) at p = 2305843009213625093, chart 2 (1275) at p = 2305843009213625129,
chart 3 (1257) at p = 2305843009213625173: every residue fibre point is excluded by the fiber check; in each case
exactly one fibre point carries one residue (c,w) solving Phi = 0 and all node minors, and it fails the division
(deletion control), in line with the README's statement that the only residue pair fails monic division.

[M, evidence only] `jl/preview.jl` (modular factor roots, before the exact factorization) showed the same picture.


## 5. Base points of the compact shapes (`jl/chartpts.jl`)

[P] Type (iii) solutions lie over the k-values of the base points of f on the closure of C (Section 2.3); there the
shape is not f(k,u), so I test every point of the chart curve C_ab over those k-values in the original chart
coordinates (`jl/chartpts.jl`: shape from the flag minors A_i + lam B_i at the residue point; `jl/fibre_roots.jl`:
exact multiplicities of the fibre of C_ab over Q(a); `jl/pencil.jl` in its general form for single exact points:
candidate lam are the common roots of the flag minors, the tail and S; logs `logs/runs/basepts_chart*.log`,
`fibre_roots.log`, `pt_*.log`).

| Chart | base k-values | points of C_ab over them | treatment |
|---|---|---|---|
| 1 I-beta F2 | k = 0 | | guard a^2 |
| | k = 1 | C_ab(1, b) = const * b^7 [X]: only (1, 0) | b = d = 0 is a chart guard; also h_1 = q_1 = 0 at a = 1 [X] (`boundary_f1.py`) |
| | k = 1/2 | C_ab(1/2, b) = const * b^4 (b+1)^3 [X] | (1/2, 0): guard d = 0; (1/2, -1): no lam satisfies the flag minors together with the tail and S, exactly over Q [X] |
| 2 II-alpha F2 | k = 0 | | guard |
| | 6k^2 - 15k + 10 = 0 | | h_1 = q_1 = 0 there [X], so every shape has f_1 = 0 |
| | 18k^3 - 39k^2 + 25k - 3 = 0 | one root of multiplicity 4 = the cubic pencil point [X] (on C_ab [X], `pencil_on_curve.py`), three simple roots | pencil point: Section 6; simple roots: excluded at a place (residue fibers excluded; the exact multiplicity 4 equals the residue multiplicity, so the 4-fold residue root lifts only to the pencil point) [X] |
| 3 II-beta F4 | k = 0, k = 1 | | guards a^2 - a |
| | k = -1/2 | | all residue points excluded at a place [X] |
| | 18k^3 - 39k^2 + 25k - 3 = 0 | two double roots x = 1/2 and x = (72k^2 - 126k + 90)/34, three simple roots [X] | x = 1/2: a free F4 pencil on which S is a nonzero constant, so no lam [X]; the other double root: the flag minors and S have one common root lam, which is exactly degenerate (rank < 6 or f_1 f_5 = 0) [X]; simple roots: excluded at a place [X] (residue multiplicities 2, 2 equal the exact ones) |


Type (ii), pencil points of the charts lying on the three curves: chart 1 F2 pencil lines a = 0, a = 1 and point
(1/2, 0) [Q previous check, dec1_F2] are guards or boundary values (above); chart 2 F2: my Singular decomposition
(`logs/sing/pencil_chart2.out`) gives a = 0, a = 1 (guards), 6a^2 - 15a + 10 = 0 (f_1 = 0) and the cubic point set
(Section 6); chart 3 F4: [Q] the previous check found q = 0 at its non-guard pencil points (not recomputed).

## 6. Pencils (`jl/pencil.jl`)

[P] For a base point (a,b) over a number field K = Q(theta) with free pencil f = h + lam q: every solution with finite
lam has S(h + lam q) = 0 (Section 3, no content division), a polynomial in K[lam] of degree <= 180 computed exactly
by interpolation at 181 rational lam and checked at one more; lam = oo is the shape q with q_5 = 0. Exact degenerate
roots: D = lcm(gcd_j M_j, f_1, f_5) in K[lam] (small degrees), with the exact multiplicity of each of its roots in S
(P_j = gcd(P_{j-1}, S^(j-1) mod P_{j-1})). Place test: a degree-one place theta -> theta0 of K with all data integral
and lc(S) a unit; every root of S mod p in the algebraic closure (one per F_p-irreducible factor) is either excluded
by the residue fiber check, or a simple root of the reduced D whose multiplicity in S mod p equals the exact
multiplicity in S (then the only characteristic-zero root of S reducing to it is the exact degenerate root, because
the multiplicities of the roots reducing to a residue root add up to its residue multiplicity). Conjugation moves any
solution to the base theta corresponding to the chosen place.

[X] Chart 2 F2 (II-alpha), cubic point set 137781 b^3 - 181035 b^2 - 18750 b - 5500 = 0, 83450 a = -122472 b^2 +
122175 b + 88350 (my Singular decomposition of the pencil locus of chart 2 F2, `sing/pencil_chart2.out`: components
a = 0, a = 1, 6a^2 - 15a + 10 = 0 and this set): the flag minors and the tail vanish identically in lam (free pencil).
S has degree 165; exact degenerate roots: the seven M_j share a factor of degree 5 in lam; together with f_1 = 0
(lam = 0) three roots of S are degenerate, with exact multiplicities 15, 30, 30. At p = 2305843009213626709 the
other residue roots (14 F_p-factors) are excluded by the fiber check, and the three degenerate residue roots have
multiplicities 15, 30, 30. **Excluded.** (The previous checker's modular gcd of degree 75 = 30 + 30 + 15 at three
roots agrees.)

Isolated pencil bases of ordinary II-beta F2 (chart 3). [X] My Singular computation (`sing/pencil_chart3_sat.sing`:
gcd of the twelve flag-minor coefficients = the common-quartic (3,3) curve; saturation by it; minimal associated
primes) gives six isolated points: three on guards ((1, 0), (5/6, 0) on b = 0 (cofactor content), (0, 1)) and the
three bases of degrees 2, 10, 3 used by the previous checker:
- degree 2 (8b^2 - 22b + 17 = 0, 6a + 4b - 13 = 0): the flag minors vanish identically, the tail has degree 5 in
  lam; gcd(S, tail) = (lam - lam_1)^2 with f_1(lam_1) = 0. **Excluded** [X].
- degree 3 (34b^3 - 135b^2 + 163b - 63 = 0, 33a + 68b^2 - 185b + 81 = 0): free pencil; S of degree 165, exact
  degenerate roots of multiplicities 15, 30, 30 (degree-5 common factor of the M_j, and f_1 = 0); place
  p = 2305843009213626709: 14 residue factors excluded, 3 exact degenerate. **Excluded** [X].
- degree 10: free pencil; same structure (S of degree 165, degenerate multiplicities 15, 30, 30); place
  p = 2305843009213626557: 8 residue factors excluded, 3 exact degenerate. **Excluded** [X].


## 7. Controls (`jl/controls.jl`, deletion controls in `jl/place.jl`)

- [M] Planted central solutions modulo 31 (`jl/controls.jl`, construction of the previous checker's
  `control_central.jl`: README Section 6 parametrization of the node identity, division imposed, scale c = 1): at all
  six planted shapes my node eliminant S vanishes, and the fiber check lists the planted (c,w) = (1,w)
  (`logs/runs/controls.log`). This is the positive control for S and for the fiber check.
- [M, Q] The three residue points quoted in the README as deletion controls ("Compact curves": (p,k,u,c,w) =
  (1013,448,897,955,782), (1009,58,387,55,49), (1009,170,542,109,53)) lie on my compact curves (C = 0), satisfy
  S = 0, Phi(c) = 0 and all 21 node minors, and have nonzero division value (746, 948, 41); the fiber check excludes
  them. So my coordinates (k,u) coincide with the README's, and these node solutions fail only the division.
- [M] Deletion control at every place used for a main factor (`jl/place.jl`): with the division dropped, the residue
  fibres contain node solutions (Phi = 0 and all node minors), see Section 4.
- [N] Shapes: Section 2.3. [X] Consistency of the multimodular R: every prime's interpolant agreed with 20 further
  values; R_int mod p equals separate modular runs at two unused primes per chart [X: an identity check of the reconstruction, not needed for the proof, which rests on the proven bound].


## 8. Limits and open points

- [Q] The A2 reduction (README Sections 6-7, 10.3), the opening charts and their guards, and the previous checker's
  decomposition of the chart flag/tail loci (which components are the three main curves, which have f_1 = 0 or
  f_5 = 0, and the pencil loci other than those recomputed here) are used as stated.
- The engine `fiber_check` is the previous checker's (copied unchanged); its correctness is supported by the planted
  controls, not by an independent reimplementation.
- Chart 3 F4: the shape at a point of the curve is determined by the F4 minors (unique off pencil points); pencil
  points of chart 3 F4 were not recomputed here (the previous check excluded them by q = 0).
- The guard k = 1 in chart 2 is used as a chart guard (cofactor content); not rederived here.
- `data/factors_R.tgz` holds the exact factors (1.9 MB); the integer R_int (up to 55 MB per chart) stays on the
  workstation (SHA-256 in the logs section below); it is regenerated in about 1.5 hours on 7 cores.

SHA-256 of R_int (one coefficient per line, constant term first): chart 1 bb8f9b42...0418, chart 2 9430fb68...37c0,
chart 3 31c6ef47...9ece.


## 9. Reproduction

Laptop (Python 3 with SymPy 1.14): `python3 compact.py && python3 birational.py && python3 contents.py &&
python3 bound.py && python3 shape_compare.py && python3 boundary_f1.py && python3 pencil_specs.py &&
python3 chartpts_specs.py && python3 pencil_ideal.py` (the last writes the Singular inputs).
Workstation (Julia 1.10, Nemo 0.58; environment as in the previous check): for each chart i and each prime p of
`data/primes61.txt` (first 429/597/411 lines): `julia jl/rmod.jl specs/chart<i>.json <i> 0 <p>` (about 45 s per
prime; `runr.sh` runs a range of primes on one core); then `julia jl/crt.jl <i> <N> <bound>`,
`julia jl/factorR.jl <i>`, `julia jl/place.jl specs/chart<i>.json <i> all`; `julia jl/pencil.jl specs/pencil_*.json`;
`julia jl/chartpts.jl specs/basepts_chart<i>.json`; `julia jl/controls.jl`. Peak memory of every job below 2 GB.
