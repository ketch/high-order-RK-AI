# Check D_b of the quoted inputs Q18 and Q21 (order 14 with 24 stages, linear problems)

Date: 2026-12-13. Checker: an agent working for the realization supervisor. Independent check: the other checker's
folder (`realization/checks/o14_qi_D_a/`) was not read; no ChatGPT code was run or imported (ChatGPT's
`prefix.py` was read once, to see which equations its "eight prefixes" contain in branch 2; see Section 2.4).
Items: `realization/checks/o14_quoted_inputs/INVENTORY.md`, Q18 and Q21.

Labels: [P] proved by hand here, [X] exact computation (over Q or a number field, or a residue computation at a
degree-one place justified by a stated lifting argument), [M] modulo a prime only, [N] numerical, [Q] quoted
(location given), [R] rerun of someone else's code.

Notation. t is normalized local time at an end, x = c t physical local time (c = c_4, the nonzero opening node),
t' / x' the reflected (opposite-end) times. B(x^i, x'^j) = i! j!/(i+j+1)!. J = integration from 0. f is the quintic
of the tested end (coefficients f_1..f_5 of t..t^5), Q(f) = [f, t f, t^2 f, J f, t J f, J^2 f] (7 x 6),
M_j = (-1)^(j-1) det(Q(f) without coefficient row j), K = (K_1..K_7) = (1,-27,225,-825,1485,-1287,429) the end
polynomial, Phi(c) = sum_j K_j M_j c^(j-1) the scale polynomial. "Chart" = one of the ten opening charts of
`cgpt/order14-24/interior/README.md` (0-3 ordinary I-alpha, I-beta, II-alpha, II-beta; 4-9 exceptional II-beta) with
flag F2 or F4. Branch 2 = case A1 with neither central node at 0 or 1; branch 3 = case A2.

## 1. Results

| Item | Result |
|---|---|
| Q21: hyperplane degrees d_f, d_g of the residual A2 central curve | **d_f = d_g <= 125 confirmed** [P, X] (Section 3): degree bound 175 [P, X], exact kernel chains at w = 0, 1 of my own giving w^30 (w-1)^20 for every hyperplane [X], hand argument [P]. Equality 125 follows with the modular lower bound already in `o14_round4_b` [M]. Route 2 (redo with bound 175) does not by itself remove the dependence; see Section 3.5 |
| Q18: branch-2 one-end exclusions | **Confirmed for every item in scope** [P, X] (Sections 2, 4-8), on the quoted inputs of Section 9 |

Q18 details (each row: the branch-2 test, own code):

| Chart / component | Result |
|---|---|
| Rational families: I-alpha F4 (b = 0), I-beta F4 (x = 1/2 and (3,1)), II-alpha F4 (7,1), I-alpha F2 (7,4) | excluded [X]: every irreducible factor of the exact scale discriminant excluded at a degree-one place; main factors of degrees 7, 8, 34, 40, 42 (ChatGPT: 7, 8, 34, 40, 42) |
| Two leftover rational points (I-beta F4 (-1/2,-3/5), II-alpha F4 (-1/3,-320/1701)) | excluded [X] (all residue points) |
| Exceptional charts 4-9, F2 and F4 (all finite sets of the team's decomposition) | excluded [X]: every set either has no repeated scale at all (exact gcds over Q or Q(a)), or f_1 f_5 = 0 exactly, or every residue point fails the test |
| I-beta F2 (27,7) curve (compact chart 1) | excluded [X]: R2 of degree 2,537 exact over Z, factored over Q; main factor degree 345 (ChatGPT: 345) excluded at a degree-one place (one residue point, fails all eight prefixes); a degree-15 factor (ChatGPT: degree 15) and all others excluded by exact degenerate-point classification |
| II-alpha F2 (48,7) curve (compact chart 2) | excluded [X]: R2 of degree 2,691; main factor degree 345 (ChatGPT: 345) excluded at a place (one residue point); degree-12 factor (ChatGPT: 12) and all others by exact classification |
| II-beta F4 (11,7) curve (compact chart 3) | excluded [X]: R2 of degree 2,889; main factor degree 343 (ChatGPT: 343); degree-10 factor (ChatGPT: 10) and all others by exact classification |
| Base points of the compact shapes | excluded [X] or guards [Q] (Section 5.4) |
| II-alpha F2 free pencil over the cubic point set; ordinary II-beta F2 isolated pencil bases of degrees 2, 3, 10 | excluded **exactly** [X]: on each pencil the scale discriminant D(lambda) has only degenerate roots (f_1 = 0 or rank < 6) |
| Ordinary II-beta F2, common-quartic component | excluded [X]: eliminant F(k) of degree 2,493 exact over Z; main factor degree 518 (ChatGPT: L_518) excluded at a place (one residue point); degree-42 factor (ChatGPT: L_42) by its exact rank-deficient point; the other factors by exact analysis or guards |
| Eight-prefix test itself | positive controls on genuine one-end shapes of three states pass; random quintics fail all eight [M] |

## 2. The branch-2 one-end test (derivation)

### 2.1 Inputs [Q]
- `cgpt/order14-24/README.md` Sections 1, 6, 7 (checked twice: `o14_casesplit_a/`, `o14_casesplit_b/`): the
  pairing B, the end line of K (K in V_7, B(K, V_6) = 0, K_7 != 0), the tails T_k(s) and the cut formulas, the A1
  description (zero central edge, nodes away from 0 and 1 in branch 2), rank six of Q(f) at each end
  (Section 7), the F4/F2 dichotomy and the opening-prefix argument of Section 6.
- The opening classification and the distinguished vector h of `interior/README.md` ("The opening equations common
  to the branches"; parent Section 6 table: q = t^2 (t-c)^2 in I, t (t-c)(t-c/2)(t-Y) in II; h = J q in alpha,
  (t - X) q in beta), and the stage-seven and stage-nine identities quoted there.
- The chart decompositions confirmed in FINDINGS 234 (`o14_a2_endcharts_b/`, `_b2/`): the components of every chart
  flag/tail locus, which of them have f_1 = 0, f_5 = 0, q = 0 or h_1 = q_1 = 0 (branch-independent), the compact
  coordinates of three charts and their birationality, the base points of the compact shapes and the exact
  multiplicities quoted in Section 5.4. Reused as allowed by the task; the branch-2 tests are new.

### 2.2 Repeated scale [P]
Physical columns are obtained from the normalized ones by scaling row j by c^(-j) and each column by a fixed power of
c, so the signed normal of the physical Q(f) is proportional to psi_j = M_j c^(j-1) (j = 1..7), and K lies in the
physical span iff sum_j K_j psi_j = Phi(c) = 0. The Gram matrix G = (B(x^i, x'^j))_{i,j<=6} is invertible; let
u = G^{-1} (psi_1..psi_6) in V_6 = x' P_5. Then B(x^j, u) = psi_j for j <= 6, and for j = 7 as well, because both
functionals vanish on K (B(K, V_6) = 0, and psi(K) = Phi(c) = 0) and K_7 != 0. So u represents the normal: B(p, u) = 0
for p in U_7(11) (physical). The annihilator of the six-dimensional U_7(11) (which contains K, the left kernel of B
on V_7 x V_6) in V_6 is one-dimensional. In A1 the central edge is zero, so the right column J'g (g the opposite
quintic, x' in T'_5(11)) vanishes through the opposite stage 13 and has physical support disjoint from T_7(11);
hence J'g is in that annihilator and u is a nonzero multiple of J'g. The linear coefficient of J'g is zero. The first
row of G^{-1} is (-336, 7560, -50400, 138600, -166320, 72072) = (-56 (7-j) K_j)_j [X: `br2.jl` asserts it], so
u_1 = -56 (6 Phi(c) - c Phi'(c)), and Phi(c) = 0, u_1 = 0, c != 0 give **Phi'(c) = 0**. The opposite quintic is
g_i = (i+1) u_(i+1) (i = 1..5), in the reflected physical time of the opposite end. Partner in physical time:
f_phys,i = c^(5-i) f_i.

Every residue computation checks (assertion in `br2.jl`, `opposite`) that u_1 = 0 at the repeated root and that
B(p, u) = 0 for all six physical columns p of Q(f_phys): the reconstruction is consistent at every point tested.

### 2.3 The eight opposite prefixes [P, given 2.1]
At the opposite end, x' in T'_5(11) has quintic g; S_g = <g, t g, J g> = U'_6(11) (g is not a monomial). The end
has one of four opening states with physical nodes c', Y' (II), X' (beta); its distinguished h lies in U'_5(9).
- (R) U'_6(9) has dimension 5 (cut formula, no correction at s = 9) and is the kernel of the nonzero stage-nine
  functional; it contains g, t g, J g, h, t h, J h, and in beta also J^2 q (stage-nine identity). So the images of
  h, t h, J h (and J^2 q) in V_6 / S_g span at most 2 dimensions: all 3x3 minors vanish.
- (F4) J h in S_g, i.e. its image is zero; (F2) (t - G) h in S_g for some G: the images of h and t h are dependent.
- (P) In F2 (and in fact in both flags): J^2 h vanishes through the opposite stage 11 (strict triangularity from
  T'_5(9)); the left column of J f vanishes through stage 13 (zero central edge); disjoint supports give
  B(J f_phys, J^2 h) = 0. I impose it in F2 only, as ChatGPT does (the "strong" option also imposes it in F4).
- (S7) In II the stage-seven functional kills g:
  (c'^5 g(Y') - Y'^3 (6 Y'^2 - 15 Y' c' + 10 c'^2) g(c')) / (c' Y' (Y' - c')) = 0 (exact polynomial division).

Each node is a point of P^1 ([c0 : c1] etc.); q, h are written with their natural bidegrees ((2,1,1) for h,
(2,1,0) for q in (c', Y', X')), so every equation is multihomogeneous with these prescribed degrees, and (S7) is
homogenized to (5,3). The test "prefix (op, lev, flag) is empty" is: the equations have no common zero in
(P^1)^n over the algebraic closure, checked on each of the 2^n strata (each node finite or at infinity) by a
Groebner basis (Groebner.jl) equal to {1}.

### 2.4 Comparison with ChatGPT's eight prefixes
After writing `br2.jl` I read `cgpt/order14-24/prefix.py` (not run) to compare: in branch 2 it uses the same four
groups (3x3 minors of the projected h, t h, J h, J^2 q; F4 projection; F2 2x2 minors plus the pairing with J of the
partner, `zero_edge=True`; the divided stage-seven equation with degrees (5,3)), with the same prescribed node
degrees, and decides emptiness by Macaulay matrices instead of Groebner bases. So my test is the same necessary
condition, implemented differently.

### 2.5 Lifting [P]
At a degree-one place (prime p, simple root of the defining factor, all data p-integral, leading coefficients that
fix the fibre units) the characteristic-zero data reduce to residue data: the shape (a nonzero integral vector) and
the normal M (when its residue is nonzero) reduce to the residue shape and normal. br2_test requires the residues of
the first and last characteristic-zero nonzero coefficients M_lo, M_hi of Phi to be units; then every
characteristic-zero root c of Phi is a unit, a repeated root reduces to a residue repeated root, and u, g, f_phys
(integral polynomial expressions) reduce to the residue ones, which are nonzero (u != 0 because the M_j are not all
zero at a unit root; g != 0 because u_1 = 0 and u != 0). A characteristic-zero opening (c', Y', X') of the opposite
end, a point of (P^1)^n, would reduce to a residue zero of the residue prefix system, because the equations are
multihomogeneous of prescribed degrees with p-integral coefficients. So "all eight residue prefixes empty at every
residue repeated unit scale" excludes every characteristic-zero solution reducing to that residue shape.

### 2.6 Controls [M]
`code/ctrl_prefix.jl` (`logs/ctrl_prefix.log`), p = 1,000,003: at three random residue points of each compact chart
curve (I-beta F2, II-alpha F2, II-beta F4; genuine one-end shapes satisfying the opening rows and flag), scaled to a
random physical scale, the prefix of the shape's own state and flag is nonempty when the pairing (which needs the
true partner) is dropped, and all other prefixes are empty; II-beta F4 (no pairing) is nonempty with the full test.
Five random quintics fail all eight prefixes. Every residue test also passes the normal-reconstruction assertion of
Section 2.2.

## 3. Q21: the hyperplane degrees of the residual A2 central curve

### 3.1 Construction [P] (`code/q21_hyper.jl`)
The eight central forms B(Op_l f, g), Op_l f in {(x-w) f, (x-w) x f, (x-w) J f, (x-w) x^2 f, (x-w) x J f, J^2 f,
x J^2 f, J^3 f} (README Section 6), built from the definitions: rows a_l(f)_j = B(Op_l f, x'^j). They agree with the
team's independent forms (`o14_a2_quartic_b2/central.json`) up to one nonzero constant per form [X]. For a 4-subset S
of the forms and a hyperplane h, row S of M(w,h) is the coefficient vector (70 quartic monomials of f) of
det[h ; a_S(f)] = sum_k (-1)^(k+1) h_k Delta_k^S(f), Delta_k^S the 4x4 minor of a_S without column k. If
(w, f, g) satisfies the eight forms and h.g = 0 with g != 0, every det[h ; a_S(f)] vanishes (g is in the kernel of
the 5x5 matrix), so the vector of quartic monomials of f (nonzero) is in the kernel: det M(w,h) = 0.

### 3.2 Degree 175 [P, X]
Forms 1-5 have degree 1 in w, forms 6-8 degree 0, so row S has w-degree <= #(S cap {1..5}) [X, checked for all 70
rows], and det M(w,h) has w-degree <= sum_S #(S cap {1..5}) = 5 * C(7,3) = 175.

### 3.3 Kernel chains at w = 0 and w = 1 [X] (`logs/q21_hyper.log`)
Write M(w0 + s, h) = sum_k h_k M_k(w0 + s). Stack the five coefficient matrices (350 x 70, entries in Q[s] of degree
<= 4). Repeat: take the common right kernel of the constant term over Q; complete a basis of it to a constant
invertible column change T (reduced echelon pivots); the kernel columns of every M_k(w0+s) T are divisible by s;
divide them by s. Each step multiplies det M(w0+s, h) by s^dim, for every h simultaneously. Results:
w = 0: kernel dimensions (9, 8, 6, 4, 2, 1), total **30**; w = 1: (7, 6, 4, 2, 1), total **20** (same as ChatGPT).
Planted control: blocks P_k D(s) T0 with D = diag(s^3, s^2, s^2, s, 1, 1) give total 8. On the f-side (hyperplane
in f) the chains give 20 at w = 0 and 30 at w = 1 (reflection).
Exact determinants (interpolation at 176 integers, 5 more checked) for h = (1,3,-4,7,13) and (2,-5,1,3,4): degree
exactly 175, orders exactly 30 at 0 and 20 at 1 (so the chains are sharp), quotient of degree 125, irreducible over
Q, nonzero at 0 and 1; the two quotients are coprime. On the f-side the determinant equals the g-side one at 1 - w up
to a constant, and the two f-side quotients are coprime. h = (1,0,0,0,0) gives det = 0 identically: that hyperplane
contains the constant sections (f_j, t'^m), m >= 2 (a control that the construction sees the constant sections).

### 3.4 The bound [P]
Let C be the residual central curve (closure in P^1_w x P^4 x P^4 of the moving part, 40 points over a generic w),
nu: C~ -> C its normalization, d_g = deg nu*O(1) for the g-coordinate.
(i) For every w0 != 0, 1 the central fibre is finite: since the two g-side quotients are coprime, for every
w0 not in {0,1} one of the two hyperplanes h has det M(w0,h) != 0, so the g-projection of the fibre misses a
hyperplane and is finite; likewise for f; so the fibre is finite [X, P] (independent of `o14_a2_quartic_b2` 3.2,
which shows the same with 126 x 126 determinants).
(ii) Consequently, at fixed w0 not in {0,1} and fixed g, the f with (w0,f,g) in the fibre form a projective linear
space (the forms are linear in f), hence at most one point; likewise for fixed f. Two distinct points over the same
w0 therefore have different g (and different f).
(iii) For a general hyperplane h: the divisor nu*(h.g) on C~ is reduced (base-point-free system in characteristic 0)
and consists of d_g points avoiding the finitely many points of C~ over w in {0, 1, oo}; two of these points over the
same w would be two points of C with different g both on the hyperplane: pairs of distinct points of C over the same
w form a family of dimension <= 1, and containing two different g is two independent linear conditions on h, so a
general h avoids all such pairs; it also avoids the g-images of the finitely many singular points of C, so distinct
points of C~ on the hyperplane are distinct points of C. So the d_g points lie over d_g distinct values w_i not in {0,1}, and each w_i is a
root of det M(w,h) by 3.1.
(iv) For general h, det M(w,h) is a nonzero polynomial (it is nonzero for the h of 3.3) of degree <= 175 divisible
by w^30 (w-1)^20 (3.3, valid for every h). Hence d_g <= 175 - 30 - 20 = **125** [P]. By the reflection
(f, g, w) -> (g, f, 1-w), which maps the central incidence and C to themselves ([X] in `o14_a2_quartic_b2` Section 1;
the f-side chains of 3.3 agree), d_f <= 125.
(v) Equality: the char-0 norm of the hyperplane section h.g has degree d_g; its reduction modulo p has degree at most
d_g; `o14_round4_b` reconstructed it modulo two primes with degree 125 from 700 values, which (since 700 > 175 + 175
+ 1, the bounds from 175) determines the reduction even under the bound 175 [M]. So d_g = d_f = 125.

### 3.5 Effect on FINDINGS 215 (a), (b), and why route 2 alone does not suffice
FINDINGS 215 (a), (b) use the degree bounds 40 * 69 + 125 * 73 = 11,885 and 40 * 69 + 125 * 138 = 20,010 of the
same-point norms Psi (a norm of a section of a line bundle of multidegree (69, 69, 4) resp. (69, 69, 69) in
(w, f, g) on C, of degree 40 * 69 + 69 d_f + 4 d_g, resp. 40 * 69 + 69 (d_f + d_g)), and the fact that the modular
interpolants attain them. With 3.4 these bounds are proved, so the modular computations of `o14_round4_a/b` (and
ChatGPT's) need not be redone.
Route 2 (repeating the interpolation with 175 in place of 125, bounds 15,535 and 26,910) would only show that the
reductions have degrees 11,885 and 20,010. The upper bound on the rational gcd from one prime needs the
characteristic-0 degree to equal the modular degree (otherwise a factor of the gcd whose non-constant coefficients
are all divisible by p could reduce to a constant); without d_f + d_g <= 250 this is not known. So route 2 would
not remove the dependence on the hyperplane degree; route 1 (this section) does.

## 4. Rational families, leftover points, exceptional charts

### 4.1 Rational families [X] (`code/families.jl`, `logs/families.log`)
Shape f(a) from the team's family specs (`o14_a2_endcharts_b/specs`), content removed; Mt = M / gcd(M) (gcd: rank
loss); Phi_s over the generic outer coefficients; D = Res_c(Phi_s, Phi_s') / (K_hi Mt_hi) exactly in Q[a]; for each
irreducible factor P of D: lo/hi recomputed exactly modulo P, a degree-one place, br2_test. All factors excluded:

| Family | removed content / gcd of M | D degree | factors (degree: result) |
|---|---|---|---|
| I-alpha F4, b = 0 | a / (a+1)^3 | 10 | 1, 1: no repeated unit scale; **7**: one repeated scale, fails all eight |
| I-beta F4, x = 1/2 (variable d) | 1 / a (a+1)^3 | 10 | 1: none; **8**: fails all eight |
| I-alpha F2, (7,4) via s | 1 / (a-6) a^2 (11a^2-132a+288)^3 (4a^3-...) | 88 | four small factors: none; **42**: fails all eight |
| I-beta F4, (3,1) | (a-1)^2 a^2 (2a+1) / (a-1)^2 a^2 (2a^2-2a-1)^3 | 70 | four small: none; **34**: fails all eight |
| II-alpha F4, (7,1) | (a-1)^3 (3a+1)(6a^2-15a+10) / ... | 80 | five small: none; **40**: fails all eight |

The main degrees 7, 42, 34, 40 and 8 are those of ChatGPT's "(7,21), (42,174), (34,123), (40,171)" and "(8,45)".
Points where the parametrization breaks down are the team's leftover points (guards, h_1 = q_1 = 0 lines [Q]) and
the two rational points of Section 4.2.

### 4.2 Finite sets, modulo a prime with all residue points (`code/points2.jl`, `logs/points_p61.log`)
p = 2^61 - 1. Every characteristic-zero point of a triangular set with unit leading coefficients reduces to a
residue root; all residue roots are tested. Excluded outright: the leftover points (-1/2,-3/5) (I-beta F4) and
(-1/3,-320/1701) (II-alpha F4), the big exceptional tail factors (degrees 12, 12, 14, 14, 7, 7 in b), the
exceptional F4 sets of charts 6, 7, 8 and all four exceptional "lambda factor" sets of charts 4-7. The other residue
points were degenerate (M_1 or M_7 zero at the residue, or rank loss) and are settled exactly in 4.3. Branch
independent, quoted from the team [Q, FINDINGS 234]: the point (-1,0) of chart 0 F2 (shape -12 t), the pencil
points of chart 2 F4 and chart 3 F4 (q = 0), and the chart 3 F2 points on the common-quartic curve (Section 7).

### 4.3 Exceptional sets exactly (`code/exactsets.jl`, `logs/exactsets_part1.log`, `_part2.log`)
Over K1 = Q or Q(a) (a root of the chart condition) and the modulus m2(b) (or the tail T(lambda) for pencil sets),
exact gcds split the points into f_1 f_5 = 0, rank < 6, and the rest, on which the homogeneous scale discriminant is
coprime to the modulus [X]. Results: every set of charts 4-9 is excluded exactly; the sets that were degenerate at the
residue have f_1 f_5 = 0 at every point (ChatGPT/the team: "the shape q, q_5 = 0"); in the pencil sets (charts 4-7) the
squarefree part of the tail has degree 4 in lambda: one root with f_1 f_5 = 0, three without any repeated scale; the degree-12 and degree-2 sets
have no repeated scale at any point (gcd = 1), in line with ChatGPT's "gcd(Phi, Phi') = 1 at that place".

## 5. The three compact curves (I-beta F2, II-alpha F2, II-beta F4)

### 5.1 Coordinates [Q, team]
Shapes f(k,u) (integer, bidegree (4,2)) and curves C(k,u) (bidegree (11,7)) are the team's
(`o14_a2_endcharts_b2/specs/chart{1,2,3}.json`); their birationality with the chart curves (27,7), (48,7), (11,7) and
the classification of chart points into (i) curve points with f(k,u) != 0, (ii) pencil points, (iii) base points of
f are quoted from that check (NOTES Section 2.3 there, FINDINGS 234).

### 5.2 Eliminant [X] (`code/r2prep.jl`, `r2mod.jl`, `crt2.jl`; logs `r2mod_charts1_3.log`, `r2mod_chart2.log`, `crt_chart*.log`)
M_int = minors of Q(f) with the columns J f, t J f, J^2 f scaled by 60, 60, 420 (integral); its content is
k^2 (k-1)^2 (chart 1), k^2 (charts 2, 3) [X]; Mt = M_int / content, bidegree (19,12), (21,12), (22,12).
S(k,u) = Res_c^(6,5)(Phi~, Phi~') (formal; = K_7 Mt_7 times the homogeneous discriminant, so it vanishes at every
repeated root in P^1 and where Mt_7 = 0), R2(k) = Res_u^(7,132)(C, S) (formal; the formal u-degree covers u = oo).
[P] R2 vanishes at the k-coordinate of every branch-2 solution of type (i). Proven Hadamard bounds (log2 of the
coefficients <= 9,508, 13,332, 9,142), CRT over 162, 226, 162 primes of 61 bits (moduli 9,882, 13,786, 9,882 bits),
each modular value set checked at 20 further nodes. Degrees 2,537, 2,691, 2,889 (formal bounds 2,915, 3,069, 3,146);
FLINT factorization verified by multiplying back. SHA-256 of the integer R2 (one coefficient per line, constant term
first): chart 1 d07b9d0e...b6d2, chart 2 e4896c85...b72e, chart 3 4be77c5a...c4f5 (files on the workstation; the
factors are in `data/R2_chart*_factors.txt`).

| Chart | irreducible factors of positive degree (multiplicity) |
|---|---|
| 1 I-beta F2 | 4k-7 (101), 2k-5 (109), k-2 (101), k-1 (734), 2k-1 (336), k (220), 2k^2-2k-1 (105), 6k^2-10k+1 (78), 2k^2-6k+5 (11), 14k^2-30k+19 (12), degree 14 (1), degree 15 (11), **degree 345 (1)** |
| 2 II-alpha F2 | 3k-5 (101), 2k-3 (101), k-2 (109), k-1 (30), 2k-1 (105), k (220), 3k^2-3k-1 (105), 6k^2-9k+1 (78), 6k^2-15k+10 (242), 42k^2-79k+39 (12), 18k^3-39k^2+25k-3 (220), degree 12 (11), degree 14 (1), **degree 345 (1)** |
| 3 II-beta F4 | 3k-5 (101), 6k-5 (12), 2k-3 (101), k-2 (109), k-1 (528), 2k-1 (105), k (220), 2k+1 (198), 3k^2-3k-1 (105), 6k^2-9k+1 (78), 6k^2-15k+10 (11), 18k^3-39k^2+25k-3 (220), degree 10 (11), degree 14 (1), **degree 343 (1)** |

### 5.3 Places [X] (`code/cplace.jl`, `cdegen.jl`; logs `cplace_chart*.log`, `cdegen_chart*.log`)
Main factors: at the first usable degree-one place, exactly one residue point over k0 has S = 0; its residue shape
has a repeated unit scale, and the reflected quintic fails all eight prefixes (charts 1, 2, 3 at p = 1,000,000,007,
1,000,000,021, 1,000,000,007). This agrees with ChatGPT's "the only residue pair ... fails all eight prefixes".
All other factors: the residue points are degenerate at every place (rank loss, zero shape, or M_1 or M_7 = 0), so
`cdegen.jl` classifies them exactly (argument in the file header): over K = Q(k)/g it computes
gcd(C(kappa,.), f_1..f_5), gcd(C, f_1 f_5) and gcd(C, Mt_j); a residue root of multiplicity m whose multiplicity in
the reduction of one of these exact divisors is also m has all its lifts in that divisor. Every residue point of
every remaining factor is then (a) S != 0 (cannot carry a solution), (b) exact f_1 f_5 = 0, (c) exact rank loss, or
(d) has exact zeros Mt_7 = 0 (the degree-14 factor in each chart) or Mt_1 = Mt_2 = 0 (chart 2, k = 1), after which the
stripped scale form gives a residue test that excludes it. No factor has points at u = oo (C(kappa, .) keeps degree
7 for every factor; the code also handles that case). Factors k and k - 1 (and 2k - 1, 6k^2 - 15k + 10 in the
relevant charts) are also chart guards or opening boundary values [Q]; they are excluded here independently.

### 5.4 Base points of the compact shapes (`code/basepts2.jl`, `ptexact.jl`; logs `basepts.log`, `pt_chart1_half.log`)
The k-values are the team's (`o14_a2_endcharts_b2` NOTES Section 5): chart 1: k = 0, 1, 1/2; chart 2: k = 0,
6k^2-15k+10, 18k^3-39k^2+25k-3; chart 3: k = 0, 1, -1/2, 18k^3-39k^2+25k-3. All points of the chart curve over them
are tested in the original chart coordinates, all residue roots at a degree-one place:
- chart 3, k = -1/2: all points excluded [X];
- chart 2 and chart 3, cubic: the simple residue roots are excluded [X]; the multiple ones are the exact points
  quoted with their multiplicities from the team (chart 2: the pencil point, multiplicity 4, Section 6; chart 3:
  x = 1/2 (a free F4 pencil) and x = (72k^2-126k+90)/34, multiplicity 2 each) [Q for the multiplicities]; these
  exact points are excluded exactly here: on the chart-3 pencil at x = 1/2 the scale discriminant is a nonzero
  constant in lambda, and at the other double root the unique lambda allowed by the flag minors is degenerate
  (`ptexact.jl`) [X];
- chart 1, k = 1/2: the point (1/2, -1) has no shape (the flag minors have no common lambda) [X]; (1/2, 0) has
  d = 0 (chart guard) [Q];
- k = 0, k = 1 (chart 1, 3), 6k^2-15k+10 (chart 2, h_1 = q_1 = 0): chart guards or boundary values [Q, team].

## 6. Pencils with all flag minors zero (`code/pencil2.jl`, `logs/pencils.log`)
Exactly over the base field K (degree 3, 2, 3, 10): shape h + lambda q, D(lambda) the homogeneous scale
discriminant (degree 50, or 55 for the degree-2 base, where the tail T has degree 5 and is intersected), and the
exact degenerate roots X = f_1 f_5 gcd(M_j) (gcd of the M_j of degree 5 for the free pencils). After removing every
root of X from D (and from gcd(D, T)), nothing is left: **no admissible lambda has a repeated scale**, so the four
pencils are excluded exactly [X], without a place: II-alpha F2 over the cubic point set, and the ordinary II-beta F2
isolated pencil bases of degrees 2, 3, 10 (the list of bases is the team's [Q]). lambda = oo is the shape q, q_5 = 0.

## 7. The common-quartic component of ordinary II-beta F2

### 7.1 Reduction [X, P] (`code/cqprep.jl`, `logs/cqprep.log`)
On the (3,3) curve C3(k,x) (the team's pencil curve, equal to `remaining.json`'s common-quartic curve [Q]):
q* = t(t-1)(t-k)(t-x) lies in the opening plane <h, q> (all 3x3 minors of [h, q, q*] divisible by C3 [X]) and
h = (t - 1/2) q* [X], so the plane is <q*, t q*> and every admissible quintic is f = (t - z) q* with z finite (z = oo
gives q*, f_5 = 0). All flag minors vanish identically on C3 (team), so the conditions are the tail
T = det[Q(f), J^2 q*] = 0 and the branch-2 test. [X] T = (1/907200) k^2 x^2 Tt(k,x,z) with Tt of degree (4,4,3) in
(k,x,z) (ChatGPT normalizes differently: "divided by k x z^2 is cubic in z"; the z-cubic agrees in degree).

### 7.2 Eliminant [X] (`code/cqmod.jl`, `crtcq.jl`; logs `cqmod.log`, `crt_cq.log`)
S(k,x,z) = Res_c^(6,5)(Phi, Phi') (integer-scaled minors, formal z-degree 66), E(k,x) = Res_z^(3,66)(Tt, S),
F(k) = Res_x^(3,462)(C3, E) (formal). Proven Hadamard bound 2^7462 on the coefficients; 128 primes of 61 bits
(7,808 bits); F has degree 2,493 (bound 2,772); SHA-256 644a3232...924c. Factors: k-1 (670), k (510),
k^2-3k+1 (11), 18k^2-37k+20 (70), 18k^3-39k^2+25k-3 (11), degree 9 (12), degree 30 (1), degree 42 (11),
**degree 518 (1)**. (ChatGPT, with its normalization: (k-1)^442 k^180 (k^2-3k+1)^5 (18k^3-...)^5 L_42^10 L_518.)

### 7.3 Places and exact points [X] (`code/cqplace.jl`, `cqdegen.jl`, `cqexact.jl`; logs `cqplace.log`, `cqdegen*.log`, `cqexact*.log`)
- degree 518: one residue point with S = 0 at (p, k0) = (1,000,000,009, 97,585,286); its reflected quintic fails all
  eight prefixes. Excluded.
- degree 30: every residue point excluded (refined residue condition, Section 8). Excluded.
- k^2-3k+1 and the cubic: exactly over K, C3(kappa, x) and the z^3-coefficient of Tt have a common linear factor
  (x = xi in K, as ChatGPT says); at xi, z = oo is the inadmissible shape q* and the finite z (Tt of degree 2) have no
  admissible repeated scale (exact gcds over K); the complementary quadratic x-piece is excluded at a place.
- degree 42: exactly one exact point (xi, zeta) in K^2 with rank < 6 (all M_j vanish; gcd computations over K, as
  ChatGPT describes); at the place the only degenerate residue point is a simple point equal to its reduction, so it
  has no other lift; all other residue points are excluded. Excluded.
- degree 9: the exact point with M_6 = M_7 = 0 is at z = 0, where f_1 = 0; same reduction argument. Excluded.
- 18k^2-37k+20 = C3(k,0)/k: the degenerate residue points all have x0 = 0, a simple residue root whose unique lift
  is x = 0, where q*_1 = -k x = 0 and hence f_1 = 0 for every z. All other residue points excluded. Excluded.
- k - 1, k: opening guards of II-beta (k != 0, 1) [Q].
So the common-quartic component carries no branch-2 one-end solution [X, P].

## 8. Code versions
`br2.jl` was refined during the work (function `repeated_scales`): first runs required the residues of the first and
last characteristic-zero nonzero scale coefficients to be units; from `cqdegen.jl` on it requires only that the
residue binary scale form has no repeated root at c = 0 or c = oo (argument in the code). The refinement is weaker as
a hypothesis, so all earlier "excluded" verdicts stand; the earlier runs were not repeated. `cdegen.jl` gained the
u = oo branch after the chart 1 and chart 2 runs (both had no points at u = oo). Environment: Julia 1.10, Nemo 0.57.2,
Groebner.jl 0.10.12, AbstractAlgebra 0.51.4, JSON (`code/Project.toml`).

## 9. Quoted inputs and limits
- [Q] Parent README Sections 1, 6, 7 and the opening classification (Section 2.1); necessity of the eight prefix
  conditions rests on them (my derivation in 2.3 uses only these). Checked twice elsewhere per the inventory.
- [Q] The chart decompositions, guards, branch-independent exclusions (f_1 = 0, f_5 = 0, q = 0, h_1 = q_1 = 0
  components), compact coordinates and their birationality, the base-point lists and the multiplicities quoted in
  5.4, from `o14_a2_endcharts_b/`, `_b2/` (FINDINGS 234). The exceptional-chart sets and family specs are the team's
  files, used as data.
- [Q] The common-quartic curve and the statement that all flag minors vanish on it (team decomposition), and the
  finiteness of the central fibres is reproved here for Q21 (3.4 (i)).
- Not done: the regular (48,29) component (it survives the one-end test; excluded later by the A1 pair test, Q19/Q20,
  not in this task); the slices x = k, 1, 1/2, 0 of the regular component; the A2 (branch-3) tests.
- A 2.4 caveat: I read ChatGPT's `prefix.py` after writing my test, only to compare the equation set.

## 10. Reproduction
Workstation folder with `env/` (Project above), the team spec folders copied as `team_b/` (= `o14_a2_endcharts_b/specs`,
`data`) and `team_b2/specs`, `specs/` (= `o14_a2_endcharts_b2/specs/chart{1,2,3}.json`), `primes61.txt` (team list),
`central.json` (from `o14_a2_quartic_b2`). Then: `julia --project=env q21_hyper.jl`; `ctrl_prefix.jl 1000003`;
`families.jl team_b/specs/{chart0_F4_cons2,chart1_F4_cons2,chart0_F2_tail2_param,chart1_F4_cons3,chart2_F4_cons3}.json`;
`run_points.sh 2305843009213693951`; `run_exact.sh` (stopped after chart 6 F2 set 1; its remaining unresolved sets
were run by `run_exact2.sh`); `run_pencils.sh`; `run_base.sh` (plus `ptexact.jl` on `pt_chart1_half` with flag F2);
`r2prep.jl i`, `run_r2.sh`, `crt2.jl i N`, `cplace.jl i`, `cdegen.jl i <factor indices>`; `cqprep.jl`, `run_cq.sh`,
`cqmod.jl` (first prime), `crtcq.jl 128`, `cqplace.jl`, `cqdegen.jl`, `cqexact.jl`, one core per job. Total CPU time
about 1.5-2 hours; the modular eliminants dominate (about 5 s per prime for R2, 16 s per prime for F). Peak memory was
not recorded; every job ran under an 8 GB cap (16 GB for the CRT steps) without reaching it.
