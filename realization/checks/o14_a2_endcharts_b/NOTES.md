# Checker B (independent recomputation): A2 one-end charts, order 14 with 24 stages (linear problems)

Claim checked: `cgpt/order14-24/README.md` Section 10.3, `interior/README.md` (Branch 3) and
`interior/end_checks/README.md`: in case A2 (independent central columns), 19 of the 20 one-end charts (ten
openings, flags F2 and F4) are excluded, and both ends lie on the regular or the common-quartic component of
ordinary II-beta F2.

No code from `cgpt/` was run or imported. `openings.json`, `branch3.json`, `sample_points.json` and
`end_checks/remaining.json` were read as data, after comparison with the README definitions (Section 1). The
opening construction (`chart_data`, `cofactor` in `a2lib.py`) was copied from `realization/checks/o14_branch2_b/`.
The README link to a one-end checklist `bb/round7/a2.md` is broken (the file does not exist).

Labels: [X] exact over Q (or over a number field), [M] modulo a prime, [P] argument written here, [Q] quoted.

## 1. The A2 one-end system (Task 1)

Unknowns: chart parameters (a, b), pencil coordinate lambda (f = h + lambda q), physical opening scale c,
physical common node w. Equations:

- opening flag: F2 = 5x5 minors of [h, q, t h, t q, J f] (rows t^1..t^6); F4 = 3x3 minors of [h, q, t f'] (rows
  t^1..t^5). Every minor is A_i + lambda B_i;
- tail (second integral): det[Q(f), J^2 q] = 0, Q(f) = [f, t f, t^2 f, J f, t J f, J^2 f];
- scale: Phi(c) = sum_j K_j M_j c^(j-1) = 0, M_j the signed maximal minors of Q(f);
- node identity: the 21 5x5 minors of [(ct-w) f, t (ct-w) f, (ct-w) J f, J^2 f, K(ct)/c] vanish. With a nonzero
  Cramer pivot this is E_0 + E_1 W + E_2 W^2 = 0 and E_3 + E_4 W = 0 (W = w/c), where
  K(ct)/c = (E_0 + E_1 t + E_2 t^2) f + (E_3 + E_4 t) J f + E_5 J^2 f; both equations are kept;
- division: u in V_6 (reflected) with B(x^j, u) = M_j c^(j-1) (j = 1..6), u = x' u~, and the partner exists only
  if D' = u~(1-w) = 0 (monic division of u by x' - (1-w));
- open conditions: chart guards and cofactor content, q != 0, f_1 f_5 c != 0, rank six, w(1-w) != 0, the four
  central columns independent.

Results:

- [X at three random rational points per generator] `t1_compare.py`: all ten opening charts agree with
  `openings.json` (h equal, q proportional; chart 0: json q = 2 x mine), and every generator of `branch3.json`
  (single-end F2 and F4: opening 6/10, second_integral 1, scale 1, node_identity 21, nonzero groups
  independent_four 35, rank_six 7, linear/quintic term, quartic line, nonzero node, node != 1, scale; output
  physical quintic 5; joint: central_block 8, coupling 1) equals a nonzero constant times one of mine, and every one
  of mine is matched. Log `logs/t1_compare.log`. The division test is not in `branch3.json` (it is applied in the
  end checks); it was rebuilt from the README text.
- [M] `t1_samples.py`: all 20 branch-3 deletion witnesses of `sample_points.json` satisfy my chart condition,
  flag, tail, Phi = 0, node quadratic, rank six and all nonzero conditions; the linear node equation (and all 21
  minors) hold exactly in the 10 cases recorded as satisfying it. Four witnesses (3/0/F4, 3/1/F2, 3/3/F2, 3/3/F4,
  at p = 17 or 23) also satisfy the division, i.e. the full A2 one-end system modulo that small prime.
- [X] The first row of the inverse 6x6 pairing matrix is (-336, 7560, -50400, 138600, -166320, 72072); the
  inverse is an integer matrix with determinant +-2^18 3^11 5^5 7^6 11^3 13 (so primes above 13 are safe).

## 2. Exact decomposition of the 20 charts (Singular over Q or over the chart field)

`e3_dec.py` -> `sing/dec{i}_{F}.sing`, output `logs/sing/dec*.out`, summary `logs/dec_summary.log`.
[X] In every F2 chart all flag minors are proportional (the consistency minors A_i B_j - A_j B_i vanish
identically); the shape is f* = (B_0 h - A_0 q)/gcd(A_0, B_0), and the flag/tail locus is the factorization of
det[Q(f*), J^2 q], plus the pencil locus (all A_i, B_i = 0) and the zeros of f* (`e3_f2zero.py`). In F4 the flag
locus is V(gcd of the consistency minors) plus finitely many residual points. Components (bidegree in the chart
coordinates (a,b); a, b as in `interior/README.md`):

| Chart | Flag | Components | Treatment |
|---|---|---|---|
| 0 I-alpha | F2 | (2,1); (7,4); a | f_5 = 0 on (2,1); (7,4) rational family (Sec. 3.2); a = 0 guard |
| 0 | F4 | b = 0; a; points (0,0) | b = 0 rational family; guards |
| 1 I-beta | F2 | (8,2); (27,7); (4,1)^2; (a-1)^4; a^6; pencil lines a, a-1; pencil point (1/2,0) | f_5 = 0 on (8,2); f_1 = 0 on (4,1); h_1 = q_1 = 0 on a = 1; (27,7) Sec. 3.4; guards |
| 1 | F4 | a; 2a-1; (3,1); (a-1)^2; point (1,0) | 2a-1 and (3,1) rational families; a = 1: h_1 = q_1 = 0; guards |
| 2 II-alpha | F2 | (14,2); (48,7); (6a^2-15a+10)^2; (6,1)^2; a^6; (a-1)^8; pencil line 6a^2-15a+10; pencil cubic point set | f_5 = 0 on (14,2); f_1 = 0 on (6,1); h_1 = q_1 = 0 on 6a^2-15a+10 = 0; (48,7) Sec. 3.4; pencil set Sec. 3.3 |
| 2 | F4 | a; 6a^2-15a+10; (7,1); (a-1)^3; points (1,0), (b=1, 6a^2-15a+10) | (7,1) rational family; q = 0 at the point; guards |
| 3 II-beta | F4 | (11,7); 9 residual/pencil point sets | (11,7) Sec. 3.4; four non-guard pencil sets have q = 0 |
| 3 | F2 | (48,29); (14,8); (12,7)^2; b^2; a^5; pencil curve (3,3); pencil points | the remaining chart (Sec. 5) |
| 4-9 exceptional II-beta | F2, F4 | finite sets of b over the chart field (tail or consistency factors, pencil points) | Sec. 3.3 |

These agree with the README curve list ("Bidegrees of curves requiring the two scale tests": I-alpha (0,1) | (7,4);
I-beta (1,0), (3,1) | (27,7); II-alpha (7,1) | (48,7); II-beta (11,7) | (48,29) plus the free pencil), with the
README remarks on x = 1 (I-beta) and 6k^2-15k+10 = 0 (II-alpha) (h_1 = q_1 = 0 [X], `logs/exact_f1f5.log`), and
with `remaining.json`: my (48,29) tail factor and my (3,3) pencil curve of chart 3 F2 equal its regular curve and
common-quartic cubic up to constants [X].

[X] `e4_exact_f1f5.py`: f*_5 vanishes identically on (2,1) (chart 0), (8,2) (chart 1), (14,2) (chart 2), (14,8)
(chart 3); f*_1 vanishes identically on (4,1) (chart 1), (6,1) (chart 2), (12,7) (chart 3) and the vertical lines;
these components are excluded by f_1 f_5 != 0.

## 3. Exclusion of the remaining components

### 3.1 Eliminants (all components)

For a shape f (projective quintic) define, with the Cramer numerators E_i for the pivot that deletes coefficient row
r in {7, 1} (degree n_E = 5 or 6 in c):
  H = E_0 E_4^2 - E_1 E_3 E_4 + E_2 E_3^2,   Lin = c E_3 + w E_4,
  R1_r = Res_c^(6, 3 n_E)(Phi, H),   R2_r = Res_c^(6, 10 + 5 n_E)(Phi, Res_w^(1,5)(Lin, D')),
formal-degree (Sylvester) resultants. [P] Each vanishes at every solution: Phi(c) = 0 at the physical scale; if the
pivot is nonzero, H(c) = 0 and Lin(c,w) = D'(c,w) = 0 at the node; if the pivot vanishes at a solution, all E_i vanish
at c (the column of K lies in the column space of rank < 6 of the pivot block), so H and Lin vanish identically there.
Formal degrees make the resultants vanish also when leading coefficients drop. R1_r, R2_r are homogeneous in f of
degrees 180/198 and 396/426.

### 3.2 Rational families: exact over Q (`jl/exact_family.jl`, logs `logs/runs/exact_*.log`)

On a component linear in one coordinate (b = -C_0(a)/C_1(a)), or rationally parametrized, the shape is a polynomial
vector f(a) (content removed); the four eliminants are computed exactly in Q[a], with their gcd G over Q, and each
irreducible factor of G is tested exactly. [X] In all five families every factor of G is a common factor of the
seven M_j (rank below six), so the family has no admissible solution. Removed contents and the points not covered by
a parametrization were tested separately (guards, h_1 = q_1 = 0 lines, or the points below).

| Component | deg P1/P2 (r=7), P1/P2 (r=1) | gcd G over Q | factors of G (all rank < 6) |
|---|---|---|---|
| chart 0 F4, b = 0 | 111/255, 156/330 | (a+1)^90 | a+1 |
| chart 1 F4, x = 1/2 (variable d) | 150/336, 198/416 | d^15 (d+1)^90 | d, d+1 |
| chart 1 F4, (3,1) | 522/1141, 555/1196 | degree 300 | a-1, a, 2a^2-2a-1 |
| chart 2 F4, (7,1) | 702/1537, 753/1622 | degree 420 | 2a-1, a, 3a^2-3a-1, 18a^3-39a^2+25a-3 |
| chart 0 F2, (7,4) via s (below) | 630/1383, 675/1458 | degree 327 | s-6, s, 11s^2-132s+288, 4s^3-95s^2+852s-2880 |

[X] The (7,4) curve of chart 0 F2 equals 6912a^4(a+1)^3 - 3168a^3(a+1)^2 b + 264a^2(a+1)(a+2)b^2 - 38a(a+1)b^3 + b^4;
with b = a(a+1)s it becomes linear in a: a = -(s^4-38s^3+528s^2-3168s+6912)/(s^4-38s^3+264s^2) (`e5_param07.py`,
`logs/param07.log`). Removed content (s-12)^2(s-8)(s-6) gives a = 0 (guard). Points of the curve with a(a+1) = 0:
(0,0) (guard) and (-1,0), where the shape is q = -12t (rank below six, f_5 = 0) [X] (`logs/ratpoints.log`).
Leftover rational points (contents of the parametrizations): chart 1 F4 (-1/2, -3/5) and chart 2 F4
(-1/3, -320/1701) have rank-six shapes; both fail the residue fiber check (Sec. 3.4) at p = 2^61-1 with nondegenerate
residues, which excludes these single rational points.

### 3.3 Finite base sets (exceptional charts 4-9, pencil points)

Two independent tests; one suffices for each set:

- [X] `e8_exactpts.py` (Singular): for a prime ideal I in Q[a,b] of base points, the Groebner basis over Q of I +
  (shape) + (Phi, 21 node minors, D') + (y c w (1-w) f_1 f_5 - 1) is {1}.
- [M -> char 0, see 3.4] `jl/points_run.jl`: at p = 2^61-1 and p = 2^62+135, every residue root of the triangular
  set (leading coefficients units) is tested with the fiber check; all residue points excluded implies the set is
  excluded.

Results (`logs/sing/ex*.out`, `logs/runs/exc_*`, `logs/runs/pts_*`, `logs/lam_pencils.log`):

- Exceptional F2 tail factors: the large ones (degrees 12, 12, 14, 14, 7, 7 in b) are excluded at every residue
  point at both primes; all others give Groebner basis {1} (several are the shape q, which has q_5 = 0).
- Exceptional F4 factors: Groebner basis {1}, or every residue point excluded (the cubic factors over Q(k) in charts
  6, 7).
- Exceptional F2 pencil points (charts 4-7): the tail is not identically zero. [X] The eliminant of its
  lambda-roots over Q (`sing/lam_*.sing`, `logs/lam_pencils.log`) has two irreducible factors: one (degree 1 or 2)
  on which f_1 = 0 (excluded), and one of degree 3 (charts 4, 5) or 6 (charts 6, 7). For the latter, all shapes
  h + lambda q with lambda any residue root of that factor (paired with every residue base point, a superset) are
  excluded by the fiber check at both primes (`jl/points_run.jl` mode lambdafactor, `logs/lamfac.log`). In the
  plain pencil run the only non-excluded residue shapes are the roots of the f_1 = 0 factor (checked for charts 4, 5
  by direct comparison of residues).
- Chart 2 F4 pencil point (b = 1, 6k^2-15k+10 = 0) and the four non-guard pencil point sets of chart 3 F4: [X] q = 0
  there (`logs/sing` rk_*), so the opening plane is not spanned and the points are excluded by q != 0.
- Chart 2 F2 pencil cubic point set: all flag minors and the tail vanish identically in lambda (free pencil),
  q != 0 [X]. `jl/pencil_run.jl` (eliminants in lambda over each residue base point, `logs/pencil_chart2_F2_p1.log`):
  at 2^61-1 the gcd has degree 75 = 30 + 30 + 15 (three roots, at every residue base point), all with rank below six;
  the first-order local analysis along the pencil (direction q) excludes the root of multiplicity 15 and lambda = oo,
  while the other two roots have rank loss of order at least two. [M] only; an exact computation over the cubic
  field (`jl/exact_pencil.jl`) did not finish in the time available.

### 3.4 Curves without a rational parametrization: modular eliminants (`jl/curve_run.jl`)

For a curve component C(a,b) with shape f*(a,b): P_k(a) = Res_b(C, R_k(f*(a,b))) with formal degrees, computed
modulo p from D_k + 1 exact values (D_k = d_k (n_b delta_a + delta_b m_a) a proven degree bound;
P_k(a0) = lc_b C(a0)^(d_k delta_b) times the product of R_k over the roots of C(a0, .), via norms), interpolated, and
checked at the remaining computed points. G = gcd of the four P_k.

Lifting argument [P]: P_k mod p is the reduction of the integer polynomial P_k (all objects have p-integral
coefficients and formal-degree resultants commute with reduction). A characteristic-zero solution on C reduces
(at a prime above p) to a point (abar, bbar) of the closure of C mod p with abar a root of G (abar = oo allowed when
no P_k has full formal degree), and its shape, scale and node reduce to a residue point of the closed fiber system
(Phi, node minors, D' homogenized with fixed formal degrees in c and w). The fiber check (`engine.jl`) computes all
residue (c, w) in P^1 x P^1 with Phi = 0 and all node minors = 0, and tests D' there; if D' != 0 at all of them, no
solution reduces to that base point. A residue base point is "degenerate" when the residue shape is zero or has rank
below six; there the residue gives no information.

Results (p = 2^61-1, second prime 2^62+135; logs `logs/runs/chart*_p*.log`):

| Curve | D_k (bounds) | deg P_k at 2^61-1 | deg G | residue base points over G at 2^61-1: excluded / degenerate |
|---|---|---|---|---|
| chart 1 F2 (27,7) | 19800, 43560, 21780, 46860 | 18456, 40564, 20208, 43484 | 16752 (also at 2^62+135) | 26 / 16 |
| chart 2 F2 (48,7) | 34920, 76824, 38412, 82644 | 20976, 46108, 22980, 49448 | 18930 (also at 2^62+135) | 31 / 23 |
| chart 3 F4 (11,7) | 34200, 75240, 37620, 80940 | 31236, 68680, 34266, 73730 | 29709 | 49 / 38 |

No residue base point produced a candidate (c,w): every one is excluded or degenerate (zero shape: 4, 6, 23; rank
below six: 12, 17, 15 at 2^61-1; many at b = oo). The factorization patterns of G at the two primes have the same
degree-weighted total and the same high multiplicities (e.g. 15, 180, 234, 262, 1035, 6134, 7698 for (27,7)).
At the second prime the local analysis (`local_check`) excluded some smooth degenerate points (rank loss of order
one) but found many degenerate points at singular points of C (`logs/runs/chart*_p4611686018427388039.log`).

G has no factor at which a nondegenerate residue point survives: every root of G is a degenerate point or is
excluded. A local analysis on smooth branches (first derivative of the shape or of the normal along the branch,
`local_check` in `curve_run.jl`) excludes some degenerate points, but many lie at singular points of the curve, and
the char-0 exactness of the degenerate points was not established. Hence for these three curves the result is [M]:
no solution reduces to a nondegenerate residue point (rigorous), and solutions reducing to the degenerate residue
points are not excluded by this check.

## 4. Controls

- Positive, one opening test dropped (`jl/control_droptail.jl`, `logs/control_droptail.log`): omitting only the
  tail determinant in charts 0 and 2 F2, the remaining A2 one-end system has solutions modulo 101 (7 and 2 base
  points (a,b), each with a candidate (c,w) passing node and division), and the omitted tail determinant is nonzero
  at each of them.
- Positive, all opening tests dropped (`jl/control_central.jl`, `logs/control_central.log`): planted central
  solutions modulo 31 built from the README Section 6 parametrization of the node identity (w, B, D, E) with the
  division imposed; the fiber check lists the planted (c,w) = (1,w) every time (6 of 6).
- Positive, ChatGPT's witnesses: the four branch-3 witnesses that satisfy the division modulo 17/23 are found by my
  fiber check (`logs/test_fiber.log`).
- Negative: moving the node by one removes every planted solution (`control_central.log`); the witnesses whose
  division value is nonzero are excluded by the fiber check (`test_fiber.log`).
- The node-only eliminant P1 is never identically zero on the tested components and has many roots outside G
  (e.g. degree 630 against gcd 327 on the (7,4) family): node solutions exist without the division.

## 5. The remaining chart: ordinary II-beta F2

[X] Its flag/tail locus consists of the regular curve (48,29), the common-quartic pencil curve (3,3), components with
f_5 = 0 ((14,8)) or f_1 = 0 ((12,7)), guard lines, and pencil points; the regular curve and the cubic equal those of
`remaining.json`. The isolated pencil bases of degrees 2, 10 and 3 appear as in the README; the degree-2 one has a
non-vanishing tail, the other two are free pencils (`logs/sing/rk_or3_F2_*`). Their exclusion (README "isolated
pencil bases settled") was not rechecked here.

## 6. Reproduction

Laptop: `python3 t1_compare.py`, `python3 t1_samples.py`, `python3 e1_export.py` (charts 0-3; 4-9 on the
workstation), `python3 e2_json.py`, `python3 e3_dec.py`, `python3 e8_sets.py && python3 e8_exactpts.py`.
Workstation (Singular 4.4.1, Julia 1.10 with Nemo 0.58): `Singular -q sing/dec*.sing`, `runcurves.sh P spec...`
(`jl/curve_run.jl specs/X.json P`), `jl/exact_family.jl specs/X.json`, `runpts.sh P spec...`, `jl/pencil_run.jl`,
`jl/exact_pencil.jl`, the controls. Running times: the largest curve run about 25 minutes, peak memory below 1 GB;
the Singular decompositions take seconds.
