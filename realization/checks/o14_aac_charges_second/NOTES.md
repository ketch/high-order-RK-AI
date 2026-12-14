# Second independent exact computation of Lemma lem:aac-charges (order 14, 24 stages, case A2)

Date: 2026-12-14. Task from the realization supervisor: give the lemma "Inadmissible zeros of Q_L"
(`writeup/order14/sections/sec5_aa_curves.tex`, lem:aac-charges) a second exact computation with own code, because
the referee (`writeup/order14/drafting/review/REVIEW.md`, finding 5(c)) noted that only `o14_a2_quartic_b2`
(FINDINGS 233) had computed it with its own code, while `o14_round4_a` reran ChatGPT's scripts. All code in `code/`
was written from the note's definitions before `realization/checks/o14_a2_quartic_b2` was read; no ChatGPT code was
run or imported.

Labels: [P] proved by hand, [X] exact computation, [N] numerical, [Q] quoted (location given).

## Notation (that of the note)

- B(p, q) = int_0^1 p(t) q(1-t) dt, so B(t^i, t^j) = i! j!/(i+j+1)! (sec2_setting.tex, "The reflected pairing").
  J = integration from 0. V_5 = polynomials of degree <= 5 vanishing at 0.
- lambda_0 = central node (ChatGPT's w); f = f_1 t + ... + f_5 t^5 (left quintic), g = g_1 t + ... + g_5 t^5 (right
  quintic, in the right end's own time).
- Z = set of (lambda_0, [f], [g]), lambda_0 not in {0, 1}, satisfying the eight equations (eq:aac-eight)
  B(p, g) = 0 for p in {(t-lambda_0)f, (t-lambda_0)tf, (t-lambda_0)Jf, (t-lambda_0)t^2 f, (t-lambda_0)tJf, J^2 f,
  tJ^2 f, J^3 f}. X = the component of lem:aac-central(b). Admissible: f_1 f_5 g_1 g_5 != 0.
- S^L_j = B(t^j, (t-(1-lambda_0)) g), j = 1..7 (eq:aac-SLR); Q_L = Q(f; S^L) with Q as defined before lem:aac-cuts
  (beta_i = f_{i+1}, m_i = S_{i+3}/((i+2)(i+3)), b, d, 4x4 determinant). Q_R(lambda_0, f, g) = Q_L(1-lambda_0, g, f).
- vartheta_4(lambda_0) = 66 lambda_0^4 - 132 lambda_0^3 + 84 lambda_0^2 - 18 lambda_0 + 1 (ChatGPT's B).
- f_d (7 <= d <= 11): the quintics of prop:rank6; g_11 = f_11 = (1, -22, 132, -286, 1001/5) (coefficients of
  t, ..., t^5). The ten constant sections of Z are (f_d, t^(d-6)) and (t^(d-6), f_d).
- For a place p of the normalization of X: ord_p = order in a uniformizer at p. tau = lambda_0 - lambda* near a node
  lambda*.

## What the lemma claims

(i) Over each root of vartheta_4 and over lambda_0 = 1/2, X has a point at which f_5 = 0 (the dependent shape of
valuation one and degree three), and ord Q_L >= 2 there. (ii) Over lambda_0 = 1/2, X has a point with f = t^5, and
ord Q_L >= 8 on the branch of X through it. (iii) Hence (2 lambda_0 - 1)^10 vartheta_4^2 divides N_L and
Norm_{Q_R}. (iv) Implicitly: all these points are inadmissible.

## Results

**R1. The cubic dependent shape [X].** (`code/s1_shapes.py`, part (c); `logs/s1_shapes.log`.) For
f = t + a t^2 + b t^3 the four central columns (t-lambda_0)f, t(t-lambda_0)f, (t-lambda_0)Jf, J^2 f are dependent
exactly for (a, b) = (0, 0), (-2/lambda_0, 0) and (-5/lambda_0, 5/lambda_0^2) (common zeros of the five 4x4 minors).
The only one of degree three is

    f* = lambda_0^2 t - 5 lambda_0 t^2 + 5 t^3   (up to a factor),

which satisfies (t - lambda_0)(t f - 2 J f) = 10 J^2 f [X]. This is the degree-three analogue of lem:depshapes:
for degree n and valuation m the top coefficients give the factor (n-m)(n+2), which is 7(5-m) for n = 5 and 10 for
(n, m) = (3, 1); the recurrence of lem:depshapes with 10 in place of 7(5-m) gives pi = (1, -5, 5) and stops at
degree three [X]. So f* has f_4 = f_5 = 0.

**R2. Where f* lies on Z [X].** (s1, part (d).) For f = f*, the eight equations are an 8x5 linear system in g with
entries in Q[lambda_0]. The gcd over Q of its 5x5 minors is

    lambda_0^6 (2 lambda_0 - 1) vartheta_4(lambda_0),

and the gcd of its 4x4 minors is lambda_0^2. So for lambda_0 not in {0, 1}, Z has a point with f = f* exactly over
lambda_0 = 1/2 and over the four roots of vartheta_4, and over each of them the partner g* is unique up to a factor.
vartheta_4 is irreducible over Q and vartheta_4(1 - lambda_0) = vartheta_4(lambda_0) [X]. Its roots are real:
0.08489, 0.26558, 0.73442, 0.91511 [N].

**R3. The five points with f = f* are smooth points of Z on X, and ord Q_L = 2 exactly [X, P, Q].**
(`code/s2_cubic_points.py`; `logs/s2_cubic_points_N6.log`.) Computed over Q (node 1/2) and over the field
Q(alpha) = Q[x]/(vartheta_4) (all four roots at once: the equations and Q_L have rational coefficients, so Galois
conjugation carries the computation at one root to the others [P]).
- g* (normalized g_1 = 1): at lambda_0 = 1/2, g* = (1, -18, 84, -132, 66); over Q(alpha) all five coefficients are
  nonzero as well. f* has three nonzero coefficients. So neither f* nor g* is a monomial [X].
- The 8x8 Jacobian of the eight equations in the affine coordinates (f_2, ..., f_5, g_2, ..., g_5) (chart
  f_1 = g_1 = 1) has rank 8 at each point [X]. Hence each point is a smooth point of Z, lambda_0 - lambda* is a local
  parameter, exactly one irreducible component of Z passes through it, and the normalization of that component has
  exactly one place over the point, unramified over the lambda_0-line [P].
- The unique power-series branch (f(tau), g(tau)), lambda_0 = lambda* + tau, was computed exactly and satisfies all
  eight equations through tau^5 [X]. On it f_5 has order 1, so f_1 f_5 g_1 g_5 has order 1 and does not vanish
  identically; by lem:aac-central(b) [Q: sec5_aa_curves.tex; checked in F233 and F244] the component through the point
  is X [P].
- **ord_tau Q_L = 2 exactly** at lambda_0 = 1/2 and over Q(alpha); the tau^2 coefficients are nonzero elements of Q
  and of the field Q(alpha) (given in the log), hence nonzero at every root [X]. (Q_R has order 0 there; the coupling
  B(Jf, g) is nonzero, e.g. 1/630 at lambda_0 = 1/2.)
- Inadmissible: f_5 = 0 at the point [X].

**R4. The point with f = t^5 over lambda_0 = 1/2 [X, P, Q].** (`code/s3_explore_t5.py`, `code/s4_t5_branch.py`;
`logs/s3_explore_t5.log`, `logs/s4_t5_branch_NS{12,17,20}.log`.)
- At f = t^5 the 8x5 system in g has kernel spanned by g_11 for every lambda_0 != 0 (gcd of the 4x4 minors is
  lambda_0^2) [X]. So the only point of Z over 1/2 with f = t^5 is P5 = (1/2, t^5, g_11), and it lies on the constant
  section (t^5, g_11), which satisfies the eight equations identically in lambda_0 [X].
- Along the section the 8x8 Jacobian (chart f_5 = g_1 = 1) has rank 7 for every lambda_0 (its determinant is
  identically 0) [X]: Z is not reduced along the section, so the implicit function theorem cannot be applied
  directly.
- Reduction (exact, with coefficients in Q(lambda_0)): put s = f_4; solve seven of the equations (all but the fourth)
  for the other seven coordinates as power series in s, using the 7x7 block, whose determinant is
  lambda_0^4/1448652673568471702747480064000000000, invertible at 1/2; all coefficients are rational functions regular
  at 1/2 [X]. The complete local ring of Z at P5 is then Q[[tau, s]]/(phi), phi = the fourth equation along this
  solution [P: implicit function theorem]. Exactly in Q(lambda_0): phi = s^5 psi, i.e. the coefficients of
  s^0, ..., s^4 vanish identically in lambda_0, and psi = phi_5 + phi_6 s + ..., where phi_5 has numerator
  proportional to 2 lambda_0 - 1 and phi_6(1/2) != 0 [X]. So the section is a component of multiplicity 5 of Z,
  and psi = 0 is the only other branch of Z through P5; it is smooth, with dpsi/dtau and dpsi/ds both nonzero at
  (0, 0), so it is transversal to the section and unramified over the lambda_0-line:
  lambda_0 - 1/2 = (5/4)s - (27/8)s^2 + (693/80)s^3 - ... [X]. One place, uniformizer s.
- On this branch f_1, f_2, f_3, f_4 have orders 4, 3, 2, 1 in s, so f_1 f_5 g_1 g_5 has order 4 and does not vanish
  identically; by lem:aac-central(b) [Q] the branch lies on X [P].
- **ord_s Q_L = 8 exactly** on the branch; leading coefficient 1/204158374560000000000000000 (precision s^14 at
  NS = 20, s^11 at NS = 17; both give the same) [X]. The branch satisfies all eight equations through s^14 [X].
  Q_L vanishes identically on the section itself [X] (it does not enter the norm, which is over X).
- Inadmissible: f_1 = 0 at P5 (f = t^5) [X].

**R5. Consequence (iii) [P, given Q].** By eq:aac-normord (ord_{lambda*} N_L = sum over the places p of the
normalization of X over lambda* of ord_p Q_L; this rests on H_f, H_g being the norms of w_1(f), w_1(g) [Q:
sec5_aa_curves.tex "Norms", round4.md, o14_round4_a CHECK.md Section 1 item 3]), the places found are distinct (the
two points over 1/2 have different f), so ord_{1/2} N_L >= 2 + 8 = 10 and ord_alpha N_L >= 2 at each root alpha of
vartheta_4. Since N_L has rational coefficients, vartheta_4 is irreducible and coprime to 2 lambda_0 - 1,
(2 lambda_0 - 1)^10 vartheta_4^2 divides N_L. For Norm_{Q_R}: it is a constant multiple of N_L(1 - lambda_0) [Q:
note, by reflection], 2(1 - lambda_0) - 1 = -(2 lambda_0 - 1) and vartheta_4(1 - lambda_0) = vartheta_4(lambda_0)
[X]. The orders found are exact (2, 2, 8), not only lower bounds. That no other zero of Q_L lies over these nodes
is not part of the lemma; it is lem:aac-modular(b) (not rechecked here).

**R6. Numerical cross-check [N].** (`code/s5_numeric.py`; `logs/s5_numeric.log`.) Newton's method at 120 digits on
the eight equations, independent of the series code. Cubic points: at lambda_0 = lambda* + eps, eps = 1e-3 ... 1e-7,
the local slope of log|Q_L| against log eps tends to 2 at 1/2 and at all four real roots of vartheta_4 (2.00000 at
the smallest eps). Point P5: with s = f_4 fixed (which excludes the section) and lambda_0 unknown, the solutions for
s = 1e-2 ... 1e-7 have (lambda_0 - 1/2)/s -> 1.2499996 (exact: 5/4), f_1/s^4 -> 0.008000002, and the local slope of
log|Q_L| tends to 8.0000145; |Q_L|/s^8 -> 4.8982e-27, which is the exact leading coefficient
1/204158374560000000000000000 = 4.8981e-27.

## Positive controls

- C1 [X] (s1 (a)): the ten constant sections (f_d, t^(d-6)), (t^(d-6), f_d) satisfy the eight equations
  identically in lambda_0, as stated in prop:rank6 and lem:aac-central(b) [Q].
- C2 [X] (s1 (b)): for the degree-five dependent shapes of lem:depshapes (valuation m = 1..4, recurrence quoted
  from the note) the same minor code gives gcds of degrees 15, 10, 5, 0, of the form (lambda_0 - 1)^3 Phi_12,
  Phi_10, Phi_5, 1, as stated after lem:depshapes [Q].
- C3 [X] (s6, see below): the reduction of s4 applied to all ten constant sections gives multiplicities compared with
  the multiplicities 1,1,2,2,3,3,4,4,5,5 of lem:aac-central(b).
- C4 [N]: R6 confirms both orders and the leading coefficient at P5 with a method that does not use the series code.

**C3 result** (`code/s6_sections_control.py`, `logs/s6_sections_control.log`, exact over Q(lambda_0)): the
reduction gives multiplicity k = d - 6 for both (f_d, t^(d-6)) and (t^(d-6), f_d), d = 7..11, i.e. exactly
1,1,2,2,3,3,4,4,5,5 [X] (the Jacobian along the section has rank 8 for d = 7 and rank 7 for d >= 8). The first
nonzero coefficient phi_k vanishes, besides at 0 and 1, at the nodes where another branch of Z meets the section:
for (t^5, g_11) and (f_11, t^5) only at lambda_0 = 1/2 (as in R4); for (t^4, f_10) at 7/9 and (f_10, t^4) at 2/9;
for (t^3, f_9) at 6/7 and (f_9, t^3) at 1/7; for d = 8, 7 at quadratic nodes. The nodes 7/9 (j = 4) and 6/7
(j = 3) are those at which `o14_a2_quartic_b2` (from round3.md) ran its controls [Q], and the left/right pairs are
reflections of each other (lambda_0 -> 1 - lambda_0) [X]. (These crossings hold where the 7x7 block used is
invertible, i.e. away from the roots of its determinant, printed in the log.)

## Reproduce

From this folder (python3 with sympy and mpmath; exact arithmetic is Fractions, sympy rational functions and an own
number-field class in `code/core.py`):

    python3 code/s1_shapes.py          # about 2 minutes
    python3 code/s2_cubic_points.py 6  # seconds
    python3 code/s3_explore_t5.py      # seconds
    python3 code/s4_t5_branch.py 17    # NS = 17: minutes (run on the workstation); 12 takes 25 s
    python3 code/s5_numeric.py         # 10 s
    python3 code/s6_sections_control.py

## Open

Nothing for the lemma itself. Its use in prop:aac-a2 also needs the upper bound lem:aac-modular(b) (modulo primes
with a lifting argument; computed in ChatGPT's quartic-certificate.md and independently in F233), and the quoted
inputs listed in R3-R5.
