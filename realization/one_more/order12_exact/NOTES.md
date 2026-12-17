# Exact 19-stage methods of order 12: the degree of the coefficient field

Date: 2026-12-17. Task from the realization supervisor: find an explicit 19-stage Runge-Kutta method of classical
order 12 with exact coefficients in a number field of small degree (for a Lean proof that 19 is the minimum).
Labels: [P] proved here by hand (not checked by anyone else), [X] exact computation, [M] modulo a prime,
[N] numerical, [Q] quoted (location given), [H] heuristic.

**Result.** An exact explicit Runge-Kutta method with 19 stages and classical order 12 was constructed, but its
coefficient field has degree **96** (a field K12 of degree 12, defined by a polynomial h12 with integer coefficients
below 2.5e13, followed by three quadratic extensions), and the coefficients of the step-2 data have about 2000-4400
digits in the basis of K12. This is probably too large for the Lean checker.
- It lies on the branch c_8 = c_3 = c_4/2 of the construction of CHECK.md (the branch of the methods `balanced`,
  `minerr`, `smallcoef` of `../order12_opt`). On this branch the node structure is forced into K24 = K12(sqrt(delta))
  of degree 24 [X]; the other factor 4 comes from the last two nonlinear equations at rational (c_11, h6) [X].
- On the generic branch (the stored methods `small` and `first`), the "middle system" that fixes the nodes has 228
  genuine solutions [M]; the real solutions have degree >= 33 over Q [M + N + H].
- c_11, c_2 and one more parameter (h6 or r2) are free; c_11 enters only linearly (Section 1.3).
- Checks: the tableau, written exactly in the tower layout (52 MB), satisfies all 7813 order conditions exactly in
  the degree-96 field, by our own exact evaluation of every tree in K96 [X]; three trees of order 13 have nonzero
  residuals [X]. spancheck modulo a prime at 4 points of the tower: order 12 holds, order 13 fails [M]. At two real
  points all conditions hold to 1e-102 in an independent decimal test, order 13 fails [N]. The real points are
  selected with exact sign computations only (Sturm sequences, Tarski queries), no interval arithmetic [X].
  The exact spancheck run on the full tableau: Section 7.

## 0. Notation

The parametrization is that of `realization/checks/one_more_order12_nonlinear/CHECK.md`, Sections 2-4, and its
code `halves.py` [Q]: left half (stages 1..11) with nodes 0, c_2, a/2, a, a, x6, x6, x8, x9, x10, x11; right half
(reflected, stages 19..12) with nodes 0, h2, h3, d, d, h6, h7, h8 and parameters rho, sig (h7 = (d - h6)/(1 + rho h6));
theta mixes stages 15, 16. Scaled left nodes: v_i = x_i/a (i = 6, 8, 9, 10), tau = t/a. r2 = h2/d, r3 = h3/d.
Dh(v) = v^3 (6v^2 - 15v + 10) (= 30 int_0^v (t(t-1))^2 dt), Dh8 = Dh(v8) - 30 (v8 - v6) v8^2 (v8 - 1)^2.
D_x, D2_x: first and second derivative at x; delta_x: value at x. tL: t times the derivative of the shifted Legendre
polynomial of degree 6; Lt(tau) = (tL)(a tau). Lambda_F(g) = int_0^1 g(s) F(1 - s) ds (the pairing `pair(g, F)` of
halves.py). q = s(s - d). f5: the polynomial with B_5 = <f5> after stage 10 (CHECK.md Section 2); F = f5 in the
variable t.

## 1. Structure of the equations (found here)

**1.1 Stage 9 (E1) [X].** For V8 = {P in tau P_4: P(v6) = Dh(v6) P(1), P(v8) = Dh8 P(1)} (the polynomials of B_5 after
stage 8, CHECK.md Section 2), the 6 x 6 determinant of [J V8, (tau - v9) V8] is, up to nonzero factors,
v9 (v8 - v9) E1 with E1 *bilinear* in (v8, v9) (and symmetric in them):
E1 = 6v6^3(v8 - 1)(v9 - 1) - 15v6^2(v8 v9 - v8 - v9) - 14v6^2 + 10v6 v8 v9 - 11v6(v8 + v9) + 10v6 + v8 v9.
So v9 is a rational function of (v6, v8) (`identities.py`, part 1). On E1 = 0 the stage-9 functional is
nu9 = D_v6 - Dh(v6) D_1 + gam D_0, gam = (v6 - 1)^3 (v6 - v8)(v8 - 1)(6v6^2 - 15v6 + 10) / (v8 (6v6^2 v8 - 6v6^2 - 15v6 v8 +
14v6 + 11v8 - 10)) [X, part 2]. Both stored methods satisfy this [N].

**1.2 Stages 9, 10 (E2, E3).** E2: nu9(Lt) = 0 is a polynomial of degree 5 in a and 2 in v8 (degrees (6, 2, 5) in
(v6, v8, a)). The stage-10 functional lies in span(D_0, D_v8 - Dh8 D_1, D2_v6 - Dh(v6) D2_1 + gam D2_0) plus nu9, and E3
(nu10(Lt) = 0) is a 3 x 3 determinant whose main factor has degrees (11, 6, 5, 2) in (v6, v8, a, v10): **quadratic in
v10** [X, flint factorization in `middle_flint.py`].

**1.3 The join: c_11 is free [P]+[N].** Write F = f5 (absolute variable t) and Lambda_F(g) = int_0^1 g(s) F(1-s) ds.
Integration by parts gives Lambda_{JF}(g) = Lambda_F(J g), and s J h = J(s h) + J J h [X, part 3]. At both stored
methods (and, by the count below, at every solution of this branch) the three numbers
  pair(q^2, JF), pair(s q^2, JF), pair(J q^2, JF)
vanish [N: below 1e-33 at the stored methods, against 1e2..1e4 after a perturbation of 1e-3]. Then the first three of
the six join equations of CHECK.md Section 3 (those with w = J q^2 and with (s - h8) q^2 against JF) hold for every
x11 and h8, since pair(J q^2, F) = 30 pair(q^2, JF) and pair(J q^2, tF) = -pair(J(s q^2) + J J q^2, F) = 0, and the
other three determine h8, rho, sig rationally for each x11 (`point1.py`). Checked [N]: with the middle point of the
small method and x11 = 1/3 instead of the stored value, all nine equations hold to 1e-42. This is the statement of
`../order12_nonlinear/NOTES.md` Section 4 that c_11 is free [Q], made explicit.
So the linear-problem part splits into:
- the **middle system**: unknowns v6, v8, a, v10, d; equations E2, E3 and the three pairings above
  (equivalently d = 2 lam3/(3 lam2), 9 lam2 lam4 = 8 lam3^2, 27 lam2^2 lam5 = 20 lam3^3, lam_k = pair(s^k, JF));
  this is a 0-dimensional system (Section 2);
- x11 free; h8, rho, sig in Q(middle point, x11).
(The 9-equation system also has another component, on which pair(J q^2, F) != 0 and x11 is determined; its fiber over
a fixed v6 has 336 points modulo 5 primes [M]. The stored methods are not on it. Not studied further.)

**1.4 Step 2 (the three nonlinear equations).** t_19 does not involve theta (mixing changes only stages 15, 16). Since
stages 15 and 16 have the same node y = 1 - d, the equations sum b t^2 = sum b c t^2 = 0 give
(i) S1 - y S0 = 0, free of theta, and (ii) with u = theta/(1 - theta) a *linear* equation for u (the u^2 terms cancel)
[P; `construct.py`, function theta]. So step 2 is: t_19 = 0 and S1 - y S0 = 0 in (r2, r3, h6), and theta is rational.
Numerically at the small method [N, rational fits at 80 digits, `step2` scripts]: both equations are symmetric in
(r2, r3); t_19 is linear-fractional in (sigma1, sigma2) = (r2 + r3, r2 r3); t_19 has degrees (1, 1, 2) and S1 - y S0
degrees (3, 3, 6) in (r2, r3, h6) (numerator degrees); in x11 they have degrees 2 and 12. For a fixed h6, after
eliminating sigma1 and removing the spurious root r2 = r3, there are 2 solutions (sigma1, sigma2), and r2, r3 are the
roots of z^2 - sigma1 z + sigma2. So for rational x11 and h6, step 2 adds at most a tower of two quadratic extensions
to the field of the middle point.
The whole construction (middle point, x11, c2, r2, r3, h6 -> tableau) is `construct.py` on top of `exact_halves.py`
(the formulas of halves.py and certify.py in exact arithmetic over any field). Check [N]: from the refined middle
point of the small method and its stored (x11, r2), it reproduces `search/solutions/s19_p12_realization_small.txt` to
5.5e-73.

## 2. The middle system on the generic branch (v8 != 1/2): about 228 solutions

Polynomial form: `middle_flint.py` (flint, exact over Q), msolve inputs from `gen_middle_flint.py`, analysis of the
outputs in finite fields F_p[T]/(g) for each irreducible factor g of the eliminating polynomial (`analyze_mid.py`,
`coord_poly.py`). Saturation by a, c5 (leading coefficient of f5), lam2, lam3 and the factors removed from E2, E3, f5.
Without saturation by lam2 there is a spurious 1-dimensional set (all lam_k = 0, d arbitrary; 24 points over a fixed
d) [M].

| form | prime | solutions | degenerate | genuine (pass all checks) | factor degrees of the genuine part |
|---|---|---|---|---|---|
| d eliminated | 1073741789 | 324 | 96 (h8 = d) | 228 | 6, 6, 6, 8, 66, 136 |
| d eliminated | 1073741783 | 324 | 96 | 228 | 2, 2, 2, 2, 2, 5, 5, 8, 12, 12, 21, 21, 27, 27, 80 |
| d eliminated | 1073741741 | 324 | 96 | 228 | 1, 1, 2, 2, 4, 4, 4, 26, 26, 79, 79 |
| with d, light saturation | 1073741789 | 546 | 222 + 96 | 228 | as in line 1 |
| with d, light saturation | 1073741783 | 546 | 222 + 96 | 228 | as in line 2 |

All [M]. "Genuine": the middle equations hold in F_p[T]/(g), the nodes 0, a/2, a, x6, x8, x9, x10 are distinct, and the
full step-1 point (x11 = 2/5) and both halves (r2 = 7/5, r3 = 2/3, h6 = 4/5) can be built without a zero division;
the 96 "degenerate" points have h8 = d (division by zero in the right half). Cost: about 15 minutes and 13 GB per
prime (d eliminated), 21 minutes and 6 GB (with d); the fully saturated form with d was stopped by the 32 GB cap.
**Structure [M]:** the 228 points come in 114 pairs with equal (v6, a, v10, d) and two values of v8 (at all three
primes). The minimal polynomials over F_p of v6 (equally a, v10, d) have degrees 3, 4, 6, 33, 68 | 1, 2, 2, 4, 5, 12, 21,
27, 40 | 1, 1, 1, 2, 4, 26, 79. So the degree over Q of an irreducible factor of the (degree-114) polynomial of v6 is
one of 3, 4, 6, 7, 9, 33, 81, ... [M: subset sums common to the three patterns]. No v6 of a genuine solution is
rational (no linear factor modulo 1073741789) [M].
**The real solutions** of this branch listed in `../order12_opt/NOTES.md` Section 3 [Q] (7 of them refined here to
600 digits, `generic_lll.py`, including the stored methods `small` and `first`) satisfy no integer polynomial
relation for v6 of degree <= 9 with coefficients below 10^(570/(n+1) - 20) (LLL) [N]. With the list above, v6 has
degree >= 33 over Q at each of them [M + N], so every exact method through these middle points has a coefficient
field of degree >= 33 (the tableau contains c4 = a and c6 = a v6), probably 66 or more with v8.
**p-adic test for small factors [M + H]** (`padic3.py`): at p = 1073741741 the genuine points whose v6 has degree
<= 4 over F_p were lifted by Newton's method in the Galois rings GR(p^64, n) (n <= 8) and their v6-factors over Z_p
(degrees 1, 1, 1, 2, 4) multiplied in all combinations of total degree <= 9: no product has coefficients that are
rationals with fewer than about 190 digits in numerator and denominator together (rational reconstruction modulo
p^64, about 10^576).
Since a factor over Q of degree <= 9 must reduce to such a product at this prime, the v6-polynomial of the generic
branch has no factor over Q of degree <= 9 unless its coefficients have more than about 190 digits [H: the height
bound is an assumption, not proved]. So on the generic branch the middle point has degree >= 33 over Q in all
likelihood, and the branch c_8 = c_3 (Section 3) is the better one. Positive control (`padic3_control.py`, the same code on the branch c_8 = c_3,
system E2, E3, F4, F5 in (v6, v9, a, v10)): at the primes 1073741789, 1073741783, 1073741741 and 1000000007 the
product of the lifted v6-factors (degrees 1+2+4+5, 1+2+4+5, 1+11, 1+3+8) reconstructs h12/47258968064 exactly; at
1000000009 the lifted factors (1, 1) do not cover h12 and nothing is found, as expected.

## 3. The branch c_8 = c_3 (v8 = 1/2): a field of degree 12, then quadratic extensions

`../order12_opt/NOTES.md` Section 3 [Q] lists three real middle solutions with x8 = a/2 "to 33 digits" (the methods
`balanced`, `minerr`, `smallcoef` and `opt_try1` lie on two of them). Here:
- The stage-9 determinant has the factor 2 v8 - 1 (`identities.py`, part 1), so at v8 = 1/2 the condition E1 holds
  for every v9 [X]; nu9 is the left kernel of the 6 x 6 matrix [J V8, (tau - v9) V8] (rank 5) [X, `half_flint.py`].
- On this branch, f5 divided by its content has coefficients of degree <= 1 in v6 and does not depend on v9, v10, a
  [X]. So the pairing conditions (equivalently F4 = 9 lam2 lam4 - 8 lam3^2 = 0, F5 = 27 lam2^2 lam5 - 20 lam3^3 = 0)
  involve only (v6, a): two equations of degrees (2, 6) and (3, 9) in (v6, a) [X].
- Res_a(F4, F5) = const * v6^6 * (500 v6^4 - 1980 v6^3 + 2481 v6^2 - 630 v6 + 45)^3 * h12(v6), with h12 irreducible of
  degree 12 over Q [X, flint]:
  h12 = 47258968064 t^12 - 598854423552 t^11 + 3323565633344 t^10 - 10449259909440 t^9 + 20184434620784 t^8
      - 24360460056960 t^7 + 17997412397116 t^6 - 7856152974660 t^5 + 2069472446041 t^4 - 333727218462 t^3
      + 32291718481 t^2 - 1723661940 t + 39051540.
  The quartic factor is removed by the saturation (the msolve count of the whole branch system is 24 = 2 x 12 [M]);
  it was not examined further.
- Over K12 = Q[t]/(h12) (t = v6): gcd(F4, F5) in a has degree 1, so a is in K12 [X]; d = 2 lam3/(3 lam2) is in K12
  [X]; E2 is a quadratic in v9 over K12, and v10 is the *other root of the same quadratic* (E3 vanishes exactly at
  (v9, v10) = (root1, root2) and at the swapped pair) [X]; its discriminant delta is not a square in K12
  (Res_t(h12, x^2 - delta) is irreducible of degree 24) [X]. So the left half and d generate K24 = K12(sqrt(delta)),
  [K24 : Q] = 24, and every exact method on this branch has a coefficient field containing K24 [X].
- h12 has 4 real roots; delta > 0 at three of them: (v6, a, d) = (0.110334, 0.647195, 0.540210),
  (0.152282, 0.500174, 0.087709), (0.174582, 1.035807, 0.655030): the three solutions of `../order12_opt` [N].
- With x11 = 1/10 (any rational x11 works), all nine linear-problem equations hold exactly in K24 [X, `exact_half.py`].

## 4. Step 2 on the branch c_8 = c_3, and the exact method

For x11 = 1/10, h6 = 39/50, c2 = 1/4 (all rational; chosen near the method `balanced`), computed exactly over K24
(`step2_line.py`):
- t_19 is linear-fractional in (sigma1, sigma2) (exact interpolation from 30 rational points (r2, r3), nullspace of
  dimension 1) [X]; on t_19 = 0, sigma1 = al + be sigma2 with al, be in K24.
- Along this line (r2 rational, r3 = (al - r2)/(1 - be r2) in K24), S1 - y S0 is N(sigma2)/D(sigma2) with N, D of
  degree <= 2 (exact interpolation from 12 points; degree <= 3 gave a 2-dimensional nullspace, degree <= 2 a
  1-dimensional one) [X]. N is a quadratic; its discriminant disc lies in K12 and neither disc nor disc*delta is a
  square in K12 (both resultants irreducible of degree 24) [X], so disc is not a square in K24 and sigma2 generates
  K48 = K24(sqrt(disc)) [X].
- r2, r3 = (sigma1 +- sqrt(disc_r))/2, disc_r = sigma1^2 - 4 sigma2 in K48: K96 = K48(sqrt(disc_r)) (whether disc_r
  is a square in K48 was not tested).
- Numerically, at the embedding v6 = 0.110334 (either sign of sqrt(delta): it exchanges c_9 and c_10):
  sigma2 = 0.0315252 with (r2, r3) = (0.497316, 0.0633907), or sigma2 = 0.583179 with (r2, r3) = (1.08602, 0.536989),
  all real [N]. At the embeddings v6 = 0.152282 and 0.174582 there are real choices too.
- In K96: all nine linear-problem equations, t_19 = 0 and S1 - y S0 = 0, and then all three nonlinear equations
  (with theta from the linear equation for u) hold exactly [X, `build_exact.py`].
Why not fewer extensions: with x11 fixed, the curve of (h6, sigma2) is a double cover of the h6-line whose
discriminant has degree > 20 in h6 [N, rational fit at the balanced embedding], so a choice of h6 that makes sigma2
lie in K24 is not to be expected; fixing r2 instead of h6 gives h6 of degree 8 over K24 [N, Section 1.4].
- The step-2 data do not involve w: on t_19 = 0, sigma1 = 1/2 + be sigma2 with be in K12, and the coefficients of N
  are in K12 [X] (the step-2 equations are symmetric under w -> -w, i.e. under exchanging c_9 and c_10).
- Degree of the coefficient field [X, `square_test.py`, `sqtest2.py`]: delta, disc and delta*disc are not squares in
  K12, so K12(w, s) has degree 48; the norm of disc_r from K12(s) to K12 is not a square in K12, so disc_r is a
  square neither in K12(s) nor (with delta) in K12(w, s). Hence K96 = K12(w, s, r) has degree 96 over Q, and it is
  generated by the tableau (c_6/c_4 = t, c_9 and c_10 give w, the nodes 1 - r2 d and 1 - r3 d give r2, r3 and with
  them s and r). **So this exact method has a coefficient field of degree exactly 96: a degree-12 field followed by
  three quadratic extensions.**

## 5. Checks of the method

| check | result |
|---|---|
| construction equations in K96 (`build_exact.py`) | all 9 linear-problem equations, t_19, S1 - y S0, and the 3 nonlinear equations are exactly 0 [X]; by CHECK.md Section 5 (Lemma 3) [Q, P there] and Section 4 this gives order 12 for the tableau assembled from these data |
| real points of the tower (`numeric_method.py`, 130 digits) | 20 real points (t = 0.110334: 8, t = 0.152282: 4, t = 0.174582: 8); at each, the 12 construction residuals are below 1e-159 [N] |
| all 7813 trees (`supervisor_alltrees.py` of the order-12 check, own tree generator, 110-digit integers) at real points 1 and 14 | all conditions through order 12 hold to 1.5e-102 and 7.1e-103; order 13: first 3000 trees, max residual 1.0 and 23 (fails) [N] |
| spancheck modulo p at an F_p-point of the tower (`modp_method.py`: the same construction over F_p), p = 1000000349, 1000000411, 1000000433 | "all rooted-tree conditions through order 12 hold" at each prime; with P = 13 "first failure at order 13" (tree [[[*]],[[*]],[[*]],[[*]]]) [M]; control: a_(17,3) + 1 fails at order 2 [M] |

Real point 1 (t = 0.110334, the middle point of `balanced`): nodes 0, 1/4, a/2, a, a, x6, x6, a/2, 0.149552, 0.896879, 1/10,
0.889023, 0.910407, 0.22 (= 1 - h6 = 11/50), 0.459790 (twice), 0.965756, 0.731345, 1; max |a_ij| = 160.5,
max |b_i| = 0.683. Real point 14 (t = 0.174582, the middle point of `smallcoef`): nodes in [0, 1.0358],
max |a_ij| = 7.03, max |b_i| = 0.815. Decimal tableaux of all 20 real points (130 digits) are written by
`numeric_method.py` (not stored; regenerated in about a minute).

**Choice of a real point without interval arithmetic [X]** (`realsign.py`). The order conditions are identities in the
tower algebra, so they hold at every one of its 96 points; a real method is obtained by choosing a real point. This
needs only exact sign evaluations of polynomials with rational coefficients at rational points:
1. Sturm sequence of h12 and exact bisection give rational isolating intervals of its 4 real roots, e.g.
   (1895515625/17179869184, 947765625/8589934592) for t = 0.11033..., (2999296875/17179869184, 749828125/4294967296)
   for t = 0.17458....
2. For g in K12 (a polynomial in t), the sign of g at the root in an isolating interval (lo, hi) is
   V(lo) - V(hi) for the signed remainder sequence of (h12, h12' g) (Sylvester's theorem; gcd(h12, g) = 1 checked).
   Applied to delta, disc, z0, z1 and z0^2 - z1^2 disc, where disc_r = z0 + z1 s.
3. Then w = +-sqrt(delta) and s = +-sqrt(disc) are real iff delta > 0, disc > 0, and r = +-sqrt(disc_r) real iff
   disc_r > 0, whose sign for each sign of s follows from the signs in 2.
Result: delta < 0 at the root 0.134326 (no real point); at 0.110334 and 0.174582 all 8 sign choices are real; at
0.152281 the 4 choices with s = +sqrt(disc) are real: 20 real points, as found numerically [X].
ChatGPT's description of the method `smallcoef` (`cgpt/order12-exact/README.md` [Q], read only) uses d = 1 - c16 as
generator of the same degree-12 field: its polynomial P(d) = 2415265875 d^12 - ... + 368 vanishes at our d [X,
`check_P.py`], so Q(d) = K12 (P irreducible [Q]). Its method fixes r2 = 427/1000 and takes h = 1 - c14 as a root of a
further equation of degree 8 over K24 (field degree up to 192 [Q, coordinator's check modulo 100019]); the choice of
rational (c11, h6) here gives 96.

## 6. Coefficient sizes

In the basis 1, t, ..., t^11 of K12 the data have these sizes (digits of numerator plus denominator of the largest
coefficient) [X, `sizes.py` on the workstation]: h12 14 digits (integer coefficients); a 116; delta = q1^2 - 4 q0 q2
82; be 433; N2 2170; disc 4222 (4430 after division by 4 N2^2). The step-2 data are thus of height about 10^2000 per
coefficient, and the tableau entries (96 rational coefficients each in the tower basis t^i w^j s^k r^l) are larger
still. Full tableau in the tower layout: see Section 7.

## 7. The exact tableau file and its checks

`build_exact.py 1/10 39/50 1/4 s19_p12_exact_c8half.txt` (one core, 34 minutes, about 130 MB resident) assembles the
tableau in K96 (all assembly checks pass: eta != 0, upper triangle 0, a_(16,15) = 0, row sums = nodes, sum b = 1 [X])
and writes it in the tower layout of spancheck.py: lines `var t` (h12 made monic), `var w w^2 - (delta(t))`,
`var s s^2 - (disc(t))`, `var r r^2 - (disc_r(t, w, s))`, then the 171 entries a i j and 19 weights b i as
polynomials in t, w, s, r with rational coefficients. The file has 52 MB (coefficients of thousands of digits); it is
kept on the workstation (in this task's folder there, not in the repository) and is regenerated by the
command above from the scripts of this folder.

| check | result |
|---|---|
| spancheck.py, exact (no prime), P = 12 | not finished: stopped after 71 minutes (492 MB) without output. The limit is the construction of the 96-dimensional tower algebra (its multiplication table) from relations whose coefficients have thousands of digits: in a separate timing run `build_tower` alone had not finished after 25 minutes. Not run at P = 13 (order 13 fails by the exact tree check and modulo p) |
| spancheck.py FILE 12 auto / FILE 13 auto (prime 1000000271, 4 points of the tower over F_p) | "all rooted-tree conditions through order 12 hold" at all 4 points; P = 13: "first failure at order 13", tree [[[*]],[[*]],[[*]],[[*]]], at all 4 points [M]; 0.25 s each |
| own code, exact in K96 (`exact_trees.py`): 17 trees of order <= 5, 5 trees of order 11-12 (tall, bushy, mixed), 3 trees of order 13 | residuals of the 22 trees of order <= 12 exactly 0; the 3 trees of order 13 nonzero [X]; 2.5 minutes |
| own code, exact in K96, ALL 7813 trees of order <= 12 (`exact_alltrees.py`, 10 shards) | every residual b.u(t) - 1/gamma(t) is exactly 0 in K96, for all 7813 trees [X]; 10 shards of 781-782 trees, 31 minutes and at most 1.75 GB each (`logs/exact_alltrees_summary.log`) |
| the file evaluated at its 20 real points (`to_decimal.py`, 130 digits) against `numeric_method.py` (the construction in mpmath) | agreement to 2e-162 at all 20 points [N] |
| all 7813 trees at real points 1 and 14 of the file (`supervisor_alltrees.py`) | order 12: 1.5e-102 and 7.1e-103; order 13 fails (1.0, 23) [N] |

## 8. Files

| file | content |
|---|---|
| `startvals.py` | parameters of a stored method in the parametrization of halves.py (Newton) |
| `exact_halves.py` | halves.py and the tableau assembly of certify.py in exact arithmetic over any field |
| `fields.py` | F_p (nmod), F_p(x) (RF), number field Q[x]/(m) (NF), finite field F_p[T]/(g) (FQ), quadratic extensions (T2, quad_ext) |
| `identities.py` | Section 1.1, 1.3 identities [X] (sympy, 20 s) |
| `linsys.py`, `linsys2.py`, `verify_linsys.py`, `model.py`, `verify_model.py`, `gen_msolve.py` | first polynomial forms of the 9 equations (with x11 as a free unknown: 1-dimensional), msolve inputs |
| `reduced.py`, `gen_reduced.py` | the component with pair(J q^2, F) != 0 (336 points over a fixed v6) |
| `middle_flint.py`, `gen_middle_flint.py`, `analyze_mid.py`, `coord_poly.py`, `small_factors.py`, `msparse.py` | the middle system on the generic branch, msolve inputs and analysis in finite fields (Section 2) |
| `padic.py`, `padic_run.py`, `padic2.py`, `padic3.py`, `padic3_control.py` | p-adic lifting of middle solutions in Galois rings and the test for small factors over Q, with its positive control (Section 2) |
| `hp_middle.py`, `minpoly_test.py`, `generic_lll.py` | high-precision middle points and LLL tests for small minimal polynomials |
| `half_flint.py`, `gen_half.py`, `half_core.py`, `half_roots.py`, `half_tower.py` | the branch c_8 = c_3: h12, a in K12, the v9/v10 quadratic (Section 3) |
| `exact_half.py` | exact step-1 point in K24 and the check of the nine equations |
| `point1.py`, `construct.py` | step-1 point from a middle point and x11; theta; tableau from all data |
| `step2_exact.py`, `step2_line.py`, `square_test.py` | step 2 exactly over K24 (Section 4); square tests by resultants |
| `build_exact.py` | the tableau in K96 and the tower-layout file |
| `realsign.py` | exact choice of the real points (Sturm sequences, Tarski queries; Section 4) |
| `check_P.py` | ChatGPT's degree-12 polynomial P vanishes at our d |
| `exact_trees.py`, `exact_alltrees.py` | own exact evaluation of trees in K96 from the tableau (a sample; all 7813 trees in shards) |
| `cmp_dec.py` | comparison of the decimals of the exact file with the mpmath construction |
| `time_span.py` | timing of spancheck's tower algebra on the exact file (run from the spancheck folder) |
| `numeric_method.py`, `modp_method.py`, `to_decimal.py` | evaluations at real points (decimal tableaux) and at F_p-points (for spancheck modulo p) |
| `num_*.py` | numerical experiments quoted in Sections 1.3, 1.4, 4 (run from this folder) |
| `logs/` | outputs quoted in this file (msolve analyses, checks, spancheck modulo p, exact tree checks) |
| `exact_data_x11_1o10_h6_39o50_c2_1o4.txt` | the exact data of the method: h12 and the K12 elements a, q9, al, be, N (87 KB) |
| `methods/s19_p12_c8half_real_1.txt`, `methods/s19_p12_c8half_real_14.txt` | 130 digits of the method at real points 1 and 14 |

Workstation runs used python-flint 0.9 and msolve built from current source (the build named in the project CLAUDE.md). The largest
completed job: the d-eliminated middle system modulo one prime, 15 minutes, 13.2 GB resident. One job (the fully
saturated middle system with d) was stopped by the 32 GB cap; it was not needed (the d-eliminated form gives the same
genuine solutions).

## 9. Open

- An exact tableau with smaller field degree: on the branch c_8 = c_3 the factor 24 is forced [X]; the remaining
  factor 4 comes from step 2 at rational (x11, h6) and might drop for special parameters (a point over K24 of a
  curve of high genus; not found). Other branches (reflected end of type A-II, `../order12_nonlinear/NOTES.md`
  Section 6) were not studied and might have smaller middle systems.
- The generic branch: whether the (degree-114) v6-polynomial has a factor of degree 3, 4, 6, 7 or 9 over Q (allowed
  by the factorization patterns modulo three primes). If such a factor exists and has real points that give valid
  methods, the field could be smaller than 24; none of the 7 known real solutions of that branch lies on such a
  factor [N].
- The 336-point component (x11 determined) was not studied.
