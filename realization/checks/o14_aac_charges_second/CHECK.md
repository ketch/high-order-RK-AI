# CHECK: lem:aac-charges (sec5_aa_curves.tex), second independent exact computation

Date: 2026-12-14. Checked against the note's notation (lambda_0, vartheta_4, Q_L, S^L, X, Z; see NOTES.md).
Own code only (`code/`), written before reading `realization/checks/o14_a2_quartic_b2`; no ChatGPT code run or
imported. Details and reproduction: NOTES.md.

## Verdict

**The lemma is correct** [X, P, given Q]. Every point it counts exists where the note says, is inadmissible, and has
the stated order; the orders are in fact exact:

| Node | Point of X | Inadmissible because | ord of Q_L (lemma: at least) | Places |
|---|---|---|---|---|
| each root of vartheta_4 | f = lambda_0^2 t - 5 lambda_0 t^2 + 5 t^3, g* unique | f_5 = 0 (also f_4 = 0) | **2** (2) [X] | one, unramified [X, P] |
| lambda_0 = 1/2 | same shape, g* = (1, -18, 84, -132, 66) | f_5 = 0 | **2** (2) [X] | one, unramified [X, P] |
| lambda_0 = 1/2 | f = t^5, g = g_11 (on the section (t^5, g_11)) | f_1 = 0 | **8** (8) [X] | one branch of X, unramified [X, P] |

Hence (2 lambda_0 - 1)^10 vartheta_4^2 divides N_L and Norm_{Q_R} [P, given eq:aac-normord and the reflection
statement, both quoted from the note].

## What was checked, with labels

1. [X] The cubic shape is derived, not taken from the note: the cubics t + a t^2 + b t^3 with dependent central
   columns are t, t - 2t^2/lambda_0 and t - 5t^2/lambda_0 + 5t^3/lambda_0^2; the last satisfies
   (t - lambda_0)(tf - 2Jf) = 10 J^2 f.
2. [X] For this f, the 8x5 system in g has gcd of 5x5 minors lambda_0^6 (2 lambda_0 - 1) vartheta_4 and gcd of 4x4
   minors lambda_0^2: the shape lies on Z exactly over 1/2 and the roots of vartheta_4 (for lambda_0 not in {0, 1}),
   with a unique partner. vartheta_4 is irreducible over Q and symmetric under lambda_0 -> 1 - lambda_0.
3. [X, P] At these five points the 8x8 Jacobian in affine coordinates has full rank: smooth points of Z, local
   parameter lambda_0 - lambda*, one unramified place. Exact power-series branches (over Q and Q[x]/(vartheta_4))
   satisfy all eight equations to the working precision; f_1 f_5 g_1 g_5 has order 1 on them, so by
   lem:aac-central(b) [Q] they lie on X. Q_L has order exactly 2 (nonzero tau^2 coefficient in the field).
4. [X] f = t^5: the kernel in g is spanned by g_11 for every lambda_0 != 0; (t^5, g_11) satisfies the eight equations
   identically; the Jacobian along it has rank 7 for every lambda_0.
5. [X, P] Exact reduction along the section with coefficients in Q(lambda_0) (s = f_4; seven equations solved by the
   implicit function theorem, 7x7 block determinant c lambda_0^4, invertible at 1/2): the remaining equation is
   s^5 psi with psi = phi_5 + phi_6 s + ..., phi_5 proportional to (2 lambda_0 - 1), phi_6(1/2) != 0. So the section
   has multiplicity 5 in Z, and through (1/2, t^5, g_11) passes exactly one other branch, smooth, transversal,
   lambda_0 - 1/2 = (5/4)s + O(s^2). On it f_1 has order 4 (f_1 f_5 g_1 g_5 not identically 0), so it lies on X
   [P, Q: lem:aac-central(b)]. Q_L has order exactly 8 on it (to s^14); Q_L vanishes identically on the section.
6. [P, given Q] Divisibility by eq:aac-normord; the two points over 1/2 are distinct; reflection identities [X].
7. [N] Newton at 120 digits along X: local slopes of log|Q_L| tend to 2.0000 at the five cubic points and to 8.0000
   at the t^5 point, with (lambda_0 - 1/2)/f_4 -> 5/4 and |Q_L|/f_4^8 -> 4.898e-27 = the exact leading coefficient.
8. Positive controls [X]: the ten constant sections satisfy the eight equations identically (C1); the minor code
   reproduces the degrees 15, 10, 5, 0 of the gcds after lem:depshapes (C2); the reduction code applied to all ten
   constant sections returns their multiplicities 1,1,2,2,3,3,4,4,5,5 exactly as in lem:aac-central(b) (C3).

Quoted, not rechecked here: lem:aac-central(b) (only components of Z on which f_1 f_5 g_1 g_5 is not identically zero
are X); eq:aac-normord with H_f, H_g the norms of w_1(f), w_1(g); the reflection relation between Norm_{Q_R} and N_L.

## Differences from the note (wording; none affects the result)

D1. **Reference to lem:depshapes.** The lemma calls the point "the dependent shape of valuation one and degree three
of lem:depshapes". lem:depshapes treats degree five only (its factor 7(5-m) comes from deg f = 5). The shape here is
the degree-three analogue, with factor (3-1)(3+2) = 10: f proportional to lambda_0^2 t - 5 lambda_0 t^2 + 5t^3, so
also f_4 = 0. Suggest writing the shape explicitly, e.g. "a point with f proportional to
lambda_0^2 t - 5 lambda_0 t^2 + 5 t^3 (a cubic; its four central columns are dependent, since
(t - lambda_0)(tf - 2Jf) = 10 J^2 f)".

D2. **Why the f_5 = 0 points lie on X.** The note argues: "neither f nor g is a monomial, so these points lie on no
component over the ten constant roots, hence on X". This needs that every component over a constant root consists
of pairs with a monomial side; lem:aac-central(b) as stated only says that one side keeps a zero outer coefficient,
which a point with f_5 = 0 also has. A self-contained argument: each of these points is a smooth point of Z
(full-rank Jacobian, item 3), so exactly one component passes through it, and on that component f_1 f_5 g_1 g_5 is
not identically zero (it has order 1 along the branch), so by lem:aac-central(b) it is X.

D3. **The t^5 point.** "computed by following X to order seven away from the constant component" is correct but
could say more: the section (t^5, g_11) is a component of multiplicity five of Z (the Jacobian has rank 7 along all
of it), Q_L vanishes identically on it, and the branch of X through the point is smooth, transversal to the section
and unramified over the lambda_0-line, with uniformizer f_4 (in the chart f_5 = g_1 = 1). The order 8 is in that
uniformizer, which is also lambda_0 - 1/2 up to a unit, so it enters eq:aac-normord directly.

D4. **Exact orders.** The orders are exactly 2, 2 and 8 (the lemma states lower bounds; lower bounds suffice for its
use).

## Comparison with the first computation (o14_a2_quartic_b2, read after this check was done)

Agrees: orders exactly 2 (at 1/2 and at the roots of vartheta_4) and 8, smooth branches, multiplicity 5 of the
section, smooth moving branch at the t^5 point. Differences of method: here the shape is derived from the dependence
minors and the nodes from the gcd of the 5x5 minors (b2 takes both from the README); the reduction at t^5 is done
with coefficients exact in Q(lambda_0), so the multiplicity 5 holds identically in lambda_0 and phi_5 is seen to
vanish only at lambda_0 = 1/2 (b2: truncated bivariate series at the point, to total degree 17); here the chart
coordinate s = f_4 is the uniformizer (b2 uses another coordinate x; consistent); an independent numerical
continuation [N] is added. b2's control values "j = 4 at w = 7/9 gives 6, j = 3 at w = 6/7 gives 4" refer to other
sections; C3 here finds that X meets (t^4, f_10) exactly at 7/9 and (t^3, f_9) exactly at 6/7 (orders of Q_L there
not computed, as they are not part of the lemma).

## Answer to the referee's point

With this check, lem:aac-charges has two independent exact computations with own code (o14_a2_quartic_b2 and this
folder), so finding 5(c) of `writeup/order14/drafting/review/REVIEW.md` is resolved for this step.
