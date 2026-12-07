# Order 12, 18 stages, h = 0: impossible over every field of characteristic 0

Date: 2026-12-07. Status: **complete proof by hand of Theorem 1 below; checked by the supervisor and independently in `../checks/order12_h0/CHECK_H0.md` (no error found).** No computer algebra is needed; the scripts listed in Section 7 repeat the algebra exactly and test the statements on data.
Labels: [P] proved here; [X] computed exactly in characteristic 0; [M] exact modulo a prime; [Q] quoted from another file.

**Theorem 1 [P].** Let K be a field of characteristic 0 and p = 12. There is no generalized tableau with the fewest possible stages n = 18 and h = bA - b(I-C) = 0.

**Corollary.** With the corollary in `NOTES.md`, Section 2 (n = 18 at order 12 forces h = 0; checked independently in `../checks/order12/CHECK_ORDER12.md`), Cat(12,18) is empty over every field of characteristic 0, and order 12 needs at least 19 stages. Nothing else from `NOTES.md` is used here.

| Case (n = 18, h = 0) | Status | Where |
|---|---|---|
| some defect in F_5 vanishes on stages 1..6 (includes m = 7 in `NOTES.md`, Section 3) | excluded [P] | Lemma 1 |
| the row V has only zero moments (om = 0 in `NOTES.md`); al = 0; c_8 = 0; right side of (*) zero | excluded [P] | Lemma 2, and L_6'(x) = 0 in Section 4 |
| dim F_4 = 3 (dimensions 0,1,2,3,5,6), three subcases A1, A2, A3 | excluded [P] | Section 3, Case A |
| dim F_4 = 4, dim F_3 = 3 (dimensions 0,1,3,4,5,6) | excluded [P] | Section 3, Case C |
| dim F_4 = 4, dim F_3 = 2 (dimensions 0,1,2,4,5,6) | V is evaluation at x = c_7 = c_8 [P] | Section 3, Case B |
| the same five rows for the reflection | same [P] | reflection, h = 0 |
| mixed cases | do not occur: only Case B is left on each side | |
| Case B on both sides | excluded [P] | Sections 4, 5 |

**Idea.** The count leaves no spare dimension. So there is a row V on stages 2..8 that annihilates F_6, and passing from V to VA, VA^2 loses one dimension at a time. Recurrences for the moments of these rows, together with the fact that C is diagonal, leave one possibility: c_7 = c_8 = x and V f(C)eta = f(x). Since V does not meet the last stage, x is a
zero of L_6' (an interior Lobatto node). The reflected column X is the evaluation at another such node x', and VAX = 0 because V ends at stage 8 and X begins at stage 11. But VAX is an integral that is not zero, because its 5-adic valuation is -1.

## 1. Notation and what is used

Everything is as in `writeup/proof/short_proofs.tex`; its lemmas are quoted by name [Q]: "Lemma min" (the columns w eta and the rows bw span), "Visible" (if 2k <= p, the zero column has only the polynomial 0 in S_k), "Growth", "End columns", "Prefix" (F_r takes all values on stages 2..r), "Opening", "A fifth defect" (dim F_5 >= 5).
<f> = int_0^1 f dt, Jf = int_0^t f, P_k = polynomials of degree <= k, L_q = shifted Legendre polynomial of degree q on [0,1] with L_q(1) = 1. In Sections 2 and 3 only p >= 10 is used, and h is arbitrary.

*Rows modulo stage 1.* All rows in Sections 2-5 are supported on stages >= 2, and an equation between rows means equality at stages 2,...,n. They are applied only to columns that vanish at stage 1. These columns are mapped to themselves by A and C, and they are spanned by the w eta with |w| >= 1. All defects vanish at stage 1.

*Moments.* If a row r annihilates F_k, its moments are r_j = r C^j eta, 1 <= j <= k. If x in E_k has polynomial P with P(0) = 0, then r x = r P(C)eta, because x - P(C)eta is in F_k. (1)
Since (j+1)AC^j eta - C^{j+1} eta is in F_{j+1}, the rows rA and r(C-d), which annihilate F_{k-1}, have the moments
 (rA)_j = r_{j+1}/(j+1),  (r(C-d))_j = r_{j+1} - d r_j,  1 <= j <= k-1. (2)
"r is f -> phi(f)" means r_j = const * phi(t^j) for all available j, const != 0.

(K) *If rA = 0, rC = xi r and r annihilates F_2, then r = 0.* From 2AC eta - C^2 eta in F_2: 0 = r C^2 eta = xi rC eta; if xi = 0, then rC eta = 0 as well. So rA eta = rC eta = 0, and by induction on the length r annihilates all w eta with |w| >= 1. (This is the argument of "Prefix".)

## 2. Two lemmas for dim F_6 = 6

**Assume dim F_6 = 6** (and n minimal, p >= 10). By "Growth" and "A fifth defect", dim F_5 = 5 and dim F_4 is 3 or 4. F_1 = 0 and F_2 is spanned by AC eta - C^2 eta/2, so dim F_2 = 1 ("Growth"). So the dimensions of F_1,...,F_6 are
 A: 0,1,2,3,5,6;  B: 0,1,2,4,5,6;  C: 0,1,3,4,5,6.

**Lemma 1.** *F_6 restricts isomorphically to stages 2..7 and F_5 to stages 2..6. If dim F_4 = 4, F_4 restricts isomorphically to stages 2..5. If dim F_3 = 3, F_3 restricts isomorphically to stages 2..4.*

*Proof.* Let k = 5, or k = 4 in Cases B and C, or k = 3 in Case C. In each case dim F_k = k and dim F_{k+1} = k+1. By "Prefix" F_{k+1} takes all values on stages 2..k+1, so its elements that vanish there form a space N of dimension 1. Suppose f != 0 in F_k vanishes on stages 2..k+1. Then f is in N, so N = Kf. Af and Cf are in F_{k+1} and
vanish on stages 1..k+1, so they are multiples of f. A is nilpotent, so Af = 0, and Cf = xi f. Hence every bwf is a multiple of bf, and bf = 0 because b annihilates F_k. So all rows bw annihilate f, which contradicts "Lemma min". So F_k restricts injectively to the k stages 2..k+1.
Finally let V be a row on stages 2..7 that annihilates F_6. VA and V(C-c_7) live on stages 2..6 and annihilate F_5, so they are 0, and V = 0 by (K). So F_6 takes all values on the six stages 2..7. QED

So there are, uniquely up to factors,
 V != 0 on stages 2..8, annihilating F_6, with V_8 != 0;  u != 0 on stages 2..7, annihilating F_5, with u_7 != 0.
VA and V(C-c_8) live on stages 2..7 and annihilate F_5. Put x = c_8:
 VA = al u,  V(C-x) = be u,  (al,be) != (0,0) by (K). Moreover **c_7 = c_8 implies be = 0** (stage 7 of the second equation; C is diagonal). (3)
Let n_1,...,n_6 be the moments of V and U_1,...,U_5 those of u.

**Lemma 2.** *No two adjacent ones of U_1,...,U_5 are both 0. Consequently al != 0, x != 0, and with al = 1, th = be:*
 (k+1-th) U_k = k x U_{k-1} for k = 2,...,5, and U_2, U_3, U_4, U_5 != 0. (4)

*Proof.* (This is Step 1 of "Opening", two degrees higher.) For 1 <= i <= 5 let y_i be C^i eta minus the element of F_5 that agrees with it on stages 2..6 (Lemma 1). y_i is in E_5, has polynomial t^i, vanishes on stages 1..6, and u_7 (y_i)_7 = u y_i = U_i. Suppose U_i = U_{i+1} = 0. Then y_i and y_{i+1} vanish on stages 1..7. The columns
Cy_i - y_{i+1} and Cy_{i+1} - (i+2)Ay_{i+1} have polynomial 0, so they are in F_6, and they vanish on stages 1..7. By Lemma 1 they are 0. So y_{i+1} = Cy_i vanishes where c_j = 0, and y_{i+1} = (i+2)C^+Ay_{i+1}, where C^+ inverts the nonzero c_j. C^+A is nilpotent, so y_{i+1} = 0. This contradicts "Visible" (2*5 <= p).

By (2) and (3), for 1 <= k <= 5: al U_k = n_{k+1}/(k+1) and be U_k = n_{k+1} - x n_k. If al = 0, then n_2 = ... = n_6 = 0 and be != 0, so U_2 = ... = U_5 = 0, a contradiction. Let al = 1. Then n_{k+1} = (k+1)U_k, and for k >= 2 the second equation is (4).
If x = 0, then (4) says that at most one of U_2,...,U_5 is not 0, and among four consecutive numbers with at most one nonzero there are two adjacent zeros, a contradiction. So x != 0. If U_k = 0 for some k in 2..5, then U_{k-1} = 0 by (4), a contradiction. QED

(In particular the moments of V are not all 0.)

## 3. The opening

**Proposition 3.** *Let p >= 10, n minimal and dim F_6 = 6. Then Case B holds, c_7 = c_8 = x != 0, and after scaling V f(C)eta = f(x) for deg f <= 6, f(0) = 0.*

**Cases B and C (dim F_4 = 4).** By Lemma 1 there is a unique row w != 0 on stages 2..6 that annihilates F_4, and w_6 != 0. uA and u(C-c_7) live on stages 2..6 and annihilate F_4, so uA = al' w and u(C-c_7) = be' w. By (2), al' w_k = U_{k+1}/(k+1) for 1 <= k <= 4. So al' != 0, since U_2 != 0. Let al' = 1 and th' = be'. As before
 (k+1-th') U_{k+1} = (k+1) c_7 U_k, 1 <= k <= 4.
For k = 2, 3, 4 compare with (4), (k+2-th) U_{k+1} = (k+1) x U_k, where U_k, U_{k+1}, x != 0: x(k+1-th') = c_7(k+2-th) for three values of k. So c_7 = x and th' = th-1. By (3), th = 0, hence th' = -1. Then n_{k+1} = x n_k for 1 <= k <= 5 (V(C-x) = 0), so **V is f -> f(x)**. Also, by (4) and (2),
 U_k = const x^{k+1}/(k+1), w_k = const x^{k+2}/((k+1)(k+2)), and u(C-x) = -w. (5)

*Case C is impossible.* By Lemma 1 there is a unique row z != 0 on stages 2..5 that annihilates F_3, and wA = al'' z, w(C-c_6) = be'' z. By (2), al'' z_k = w_{k+1}/(k+1), 1 <= k <= 3, so al'' != 0; let al'' = 1. Then (k+1-be'')w_{k+1} = (k+1)c_6 w_k. By (5), w_{k+1}/w_k = x(k+1)/(k+3), so x(k+1-be'') = c_6(k+3) for k = 1,2,3, and c_6 = x.
But c_6 = c_7 = x makes the left side of u(C-x) = -w zero at stage 6, and w_6 != 0. Contradiction.

**Case A (dim F_4 = 3) is impossible.** Now "Opening" applies: c_4 = c_5 = c != 0, u_4 on stages 2..5 annihilates F_4 and is f -> f(c) (degrees 1..4), u_3 on stages 2..4 annihilates F_3 and is f -> int_0^c f (degrees 1..3), and (u_4)_5 != 0.
F_4 is injective on stages 2..4 and F_3 on stages 2,3 ("Prefix"). So:
- the rows on stages 2..6 that annihilate F_4 form a space N of dimension 2, which contains u_4; a row in N with entry 0 at stage 6 is a multiple of u_4;
- the rows on stages 2..5 that annihilate F_3 are the combinations of u_3 and u_4. They are determined by their three moments, and the moments c^k f_k (k = 1,2,3) occur if and only if (k+1)f_k is an affine function of k on {1,2,3}:
 2f_1 - 6f_2 + 4f_3 = 0. (6)

uA and u(C-c_7) are in N. So there are (la,ka) != (0,0) and eps with la u(C-c_7) - ka uA = eps u_4. Let T_j = U_{j+1}/(j+1) be the moments of uA, 1 <= j <= 4; they are not 0. (4) says (j+2-th)T_j = x U_j for 1 <= j <= 4, and x U_j = j x T_{j-1} for 2 <= j <= 4. So the equation is
 T_j (a j + b) = eps c^j, 1 <= j <= 4, with a = la(1 - c_7/x), b = la - ka - la(c_7/x)(2-th). (7)
If eps = 0, then a = b = 0. Then la != 0 (otherwise b = -ka != 0), so c_7 = x, and th = 0 by (3). This is type A3.
If eps != 0, then a j + b != 0 for 1 <= j <= 4. Dividing consecutive equations and using (j+2-th)T_j = j x T_{j-1},
 j x (a j + b) = c (j+2-th)(a(j-1) + b) for j = 2,3,4.
Both sides are polynomials in j of degree <= 2, so this is an identity. If a != 0, then x = c, and the zeros {0, -b/a} and {th-2, 1-b/a} agree; 0 = th-2 would give -b/a = 1-b/a, so b = a and th = 1: type A1. If a = 0, then b != 0, x = c and th = 2: type A2.

*Type A1: th = 1, x = c.* By (4), U_k = const c^k: u is f -> f(c), and w = uA in N is f -> int_0^c f (degrees 1..4). wA lives on stages 2..5 and annihilates F_3; its moments are const c^{k+2}/((k+1)(k+2)), k = 1,2,3. For f_k = 1/((k+1)(k+2)) the left side of (6) is 1/3 - 1/2 + 1/5 = 1/30. Contradiction.

*Type A2: th = 2, x = c.* By (4), (k-1)U_k = k c U_{k-1}, so U_k = const k c^{k-1}: u is f -> f'(c). Scale so that const = 1. Since th != 0, c_7 != c by (3). The row w = u(C-c_7) in N has the moments c^k + (c-c_7) k c^{k-1}, 1 <= k <= 4. w(C-c_6) lives on stages 2..5 and annihilates F_3. Its moments, ((t-c_6)t^k)(c) + (c-c_7)((t-c_6)t^k)'(c), are
 (2c-c_6-c_7) c^k + (c-c_6)(c-c_7) k c^{k-1}, k = 1,2,3. The first part satisfies (6) (it belongs to u_4). For f_k = k the left side of (6) is 2 - 12 + 12 = 2. So c_6 = c, and w(C-c) = (c-c_7)u_4. But c_5 = c, so the left side is 0 at stage 5 and the right side is not. Contradiction.

*Type A3: th = 0, c_7 = x.* As in (5), u is f -> int_0^x f, w = uA in N has the moments const x^{k+2}/((k+1)(k+2)), 1 <= k <= 4, and la u(C-x) = ka w with la != 0; comparing moments, u(C-x) = -w. Also w_6 != 0, since otherwise w is a multiple of u_4, but w_{k+1}/w_k = x(k+1)/(k+3) is not constant. Let rho = x/c.
wA lives on stages 2..5, annihilates F_3, and has the moments const x^k/((k+1)(k+2)(k+3)). By (6), rho/12 - rho^2/10 + rho^3/30 = 0, that is **2 rho^2 - 6 rho + 5 = 0**. Its discriminant is -4, so over the real numbers this is already a contradiction.
In general, w(C-c_6) also lives on stages 2..5 and annihilates F_3. Its moments are const x^k ( x/((k+2)(k+3)) - c_6/((k+1)(k+2)) ), and (6), divided by rho, gives
 x(1/6 - 3rho/10 + 2rho^2/15) = c_6(1/3 - rho/2 + rho^2/5).
With rho^2 = 3rho - 5/2 both brackets are equal to rho/10 - 1/6. This is not 0, because 2rho^2 - 6rho + 5 = 5/9 at rho = 5/3. So c_6 = x. But then u(C-x) = -w is violated at stage 6, where the left side is 0 and w_6 != 0. Contradiction. QED (Proposition 3)

## 4. The last stage: x and x' are zeros of L_6'

Now let p = 12, n = 18 and h = 0. The method can be reflected, and "A fifth defect" for both gives dim F_5, dim Fh_5 >= 5 and dim F_6, dim Fh_6 >= 6. Since Fh_5 is orthogonal to E_6 and dim E_6 = 7 + dim F_6, 18 >= 13 + 5. So dim F_6 = 6, dim Fh_5 = 5 and **E_6 = Ann(Fh_5)**; by reflection dim Fh_6 = 6. Proposition 3 applies to the method and to its reflection.

By "End columns", e = e_18 satisfies Ae = 0, Ce = e, be != 0, Fh_5 e = 0, and r e = om(1) be for every row r in Eh_k with weight om. So e is in E_6. Let G be its polynomial. G(0) = 0 because e_1 = 0, so G = tQ with Q in P_5, and by the pairing (5 + 6 = 11) <om G> = om(1) be for all om in P_5. The polynomial be * t L_6' has this property:
<t L_6' om> = [t om L_6]_0^1 - <L_6 (t om)'> = om(1), since deg (t om)' <= 5. It is the only one, since <t Q om> = 0 for all om in P_5 implies Q = 0. So **G = be * t L_6'**.
V is zero at stage 18, so by (1) 0 = Ve = G(x) up to a factor. Since x != 0, **L_6'(x) = 0**.

*Reflection.* The reflected row is a column X != 0 on stages 11,...,17 that annihilates Fh_6 (as a column: Fh_6 X = 0), and there are x' != 1 and ka != 0 such that
 r X = ka psi(x') for every row r in Eh_6 with weight psi, psi(1) = 0. (8)
(Reflected Proposition 3 and (1). The reflected node is 1-x', and it is a zero of L_6'. Since L_6'(1-t) = -L_6'(t), also L_6'(x') = 0.)

*The polynomial of X.* The annihilator of Fh_6 has dimension 18 - 6 = 12. It contains E_5 (dimension 6 + 5 = 11; 6 + 5 = 11 = p-1) and e, and e is not in E_5 ("End columns" (c)). So X = x_0 + nu e with x_0 in E_5. Let Om in P_5 be the polynomial of x_0. Om(0) = 0, because X and e vanish at stage 1; so Om = tQ with Q in P_4.
For every psi = (1-t)s, s in P_5, the row b psi(C) annihilates e, so (8) and the pairing (6 + 5 = 11) give
 <t(1-t) Q s> = ka (1-x') s(x') for all s in P_5.
So Q != 0. With s = (t-x')s_1, s_1 in P_4, we see that (t-x')Q, of degree <= 5, is orthogonal to P_4 for the weight t(1-t). L_6' has the same property (<t(1-t)L_6' s_1> = -<L_6 (t(1-t)s_1)'> = 0, since the degree is at most 5), and such a polynomial is unique up to a factor. So, up to a nonzero factor,
 **Om = t L_6'(t)/(t-x')**. (9)

## 5. The contradiction

X vanishes on stages 1..10, so AX vanishes on stages 1..11, and V lives on stages 2..8. So VAX = 0. On the other hand Ae = 0, so AX = Ax_0, which is in E_6 and has polynomial J Om. By (1) and Proposition 3, VAX = (J Om)(x). Hence
 **int_0^x t L_6'(t)/(t-x') dt = 0, where L_6'(x) = L_6'(x') = 0.** (10)

*(10) is false.* Put y = 2t-1, a = 2x-1, b = 2x'-1. (From here on b is this number.) L_6' is proportional to P(y) = 33y^5 - 30y^3 + 5y, so P(a) = P(b) = 0, and up to a nonzero factor the integral is
 I(a,b) = int_{-1}^a (y+1) P(y)/(y-b) dy,
 P(y)/(y-b) = 33y^4 + 33b y^3 + (33b^2-30)y^2 + (33b^3-30b)y + (33b^4-30b^2+5).
The numbers a, b are algebraic over Q. Extend the 5-adic valuation v (v(5) = 1) to Q(a,b). P has 5-integral coefficients, its leading coefficient 33 is a unit, and the other coefficients are divisible by 5. So v(a) > 0 and v(b) > 0 (v(0) = infinity). In the antiderivative of (y+1)P(y)/(y-b) the denominators are 1, 2, 3, 4, 5, 6, and 5 occurs only in the term of degree 5,
 (33 + 33b) y^5/5. So
 I(a,b) = (33/5)(1+b)(1+a^5) + (a number with v >= 0).
1+b and 1+a^5 are units, so **v(I(a,b)) = -1 and I(a,b) != 0**. This contradicts (10) and proves Theorem 1. QED

## 6. Remarks

**Where characteristic 0 is used.** In Section 3 only through small integers. Section 5 is the arithmetic step. The resultant that is the product of I(a,b) over all 25 pairs of zeros of P, times 33^50, is 2^38 3^18 7^6 11^35 283^2 293^2 11369^2 58913 / 5^25 [X]. So modulo 283, 293, 11369 and 58913 equation (10) has solutions, and the proof does not exclude 18 stages there. I did not look for tableaux over these fields.
(Added after the check: VX = 0 gives Om(x) = 0, so x != x'. The prime 283 comes only from pairs with x = x', so it is excluded too, and 293, 11369 and 58913 remain.)

**Over the real numbers** nothing becomes much shorter, except that type A3 ends at 2rho^2 - 6rho + 5 = 0. Instead of the valuation one can use numbers: |I(a,b)| >= 0.0153 for all pairs.

**Relation to `NOTES.md`, Section 3.** The index m there is always 8. Equation (*) holds with th = 0 and W' proportional to (1-t)L_6'/(t-x), and c_8 is a zero of L_6'. No error was found in that section. The case dim F_4 = dim Fh_4 = 3, which looked most accessible there, does not occur; the case that does need the last step is dim F_4 = dim Fh_4 = 4.

**Type B is not excluded by the first eight stages** [M]: there are openings with five free parameters, besides the scaling of t (`h0_openings.py`). So the last step cannot be omitted without using later stages.

**Order 8 again [P].** At (8,10), V = u_4 on stages 2..5 is f -> f(c) by "Opening", and the argument of Sections 4 and 5 gives L_4'(c) = L_4'(c') = 0 and int_0^c t L_4'(t)/(t-c') dt = 0. With P = 7y^3 - 3y and the 3-adic valuation, I(a,b) = (7/3)(1+b)(1+a^3) + (3-integral) != 0. This is another proof of the last step at order 8.

**By-product: a further defect in degree 7 [P], not needed above.** *Let p >= 12 (p >= 10 is enough) and n minimal. Then dim F_7 >= 8, hence dim F_k >= k+1 for 7 <= k <= p-1.*
Proof. Otherwise dim F_7 = 7, and by "Growth" and "A fifth defect" dim F_6 = 6, dim F_5 = 5. Proposition 3 applies, so th = 0 for V. The proof of Lemma 1 shows that F_7 restricts isomorphically to stages 2..8. Let V' != 0 be the row on stages 2..9 that annihilates F_7: V'A = al V, V'(C-c_9) = be V, and c_8 = c_9 implies be = 0. V has the moments n_k = x^k != 0, k = 1..6.
If al = 0, then V'_2 = ... = V'_7 = 0 (moments), so be n_k = 0 for k >= 2, hence be = 0 and V' = 0 by (K). So let al = 1. Then (k+1-be)n_k = k c_9 n_{k-1} for k = 2,...,6, that is, (k+1-be)x = k c_9. So c_9 = x and be = 1. But c_8 = x = c_9 implies be = 0. Contradiction. QED
With the counts of `short_proofs.tex` this gives n >= 3q+1 for p = 2q >= 14 (dim E_q >= 2q+2 and dim Fh_{q-1} >= q-1), so n >= 22 at order 14, and n >= 3q+3 for p = 2q+1 >= 15: dim E_q >= 2q+2; if h = 0, dim Fh_q >= q+1 and e_n gives one more; if h != 0 and there is an end column, dim Fh_q >= q and the end column gives one more; if h != 0 and there is
no end column, dim Fh_q >= q+1. These counts do not use `NOTES.md`. They were checked in CHECK_H0.md, Section 6. Stronger bounds, which use `NOTES.md`, are in `README.md`.

**What a checker should look at first.** (i) Lemma 1: the one-dimensional kernel N and the use of b f = 0. (ii) Lemma 2, in particular that y_i is taken modulo F_5 and the conclusion uses F_6 on stages 2..7. (iii) The statement "c_7 = c_8 implies be = 0", and its analogues at stages 5 and 6; they carry the whole of Section 3. (iv) (7) and the identity in j. (v) The lengths in Section 4: 5+6, 6+5 and, for VAX, that V annihilates F_6.

## 7. Scripts (run from any directory; each takes a few seconds or less)

- `python3 h0_check.py` [X]: the end polynomial; the types A1, A2, A3 and their contradictions, including c_6 = x; the comparison of recurrences in Cases B, C; the formula for I(a,b) with its 5-adic leading term; independently, the ideal (P(a), P(b), I(a,b)) is the unit ideal (Groebner basis over Q); the same for order 8 with the prime 3.
- `python3 h0_openings.py` [M]: type B openings with eight stages, built from the ladder and then tested from the definition of F_k: dimensions 1,2,4,5,6 of F_2..F_6 on stages 2..8, the isomorphisms of Lemma 1, c_7 = c_8 = x and V f(C)eta = const f(x). For type A3 it confirms c_6 = c_7 = c_8 for both values of rho.
- `python3 h0_test_order10.py` [M]: the argument of Section 4 and VX = VAX = 0 at order 10 with 14 stages, for the stored tableaux over the fields with 73, 463 and 1231 elements: the row on stages 2..7 that annihilates F_5 kills t L_5', the reflected column has the polynomial predicted by the pairing, and both products vanish.
No stored method has dim F_6 = 6 (the stored methods of orders 10 and 11 for which `test_dims.py` was run have dim F_6 and dim Fh_6 equal to 8 or 9), so Proposition 3 could be tested only on the openings constructed here.
