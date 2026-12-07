# Order 13 needs at least 21 stages, over every field of characteristic 0

**Superseded (2026-12-07):** order 13 needs at least 22 stages, by a shorter proof: `../growth/PROOF.md`.

Date: 2026-12-07. Status: **complete proof by hand, given the quoted results in Section 1; checked by the supervisor and independently in `../checks/order13/CHECK.md` (no error found).** Over the real numbers (or any ordered field) it ends with Section 3.
Labels: [P] proved here; [Q] quoted from another file; [X] computed exactly over Q.

**Theorem [P].** Let K be a field of characteristic 0. There is no generalized tableau of order 13 with 20 stages over K. So every explicit Runge-Kutta method of order 13 has at least 21 stages, already because of the caterpillar conditions.

| Case (n = 20) | Excluded by | Field |
|---|---|---|
| h != 0, with an end column | count, dim Fh_5 >= 6 [Q] | any K |
| h != 0, no end column | count, dim Fh_6 >= 8 (Lemma E) [Q] | any K |
| h = 0 | Sections 2, 3 | ordered fields |
| h = 0 | Sections 2, 3, 4 | any K |

There are no further cases; in particular the dimensions of F_7 and Fh_7 and the nodes c_9,...,c_12 are not needed.

**Idea.** The method begins as at order 12, and by reflection it also ends that way. This gives a row v on stages 1..12 whose weight is (sigma^3)'', sigma = (1-t)(t-x'), and a column y on stages 11..19 whose polynomial is (theta^2 T)', theta = t(t-x), deg T <= 2. Two multiplications by A move y beyond the support of v. The order conditions then say that T is orthogonal to all quadratic
polynomials for the weight sigma^2 theta^2. Over the reals this weight is positive, so T = 0, a contradiction. Over other fields two more equations between x and x' are needed, and the three equations have no common solution for a 13-adic reason.

## 1. Notation and what is used

Notation of `writeup/proof/short_proofs.tex`: (A, C, eta, b) is a generalized tableau with the fewest possible stages n; E_k and F_k are the columns and the column defects of words of length <= k; Eh_k, Fh_k (hats in the document) are the rows and the row defects; h = bA - b(I-C); an *end column* is e != 0 with Ae = 0, Ce = e; <f> = int_0^1 f dt; Jf = int_0^t f; J*f = int_t^1 f;
P_k = polynomials of degree <= k. The *pairing*: if r in Eh_k has weight om and z in E_l has polynomial P, then r z = <om P> when k + l <= p-1 = 12.

Quoted [Q]:
1. n >= 20 at order 13 ("Order 11 and higher"); the lemmas "Polynomials are visible", "Growth", "End columns"; dim F_5 >= 5.
2. If h != 0, then dim Fh_5 >= 6 (`../order12/NOTES.md`, Section 2). If h != 0 and there is no end column, then dim Fh_6 >= 8 (Lemma E, `../checks/order12_h0/CHECK_H0.md`, Section 6).
3. Proposition 3 and Lemma 1 of `../order12/PROOF_H0.md` (p >= 10, n minimal). *If dim F_6 = 6, then dim F_5 = 5 and dim F_4 = 4; a column in F_5 that vanishes on stages 2..6 is zero, and a column in F_4 that vanishes on stages 2..5 is zero; and there are x != 0 in K and a row V != 0 on stages 2..8 that annihilates F_6, with V f(C)eta = f(x) for deg f <= 6, f(0) = 0.*
   Consequently **V z = P(x) if z in E_6 has polynomial P and P(0) = 0**, because z - P(C)eta is in F_6.  (1)

*On Lemma E.* It had been checked by one person when this was written (an independent proof is now in `../checks/short_proofs_12/CHECK.md`). I derived it again line by line (cases A1, A2, A3, B and C, and the final step) and found no error. The exclusion of its Case C is not needed there: Cases B and C both give the moments x^k and the equal nodes that the final step uses.

**n = 20 forces h = 0 and dim F_6 = dim Fh_6 = 6.** Suppose a tableau with 20 stages exists; then n = 20. We have dim E_6 = 7 + dim F_6 >= 13, and Fh_6 is orthogonal to E_6 (6 + 6 = 12). If there is an end column e, it is not in E_6, and Fh_6 e = 0.
- h != 0 with an end column: dim Fh_6 >= 7 by Growth, so n >= 13 + 1 + 7 = 21. h != 0 without an end column: n >= 13 + 8 = 21. So h = 0.
- h = 0: the method can be reflected, e = e_20 is an end column, and dim F_6, dim Fh_6 >= 6. From 20 >= (7 + dim F_6) + 1 + dim Fh_6, both dimensions are 6.

So item 3 holds for the method and for its reflection. Reflected, it says: dim Fh_5 = 5, dim Fh_4 = 4; a row in Fh_4 that vanishes on stages 16..19 is zero; and there are x' != 1 and a column X != 0 on stages 13..19 that annihilates Fh_6, such that, after scaling,
 **r X = psi(x') for every row r in Eh_6 with weight psi, psi(1) = 0.**  (2)
Put theta = t(t-x) and sigma = (1-t)(t-x'). We use x != 0 and x' != 1; x = x', x = 1 and x' = 0 are allowed.

## 2. One column and one row

**The column y.** dim E_5 = 6 + 5 = 11, and e is not in E_5. So E_5 + Ke has dimension 12, and it contains a column y != 0 that vanishes on stages 1..10 and at stage 20 (11 conditions). Write y = y_0 + nu e with y_0 in E_5, and let H in P_5 be the polynomial of y_0. Since y and e vanish at stage 1, H(0) = 0.
- *H != 0.* Otherwise y_0 is in F_5 and vanishes on stages 2..6, so y_0 = 0, and y = nu e vanishes at stage 20, so y = 0.
- V lives on stages 2..8, so Ve = 0, Vy = 0 and VAy = 0. Since Ae = 0, (1) gives H(x) = 0 and (JH)(x) = 0.

So G = JH, of degree <= 6, has double zeros at 0 and at x, and x != 0:
 **G = theta^2 T, T in P_2, T != 0.**  (3)

**The row v.** dim Eh_4 = 5 + 4 = 9. So there is v != 0 in Eh_4 that vanishes on the eight stages 13..20. Let om in P_4 be its weight and Sigma = J*J*om in P_6, so Sigma'' = om and Sigma(1) = Sigma'(1) = 0.
- v e = 0 gives om(1) = 0.
- X, AX, A^2X live on stages 13..20, so vX = vAX = vA^2X = 0. The rows v, vA, vA^2 are in Eh_6, and their weights om, J*om, J*J*om vanish at 1. By (2) they vanish at x'.

So Sigma has triple zeros at 1 and at x', and x' != 1, so Sigma = const sigma^3. The constant is not 0: otherwise v is in Fh_4 and vanishes on stages 16..19, so v = 0. After scaling,
 **om = Sigma'', Sigma = sigma^3.**  (4)

**The reflected row.** The reflection of v is a column z != 0 in E_4 that vanishes on stages 1..8 and has the polynomial (theta^3)''. (It is used only in Section 4.)

## 3. T is orthogonal to P_2

y vanishes on stages 1..10, so A^2y vanishes on stages 1..12, and v lives on these stages. So
 v A^2 y = v A^3 y = v C A^2 y = 0.
Since Ae = 0, y may be replaced by y_0. The total lengths are at most 4 + 3 + 5 = 12, so the pairing gives <om JG> = <om J^2G> = <t om JG> = 0. Integrate by parts, with Sigma(1) = Sigma'(1) = 0 and (t Sigma' - Sigma)' = t Sigma'':
 <Sigma' G> = 0, <Sigma G> = 0, <(t Sigma' - Sigma) G> = 0.
With Sigma = sigma^3, Sigma' = 3 sigma^2 sigma' and (3), this is <sigma^2 theta^2 T r> = 0 for r = sigma', sigma, t sigma'. These three polynomials span P_2: the determinant of their coefficients is (1-x')^2 != 0. Hence

 **<sigma^2 theta^2 T r> = 0 for all r in P_2, and T != 0.**  (5)

**If K is an ordered field, for example the real numbers, take r = T: <(sigma theta T)^2> = 0, which is impossible for sigma theta T != 0. This proves the theorem over such fields.** (Over any ordered field <f^2> > 0 for a polynomial f != 0, because the Gram matrix of the monomials is rational and positive definite.)

## 4. Other fields of characteristic 0

Over the complex numbers (5) only says that the weight sigma^2 theta^2 has a singular Gram matrix on P_2. We use three equations for x and x'.

**(E3)** By (5), det( <sigma^2 theta^2 t^(i+j)> ), i,j = 0,1,2, is zero.

**(E1)** z vanishes on stages 1..8, so A^4 z vanishes on stages 1..12 and v A^4 z = 0. The length is 4 + 4 + 4 = 12. Since J^2 (theta^3)'' = theta^3 and J*J*om = sigma^3, the pairing gives **<sigma^3 theta^3> = 0**.

**(E2)** The annihilator of Fh_6 has dimension 20 - 6 = 14, and E_6 + Ke is a subspace of the same dimension 13 + 1. So X = x_0 + nu' e with x_0 in E_6. Its polynomial vanishes at 0, so it is tQ with Q in P_5. For s in P_5 the row b(I-C)s(C) is in Eh_6 and annihilates e, so (2) and the pairing (6 + 6 = 12) give <t(1-t) Q s> = (1-x') s(x').
So Q = (1-x') k(t,x'), where k is the reproducing kernel of P_5 for the weight t(1-t): <t(1-t) k(t,x') s> = s(x') for s in P_5. V and X have disjoint supports and Ve = 0, so 0 = VX = V x_0 = x Q(x) by (1). Hence **k(x,x') = 0**.

**The equations in symmetric form [X].** Put al = 2x-1, be = 2x'-1 (so be is a number here, not b times e), S = (al+be)^2 and q = al be. All three expressions are symmetric in al, be and unchanged by (al,be) -> (-al,-be), so they are polynomials in S and q. Up to nonzero rational factors they are

(E1) 5 + 13 (11 Sq + 3 S + 33 q^3 + 11 q^2 + 3 q) = 0;

(E2) 13 (165 S^2 q - 990 S q^3 + 1089 q^5) + (165 S^2 - 10890 S q^2 + 29205 q^4) - 2970 Sq + 21450 q^3 - 150 S + 6690 q^2 + 825 q + 25 = 0;

(E3) 13 (121 S^3 + 1089 S^2 q^2 - 5445 S q^4 + 11979 q^6) - 13 (242 S^2 q + 7260 S q^3 - 21054 q^5) + (-935 S^2 - 28446 S q^2 + 200013 q^4) - 1980 Sq + 75108 q^3 + 55 S + 14905 q^2 + 1430 q + 75 = 0.

Here S has weight 2 and q has weight 1, and the terms are grouped by weight, from the highest to the lowest.

**They have no common solution in characteristic 0.** If they had one in K, they would have one in the algebraic closure of Q. Extend the 13-adic valuation v (v(13) = 1) to that field, and let A = v(S), B = v(q); in this paragraph A and v have this meaning. By (E1), S and q are not both 13-integral.

1. *B >= 0.* Then A < 0. In (E2) the terms with S^2 are 165(1+13q)S^2, of valuation 2A, and all other terms have valuation >= A > 2A. Contradiction.
2. *-1/3 < B < 0.* Then v(11q+3) = B. In (E1), written as 13 S(11q+3) = -5 - 13(33q^3+11q^2+3q), the right side has valuation 0, so A = -1-B. In (E2) the term 165 S^2 has valuation 2A = -2-2B, and every other term has a larger valuation (the closest is q^4, and 4B > -2-2B because B > -1/3; for Sq^2, A+2B > 2A for the same reason). Contradiction.
3. *B = -1/3.* By (E1), 1 + A + B >= 0, so A >= -2/3 and tau = S/q^2 is 13-integral. In (E2) and (E3) the terms of weight 4 without a factor 13 have valuation >= -4/3, and all other terms have valuation >= -1. Dividing by q^4 and reducing modulo the maximal ideal, up to unit factors,
 (E2): tau^2 - tau + 8 = 0, (E3): tau^2 - 2 tau + 8 = 0 modulo 13. So tau = 0 and 8 = 0. Contradiction.
4. *B < -1/3.* Now 13*33 q^3 has the strictly smallest valuation, 1+3B < 0, on the right side of the equation in 2. So A = 2B, and tau = S/q^2 is congruent to -3. In (E2) the terms of weight 5 are 13 q^5 (165 tau^2 - 990 tau + 1089), and the bracket is congruent to 5544, a unit; the terms of weight 4 are q^4 (165 tau^2 - 10890 tau + 29205), and the bracket is congruent to 63360, a unit. All other terms have
 valuation >= 3B > 4B. So 1+5B = 4B, that is, B = -1. In (E3) the terms of weight 6 are 13 q^6 (121 tau^3 + 1089 tau^2 - 5445 tau + 11979), and the bracket is congruent to 34848 = 2^5 3^2 11^2, a unit. So they have valuation 1+6B = -5. The terms of weight 5 have a factor 13 and valuation >= 1+5B = -4, and those of weight <= 4 have valuation >= -4. Contradiction.

This proves the theorem. QED

## 5. Remarks

**Simplification (found by the checker).** In Section 2 the multiple of e is not needed: dim E_5 = 11, so E_5 itself contains y != 0 that vanishes on stages 1..10, and everything below holds for it. The version in `writeup/proof/short_proofs.tex` uses this.

**Second proof of the last step [X].** The Groebner basis of (E1), (E2), (E3) over Q is {1} (`check_algebra.py`, computed over Q, not modulo a prime). (E1) is linear in S; inserting S in (E2) and (E3) gives polynomials of degrees 7 and 9 in q with resultant ± 2^93 3^9 5^10 7^6 11^21 13^19 113647. All three equations are needed in this form: (E1) and (E2) alone have seven common solutions (S,q) over the algebraic closure of Q, counted with multiplicity.

**Other characteristics.** For primes above 13, (E1)-(E3) have a common zero only for 113647 [X]. This is a statement about these three equations only. I did not check the quoted lemmas in positive characteristic or look for a tableau there.

**Relation to the suggested route.** The row r_7 and the column y_7 of the task description (annihilating F_7 and Fh_7) exist; y_7 is the column y here. The differential equations for their weights and the case distinctions on c_9, c_10 are not needed, because y is paired with the row v in Eh_4, which ends at stage 12 instead of 10 but belongs to words of length 4 only, so that three more letters are available.

**Order 9 [P, sketch].** The same step works at order 9 with 12 stages: there v has the weight (sigma^2)', y in E_4 + Ke lives on stages 8..11 and has the polynomial theta T, and vy = vAy = vCy = 0 give <sigma theta T r> = 0 for all r in P_2. The weight is not positive there, and the proof in `short_proofs.tex` is different. This case is used as a test in (a) below.

## 6. Scripts and where to look first

- `python3 check_algebra.py` [X], 2 s: the integrations by parts of Section 3 for general T; the determinant (1-x')^2; (E1), (E2), (E3) from their definitions as integrals in x, x'; all numbers in the 13-adic argument; the Groebner basis and the resultant.
- `python3 test_structure.py`, 1 s, exact over finite fields, from the definitions. (a) The order-9 version of Sections 2 and 3 on the stored 12-stage tableau over the field with 139^2 elements. (b) At order 10 with 14 stages, on four stored tableaux: y, H = theta T, and vA^2y = 0, which gives <sigma^2 J(theta T)> = 0. (c) On three openings with dim F_6 = 6:
 the combinations of words of length <= 4 that vanish on stages 1..8 have polynomials proportional to (theta^3)''. No stored method has dim F_6 = dim Fh_6 = 6, so the complete argument of Sections 2 and 3 could not be tested on one object.

**A checker should look first at:** (i) the supports and lengths in Section 3: v on stages 1..12, A^2y on 13..20, 4+3+5 = 12; (ii) the use of nu e in y (Ae = 0, Ve = 0, e not in E_5); (iii) dim Eh_4 = 9, which needs dim Fh_4 = 4 from Proposition 3 for the reflection; (iv) Lemma E, on which h = 0 depends; (v) cases 2-4 of the 13-adic argument.
