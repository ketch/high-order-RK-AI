# Cat(10,14) is empty over every field of characteristic 0: a short proof

Date: 2026-12-07. Status: **complete proof by hand [P]; no computer algebra is needed. Checked independently (`realization/checks/order10_short/CHECK_ORDER10_SHORT.md`: correct; corrections included). The real case is written out in `writeup/proof/short_proofs.tex`, Section 8.** Every formula and every final system is also verified exactly over Q by
`check_proof.py` [X]. Labels: [P] proved here; [X] computed exactly in characteristic 0; [M] exact modulo a prime; [N] numerical; [Q] quoted. It uses Lemmas 2-4 of `../order9/PROOF.md` (Lemmas A, B of `../order9/SHARED.md`), and nothing from
`../cat10_theory/NOTES.md`. Over the real numbers the proof is shorter: see the remark after Step 3.

**Theorem.** Let K be a field of characteristic 0. No explicit 14-stage tableau over K with c = A1 satisfies the 512 caterpillar conditions through order 10.

# Part I. Proof

## 0. Notation

<f> = int_0^1 f dt, Jf = int_0^t f, J*f = int_t^1 f (formal, on polynomials), so <(J*f)h> = <f Jh>. P_k = polynomials of degree <= k. "Orthogonal" always refers to the weight t(1-t) on [0,1].
*Gram fact:* Gram matrices of 1,...,t^k for the weights t and t(1-t) have positive rational determinant, so q in P_k orthogonal to P_k for such a weight is 0 over K.

**Datum** (A, C, eta, b) with s stages: A strictly lower triangular, C = diag(c_i), A eta = C eta, eta_1 != 0, and b w eta = <w^ 1> for all words w in A, C of length |w| <= 9; w^ replaces A by J and C by multiplication by t.
A tableau satisfying the conditions is a datum with eta = 1. Stage 1 of A eta = C eta gives c_1 = 0.

S_k = span{(w eta, w^ 1) : |w| <= k}, E_k = its first components, F_k = {x : (x,0) in S_k}. If (x,P) is in S_k, then (Ax,JP), (Cx,tP) are in S_{k+1} and x_1 = P(0) eta_1.
T_k = span{b w : |w| <= k}. The row b w has the *weight* om with <om P> = <w^ P> for all P: A acts on weights by J*, C by multiplication by t. F'_k = {rows in T_k of weight 0}. For v in T_k with weight om and (x,P) in S_l:
 (1) v x = <om P> if k + l <= 9. So T_k kills F_l and F'_k kills E_l if k + l <= 9.

## Step 1. The count

Suppose a datum with at most 14 stages exists, and take one with the smallest number s of stages. Then **the columns w eta span K^s and the rows b w span its dual**: restrict to the span of the columns, and then pass to the quotient by {x : b w x = 0 for all w}, in a basis of C-eigenvectors
adapted to the flag of stages (`order9`, Lemma 1; `order8`, Step 0; `order11`, Section 1). In particular b_s != 0, and the datum is irreducible: the w eta with |w| >= 1 span {x : x_1 = 0}.

*Growth.* (a) F_j != F_{j+1} for 1 <= j <= 4. If F_j = F_{j+1} = U, then U is invariant under A, C and contains AC eta - C^2 eta/2. Let C^+ invert the nonzero entries of C (a polynomial in C) and z = C eta. Then z - 2C^+Az is in U and C^+A is nilpotent, so z is in U. But bU = 0 and bz = 1/2.
(b) F'_j != F'_{j+1} for 1 <= j <= 3, by the same argument with Y = I-C, z = bY and zY - 2zA in F'_2: z would be in U, but U eta = 0 and z eta = 1/2. (c) F'_1 is spanned by h = bA - bY.
So dim F_4 >= 3 and dim F'_4 >= 3 + [h != 0].

*Separation.* If (0,P) is in S_5, then P(0) = 0, P = tq with q in P_4, and (1) with bC^i, i <= 4, gives <t q t^i> = 0, so P = 0. Hence dim E_k = k+1+dim F_k for k <= 5.

*dim F_5 >= 5.* If dim F_4 >= 4, this is (a). If dim F_4 = 3, then dim F_j = j-1 for j <= 4, so Lemmas 2-4 of `order9` apply (they are stated for 12 stages, but their proofs use only that the words span, that (0,P) in S_3 implies P = 0, and that dim F_j = j-1 for j <= 4), and Lemma 4 (a row on stages 2..6 that kills F_5 is 0) gives dim F_5 >= 5.

*Count.* F'_4 kills E_5 and dim E_5 >= 11, so 14 >= s >= 11 + 3 + [h != 0]. Hence **s = 14, h = 0, dim F'_4 = 3.** So bA = b(I-C), and (A^T, I-C, b^T, eta^T) with the stages in reversed order is again a datum (substitute t -> 1-t). It has 14 stages, so everything proved for the datum holds for this *reflection*;
its spaces E_k, F_k are T_k, F'_k. In particular dim F_4 = 3. So **both data satisfy dim F_j = j-1 for j <= 4 and the hypotheses of Lemmas 2-4 of `order9`**, and dim E_3 = dim T_3 = 6.

(2) *A row in T_4 supported on stages 1..6 is 0. Reflected: an element of E_4 supported on stages 9..14 is 0.* The row v kills F_5 (4+5 = 9), so v = ka e_1^T by Lemma 4. By (1) its weight om in P_4 satisfies <om t^k> = 0 for 1 <= k <= 5, so om = 0 (weight t), and 0 = <om> = v eta = ka eta_1.

## Step 2. One column and one row

By Lemma 3 of `order9`, c_4 = c_5 = c != 0, and the two rows on stages 2..5 and 2..4 that kill F_4 and F_3 act on polynomials by f(c) and int_0^c f. Since dim E_3 = 6 there is x != 0 in E_3 that vanishes on stages 1..5. So its polynomial vanishes at 0 and at c and has integral 0 over [0,c]; it is not 0 because F_3 is injective on stages 2,3
(Lemma 2). So its integral from 0 to t has degree <= 4 and double zeros at 0 and c, and after scaling the polynomial is
 (th^2)' = 2 th th', **th = t(t-c)**.
Reflected: c_10 = c_11 = c' != 1, and there is v != 0 in T_3 that vanishes on stages 10..14, with weight
 (si^2)' = 2 si si', **si = (1-t)(t-c')**.
So x lives on stages 6..14, v on stages 1..9, and they overlap on the four stages 6..9. By (1), v w x = <(si^2)' w^ (th^2)'> for all words with |w| <= 3: the stages 6..9 look like a four-stage method of order four for this functional. Note that
 Ax has the polynomial th^2, A^2 x has Jth^2, and vA has the weight J*(si^2)' = -si^2.

## Step 3. Stages 6, 7 and 8, 9

**Claim.** *Exactly one of the following holds:*
 (P, pair of equal nodes) c_6 = c_7 =: a, and X := (C-a)x vanishes on stages 1..7;  (Z, zero entry) a_76 = 0, and X := Ax vanishes on stages 1..7.
*Exactly one of the following holds:*
 (P') c_8 = c_9 =: b, and V := v(C-b) vanishes on stages 8..14;  (Z') a_98 = 0, and V := vA vanishes on stages 8..14.

*Proof.* For any e in K, Ax and (C-e)x are linearly independent elements of E_4, since their polynomials t^2(t-c)^2 and 2t(t-c)(2t-c)(t-e) are (c != 0). By the reflection of (2), **the elements of E_4 that vanish on stages 1..7 form a space of dimension <= 1.** If x_6 = 0, then Ax and (C-c_7)x contradict this. So x_6 != 0.
Ax and (C-c_6)x vanish on stages 1..6, and their entries at stage 7 are a_76 x_6 and (c_7-c_6)x_7, not both 0. Reflected: v_9 != 0, and vA, v(C-c_9) vanish on stages 9..14, with entries v_9 a_98 and v_8(c_8-c_9) at stage 8.
So some combination V_0 != 0 of vA and v(C-c_9) vanishes on stages 8..14. V_0 is in T_4, and its entry at stage 7 is not 0 by (2). Since tJf - J(tf) = J^2 f, (1) gives V_0(CA - AC - A^2)x = 0 (lengths 4+2+3 = 9). A^2 x vanishes on stages 1..7, so V_0 A^2 x = 0, and
 0 = V_0(CA-AC)x = sum over 6 <= j < i <= 7 of (V_0)_i (c_i-c_j) a_ij x_j = (c_7-c_6) (V_0)_7 a_76 x_6.
So c_6 = c_7 or a_76 = 0, and not both. If c_6 = c_7, then (C-c_6)x vanishes at stage 7 **because C is diagonal**. Reflect for the second statement. QED

Let N = <si^2 th^2>, E = <si^2 Jth^2>.

*Remark (real numbers).* If c, c' are real, then **N > 0 and E > 0**. Since v A^3 x = <(si^2)' J^2 th^2> = -E and only the product v_9 a_98 a_87 a_76 x_6 contributes to v A^3 x, a_76 and a_98 are not 0: over R only Case 1 below occurs.

**Consequences.**
 (3) *If (P) holds and V has the weight om, then <(t-a) om th f> = 0 for all f in P_2.* V(C-a) is supported on stages 1..5 (C diagonal), so it kills x, Cx and Ax (lengths 5+4 = 9). Their polynomials are 2 th th', 2t th th', th^2, and th' = 2t-c, t th', th span P_2, since c != 0.
 Reflected: *if (P') holds and X has the polynomial g, then <(t-b) g si f> = 0 for all f in P_2.*
 (4) V A^2 x = 0 and v A^2 X = 0 (VA is on stages 1..6 and Ax on 7..14; vA is on 1..8 and AX on 9..14).

## Step 4. Case 1: (P) and (P')

Here om = 2(t-b) si si' and g = 2(t-a) th th'. Put M = (t-a)(t-b)(t-c)(t-c'). Since si th = t(1-t)(t-c)(t-c'), si' = -2(t-(1+c')/2) and th' = 2(t-c/2), (3) and its reflection say:
 **M(t-(1+c')/2) and M(t-c/2) are orthogonal to P_2.**
(4) says, after integration by parts (si(1) = 0, Jth^2(0) = 0, J((t-a)(th^2)') = (t-a)th^2 - Jth^2), that <si^2 (Jth^2 + (t-b)th^2)> = 0 and <si^2 ((t-a)th^2 - Jth^2)> = 0. The difference is
 **(5) (b-a) N = 2E.**

**(i) c != 1+c'.** The difference of the two quintics is a nonzero multiple of M. So M is orthogonal to P_2, hence so is tM, and M is orthogonal to P_3. So a, b, c, c' are the four zeros of the monic orthogonal polynomial of degree 4, which in y = 2t-1 is proportional to 21y^4 - 14y^2 + 1 (the interior Lobatto nodes):
 y = +-r_1, +-r_2, r_1^2, r_2^2 = (7 +- 2 sqrt 7)/21.
The field generated by a, b, c, c' over Q embeds in R, so we may compute in R. *For any two of the four zeros there is a field automorphism that exchanges them.* Let L = Q(sqrt 7). r_1^2 and r_2^2 are not squares in L, because their norm 1/21 is not a square in Q. Their product 1/21 is not a square in L, because neither 21 nor 21*7 is a square in Q (a rational number d is a square in L only if d or 7d is a square in Q). So
Q(r_1,r_2) has degree 8 over Q, and all 8 permutations of the zeros that commute with y -> -y are automorphisms. If b = -a (in y), change the sign of a and b only; otherwise exchange a with b and -a with -b.
Let tau exchange a and b. It fixes or exchanges c and c', so tau(N) = N, because si^2 th^2 is symmetric in c, c'. (5) and its image give 2E + 2tau(E) = (b-a)N + (a-b)N = 0. But E and tau(E) are values of <si^2 Jth^2> at real c, c', so they are positive. Contradiction.

**(ii) c = 1+c'.** Put m = c', q = m^2, and use y = 2t-1. The two quintics coincide; their zeros are 2m+1, 2m-1, m and a_1 = 2a-1, b_1 = 2b-1. Let (y-a_1)(y-b_1) = y^2 - sy + r.
The moments of the weight 1-y^2 on [-1,1] for 1, y^2, y^4, y^6 are proportional to 105, 21, 9, 5. Orthogonality of ((y-2m)^2-1)(y-m)(y^2-sy+r) to 1, y, y^2 is
 35m^3 r + (14m^2-1)s + 7m^3+2m = 0, (42m^2-3)r + (21m^3+6m)s + 18m^2-1 = 0, (21m^3+6m)r + (18m^2-1)s + 9m^3+4m = 0.
Also N = (21q^2-6q+1)/630 and E = (10q^2-5q+1)/1800, so if N != 0, (5) says
 (6) s^2 - 4r = (b_1-a_1)^2 = (49/25) R^2, R = (10q^2-5q+1)/(21q^2-6q+1).
- *m = 0:* s = 0, r = -1/3, R = 1, and (6) reads 4/3 = 49/25: false.
- *m != 0:* put s = mU. The first and third equations, divided by m, and the second are
 (A) 35q r + (14q-1)U + 7q+2 = 0, (C) (21q+6)r + (18q-1)U + 9q+4 = 0, (B) (42q-3)r + (21q^2+6q)U + 18q-1 = 0.
 Half of (C)-(A) is (3-7q)r + 2qU + q+1 = 0. Multiply it by 14q-1 and subtract 2q times (A): D r = 9q-1, D = 168q^2-49q+3. (D != 0, since q = 1/9 is not a zero of D.) Then U = -(84q^2+28q-6)/D, and (B) times D is -14q(126q^3-138q^2+51q-5) = 0.
 So k(q) = 126q^3-138q^2+51q-5 = 0. This cubic is irreducible over Q (it has no zero modulo 11). Its derivative has no real zero (discriminant -936), and k(0.15) < 0 < k(0.16): it has one real zero, in (0.15, 0.16). We may therefore embed Q(m,a_1,b_1) in the complex numbers so that q is this real zero.
 Then m, s, r are real and N != 0, and (6) gives r >= -(49/100)R^2. On [0.15,0.16], 0 < 10q^2-5q+1 <= 0.475 and 21q^2-6q+1 >= 0.5725, so R < 0.83 and r > -0.34. But 9q-1 >= 0.35 and -0.57 <= D < 0, so r = (9q-1)/D < -0.61. Contradiction.

This ends the proof over R.

## Step 5. Case 2: (Z) and (Z')

V = vA and X = Ax have weight -si^2 and polynomial th^2. V, VC are on stages 1..7 and VA on 1..6, X on 8..14. So VX = VCX = VAX = 0, which is N = <t si^2 th^2> = E = 0. With y = 2t-1, p = 2c-1, e = 2c'-1:
 10080 N = 21p^2e^2 + 3p^2 + 12pe + 3e^2 + 1,  5040 <(2t-1) si^2 th^2> = -(p+e)(3pe+1),
 100800 E = 35p^2e^2 - 10p^2e + 5p^2 + 10pe^2 + 10pe + 5e^2 + 1.
- e = -p: 100800E - 10080N = 2p^2(p+1)(7p+3), and 10080N = 21p^4-6p^2+1 is 1, 16, 1456/2401 at p = 0, -1, -3/7. Contradiction.
- pe = -1/3: N = 0 gives p^2+e^2 = 2/9, so (p-e)^2 = 8/9. E = 0 gives 8/3 + (10/3)(p-e) = 0, so (p-e)^2 = 16/25. Contradiction.

## Step 6. Case 3: (P) and (Z'); and its reflection, (Z) and (P')

V = vA has the weight -si^2. (3) says that (1-t)(t-c')^2(t-c)(t-a) is orthogonal to P_2, and V A^2 x = 0 is E = 0. With y, p, e as in Step 5 and (y-p)(y-(2a-1)) = y^2 - sy + r, orthogonality of (y-1)(y-e)^2(y^2-sy+r) to 1, y, y^2 is
 (35e^2+14e+7)r + (7e^2+14e+3)s + 7e^2+6e+3 = 0,
 (21e^2+42e+9)r + (21e^2+18e+9)s + 9e^2+18e+5 = 0,
 (21e^2+18e+9)r + (9e^2+18e+5)s + 9e^2+10e+5 = 0.
The determinant of the 3x3 coefficient array is 32F(e), F(e) = 63e^6+42e^5-21e^4-12e^3+5e^2+2e+1. So F(e) = 0.

*F is irreducible over Q.* Up to a constant, F(e) is the Gram determinant of 1, y, y^2 for the weight (1-y)^2(1+y)(y-e)^2 on [-1,1], so F has no real zero and no factor of odd degree over Q. If F is reducible, then G(z) = z^6 F(1/z) = z^6+2z^5+5z^4-12z^3-21z^2+42z+63 has a factor z^2+uz+w with integers u, w, without
real zeros: w > 0 and u^2 < 4w; and w divides 63. Modulo 2, G = (z+1)^6, so u is even. The Newton polygon of G at 7 gives three zeros of valuation 1/3 and three of valuation 0, so 7 does not divide w. At 3 it gives zeros of valuation 1 (one), 1/3 (three) and 0 (two). If 3 divides w, the two zeros of the factor have valuations 1 and 0
and are therefore in Q_3; but the zeros of valuation 0 reduce to the zeros of z^2+2z+2, which is irreducible modulo 3. So w = 1 and u = 0. But G(i) = 88+56i != 0.

*Contradiction modulo 7.* F(4) = 0 modulo 7, and 4 is a simple zero. By Hensel's lemma F has a zero in Z_7 congruent to 4, and since F is irreducible we may embed Q(e) in Q_7 so that e is this zero. The determinant of the first two equations is prime to 7 there (see below), so r and s are in Q(e), and p and a are algebraic over Q(e); extend the embedding to Q(e,p,a). Modulo 7 the first two equations are 3s + 6 = 0 and 2r + 4s + 4 = 0, with determinant prime to 7. So s, r are integral,
s = 5 and r = 2 modulo 7. Then p is integral, with p^2 - 5p + 2 = 0 modulo 7. And 100800E = 4p + 4 modulo 7 (the coefficient of p^2, 35e^2-10e+5, vanishes), so E = 0 gives p = -1 modulo 7. But 1+5+2 = 8 is not 0 modulo 7. Contradiction.

The case (Z), (P') is the case (P), (Z') for the reflection. This proves the Theorem. QED

# Part II. Remarks

**The idea.** Orders 8, 9 and 10 now have the same proof: the column x with polynomial (th^2)' and the row v with weight (si^2)' meet in a block of stages. At (9,12) the block has two stages, v A^2 x = 0, and over R one integral of a square finishes. At (10,14) the block has four stages, and it is a four-stage scheme
that must reproduce all words of length <= 3. The chain of products v A^3 x = -E != 0 and the commutator identity force c_6 = c_7 and c_8 = c_9. So the nodes come in pairs: c_4 = c_5, c_6 = c_7, c_8 = c_9, c_10 = c_11, and (apart from the degenerate case (ii)) the four double nodes must be the interior nodes of the six-point Lobatto rule.
What fails is the one remaining relation (5). (At (8,10) the double nodes are zeros of the corresponding cubic; `order8`, Step 5.)

**Relation to the leads.** Lead 1 (supports overlap on 6..9) is the starting point. Lead 2 is correct; with X and V written as combinations of Ax, (C-c_6)x and of vA, v(C-c_9), the case x_6 = 0 is excluded by (2), and the two others become (P), (Z). Lead 3 was not needed. Lead 4: the positive quantities are N and E. Positivity alone does not finish Case 1; it is combined with
orthogonality and with an automorphism that exchanges a and b.

**Relation to NOTES.** om and g of NOTES, Section 5, are the weight of V and the polynomial of X. In NOTES they are unknown elements of two-dimensional spaces; here they are known explicitly. This replaces the resultants of degree up to 648 by the computations of Steps 4-6. In Case 1 and Case 3, (3) is alternative (I) of NOTES, Lemma 5.

**Where diagonal C is used:** C^+ and the eigenbasis (Step 1), Lemmas 3, 4 of `order9`, and at the interior nodes 6..9 in two places: (C-c_6)x vanishes at stage 7 if c_6 = c_7 (and its reflection), and V(C-a) vanishes at stages 6, 7 in (3).

**Numbers checked by machine only in the sense of arithmetic.** The formulas for N, E and <(2t-1)si^2 th^2> in Steps 4, 5, the three linear systems, and the determinant 32F are elementary but tedious; `check_proof.py` verifies each.

**c != A1.** The proof is for data, that is, for A eta = C eta only. The last table of `order11/PROOF.md`, Section 5, says that a minimal realization of order 10 with m = 0 has at least 15 stages unless A eta = C eta and bA = b(I-C). Those are data in the present sense. So together with that table (which I read but did not check in detail) the
conclusion s >= 15 also holds for tableaux with c != A1 that satisfy the conditions for all 2^10 - 1 words of length <= 9. **Not covered:** the weighted systems with m >= 1.

**Characteristic 0 is needed.** There are 14-stage tableaux satisfying all conditions over the fields with 13, 73, 463 and 1231 elements (`checks/order10_short/tableau_F*.txt`), in Cases 2, 1(ii), 3 and 3. In Case 1(i) there are 14-stage data over F_251, F_563 and F_73369.

**What fails at 15 stages.** The count leaves one spare dimension. In Stepanov's method dim F_4 = 4 on one side, so the row corresponding to v is not available. On the other side the opening, x_6 != 0, c_6 = c_7 and a_76 != 0, i.e. (P), hold [M].

# Part III. Tests

- `check_proof.py` (log `check_proof.log`) [X]: every formula of Steps 2-6; and, independently of the hand eliminations, Groebner bases over Q (sympy, about one second in total) of the final systems of Case 1(i), 1(ii), Case 2 and Case 3: each is the unit ideal.
- `test_data.py` (log `test_data.log`):
 - *Relaxed solutions* of NOTES, Section 8 (two) [N]. Steps 1-3 hold up to the use of diagonal C: dimensions 0,1,2,3,5 on both sides, (2), the polynomials of x and v, all 15 pairings v w x, x_6, v_9, a_76, a_98 != 0, and c_6 = c_7, c_8 = c_9 (to 1e-53). The next step fails, as it must: ((C-a)x)_7 = C_76 x_6 and (v(C-b))_8 = v_9 C_98 are
 not 0, and (5) does not hold.
 - *Zhang's (11,17) method* [N], where both sides have dimensions 0,1,2,3,5: (2), the polynomials of x and v, and all 31 pairings v w x with |w| <= 4 hold.
 - *Stepanov's (10,15) method* [M]: see above.
- `block.py` (log `block.log`) [M]: the 15 equations v w x = <(si^2)' w^ (th^2)'>, |w| <= 3, for a four-stage block written from the definitions, with E, c, 1-c' != 0: the unit ideal modulo 32003 (Singular). This tests Steps 3 and 4 as a whole, without the claim of Step 3. It is evidence, not a proof in characteristic 0.
 Control: the same equations, with two more unknowns C_76 and C_98, vanish at the two relaxed solutions (residuals below 1e-50) [N], and do not when these two entries are set to 0.
 The same run over Q and the Groebner basis with C_76, C_98 free were stopped after some minutes without a result; they are not used.

Commands (from this directory): `python3 check_proof.py`; `python3 -B test_data.py`; `python3 -B block.py control`; `python3 -B block.py 32003 0 > block.sing; Singular -q block.sing` (workstation, under a minute).

# Part IV. Attempts that were replaced

- *Case 3 over all fields* was first done by elimination: the resultant of F with the resultant in p of the two quadratics is 2^62 5^6 7 17 41 463 1231 / 3^8, not 0. The argument modulo 7 replaces it. Irreducibility of F is needed there: at the other unramified place above 7 (e^2+3e+6 = 0 modulo 7) the equations are consistent modulo 7.
- *The sum of the two relations (4)* is (a+b)N = 2<t si^2 th^2>. It follows from (3), so it gives nothing new; only the difference (5) does.
- No other route was tried.
