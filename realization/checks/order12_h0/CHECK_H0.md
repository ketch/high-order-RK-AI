# Independent check of `realization/order12/PROOF_H0.md` (order 12, 18 stages, h = 0)

Date: 2026-12-07. Every step was re-derived by hand from the definitions in `writeup/proof/short_proofs.tex`; the scripts in this folder are my own and share no code with the author's.
Not checked here: `NOTES.md`, Section 2 (its lemma is called **(N)** below: p >= 9 and h != 0 imply dim Fh_5 >= 6). I did not read `realization/checks/order12/`.

## Verdict

**Theorem 1 is correct, and the proof is complete.** I found no error and no gap that needs a repair. **Both by-products of Section 6 are correct** as stated, and so are the two bounds derived from them.
The corollary "order 12 needs at least 19 stages" depends on (N).

Notation: as in `PROOF_H0.md` (E_k, F_k columns and column defects; Eh_k, Fh_k rows and row defects; n the fewest possible number of stages; P_k polynomials of degree <= k;
A, B, C the dimension sequences 0,1,2,3,5,6 / 0,1,2,4,5,6 / 0,1,3,4,5,6 of F_1..F_6). An *end column* is e != 0 with Ae = 0, Ce = e.

| Statement | Verdict | Remark |
|---|---|---|
| Rows modulo stage 1; (1), (2), (K) | correct | see 2 |
| List of cases A, B, C | correct, complete | F_2 is spanned by one vector, growth is strict up to F_{p-1} |
| Lemma 1 | correct | see 3 |
| Lemma 2, (3), (4) | correct | see 3 |
| Prop. 3, Cases B and C, (5) | correct | |
| Prop. 3, Case A: (6), (7), types A1, A2, A3 | correct | |
| Section 4: dimensions, polynomial of e, (8), (9) | correct | |
| Section 5: (10) and the valuation | correct | a = 0, b = 0, a = b included |
| Section 6, other primes | correct, can be sharpened | 283 is excluded by V X = 0, see 6 |
| Section 6, last step at order 8 | correct | |
| Section 6, dim F_7 >= 8 | correct | holds for p >= 10, not only p >= 12 |
| Section 6, n >= 3q+1 (p = 2q >= 14), n >= 3q+3 (p = 2q+1 >= 15) | correct | independent of (N) |

## 1. Quoted lemmas of `short_proofs.tex`

I re-derived "Lemma min", "Visible", "Growth", "End columns", "Prefix", "Opening", "Six stages", "A fifth defect" and the last lemma (no end column). All are correct. Hypotheses where they are used:

- *"Prefix"*: no relation between r and p is needed, eta is arbitrary, h is arbitrary; only minimality. Used for F_4..F_7.
- *"Growth"*: F_j != F_{j+1} for j <= p-2. Used up to F_7.
- *"Visible"* (2k <= p for columns): used with k = 5 in Lemma 2 (this is where p >= 10 enters), and with k = 5, 6 in Section 4 for p = 12.
- *"A fifth defect"*: p >= 8, h arbitrary. For Fh it is applied to the reflection, which needs h = 0; this holds in Section 4.
- *"Opening"*: p >= 8 and dimensions 0,1,2,3 of F_1..F_4, as in Case A. It gives c_4 = c_5 = c != 0, u_4 with moments of degrees 1..4, u_3 with moments of degrees 1..3. (u_4)_5 != 0 is part of "Prefix". Nothing beyond these degrees is used.
- *"End columns"*: (a) needs h = 0; (b) holds for Fh_k with any k, so Fh_5 e = Fh_6 e = 0; (c) is used for q = 5, and 2*5 <= p-1 = 11.
- The reflection of a minimal tableau with h = 0 is minimal and has h = 0. Its start vector is b^T, so arbitrary eta is needed, and allowed, in Proposition 3.

## 2. Rows modulo stage 1

V, u, w, z have entry 0 at stage 1 by definition. The products rA may have an entry there. They are multiplied only by C^j eta with j >= 1, by defects, by y_i, or by A or C applied to such columns, and all of these vanish at stage 1. The one exception is rA eta in (K); there A eta = C eta is used as an exact identity, which is correct.
Right multiplication by C does not create an entry at stage 1. For VAX the rows VA and the column X are the true ones: X_1 = 0, and the zero of VAX comes from supports.
Mirrored: X itself has entry 0 at stage 18 and Fh_6 X = 0 exactly. Only the relations among the reflected rows hold modulo stage 18, and they are not used after Proposition 3.

## 3. Sections 2 and 3

*Lemma 1.* F_{k+1} is mapped onto the k stages 2..k+1 and has dimension k+1, so N has dimension exactly 1. For f in F_k and in N, Af and Cf are in F_{k+1} and vanish on stages 1..k+1, so they are in N = Kf. b annihilates F_k because 0+k <= p-1. This gives bwf = 0 for all words w. The argument needs only dim F_k = k and dim F_{k+1} = k+1; this holds for k = 5 always, k = 4 in B and C, k = 3 in C.
The statement for F_6 and stages 2..7 does not use the kernel argument, only the result for F_5 and (K).

*Lemma 2.* y_i is in E_5, the two auxiliary columns are in F_6 and vanish on stages 1..7, and F_6 is determined by stages 2..7. The index i+1 is at most 5. In (4) the substitution n_k = k U_{k-1} needs k >= 2, as stated. U_1 may be 0, and the proof never divides by it.

*Cases B and C.* The comparison uses k = 2, 3, 4, where U_k, U_{k+1} and x are not 0. n_1 != 0 follows from n_3 = 3U_2 != 0. The step be = 0 from c_7 = c_8, and the contradiction at stage 6 in Case C, are correct.

*Case A.* N has dimension 5 - 3 = 2, and the rows on stages 2..5 orthogonal to F_3 have dimension 4 - 2 = 2. (6) is right. I obtained the same a and b in (7). T_1,...,T_4 != 0 because U_2,...,U_5 != 0. If eps = 0, the four equations give a = b = 0. If eps != 0, then c != 0 gives aj+b != 0, and the quadratic identity holds at three points. The two ways of matching the zeros are both treated.
The constants 1/30 (A1), 2 (A2), 2rho^2-6rho+5 and the common bracket rho/10-1/6 (A3) are correct. In A2 the conclusion w(C-c) = (c-c_7)u_4 is allowed, since rows on stages 2..5 orthogonal to F_3 are determined by three moments. In A3 the relation u(C-x) = -w follows directly from b = 0 (ka = -la).

## 4. Section 4

18 >= dim E_6 + dim Fh_5 = 7 + dim F_6 + dim Fh_5 >= 18 forces equality, and the reflection gives the mirrored equalities. Word lengths: Fh_5 with E_6: 11; weights in P_5 with e in E_6: 11; Fh_6 with E_5: 11; b psi(C) of degree 6 with x_0 in E_5: 11. The limit is 11. VAX uses no order condition: A x_0 is in E_6 with polynomial J Om, and V annihilates F_6.
The weight in (8) is psi(t) = f(1-t), where f is the reflected polynomial, f(0) = 0 becomes psi(1) = 0, and the reflected node y != 0 becomes x' = 1-y != 1. The factors 1-x' and ka are not 0, so Q != 0. (9) is correct, and it gives L_6'(x') = 0 a second time.

## 5. Section 5

V ends at stage 8 and AX starts at stage 12, so VAX = 0. The quotient P/(y-b), the term (33+33b)y^5/5 and the lower limit -1 (giving a^5+1) are correct. If v(a) <= 0, then 5v(a) = v(33a^5) = v(30a^3-5a) >= 1+3v(a), which is impossible; so v(a) > 0, also for a = 0 (v = infinity).
The other denominators 1, 2, 3, 4, 6 are 5-adic units. The argument treats a and b as separate elements of one valued field, so a = b needs no special treatment. The valuation extends from Q to the finite extension Q(a,b) in K, as it always does.

## 6. Section 6

*Other primes.* The product over the 25 pairs has the prime factors > 11 stated by the author. But V X = 0 gives one more equation, Om(x) = 0, hence x != x' (the zeros of L_6' are simple). The prime 283 comes only from the five pairs with x = x'. So the proof with V X = 0 added also excludes 283, and only 293, 11369 and 58913 remain. This does not matter in characteristic 0.

*Order 8.* All lengths work: 3+4, 4+3 <= 7, and V = u_4 annihilates F_4. In the product for order 8 the only prime above 7 is 11, again from x = x' only. With V X = 0 no prime above 7 is left, in agreement with the other proof for order 8, whose obstructions contain only the primes up to 7.

*dim F_7 >= 8.* If dim F_7 = 7, strict growth and dim F_5 >= 5 give dim F_6 = 6 and dim F_5 = 5. Proposition 3 gives the moments x^k of V, k = 1..6. A row on stages 2..8 orthogonal to F_7 is 0, because F_6 is determined by stages 2..7. So V' exists, is unique, and V'A, V'(C-c_9) are multiples of V. The recurrence for k = 2..6 gives c_9 = x and be = 1, and c_8 = c_9 gives be = 0. Correct.
The proof uses p >= 10 only (through Proposition 3). So dim F_k >= k+1 for 7 <= k <= p-1 at every order p >= 10, for arbitrary h.

### The bounds, case by case

Let d = dim E_q. For q >= 7, d >= 2q+2. For p = 2q the count is n >= d + dim Fh_{q-1} (an end column gives nothing more, since 2q > p-1). For p = 2q+1 it is n >= d + dim Fh_q, plus 1 if there is an end column.

| Case | p = 2q = 14 | p = 2q >= 16 | p = 2q+1 >= 15 |
|---|---|---|---|
| h = 0 | 3q+1 (dim Fh_6 >= 6) | 3q+2 (dim Fh_{q-1} >= q, by-product for the reflection, q-1 >= 7) | 3q+4 |
| h != 0, no end column | 3q+2 | 3q+2 | 3q+3 |
| h != 0, end column, without (N) | 3q+1 | 3q+1 | 3q+3 |
| h != 0, end column, with (N) | 3q+2 | 3q+2 | 3q+4 |
| **all cases, without (N)** | **3q+1 = 22** | **3q+1** | **3q+3** |
| **all cases, with (N)** | **3q+1 = 22** (n = 22 forces h = 0) | **3q+2** | **3q+3** |

So the conjecture "with (N), p = 2q >= 16 gives 3q+2" is **confirmed**. For odd orders (N) alone changes nothing, because the case without an end column is then the weakest.

For p = 13 (q = 6) the by-product does not apply to F_6, and the bound stays at ceil(3p/2) = 20, with or without (N).

| p | 12 | 13 | 14 | 15 | 16 | 17 | 18 | 19 | 20 | 21 |
|---|---|---|---|---|---|---|---|---|---|---|
| ceil(3p/2) | 18 | 20 | 21 | 23 | 24 | 26 | 27 | 29 | 30 | 32 |
| without (N) | 18 | 20 | 22 | 24 | 25 | 27 | 28 | 30 | 31 | 33 |
| with (N) | 19 | 20 | 22 | 24 | 26 | 27 | 29 | 30 | 32 | 33 |
| with (N) and Lemma E below | 19 | 20 | 22 | 25 | 26 | 28 | 29 | 31 | 32 | 34 |

### An addition (not in `PROOF_H0.md`; proved here, not checked by anyone else)

**Lemma E.** *Let p >= 9, h != 0, and suppose that there is no end column. Then dim Fh_6 >= 8, hence dim Fh_k >= k+2 for 6 <= k <= p-1.*

Proof. Transpose and reverse as in the last lemma of `short_proofs.tex` (letters A, D, start vector z, F_k for the transpose of Fh_k, and no row r != 0 with rA = rD = 0). Compared with `PROOF_H0.md`, stages 2..r+1 become stages 1..r, F_{k+1} becomes F_k, and moments r_j = rD^j z start at j = 0. Formulas (2) are unchanged.
(K) becomes: rA = 0, rD = xi r and r orthogonal to F_1 imply r = 0. Indeed 0 = r(Az-Dz) = -xi rz; if xi = 0, r = 0 by hypothesis, and otherwise rz = 0 and r kills all words. So a row on stages 1..r orthogonal to F_r is 0 for every r.
By the last lemma of `short_proofs.tex`, dim F_4 >= 5. Suppose dim F_6 = 7. Then dim F_5 = 6, dim F_4 = 5, and the dimensions of F_1,F_2,F_3 are 1,2,3 or 1,2,4 or 1,3,4. Lemma 1 holds as before (a row defect f satisfies f eta = 0, which replaces bf = 0).
In Lemma 2, y_0,...,y_4 are in E_4, which needs visible weights of degree 4 (8 <= p-1). It gives (k+1-th)U_k = k x U_{k-1} for k = 1..4, U_1,...,U_4 != 0 and x != 0.
Cases B and C: the comparison is made at k = 1, 2, 3, and the conclusions are the same. Case A: the last lemma of `short_proofs.tex`, (e), gives d_3 = d_4 = d != 0, u_3: f -> f(d), and u_2: f -> int_0^d f. (7) holds for j = 0..3 and the identity in j at j = 1, 2, 3, so the types are the same.
(6) becomes f_0 - 4f_1 + 3f_2 = 0. Type A1: the left side is 1/12. Type A2: U_0 = 0, and f_k = k gives 2. Type A3: 3rho^2-10rho+10 = 0, and both brackets are rho/6-1/3, which is not 0 since the quadratic is 2 at rho = 2; so the node of stage 5 is x, with the same contradiction.
So V has the moments x^k, k = 0..5, and the two last nodes of V are equal to x. The proof of dim F_7 >= 8, with k = 1..5 in the recurrence, now excludes dim F_6 = 7. QED

Consequence: without an end column (h != 0), n >= 3q+3 for p = 2q >= 14 and n >= 3q+4 for p = 2q+1 >= 15. Together with (N), **n >= 3q+4 for all p = 2q+1 >= 15**. At order 13, with (N), n = 20 forces h = 0 and dim F_6 = dim Fh_6 = 6, so Proposition 3 applies at both ends. I did not try to exclude that case.

## 7. Minor points of presentation (no effect on the proof)

1. By-product: "p >= 12" can be replaced by "p >= 10".
2. Remark on other primes: add V X = 0, which removes 283.
3. The header of `h0_openings.py` refers to a "Section 3, Remark" that is not in the file, and says that in type A3 C "is then not diagonalizable"; the script only asserts c_6 = x.
4. In n >= 3q+3 the case h = 0 actually gives 3q+4. The stated bound is the minimum over the cases.

## 8. What the scripts tested

`python3 last_step.py` (exact, over Q; under 1 s). Final equation (10) as a determinant on Q[x,x']/(pi(x),pi(x')), in the variable t, without Groebner bases or resultants: not 0; 5-adic valuation -25 for the product of 25 factors; primes as stated by the author. Formula (9) and the end polynomial, as identities. Order 8: valuation -9 at the prime 3. All constants of Section 3 and of Lemma E.
*Validation on known answers:* the folder `../order8` contains tableaux with 10 stages that satisfy the order-8 conditions with the weight (1-t)^m/m! instead of 1, over the fields with 79 (m=2), 1613 (m=3) and 23 (m=4) elements. If the argument of Sections 4 and 5 is right, these primes must divide the corresponding determinant. They do.

`python3 tableaux.py` (exact over finite fields; under 1 s). On these three tableaux every step of Sections 4 and 5 holds in the field: V is evaluation at c, X is evaluation at c', both are zeros of the end polynomial, (9), V X = V A X = 0, and the integral (10) is 0 there. This is the complete last step in cases where everything but the characteristic is as in the proof.
On the four stored order-10 tableaux with 14 stages (13, 73, 463, 1231 elements): order conditions, spanning of words, E_5 = Ann(Fh_4), polynomial of e_14, X = x_0 + nu e, V X = V A X = 0. They have dim F_k = 0,1,2,3,5,7,9,11,12 (k = 1..9), the same for Fh_k. This agrees with Proposition 3 (dim F_4 = 3 excludes dim F_6 = 6) and with dim F_7 >= 8.

`openings.cpp` (exact over the field with P elements; workstation). Enumerates, from the definition of F_k, the possible stages 2..8 with given dimensions of F_2..F_6, using that the conditions on a new stage are linear once its node is chosen. Only the isomorphisms of Lemma 1 and the first statement of Lemma 2 (no two adjacent zero moments) are put in. The second one had to be put in: without it the program finds openings of type A that violate Proposition 3.
These are not counterexamples. They have two adjacent zero moments, and cannot be continued to a tableau because of "Visible", a property that the first stages alone do not have. The program then tests Proposition 3 and whether a ninth stage with dim F_7 = 7 exists.

All runs are exhaustive over the stated field, up to scaling of t, scaling of stages, and adding multiples of earlier stages with the same node (`openings.log`; 32 runs, at most 75 minutes and 4 MB each):

| Type (dimensions of F_2..F_6) | Fields | Openings with stages 2..8 | Violating Prop. 3 | Extendable to stage 9 with dim F_7 = 7 |
|---|---|---|---|---|
| A (1,2,3,5,6) | P = 11, 13, 17 | 0, 0, 0 | 0 | - |
| B (1,2,4,5,6) | P = 11, 13 | 25370, 61470 | 0 | 0 |
| C (1,3,4,5,6) | P = 11 | 0 | 0 | - |
| Lemma E, A | P = 11, 13, 17, 23 | 0, 0, 0, 0 | 0 | - |
| Lemma E, B | P = 11 | 19047 | 0 | 0 |
| Lemma E, C | P = 11 | 0 | 0 | - |

In every type B opening c_7 = c_8 = x != 0 and V has the moments const x^k. For P = 13, 17 (and P = 23 for Lemma E) the quadratic for rho in type A3 has roots in the field, so type A3 is really tested. The growth from 25370 to 61470 is consistent with the five free parameters stated by the author.
These runs say nothing about elements outside the field with P elements, and nothing directly about characteristic 0; they test the case analysis. The proof is the hand derivation.
Build and run: `c++ -O3 -std=c++17 -o openings openings.cpp`, then for example `./openings 11 1 1 2 3 5 6 1 1` (type A, 2 s). The other argument lists can be read from the log.

I also ran the author's three scripts; all assertions hold.
