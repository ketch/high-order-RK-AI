# Check of `../order14_idea/NOTES.md` and `../order14_idea/OTHER_ORDERS.md`

Date: 2026-12-08. An independent check by one agent; not peer reviewed, not formalized.
**Verdict: Lemmas 1 to 4, Theorem 1 and Corollaries 2 and 3 are correct under their hypotheses (order 14, 24 stages, d nonzero at stage 2 only).
`OTHER_ORDERS.md` is correct for orders 12 to 16, including zeta_6 >= 2 at order 16 with 29 stages. Its range of k is wrong from order 17 on (Section 3).**
Two statements depend on more than the notes say (Section 2, items Q1 and Q5). Nothing here proves or refutes the existence of a method.

Notation: as in the two notes. [SP] = `writeup/proof/short_proofs.tex`. p: order, q = floor(p/2), n: number of stages,
m = n - (5q-11) for even p, n - (5q-8) for odd p. I_k = {P in P_k : P(0) = 0, <t^a P> = 0 for a <= p-1-k}.

## 1. Statements of NOTES.md

| statement | verdict | how checked |
|---|---|---|
| Lemma 1 (a), j+k = 6 | correct | y*f kills E_7, because f*x is in Fn_(j+7); Ann(E_7) = hat-F_6 by dimension |
| Lemma 1 (a), j+k < 6 | used only for "b*u is in hat-F_3" in (d); rests on the descent in order14_proof11, Section 1, item 5 | not redone |
| Lemma 1 (b) | correct | b*f in hat-F_6; rows of weight 0 vanish at stage 24 ([SP], lem:end (b)); b_24 != 0 |
| Lemma 1 (c) | correct | derivation redone; <K> = 1/56 recomputed |
| Lemma 1 (d) | correct if the last positions of hat-F_6 are 17..23 | this needs dim hat-F_4 = 3, see Q5 |
| Lemma 2 | correct, also when nodes coincide | see below |
| Lemma 3 | correct | derivation redone; dimensions 2, 4, 6 and the values of P_7 recomputed |
| u*E_(k-3) in Fn_k | correct | u is a combination of forests with at most 3 vertices and polynomial 0; polynomials multiply under * |
| Theorem 1 | correct | d and u*E_(k-3) are independent because u_2 = 0; the counts 12-12, 15-15, 17-18 are right |
| Corollary 2 (a), (b) | correct | gcd recomputed: t(t-1) |
| Corollary 3 (a) | correct | b_2 = 0 from b d = 0; Pi has at least 7 different nonzero nodes also if b_24 is cancelled in the node sum at 1 |
| Corollary 3 (b) | correct | see below |
| Lemma 4 | correct | merging stage j into stage i < j keeps A strictly lower triangular, because a_kj != 0 only for k > j |
| Remarks 1, 2 (first statements), 3 | correct | the last three statements of Remark 2 use order14_proof, Theorem 1; not checked |

**Lemma 2 with coinciding nodes.** Let Z be the kernel of P -> P(c) on P_k, of dimension z. Z is contained in the space of all P with P(c) in Fn_k, and this
space is contained in I_k. So the intersection of Fn_k with the columns P(c) has dimension at most dim I_k - z, and z cancels in the count. This is correct.
The lemma is even an equality for the polynomial part: dim PP_k = dim I_k = 2k-p (computed for p = 12, 14, ..., 20), so P(c) is in F_k for *every* P in I_k, and
dim Fn_k = dim En_k - (p+1-k) holds exactly for even p with m = 0 and k = q+1, ..., q+4.

**Corollary 3 (b), the families of X'.** I did not use the list of four-stage methods, because the reflected starting vector is b and can have zeros. Let a = c'_21 and
x = c'_23. The defect row mh lives on one node (definition of X'), and it is not 0 at stage 23, so x != 0 and b_23 != 0. The row of the opening lemma integrates tP_2 over [0,a]. It kills mh, and its entry at stage 21 is not 0.
If c'_22 != x, then mh is 0 at stage 22. If also a != x, mh is 0 at stage 21, so the entry at stage 23 is 0 and the two nodes c'_22, a integrate tP_2; this gives c'_22 = a/2.
If a = x, again only the nodes c'_22 and a occur. If c'_22 = x, then x != a (one node cannot integrate t and t^2), and x = a/2. So c'_22 = a/2 in every case.
The integrals of t(t-x)(t-a), t(t-x)(t-a/2), t(t-a), t(t-a/2) over [0,a] are a^3(x-a/2)/6, a^3(a-x)/12, -a^3/6, a^3/12. So stages with nonzero weight have the nodes a and a/2, as claimed.
L(1/2) = -5/64, L(2) = 4279 and Res(L(t),L(2t)) != 0 are confirmed.
**Order 16 is different here:** there L has degree 7 and L(1/2) = 0, so a = 1, a/2 = 1/2 is not excluded, and Corollary 3 (b) does not carry over to order 16 without a further argument.

## 2. Which quoted facts are proved

- **Q1.** dim F_5, F_6, F_7 = 5, 7, 9 and dim hat-F_5, hat-F_6 = 5, 7: from the count of [SP], if h = bA-b(1-C) = 0. **h = 0 is not proved in [SP]:** for h != 0 with an end column the count there
 gives only n >= 24. It needs the lemma "h != 0 implies dim hat-F_5 >= 6" of `realization/order12/NOTES.md`, Section 2. I read that proof and found no error; it was also checked in `realization/checks/order12/`.
 dim F_4 = 3 and dim hat-F_4 = 3 are **not** consequences of the count (4 is possible); they rest on computations in later unchecked notes. Lemma 2, Lemma 3, Theorem 1, Corollaries 2 and 3 (a) do not need them: they use only dim hat-F_4 >= 3 and dim hat-F_3 >= 2.
- **Q2, Q3:** proved in [SP] (lem:end, lem:sep, eq:pair).
- **Q4:** elementary; redone.
- **Q5:** Piv F_2 to F_4: [SP], lem:prefix, if dim F_4 = 3; Piv F_5: lem:six. Piv F_6 = {2..8} is Lemma 2 of `../order14_proof/NOTES.md` (unchecked) for dim F_4 = 3; for dim F_4 = 4 that note has {2..7,9}. Only Lemma 1 (d) uses Piv F_6.

## 3. OTHER_ORDERS.md

- dim F_j, dim hat-F_j >= 2j-5 for 4 <= j <= p-4: correct. [SP] states it for a tableau with the fewest stages, but it holds for every method with any number of stages: the proofs use minimality only through
 "words span all columns and all rows", and the reduction to such a tableau does not increase any dimension. So extra stages (m > 0) are allowed.
- dim Fn_k <= 3k-q-5+m for q < k <= p-5: correct for both parities (dim I_k = 2k-p needs k >= p/2).
- **Error: the range of k.** dim E_(k-3) = k-2+dim F_(k-3) uses the uniqueness of polynomials ([SP], lem:sep), which needs 2(k-3) <= p. So the bound zeta_(k-3)-(q-7)+m is proved for
 max(7,q+1) <= k <= min(p-5, q+3). For p <= 16 this is the stated range. For p >= 17 the values q+3 < k <= p-5 are not covered; there one has to add 2(k-3)-p to the bound.
- For k = p-4, p-3 the bound can be lowered by 1 and 2, because dim hat-F_3 >= 2 and dim hat-F_2 >= 1 (for k = 10 at order 14 this is Theorem 1).
- "Larger dimensions only strengthen it": correct.
- **Even orders, m = 0.** Dimensions: forced for F_5, ..., F_q and hat-F_5, ..., hat-F_q (h = 0 by the lemma above: h != 0 gives n >= 5q-10). e_n is in Ann(hat-F_(q-1)) = E_q. Its polynomial is q(q+1) b_n K with K = tL, L of degree q-1
 orthogonal for t(1-t), L(1) = 1. F_(q-1) vanishes at stage n (proof of Lemma 1 (b)), so u_n = 0 and n is in Pi for q >= 4. (JK)(1) = <K> = 1/(q(q+1)), not 0. So **zeta_(q-2) >= q-6 is correct, and zeta_6 >= 2 at order 16 with 29 stages.**
 It needs d nonzero at stage 2 only. It is a weak condition: in the stored methods zeta_6 is 8 to 12.
- If also b*u = 0, the argument of Corollary 3 (a) gives at order 16 with 29 stages: zeta_6 >= 2, zeta_7 >= 3, zeta_8 >= 4.

## 4. Numerical tests

`ineq_check.py` computes all spaces from the definitions (fixed-point numbers with 400 bits). In the table, "bound" is zeta_(k-3)-(q-7)+m, and "rank" is the rank of Fn_k on Pi.

| method | support of u | m | (k: rank <= bound) in the range of OTHER_ORDERS.md |
|---|---|---|---|
| order 12, 19 stages (two methods) | 3,4,6 | 0 | 7: 6 <= 6 |
| order 13, 22 stages | 3,4,6 | 0 | 7: 6 <= 6; 8: 9 <= 9 |
| order 14, 25 stages | 3,4,6 | 1 | 8: 9 <= 9; 9: 12 <= 13 |
| order 15, 28 stages | 3,4,5,6,8,11 | 1 | 8: 6 <= 6; 9: 9 <= 9; 10: 12 <= 13 |
| order 16, 31 stages | 3,4,5,6,8,11 | 2 | 9: 9 <= 9; 10: 12 <= 13; 11: 15 <= 17 |

All satisfy the hypothesis on d, and no inequality is violated. With the true dimensions of the method in place of the lower bounds, the inequality is an equality for every k tested (up to p-3 or p-2).
So the stored methods give no room for a stronger inequality of this kind. En_k = E_k and Fn_k = F_k in all of them.
The smallest accepted pivot was 4e-9 and the largest rejected one 1e-89, so the ranks are clear.
*Correction to the task description:* at orders 15 and 16, u is nonzero at six stages, not only at 3, 4, 6.

A first version of `ineq_check.py` normalized products that are zero up to rounding, and reported violations at k >= 6. This was an error of the program: `order14_idea/hilbert.py` and the order conditions showed it. The log is from the corrected version.

## 5. Programs

    python3 poly_check.py                                  logs/poly_check.log     exact (fractions), p = 12 to 20
    python3 ineq_check.py FILE STAGES ORDER KMAX           logs/ineq_check.log     each under 1 minute
