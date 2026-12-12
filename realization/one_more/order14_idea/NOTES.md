# Order 14 with 24 stages: inequalities for the stages where u vanishes

Date: 2026-12-08. **Nonexistence is not proved, and no method was found. The branch X3 is not closed.**

**Current status (2026-12-12):** this approach was followed by `../order14_proof/` to `../order14_proof12/` (not continued) and then by ChatGPT's case split. Order 14 with 24 stages is still open. Of ChatGPT's case split (`../../../cgpt/order14-24/`), branch 1 is excluded over Q (FINDINGS 208), the A2 cases are excluded given quoted inputs (FINDINGS 215) and one of the seven B-B state pairs is excluded (FINDINGS 213); six B-B pairs remain, and branch 2 is claimed by ChatGPT but unchecked (`../order14_24_branches/`, `../order14_24_finish/`; `../../../FUTURE_TASKS.md`, High).

Checked by a separate agent in `../order16_29/CHECK.md`: Lemmas 1 to 4, Theorem 1 and Corollaries 2 and 3 are
correct under their hypotheses. Sections 6 and 7 are not checked, and some notes quoted here are not in the repository. New here: a family of inequalities (Theorem 1) that uses forests with 8 to 10
vertices, the unit vector of the last stage, and multiplication by u. They hold in all of case X with d
at stage 2 only, for every left opening and every right end, over every field of characteristic 0.
Consequences: Corollary 2 (cases X1, X2 need many columns of E_6, E_7 that vanish where u does not;
under a rank condition all weights sit at Lobatto nodes and the right end X' is impossible) and
Corollary 3 (under a rank condition b*u != 0, and u vanishes only at stages with node 0 or 1).
Labels: [P] proved by hand here; [X] exact computation; [N] numerical; [Q] quoted; [C] heuristic.
Quoted notes: [SP] = `writeup/proof/short_proofs.tex`, [N1] = `../order14_proof/NOTES.md`,
[N11] = `../order14_proof11/NOTES.md`, [N12] = `../order14_proof12/NOTES.md`.

## 1. Notation and quoted facts

n = 24, p = 14, K a field of characteristic 0. A, C, b, E_k, F_k, hat-E_k, hat-F_k as in [SP]; P_k:
polynomials of degree <= k; <f> = integral of f over [0,1]; J = integration from 0. * is the
componentwise product. En_k: span of the stage values of all forests with at most k vertices; Fn_k: values
of formal combinations of such forests whose polynomial is 0. e_i: i-th unit column. For a polynomial P,
P(c) is the column (P(c_i)).
d = Ac - c^2/2, u = Ad. **Case X with d nonzero only at stage 2** is assumed from Section 3 on
([N12], Section 1). S_u = {i : u_i != 0} (inside 3..23, see Lemma 1), and

    Pi = {1,...,24} without stage 2 and without S_u      (stages i != 2 with u_i = 0; contains 1 and 24).

L = 429t^6-1287t^5+1485t^4-825t^3+225t^2-27t+1 (roots: the six interior Lobatto nodes of the formula with
eight nodes), K = tL. "Lobatto node": 0, 1 or a root of L.

Quoted [Q]:
- (Q1) dim F_k = dim hat-F_k = 0,1,2,3,5,7 (k = 1..6), dim F_7 = 9, b(A-1+C) = 0, c_24 = 1, b_24 != 0,
  E_7 = Ann(hat-F_6) ([N1], Section 2; [SP], lem:end, lem:min).
- (Q2) A row with weight w has the entry w(1) b_24 at stage 24; rows of hat-F_k vanish there ([N1],
  Section 3, step 5: the last column of A is 0 and c_24 = 1). Columns of F_k and Fn_k vanish at stage 1.
- (Q3) Polynomials are unique in E_k for k <= 7, weights in hat-E_k for k <= 6; a row of hat-E_k with
  weight w and a column of E_l with polynomial P have the product <wP> if k+l <= 13 ([SP], eq:pair, lem:sep).
- (Q4) A row of hat-E_k times a column of En_l (k+l <= 13) is a combination of tree conditions of order
  <= 14, so it has its exact value; for rows of hat-F_k, or columns of Fn_l, the value is 0 ([N11], Section 1).
- (Q5) First nonzero positions: Piv F_2 = {2}, F_3 = {2,3}, F_4 = {2,3,4}, F_5 = {2..6}, F_6 = {2..8}
  ([SP], lem:prefix, lem:six; [N1], Section 4, Lemma 2). By reflection the last nonzero positions of rows
  of hat-F_k are {23}, {22,23}, {21,22,23}, {19..23}, {17..23} for k = 2..6.

## 2. The last stage and supports [P]

**Lemma 1.** (a) For f in F_j, y in hat-E_k, j+k <= 6: y*f lies in hat-F_(j+k). If y*f != 0, its last
nonzero entry is at one of the stages listed in (Q5) for j+k.
(b) Every f in F_6 has f_24 = 0. In particular u_24 = 0, so a_(24,2) = 0.
(c) e_24 lies in E_7, and its polynomial is 56 b_24 K.
(d) If f in F_j (j <= 6) vanishes on the stages 17..23, then y*f = 0 for all y in hat-E_(6-j): f vanishes
wherever some row of hat-E_(6-j) is not 0. In particular: **if a_(i,2) = 0 for i = 17..23, then b*u = 0
and y*u = 0 for all y in hat-E_3** (case X1 of [N12] without its assumption on u_3..u_12). In case X3 of [N12]
(b*u != 0): b_22 u_22 != 0 or b_23 u_23 != 0.

*Proof.* (a) For x in E_7 the product (y*f)x = y(f*x) is a row of hat-E_k times a column of Fn_(j+7), and
k+j+7 <= 13. By (Q4) it is 0. So y*f is in Ann(E_7) = hat-F_6. For j+k < 6 see [N11], Section 1, item 5.
The positions are (Q5). (b) b*f is in hat-F_6 by (a) with y = b, so b_24 f_24 = 0 by (Q2), and b_24 != 0.
(c) By (Q2) every row of hat-F_6 kills e_24, so e_24 is in Ann(hat-F_6) = E_7. Let P be its polynomial.
P(0) = 0 (entry at stage 1), and for a row of hat-E_6 with weight w: w(1) b_24 = <wP> by (Q2), (Q3). So P is
orthogonal to (1-t)P_5, that is P = tQ with Q orthogonal to P_5 for the weight t(1-t), deg Q <= 6: P is a
multiple of K. <K> = 1/56 [X] and <P> = b e_24 = b_24. (d) follows from (a). QED

## 3. Defects of degree 8 to 10 [P]

**Lemma 2 (upper bounds).** dim Fn_8 <= 12, dim Fn_9 <= 15, dim Fn_10 <= 17.
*Proof.* Rows of hat-F_(13-k) kill En_k (Q4), so dim En_k <= 24 - dim hat-F_(13-k) = 19, 21, 22 for
k = 8, 9, 10. En_k contains Fn_k and the columns P(c), P in P_k. If P(c) is in Fn_k, then P(0) = 0 (Q2), and
the rows bC^a, a <= 13-k, kill it; as the weights integrate P_13 exactly, <t^a P> = 0 for a <= 13-k. These
P form a space I_k of dimension k - (14-k) = 2k-14 (the form <t f g> is nondegenerate on P_(13-k)). Let
V = {P(c) : P in P_k} and z the dimension of the kernel of P -> P(c). Then dim V = k+1-z and
dim(Fn_k and V) <= 2k-14-z, so dim En_k >= dim Fn_k + k+1 - (2k-14) = dim Fn_k + 15 - k. QED

**Lemma 3 (polynomial defects).** Let PP_8 = span{(t-1)K, JK}, PP_9 = PP_8 + t PP_8 + J PP_8,
PP_10 = PP_9 + t PP_9 + J PP_9. Then P(c) lies in F_k for P in PP_k (k = 8, 9, 10), dim PP_k = 2, 4, 6
[X], and P_7 := 8JK - (t-1)K lies in PP_8, has degree 7, P_7(1) = 1/7, <P_7 t^6> = 1/168168 [X].
*Proof.* By Lemma 1 (c), f_K := e_24 - 56 b_24 K(c) is in F_7. (C-1)e_24 = 0 gives ((t-1)K)(c) = -(C-1)f_K/(56 b_24)
in F_8. A e_24 = 0 gives A K(c) = -A f_K/(56 b_24) in F_8, and A P(c) - (JP)(c) is in F_(deg P + 1) for every
polynomial P (it is a combination of the columns mu_j 1). So (JK)(c) is in F_8. The same two steps give the
claim for k = 9, 10. Dimensions and values: `check_poly.py`. QED

## 4. The inequalities [P]

Case X, d = d_2 e_2. For j <= 7 let

    zeta_j = dim {e in E_j : e vanishes on S_u}     (zeta_j >= 1 for j >= 2 because of d; zeta_7 >= 2 because of e_24).

**Theorem 1.** For k = 8, 9, 10 the restriction of Fn_k to the stages of Pi has dimension at most
zeta_5, zeta_6, zeta_7 - 1, respectively. It contains the restrictions of the columns P(c), P in PP_k.

*Proof.* u is in F_3, so u*e is in Fn_k for e in E_(k-3) (the polynomial of a product of forests is the
product of the polynomials). The columns u*e, e in E_(k-3), vanish outside S_u and form a space of dimension
dim E_(k-3) - zeta_(k-3). With d (at stage 2, where u = 0) this gives a subspace of Fn_k of dimension
1 + dim E_(k-3) - zeta_(k-3) that vanishes on Pi. Here dim E_5, E_6, E_7 = 11, 14, 17. By Lemma 2 the
restriction of Fn_k to Pi has dimension at most 12-12+zeta_5, 15-15+zeta_6, 17-18+zeta_7. Lemma 3 gives the
second statement. QED

**Corollary 2 (rank conditions).**
(a) If zeta_5 = 1 (no column of E_5 except multiples of d vanishes on S_u), then
Fn_8 = K d + u*E_5 + K P_7(c) (direct sum, dimension 12, dim En_8 = 19); every f in F_6 vanishes on Pi;
every f in F_7 equals 7 f_24 P_7(c) on Pi; and **every stage of Pi has a Lobatto node**.
(b) If zeta_6 = 1, then every stage of Pi has node 0 or 1.
*Proof.* (a) The restriction of Fn_8 to Pi has dimension <= 1 and contains that of P_7(c), which is not 0 at
stage 24 (Lemma 1 (b): 24 is in Pi). So Fn_8 = (K d + u*E_5) + K P_7(c), and every f in Fn_8 equals
7 f_24 P_7(c) on Pi. For f in F_6, f_24 = 0. For f = ((t-1)K)(c), f_24 = 0, so c_i(c_i-1)L(c_i) = 0 on Pi.
(b) zeta_6 = 1 implies zeta_5 = 1. As in (a), for P in PP_9 the polynomial P - 7P(1)P_7 vanishes at
the nodes of Pi. The gcd of these polynomials is t(t-1) [X]. QED

**Corollary 3 (cases X1, X2: b*u = 0).** Assume b*u = 0. Then
(a) zeta_6 >= 2 and zeta_7 >= 4: at least one column of E_6 outside K d, and at least two columns of E_7
independent of d and e_24, vanish on S_u. So **if zeta_6 = 1, then b*u != 0 (case X3).**
(b) If zeta_5 = 1: F_7 vanishes on Pi; every stage with b_i != 0 has a Lobatto node, so the weights form
the Lobatto formula with eight nodes on their node sums; and **the right end is not of type X'**.
*Proof.* (a) The stages with b_i != 0 lie in Pi (b_2 = 0). The node sums of b integrate P_13 exactly, so
at least 7 nodes have a nonzero sum (with m <= 6 nodes the node polynomial would be orthogonal to itself);
if exactly 7, they are the roots of the Legendre polynomial, and 0, 1 (stages 1, 24) are further nodes of Pi.
So Pi has at least 7 different nonzero nodes. A polynomial of PP_k (inside t P_(k-1), dimension k)
that vanishes at 7 nonzero nodes lies in a space of dimension k-7. So the columns P(c), P in PP_k, have rank
at least (2k-14) - (k-7) = k-7 on Pi: 2 for k = 9, 3 for k = 10. Theorem 1.
(b) By Corollary 2 (a), f in F_7 is delta d + u*e + pi P_7(c). As b vanishes at stage 2 and on S_u,
0 = b(f*c^6) = pi <P_7 t^6> (f*c^6 is in Fn_13; degree 13). So pi = 0. Nodes: Corollary 2 (a).
Type X' ([N12], Section 1; families of [N11], Section 2, reflected; nodes c' = 1-c): c'_22 = c'_21/2 in all three
families. The row of the reflected opening lemma on stages 23, 22, 21 integrates t P_2 over [0,c'_21] ([SP],
lem:opening, lem:reflection); its entries are multiplied by b_23, b_22, b_21. Testing with
t(t-c'_23)(t-c'_21), t(t-c'_23)(t-c'_22) (general family), t(t-c'_22), t(t-c'_21) (the two special families;
b_23 != 0 because the defect row is b_23(1-c_23)^2/2 at stage 23 and not 0 there by (Q5)) shows that stages
with nonzero weight have the nodes c'_21 and c'_21/2. Both would be in {0,1} or roots of L (L(1-t) = L(t)).
c'_21 != 0. L(1/2) = -5/64, L(2) = 4279, Res(L(t),L(2t)) != 0 [X]. QED

Remarks.
1. General form of Theorem 1 [P]: for f_0 in F_j with support S_0, f_0*En_(k-j) lies in Fn_k, so
   rank(En_(k-j) on S_0) + dim(Fn_k restricted to the complement of S_0) <= dim Fn_k. For case Y with f_0 = d
   and k = 8 this gives rank(E_6 on the support of d) <= 11. Not pursued. Case X with d at several stages is
   not covered by Section 4.
2. The rank conditions cannot be dropped with this argument: in the stored methods S_u = {3,4,6}. Whether
   zeta_5 = 1 or zeta_6 = 1 can hold at 24 stages is not known. zeta_6 = 1 needs at least 13 stages in S_u.
   In the main case of [N12], Section 3 (u_i != 0 exactly for i = 3..12) zeta_6 >= 3 and zeta_7 >= 6, so
   Corollary 3 (a) is satisfied there; zeta_5 = 1 holds unless a column of E_5 equals e_1 on stages 1..12.
   (These three statements use dim U_6(12) = 2, dim U_7(12) = 5, U_5(12) = 0 from [N1], Theorem 1, which
   holds outside the special points listed there.)
3. Theorem 1 and Corollaries 2, 3 use only (Q1) to (Q4), Lemma 1 (b), (c) and, for X', the opening lemma.
   They do not use the classification of the halves.

## 5. All stages are different; Hilbert function [P], [N]

**Lemma 4.** For i != j some forest has different values at stages i and j. So the union of the En_k is K^24.
*Proof.* Otherwise let i < j. Add column j of A to column i, b_j to b_i, and delete stage j. By induction on
the number of vertices all forest values at the other stages are unchanged, A stays strictly lower triangular,
and the weights of all trees are unchanged: a method of order 14 with 23 stages, against the bound 24. A
subalgebra of K^24 with 1 that separates the stages is K^24. QED
With (Q4): dim En_k = 1,2,4,6,8,11,14,17 (k <= 7), <= 19, 21, 22, 23 (k = 8..11), and 24 only for some k >= 12
(the defect row of hat-F_2 kills En_11).
[N] `hilbert.py`, `logs/hilbert.log`: the stored methods of orders 12, 13, 14 have dim En_k =
1,2,4,6,8,11,14,16,17,18,19; 1,2,4,6,8,11,14,17,19,20,21,22; 1,2,4,6,8,11,15,18,20,22,23,24,25: all bounds
of the type of Lemma 2 are equalities there, En_(p-2) is the whole space, and the unit vector of every stage
with nonzero weight, except the last, first appears in En_(p-2).

## 6. What changes in the list of cases ([N12], Table 2)

| case | before | now |
|---|---|---|
| X1, X2 (b*u = 0), zeta_6 = 1 | open | impossible [P]+[X] (Corollary 3 (a)) |
| X1, X2, zeta_5 = 1, right end X' | open (X1 with pure stages, X2) or settled by node count | impossible [P]+[X] (Corollary 3 (b)) |
| X1, X2, zeta_5 = 1, right end Y' | X1: II alpha F4 open (nine nodes) | all weights at the eight Lobatto nodes; the finite test of [N12], Section 3 ("eight nodes") applies to every right end, also II alpha F4 and with pure stages; not run for the new cases |
| X1, X2, zeta_5 >= 2 | open | open; needs zeta_6 >= 2, zeta_7 >= 4 |
| X3 (b*u != 0) | open | open. Necessary: b_22 u_22 != 0 or b_23 u_23 != 0 (Lemma 1). If zeta_5 = 1, F_6 = K d + (F_6 and u*E_5), and u_i = 0 (i != 2) only at Lobatto nodes; if zeta_6 = 1, only at nodes 0, 1 |
| X, d at more than one stage; Y | open | unchanged |

## 7. Tried without result

- X3 directly. With w = b*u in hat-F_3 I found only consistent structure: in case Y', w = (al+be C)mh, so
  (al+be c_j) mh_j = b_j u_j at all stages; if 1, c, ..., c^4, u, cu are independent on the support of mh,
  then hat-F_k = mh*E_(k-2) for k = 2..6. For X': hat-F_k = mh*E_(k-2) + (mh A)*E_(k-3) in the generic case.
  No contradiction with the positions (Q5).
- Signs over the reals (the form sum b_i x_i y_i on E_6, isotropic subspaces): only lower bounds for the
  numbers of positive and negative weights.
- The graded algebra of the filtration En_k (dimension 24 by Lemma 4, Hilbert function
  1,1,2,2,2,3,3,3 and a tail with sum 7): the tail 2,2,1,1,1 of the stored methods is consistent.
- Columns of E_j that vanish on the first s stages times columns supported on the first s stages
  (orthogonality of their polynomials for j+k <= 13): consistent with the dimensions of all cuts.
- Theorem 1 for k = 11, 12, 13 needs dim En_8, En_9, En_10, which are known only up to 1.

## 8. Programs (laptop, python3; each under 1 minute)

    check_poly.py            exact facts on K, P_7, PP_8, PP_9, PP_10, the gcd, L        logs/check_poly.log
    hilbert.py FILE N KMAX   dim En_k, pivots, degree of the unit vectors                logs/hilbert.log
    look.py FILE N KMAX      supports, first and last positions of F_k                   logs/look12.log, look13.log, look14.log
    nlspace.py               copy from part 12 (used by look.py)

Controls: the stored methods of orders 12, 13, 14 have S_u = {3,4,6}; they satisfy Lemma 1 (b) where it
applies (order 14 with 25 stages: F_6 vanishes at the last stage), and nothing in Sections 2 to 5 excludes
them: Theorem 1 uses dim hat-F_5 = 5 with n = 24, and in them zeta_5 > 1.

**What a checker should look at first:** Lemma 2 (the count of polynomials P with P(c) in Fn_k), the
claim u*E_(k-3) in Fn_k, and Corollary 3 (b) (the three families of X' and the nonzero weights).
No workstation job was started. No command was refused.
