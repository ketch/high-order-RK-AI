# Order 12: is Cat(12,18) empty?

Date: 2026-12-07. Status: **Sections 1-3 checked independently (`../checks/order12/CHECK_ORDER12.md`) and corrected accordingly. The remaining case n = 18, h = 0 is treated in `PROOF_H0.md`.**

**Current status (2026-12-12):** answered: yes, Cat(12,18) is empty, so order 12 needs at least 19 stages (`README.md`, `PROOF_H0.md`; FINDINGS 46).

Notation and lemma names are those of `writeup/proof/short_proofs.tex`: generalized tableau (A, C, eta, b) with the fewest stages n; E_k, F_k columns and column defects;
Eh_k, Fh_k (hats in the document) rows and row defects; h = bA - b(I-C) in Fh_1; <f> = int_0^1 f; J = int_0^t, J* = int_t^1; P_k = polynomials of degree <= k; K has characteristic 0.
An *end column* is e != 0 with Ae = 0, Ce = e. The known bound is n >= 18. Zhang states 19 for real methods, using all rooted trees (not checked here).

## 1. Suggestions from ChatGPT (2026-12-07), re-derived: all correct

(a) *No end column: n >= 19*, and n >= 3q+1 at every even order 2q >= 12. [dim E_q >= 2q+1; dim Fh_4 >= 5, so dim Fh_{q-1} >= q.]

(b) *If n = 18:* there is an end column e; dim F_5 = dim Fh_5 = 5; dim F_6 = dim Fh_6 = 6; E_6 = Ann(Fh_5) and Eh_6 = Ann(F_5); weights are visible in Eh_6. (The visibility lemma of the document stops at 2k <= p-1; here the end column gives it: CHECK_ORDER12.md, Section 2.)

(c) Let L = L_6 be the shifted Legendre polynomial, be = 1, and l = e_1^T/eta_1. Then e is in E_6 with polynomial t L', and l is in Eh_6 with weight -(1-t) L'.

(d) The pairing (Fh_6/Fh_5) x (F_6/F_5) -> K is nonzero. So a proof that Fh_6 F_6 = 0 would exclude n = 18. The order conditions reach total length 11, and this needs 12.

Tests (`test_equality.py`, exact): the formulas in (c) for all degrees 2..8. At order 10 with 14 stages the same argument predicts e_14 in E_5 with polynomial t L_5', the reflected statement, and a nondegenerate
pairing of the two-dimensional spaces Fh_5/Fh_4 and F_5/F_4. All three hold for the tableaux over the fields with 73, 463 and 1231 elements.

## 2. New: h != 0 gives dim Fh_5 >= 6, with or without an end column

**Lemma.** Let p >= 9 and h != 0. Then dim Fh_5 >= 6.

**Corollary.** At even order p = 2q >= 12, h != 0 implies n >= (2q+1) + q = 3q+1. **So n = 18 at order 12 forces h = 0, and the reflection is available.** (In (d) it is therefore not necessary to allow h != 0.)

*Proof of the lemma.* Without an end column, dim Fh_4 >= 5 (last lemma of the document) and defects grow. So let e be an end column.

*Normalization: we may assume e = e_n.* Let j be the first nonzero stage of e. All stages in the support of e have node 1. Replace the j-th basis vector by e. This change of basis is lower triangular and commutes with C, so A stays
strictly lower triangular and C stays diagonal. Now column j of A is zero, so stage j can be moved to the end. The relation A eta = C eta, h != 0 and all dimensions are unchanged.

Transpose and reverse the stages as in the last lemma of the document: D = I-C, z = b^T, A for A^T, F_k for the transpose of Fh_k, with A -> J and D -> t. Now stage 1 (the old stage n) satisfies: row 1 of A is zero and d_1 = 0. So words of
positive length and all defects of words vanish at stage 1 (for del below because h e = 0), z_1 != 0, and the words of positive length span {x : x_1 = 0}. Rows are considered at stages 2, 3, ...
F_1 is spanned by del = Az - Dz != 0. *Suppose dim F_5 = 5.* By growth dim F_j = j for j = 1,...,5.

(i) *A row u on stages 2..r with uA = 0 at stages 2,3,..., uD = d u, and u orthogonal to F_2, is zero.* From 2ADz - D^2 z in F_2: 0 = u D^2 z = d uDz, and uDz = 0 also if d = 0. From del: uAz = uDz = 0. Any longer word is Aw'z or Dw'z with w'z zero at stage 1.
So u kills all words of positive length, and u = 0. (uD = d u holds at all stages, uA = 0 only at stages 2, 3, ....)

(ii) *del_2 != 0.* By (i), applied to a row on stage 2 alone, some element of F_2 is nonzero at stage 2. Suppose del_2 = 0. Then the elements of the two-dimensional space F_2 that vanish at stage 2 are the multiples of del. A del and D del are in F_2 and vanish at
stage 2, because del_1 = del_2 = 0. So A del is a multiple of del, hence 0 (A is nilpotent), and D del = d del. In the original notation hA = 0 and hC is a multiple of h. Since h eta = 1/2 - 1 + 1/2 = 0, h kills all columns w eta, so h = 0. Contradiction.

(iii) *For r = 1,...,5, F_r restricts isomorphically to stages 2..r+1.* r = 1 is (ii). Let u on stages 2..r+2 be orthogonal to F_{r+1}. Then uA and u(D - d_{r+2}) live on stages 2..r+1 and are orthogonal to F_r, so they are zero, and u = 0 by (i).
Hence for j <= 5 there is exactly one row u_j != 0 (up to a factor) on stages 2..j+2 orthogonal to F_j, and its entry at stage j+2 is not zero.

(iv) *The proofs of "Opening" and "Six stages" now apply with every stage index raised by one.* For j = 3, 4: u_j A = al_j u_{j-1}, u_j(D - d_{j+2}) = be_j u_{j-1}, and d_{j+1} = d_{j+2} implies be_j = 0. The moments u_j D^k z are used only for k >= 1, where D^k z vanishes at stage 1.
Step 1 uses that F_3 and F_4 are determined by their entries at stages 2..4 and 2..5, which is (iii), and that weights of degree <= 3 are visible. Where the old proofs conclude "u kills all words of positive length", use (i).
The result is d_5 = d_6 = d != 0, u_4 D = d u_4 and u_4 f(D)z = f(d) for deg f <= 4, f(0) = 0; and then: a row on stages 2..7 that is orthogonal to F_5 is zero. So dim F_5 >= 6. Contradiction. QED
Both shifted proofs are written out in full in `../checks/order12/CHECK_ORDER12.md`, Section 4, which is part of this proof. It also shows that p >= 6 is enough for the lemma.

*Test* (`test_h_nonzero.py`, numerical): all stored methods have h = 0. Changing b within the conditions of order 7, 8 or 9 gives tableaux with h != 0 and c_n = 1. In all of them dim Fh_5 >= 10. This is consistent but a weak test, since the bound is 6.

## 3. The remaining case: n = 18 and h = 0

Then e = e_18, and everything below also holds for the reflection.

**A differential equation for one weight.** Since l is not in Eh_5, Ann(F_6) = Eh_5 + K l (dimension 11 + 1). Let m be the smallest index such that some row V != 0 on stages 2..m is orthogonal to F_6. Since F_6 takes all values on
stages 2..6 and has dimension 6, m is 7 or 8. Write V = v + mu l with v in Eh_5, and let om in P_5 be the weight of v. Since V e_18 = 0, om(1) = 0.

VA and V(C - c_m), at stages 2..m-1, are orthogonal to F_5. *The rows on stages 2..m-1 orthogonal to F_5 form a space of dimension at most 1*, because F_6 takes all values there and F_5 has codimension 1 in F_6. So VA and V(C - c_m) are multiples al u and be u of one row u,
up to multiples of l. They are in Eh_6, where weights are visible. Eliminating u, with W = J* om (so W' = -om and W(1) = W'(1) = 0):

    al (t - c_m) W' + be W = const * (1-t) L_6'(t),      (al, be) != (0,0).                                   (*)

((al, be) = (0,0) would give V = 0 by the argument of the prefix lemma.)

If om != 0, then al != 0, because W has a double zero at 1 and (1-t)L_6' a simple one. For a right side that is not zero, (*) and W(1) = 0 determine W in P_6, up to a factor, from c_m and th = be/al, and give one polynomial relation between c_m and th.
(Corrected: if th is one of 0, -1, ..., -5, then (*) alone does not determine W, because the operator on the left is not invertible; see CHECK_ORDER12.md, 5.3.)
*Not excluded here* (but see `PROOF_H0.md`, and CHECK_ORDER12.md, 5.4 and 5.5): om = 0 (v in Fh_5 supported on stages 1..8), and a zero right side, which requires c_m = 1 and W = (1-t)^j, 2 <= j <= 6.

**Check against order 8.** For p = 8, n = 10 the same derivation holds with L_4, and there c_4 = c_5 gives be = 0 and W = -sigma^2, sigma = (1-t)(t-c'). Then (*) says that (t-c)(t-c')(t-(1+c')/2) is proportional to L_4', which is
the orthogonal cubic pi_3 in the proof for order 8. So (*) generalizes the main step of that proof.

**Remark (superseded).** An earlier version listed further equations (vX = vAX = vCX = 0) and expected the case dim F_4 = dim Fh_4 = 3 to be the main one. `PROOF_H0.md` shows that this case does not occur, and that only dim F_4 = dim Fh_4 = 4 needs the last arithmetic step.
