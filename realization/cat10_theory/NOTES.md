# Cat(10,14) is empty over every field of characteristic 0

Date: 2026-12-07. Status: **proof written out below, with finite exact computations over Q. Checked independently
on 2026-12-07 (`realization/checks/cat10/CHECK_CAT10.md`: every hand step re-derived, Section 6 redone with separate code over Q), and Sections 2-5 also read
line by line by the supervisor. The checker's corrections are included. Not a formal (Lean) verification; Section 6 relies on Singular, FLINT and sympy.** Labels: [P] proved here; [X] computed exactly over Q or Z; [N] numerical; [Q] quoted.

**Theorem 1 [P + X].** Let K be a field of characteristic 0. No explicit 14-stage tableau over K satisfies the 512
caterpillar conditions through order 10.

**Consequences.** With the bound s >= 14 of the three-halves note, every explicit tableau over K that satisfies the caterpillar
conditions of order 10 has at least 15 stages. So order 10 on linear non-autonomous systems (for tableaux with c = A1), and order 10 on
nonlinear systems over C (or any field of characteristic 0), need at least 15 stages. Real 15-stage methods of order 10 exist
(Stepanov's, in `data/`), so over R and C the minimum is 15 for both problems. At order 10 there is no gap between the
caterpillar and the full stage counts.

Not covered: the weighted systems Cat_m(10,14) with m >= 1 (Section 2 uses the symmetry t -> 1-t, which needs m = 0).

## 0. Notation and setting

J f = integral from 0 to t; J* f = integral from t to 1; `<f> = int_0^1 f`; P_k = polynomials of degree <= k; tP_k = t*P_k.
All integrals are formal (rational on monomials). `<(J*w) f> = <w (Jf)>`.

**Datum.** (A, C, eta) on K^s: A strictly lower triangular, C = diag(c), A eta = C eta, eta_1 != 0. (So c_1 = 0.) For a tableau
eta = 1. Entries of eta other than the first may vanish; this is needed for the reflected datum in Section 2.
S_k = span of the pairs (w eta, w^ 1), |w| <= k, where w is a word in A, C and w^ replaces A by J and C by t.
E_k = first components, F_k = {v : (v,0) in S_k}. Every (v,P) in S_k has v_1 = P(0) eta_1, so F_k vanishes at stage 1.
*Irreducible*: the vectors w eta, |w| >= 1, span {v : v_1 = 0}. Leading blocks of irreducible data are irreducible.
*Separated (through 5)*: (0,P) in S_5 implies P = 0. Then E_k = P_k(C)eta + F_k (direct), dim E_k = k+1+dim F_k for k <= 5.

"Moments" of a row u: m_k(u) = u C^k eta, k >= 1. If u kills F_j, then u v = u P(C)eta for (v,P) in S_j, so u acts on
E_j through the functional t^k -> m_k(u).

## 1. Check of the three-halves note (Step 1)

I went through `cgpt/caterpillar-three-halves-bound.md` and `writeup/three_halves/caterpillar_stage_bound.tex` line by line
(word-length budgets, both parities, the plateau arguments, the prefix-weight lemma, the noninvariance lemma, the two
moment cases). **I found no error.** Remarks:
- The .md relies on the project's weight lemmas; the .tex proves what it uses. I checked the .tex versions.
- The .tex states its lemmas for tableaux (eta = 1). Section 1a gives the changes for general data, which are needed in Section 2.

I wrote this verdict before opening any file of the checker (`realization/checks/`), so it is a second independent check.

So the note proves:

**Lemma 1 (surplus) [P, by the argument of the note].** For an irreducible datum separated through 5:
dim F_k >= k-1 for 1 <= k <= 5, the inclusions F_1 < F_2 < ... < F_5 are strict, and dim F_5 >= 5.

**Lemma 2 (prefix) [P, same source].** For an irreducible datum and 2 <= r <= s, the restriction of F_r to stages 2..r is all of
K^{r-1}. (A row on stages 2..r that kills F_r is zero.)

### 1a. Lemmas 1 and 2 for data [P] (written out by the checker, `CHECK_CAT10.md`, Section 2)

No entry of eta after the first is assumed nonzero. C^+ inverts the nonzero entries of C and is a polynomial in C.

- *Growth.* Let d = A C eta - C^2 eta/2, in F_2. If d = 0, then z = C eta satisfies z = 2 C^+ A z, so z = 0 by nilpotence and (0,t) is in S_1, contradicting separation
  (the .tex uses Lc != 0 here). If F_j = F_{j+1} with 2 <= j <= 4, then F_j is invariant under A and C and contains d, so C eta is in F_j and (0,t) is in S_j: contradiction.
- *Lemma 2.* Induct on r. Let u kill F_r on an irreducible r-prefix and x = c_r. Then uA and u(C-x) are supported on 1..r-1 and kill F_{r-1}, so they are multiples of e_1^T. Hence
  u_i = 0 if i >= 2 and c_i != x, and m_2(u) = 2 u A C eta = 0 because (C eta)_1 = 0. If x = 0, all m_k(u), k >= 1, vanish; if x != 0, m_2 = x^2 (sum of u_i eta_i over i >= 2, c_i = x) = 0, and
  again all vanish. So u kills all words of length 1..r, which span {v : v_1 = 0}.
- *Five-stage alternatives.* The argument of the .tex uses only moments, diagonal C, v_4 != 0 and Lemma 2. Unchanged.
- *Noninvariance of F_4 under C when dim F_5/F_4 = 1.* Replace P(c) by P(C) eta. An abscissa x is represented if some row lambda on its block kills F_4 and has lambda eta = 1; this happens iff the
  projection of eta on the block is not in F_4. The classes of P(C) eta, deg P <= 4, are independent modulo F_4 and lie in the span of these projections, so at least five x are represented. The row for x = 0
  is e_1^T/eta_1. The rest is unchanged, since A g(C) eta - (Jg)(C) eta is in F_4 for deg g <= 3.
- *Surplus.* Unchanged, with v_i = C^i eta minus an element of F_4; separation through 4 is used.

## 2. What equality forces (leads (a), (b), (d)) [P]

Let (A,b) be a point of Cat(10,14). Cat(10,13) is empty by the note, so b_14 != 0 and the tableau is irreducible
(redundant-stage lemma, proof.tex Lemma "removal of a redundant stage"). Separation through 5 holds by the note's Gram argument.

**2.1 (lead (a), confirmed).** V_3 kills E_5, dim E_5 >= 11, dim V_3 >= 3 + [h_1 != 0]. Hence h_1 = 0, dim F_5 = 5, dim E_5 = 11,
dim V_3 = 3, V_3 = annihilator of E_5. h_1 = 0 is D(1) at all 14 stages: bA = b(I-C); stage 14 gives c_14 = 1.

**2.2 (reflection).** Let T_k = span{b w : |w| <= k}. Since bA = b(I-C), b_14 != 0 and (reversing the order of the stages)
A^T is strictly triangular, (A^T, I-C, b^T) with stages reversed is a datum. Its exact model is the original one under t -> 1-t:
the row b w has weight w* 1, where A -> J*, C -> multiplication by t. Write F'_k for its defect spaces
(rows in T_k with weight 0). For v in T_k with weight om and (x,X) in S_l with k+l <= 9: v x = <om X>. **(1)**
So F'_k kills E_{9-k}, and F_k kills T_{9-k}. It is separated through 5: if the zero row has weight om in P_5, then om(1) = 0
(pair with e_14: every row b w has (b w)_14 = b_14 (w*1)(1)) and <om t^a> = 0 for a <= 4 by (1), so om = (1-t)q with q in P_4 and the
Gram matrix for 1-t gives q = 0.

**2.3 (dim F_4 = 3; the key step).** T_inf = sum of the T_k is invariant under right multiplication by A and C. C is
diagonal and preserves the flag {rows supported on 1..r}, so T_inf has a basis of C-eigenrows with distinct last indices
(T_inf ∩ {rows on 1..r-1} is C-invariant, so it has a C-invariant complement in T_inf ∩ {rows on 1..r}, of dimension at most 1).
In this basis the reflected datum restricted to T_inf is an irreducible datum, separated through 5, and its first coordinate is that
of stage 14. Lemma 1 gives dim F'_5 >= 5, so dim T_5 >= 11. F_4 is killed by T_5, so dim F_4 <= 14 - 11 = 3.
By Lemma 1, **dim F_1..F_5 = 0,1,2,3,5** and dim T_5 = 11, T_5 = annihilator of F_4. In the same way F'_4 kills E_5, so
**dim F'_1..F'_5 = 0,1,2,3,5**. Also dim E_4 = dim T_4 = 5+3 = 8.

**2.4 (the reflected datum is irreducible).** Let N = {x : T_inf x = 0}. Then N is in the annihilator of T_5, which is F_4, so N vanishes at
stage 1, N is contained in E_5, and N is invariant under A, C. K^14/N with its induced flag (dual to the basis of T_inf in 2.3, which
contains a multiple of e_1^T because N vanishes at stage 1) is an irreducible datum; it is separated through 5 by the same tests with b.
Lemma 1 gives dim(E_5/N) >= 11 = dim E_5, so N = 0.

So **both the point and its reflection are irreducible data with dim F_1..F_4 = 0,1,2,3**, and Lemma 2 and Section 4 apply to both.

**2.5 (lead (b), confirmed).** V_3 e_14 = 0, so e_14 is in E_5: (e_14, P) in S_5 with P(0) = 0, and <t^a P> = b_14 for 0 <= a <= 4. Hence
P = kappa t Q with Q = 42t^4 - 84t^3 + 56t^2 - 14t + 1 (interior Lobatto nodes of the 6-point rule), and P(1) = 30 b_14. (Same as 2 b_14 t P_5'(2t-1), the form in
`realization/checks/CHECK_THREE_HALVES.md`, read after this section was written.)

**2.6 (lead (c), confirmed, but it gives no contradiction alone).** (0,(t-1)P) and (0,JP) are in S_6, hence (0,R) with
R = JP - (t-1)P/6 = (b_14/2)(L_4 + L_5), L_n the Legendre polynomials on [0,1]. Let Z_k = {P : (0,P) in S_k}. Then (1) says Z_k is contained in
{P in tP_{k-1} : P orthogonal to P_{9-k}}, of dimension 2k-10. The family of these spaces is closed under J and t,
so this route never produces a contradiction by itself. The proof below does not use 2.5 or 2.6.

## 3. Rows that kill F_j on a prefix [P]

In Sections 3-4 the datum is irreducible with dim F_j = j-1 for j <= 4. R_j(r) = rows on stages 2..r killing F_j (column 1 is ignored;
all word vectors of positive length vanish at stage 1). By Lemma 2, F_j restricts isomorphically to stages 2..j, so
**dim R_j(r) = r - j for r >= j**, j = 2,3,4. Since AF_{j-1} + CF_{j-1} is in F_j: R_j A and R_j C are in R_{j-1}; if v in R_j(r) then vA and
v(C - c_r) are in R_{j-1}(r-1). For v in R_j: m_k(vA) = m_{k+1}(v)/(k+1) for k+1 <= j, and m_k(vC) = m_{k+1}(v).
A nonzero element of R_j(j+1) has (m_1..m_j) != 0: otherwise it kills all words of length 1..j, which span stages 2..j+1.

## 4. The opening [P]

R_4(5) = <u>, R_3(4) = <p>, R_2(3) = <w>, with u_5, p_4, w_3 != 0. Let m_k, s_k, w_k be their moments.
 uA = l1 p, u(C-c_5) = l2 p, pA = n1 w, p(C-c_4) = n2 w, hence
 (2) m_{k+1} = (k+1) l1 s_k and m_{k+1} - c_5 m_k = l2 s_k (k=1,2,3); s_{k+1} = (k+1) n1 w_k and s_{k+1} - c_4 s_k = n2 w_k (k=1,2).
 (3) Stage 4 of the second relation: u_4(c_4 - c_5) = l2 p_4. So **c_4 = c_5 implies l2 = 0** (this uses that C is diagonal).

**Lemma 3.** One of the following holds (m and s each up to its own nonzero factor):
 (G) c_4 = c_5 = c != 0, m_k = c^k (k <= 4), s_k = c^{k+1}/(k+1) (k <= 3);
 (a1) m = (m_1,m_2,0,0), m_2 != 0, s = (1,0,0);  (a2) m = (1,0,0,0), s = (1,0,0);
 (b) m = (m_1,0,0,m_4), m_4 != 0, c_5 m_1 = 0, s = (0,0,1).
*Proof.* If l1 = 0: m_2 = m_3 = m_4 = 0, m_1 != 0, l2 s = -c_5(m_1,0,0). If l2 = 0 then c_5 = 0, uC = 0 and m_1 = 0, a contradiction. So s is
proportional to (1,0,0): (a2). Let l1 != 0, s_k = m_{k+1}/((k+1) l1), th = l2/l1. From (2), (k+1-th) m_{k+1} = (k+1) c_5 m_k (k=1,2,3), so
(k+2-th) s_{k+1} = (k+1) c_5 s_k (k=1,2). If s_2 = s_3 = 0: (a1). If s_1 = s_2 = 0: s = (0,0,1), m_2 = m_3 = 0 and 2c_5 m_1 = (2-th)m_2 = 0: (b).
Otherwise n1 != 0, and with th' = n2/n1 also (k+1-th') s_{k+1} = (k+1) c_4 s_k (k=1,2).
 If s_2 = 0, then s_1 != 0 (else the previous case), so c_5 = c_4 = 0, l2 = 0 by (3), th = 0, and 4 s_3 = 3c_5 s_2 = 0: excluded, s_2 = s_3 = 0.
 If s_2 != 0 = s_3, then c_5 = c_4 = 0 from k = 2, th = 0 by (3), and 3 s_2 = 2 c_5 s_1 = 0, a contradiction.
 If s_2 s_3 != 0, put X = 2s_1/s_2, Y = 3s_2/s_3: c_5 X = 3-th, c_5 Y = 4-th, c_4 X = 2-th', c_4 Y = 3-th'. So c_5(Y-X) = 1 = c_4(Y-X),
 c_4 = c_5 != 0, l2 = 0 by (3), m_{k+1} = c_5 m_k: (G). QED

Case (G) is the classical four-stage order-four method on [0,c], followed by a stage (a combination of stages 4 and 5) at its endpoint.

**The two-dimensional space R_4(6).** Let q in R_4(6) with q_6 = 1, q_5 = 0, moments n_k, and a := c_6. q(C-a) is supported on 2..5, is 0 at stage 5,
and lies in R_3(5) = <p,u>; so q(C-a) = l p. Also qA = x p + y u. Let
 **G := {g in tP_3 : g is killed by the functionals m(u) and m(q)}** (functional: t^k -> moment, k = 1..4).

**Lemma 4.** G is one of
 G1 = <Phi, Psi>, Phi = t^2(t-c)^2, Psi = t(t-c)(2t-c)(t-a), c != 0, in case (G);
 G2 = <t^3,t^4>, G3 = <t^2,t^3>, G4 = <t^2,t^3,t^4>, G5 = <t,t^2,t^3>, in the other cases.
*Proof.* (*) If s and (m_1,m_2,m_3) are independent, then m(u) and m(q) are independent on tP_3. Otherwise v = q - xu has zero moments 1..4;
 vA and v(C-a) lie in <p,u> (for the second, u(C-a) = l2 p + (c_5-a)u) and have zero moments 1..3, so they are 0; then v kills every word of
 positive length, contradicting irreducibility.
 (G): phi = t(t-c)(t-c/2) satisfies phi(c) = 0 and int_0^c phi = 0, so it is killed by p and u on tP_2. Hence u and q kill J phi = Phi/4 and
 (t-a)phi = Psi/2, which are independent. By (*) dim G = 2, so G = G1.
 (a1): n_3 = 3y m_2, n_4 = 0, n_3 = a n_2, n_4 = a n_3. So a^2 n_2 = 0, hence n_3 = a n_2 = 0. With (*), G = G2.
 (a2): n_3 = n_4 = 0. G = G2 if n_2 != 0, and G4 if n_2 = 0.
 (b): n_3 = 0, n_2 = a n_1, 0 = n_3 = a n_2. So a^2 n_1 = 0 and n_2 = 0. If m_1 != 0, (*) gives G = G3. If m_1 = 0: G3 if n_1 != 0, G5 if n_1 = 0. QED

Reflected datum: the same with s := 1-t for t, stages 14,13,...,9 for 1,...,6, parameters d (= 1-c_11 = 1-c_10) and e := 1-c_9. Let X1..X5 in (1-t)P_3 be
the reflections of G1(d,e), G2, ..., G5, and X the space that occurs.

## 5. The cut between stages 7 and 8 [P]

**Row.** dim T_4 = 8, so there is v != 0 in T_4 supported on stages 1..7. Let om be its weight. om is in P_4, om(1) = 0 (stage 14). om != 0, since otherwise
v is in F'_4, which by Lemma 2 for the reflection restricts injectively to stages 11..13. **Column.** Likewise there is x in E_4, x != 0, supported on stages 8..14, with
polynomial g != 0, g in tP_3.
- v kills F_5, so vA and v(C-c_7), restricted to stages 2..6, are in R_4(6). By (1) their functionals on tP_3 are J*om and (t-c_7)om. So
  **<om Jh> = 0 and <(t-c_7) om h> = 0 for all h in G.** Likewise **<f Jg> = 0 and <(t-c_8) f g> = 0 for all f in X.**
- v, vA, vC are supported on 1..7, x, Ax, Cx on 8..14, and 5+4 = 9. So **<om g> = 0, <t om g> = 0.**
- **om is in X and g is in G.** The elements of the reflected R_4(6) are columns y on stages 9..13, killed by F'_4; extended by 0 at stage 14 they are still killed by
  F'_4, so they lie in E_5, the annihilator of F'_4. v is supported on 1..7, so v y = 0, and (1) (lengths 4+5) says that om is killed by the functional of y. For g: the rows u, q, extended by 0
  at stage 1, kill F_4, so they lie in T_5, and u x = q x = 0 because x is supported on 8..14.

**Lemma 5 (stage 7 in case (G)).** If G = G1(c,a), then one of
 (I) (t-a) om is a multiple of evaluation at c on tP_3, i.e. <(t-a)(t-c) t^k om> = 0 for k = 1,2,3;
 (II) <om Phi> = <om t Phi> = 0.
*Proof.* If v_7 = 0, then v(C-c_6) is in R_4(5) = <u>: (I). Let v_7 != 0. If c_7 = c_6, write v(C-c_7) = al q + be u on stages 2..6; stage 6 gives
al = v_6(c_6-c_7) = 0: (I). **This is where semisimplicity of C at an interior node is used.** If c_7 != c_6: Psi/2 = (t-a)phi, Phi/4 = J phi.
0 = <om J((t-a)phi)> = <om(t J phi - J J phi)> - a<om J phi> = <om t J phi> - a <om J phi>, using J(t phi) = tJphi - JJphi and <om J Phi> = 0.
Also <om t J phi> = c_7 <om J phi>. So (c_7 - a)<om Phi> = 0, and (II) follows. QED

The reflected alternatives (I'), (II') hold for g when X = X1(d,e): (I') <(s-e)(s-d)s^k g> = 0, k = 1,2,3; (II') <g Phi'> = <g t Phi'> = 0, Phi' = s^2(s-d)^2.

## 6. No pair (om, g) exists [X]

In every case there would be om != 0 in X and g != 0 in G with <om J h> = 0 (h in G), <f Jg> = 0 (f in X), <om g> = <t om g> = 0, and Lemma 5.
(a) **G, X both in {2,..,5}**: the matrix <f_i J h_j> has full rank min(dim X, dim G), so om = 0 or g = 0. `middle_cut.py monomial` (16 rational matrices).
(b) **G = G1, X in {X2,..,X5}** (and its reflection): alternatives (I), (II), all affine charts: 40 ideals in Q[a,c,...], with c inverted; every one is the unit ideal.
(c) **G1 and X1, (I)x(II'), (II)x(I'), (II)x(II')**: 12 ideals, with cd inverted; every one is the unit ideal.
 (b), (c): Singular, `std` over Q (characteristic 0, not modular). To speed up (b), (c), polynomials that follow from the conditions are added (explained in `middle_cut.py`).
(d) **G1 and X1, (I)x(I')**: `case_I_I.py`. Write om = s kap(s), kap of degree <= 3. (I) and <om J Phi> = 0 are 4 linear conditions on kap with determinant F(a,c), so F(a,c) = 0,
 and likewise F(e,d) = 0. kap is proportional to the vector of 3x3 minors of the conditions (I), unless these all vanish; the ideal of the minors contains Q(c), Q as in 2.5. om in X1(d,e)
 means kap(d) = 0 and a relation linear in e. Eliminating a: if Q(c) != 0 then S(c,d) = 0 and U(c,d) = 0 for explicit S, U in Z[c,d] (degrees (12,9) and (36,27)).
 - Q(c)Q(d) != 0: S(c,d) = S(d,c) = U(c,d) = 0. Res_d(S(c,d),S(d,c)) (degree 225) and Res_d(U,S) are coprime in Q[c].
 - Q(c) = 0 != Q(d) (or reflected): S(d,c) = U(d,c) = 0. The resultants with Q(c) are coprime in Q[d].
 - Q(c) = Q(d) = 0: F(a,c) = 0 forces a to be another root of Q, likewise e. The 4x2 system for om in X1 then has rank 2 at all 144 points (unit ideal, Singular over Q), so om = 0.

This proves Theorem 1. A solution over K would give a homomorphism from the corresponding Q-algebra to K, and these algebras are 0.

Commands: `SING=... PY=... bash run_all.sh > run_all.log` (Singular; Python with sympy and python-flint). Log: `run_all.log`.

## 7. Tests on real data [N]

`verify_lemmas.py` (log `verify_lemmas.log`; float64 ranks by SVD):
- Equality cases (5,6), (6,7), (7,9) (points found by the checker, `realization/checks/points`): the statements of Section 2 in the form they take there hold. At (6,7): D(1), dim F_1..F_3 = 0,1,2 for the point and
  its reflection, e_7 in E_3 with the 4-point Lobatto polynomial, lead (c) in S_4. At (5,6) and (7,9) (odd order) D(1) is not forced, and a point without it occurs at (5,6).
  At (6,7) the corresponding row and column overlap at stage 4. A clean cut also occurs in methods that exist (8|9 in Stepanov's (10,15) method).
  What is specific to 14 stages is that dim F_4 = dim F'_4 = 3 on both sides and that the cut is 7|8, so that Lemmas 4 and 5 apply on both sides.
- Seven stored methods of orders 10 and 11: dim F_5 >= 5 always, also for the reflections. The minimal pattern 0,1,2,3,5 occurs: for the reflections of all seven, and for Zhang's 17-stage order-11 method
  also directly. So dim F_4 = 3 on one side is not contradictory at 15 stages; 14 stages force it on both sides. All eight of these openings are of type (G), with c_4 = c_5 and G = G1(c_5,c_6), as Lemmas 3, 4 say.
- Six-stage blocks with dim F_4 = 3 found from 60 random perturbations: 28 converged to reducible blocks (or smaller F_4), 4 to irreducible ones, all of type (G). The sparse cases (a1), (a2), (b) of Lemma 3
  were not met in this random search, but they occur over Q: `realization/checks/cat10/sparse_examples.py` gives a rational six-stage opening for each of them and for each of G2-G5.
- `sanity_base.py`: the relaxed solution of Section 8 satisfies the base equations generated by `middle_cut.py` to 1e-62 and violates (I) and (II). So the ideals of Section 6 are not contradictory for a trivial reason.

## 8. Semisimplicity at interior nodes is essential [N]

(Suggested by the supervisor's remark on `realization/order_five/NOTE.md`.) `relaxed_module.py` drops only the step "c_7 = c_6 implies al = 0" of Lemma 5 (and its reflection) and constructs, to 60 digits,
14-dimensional data with A strictly triangular and C triangular satisfying **all 512 conditions** (residual < 1e-55), real, with c_4 = c_5, c_6 = c_7, c_8 = c_9, c_10 = c_11, c_14 = 1 and Jordan blocks
of C at stages (6,7) and (8,9). In the symmetric branch c is a root of a polynomial of degree 20, with c = 0.8686107641..., c_6 = 0.5252998199... as one real solution (nodes c_2, c_3, c_12, c_13 are free).
So the conclusions of Sections 2-5 other than Lemma 5 are consistent, and any proof of Theorem 1 must use that C is diagonalizable at interior nodes. A numerical search can approach these data with two nearly equal nodes and unbounded
coefficients (c_6 - c_7 -> 0): decreasing residuals with growing coefficients there are not evidence for a solution.

## 9. Relation to Zhang's work [Q, statements only]

`ai-generated/research/erk10-real-minimum-dispatch` (revision 142293ce; README read, proofs not checked) proves s >= 15 over R with all trees. Its first step (equality at 14: b_14 != 0, c_14 = 1, dim F_4 in {3,4}) agrees with
Section 2. It then uses positivity (a square in the quadrature formula gives at least six distinct abscissae with nonzero weight) and a "visible-defect" theorem, followed by a long case list by the number of zero weights. I did not determine
which of those later steps use non-caterpillar trees. The proof here uses neither an ordering nor other trees. New relative to that dispatch, as far as I read it: the surplus applied to the reflected datum (2.3), and the cut 7|8.

Operator R = CA - AC - A^2 and the enlarged test rows Vfull_j (from `realization/connections/CONNECTIONS.md`, Section 3, via the supervisor): Vfull_3 is the space F'_4 of 2.2, and 2.1-2.3 give dim F'_4 = 3 = dim V_3 directly. Nothing else from there is used.

## 10. Failed or superseded attempts

- Lead (c) alone: see 2.6.
- dim F_4 = 4 (the other value allowed by the count from one side): I first excluded parts of this case by following stages 6, 7, 8; 2.3 makes that unnecessary.
- Computation (d) by a direct standard basis over Q did not finish in 15 minutes, although modulo 32003 it gives the unit ideal at once. A modular result is not a proof, so it was replaced by the resultants above.
