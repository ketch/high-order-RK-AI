# Independent check of `realization/order12/NOTES.md`, Sections 1-3

Date: 2026-12-07. The notes were read in the version of 12:15 that day. No other file on the remaining case was read.
Labels: [P] derived here by hand; [X] exact computation in characteristic 0; [F] exact computation over a finite field (evidence, not proof, in characteristic 0); [N] numerical.

## 1. Verdicts

| Claim in NOTES.md | Verdict |
|---|---|
| 1(a), 1(b), 1(c), 1(d) | **correct**; the notes omit most of the justification, given in Section 2 |
| 2, normalization e = e_n | **correct**, also with several stages of node 1 |
| 2, what vanishes at the new stage 1; span of the words of positive length | **correct** |
| 2, steps (i), (ii), (iii) | **correct** |
| 2, step (iv) | **correct but only sketched**; written out in Section 4, and nothing fails |
| 2, the lemma (h != 0 implies dim Fh_5 >= 6) | **correct**; p >= 6 is enough |
| 2, the corollary (h != 0 implies n >= 3q+1 at order 2q >= 12; n = 18 forces h = 0) | **correct** |
| 3, Ann(F_6) = Eh_5 + K l; m is 7 or 8; space of dimension at most 1; om(1) = 0 | **correct** |
| 3, equation (*) | **correct**; (al,be) != (0,0) is stated without a reason, supplied below |
| 3, om != 0 implies al != 0 | **correct** |
| 3, "W is determined, up to a factor, by c_m and th = be/al" | **wrong as stated when th is one of 0,-1,...,-5**; repaired completely (Section 5.3). One relation between c_m and th holds in every case |
| 3, list of cases not excluded | **complete**, once the exceptional th are treated as in 5.3. Both listed cases can in fact be **excluded** (Sections 5.4, 5.5, new) |
| 3, comparison with order 8 | **correct** |
| 3, "generally only one of these three equations is new" | **correct**; reason in 5.6 |
| 3, "over finite fields solutions may exist, as at orders 8, 9 and 10" | **inaccurate for order 8** (Section 5.7); not used |
| Tests quoted in the notes | reproduced (Section 6) |

No error affects the conclusion that n = 18 at order 12 forces h = 0. Section 3 does not prove n >= 19, and neither does this check.

Notation is that of the notes and of `writeup/proof/short_proofs.tex`: E_k, F_k are the columns and column defects of words of length <= k; Eh_k, Fh_k the rows and row defects; S_k and Sh_k the spaces of pairs (vector, polynomial) and (row, weight).
"Visible in S_k" means that (0,P) in S_k only for P = 0. "Pairing" means v x = <om P> when the total length is at most p-1. Ann is the annihilator.
L = L_6 is the shifted Legendre polynomial with L(1) = 1 and L(0) = 1. A row "kills" a space if it is orthogonal to it.

## 2. Section 1 of the notes [P]

**(a)** If there is no end column, then h != 0 (with h = 0, e_n is one). For p >= 9 the last lemma of the document gives dim Fh_4 >= 5. I re-derived that lemma too, steps (a)-(f), and found no gap. Growth (Fh_j != Fh_{j+1} for j <= p-2) gives dim Fh_{q-1} >= 5 + (q-5) = q.
dim E_q = q+1 + dim F_q >= 2q+1, by visibility (2q <= p) and the fifth-defect corollary (q >= 5). Fh_{q-1} kills E_q, of total length 2q-1 = p-1. So n >= 3q+1. (The argument also works for q = 5.)

**(b)** By (a) there is an end column e. dim E_6 = 7 + dim F_6 >= 13. dim Fh_5 >= 5: by growth if h != 0, by the fifth-defect corollary for the reflection if h = 0. The two spaces are orthogonal (6+5 = 11), so with n = 18 both are equalities, E_6 = Ann(Fh_5), dim F_6 = 6. Since F_5 != F_6 and dim F_5 >= 5, dim F_5 = 5.
*Weights are visible in Eh_6.* The general lemma needs 12 <= p-1 and does not apply. With an end column: (0,om) in Sh_6 gives 0 = om(1) be, so om = (1-t) ka with deg ka <= 5. Pairing with C^a eta, a <= 5 (length 11), gives <(1-t) ka t^a> = 0, so ka = 0.
Hence dim Eh_6 = 7 + dim Fh_6. Eh_6 kills F_5, so dim Eh_6 <= 13 and dim Fh_6 <= 6. Growth gives dim Fh_6 >= 6. So dim Fh_6 = 6 and Eh_6 = Ann(F_5).

**(c)** Fh_5 e = 0, so e is in E_6. Its polynomial P has degree <= 6, P(0) = 0 (since e_1 = 0), and <t^a P> = b C^a e = 1 for a <= 5. These conditions have one solution at most. For deg r <= 5, <t L' r> = L(1) r(1) - <L (t r)'> = r(1). So P = t L'.
F_5 vanishes at stage 1, so l is in Ann(F_5) = Eh_6. Its weight om has om(1) = l e = 0 and <om r> = r(0) for deg r <= 5, and <-(1-t) L' r> = L(0) r(0) + <L ((1-t) r)'> = r(0). For general q the sign is (-1)^{q+1}; for q = 6 it is the one in the notes.

**(d)** The pairing is well defined, because Fh_5 F_6 = Fh_6 F_5 = 0 (length 11). Suppose Fh_6 F_6 = 0. Fh_6 also kills C^a eta for a <= 5 and kills e. The polynomial t L' of e has degree exactly 6, so E_6 = F_6 + span{C^a eta : a <= 5} + K e. Then Fh_6 kills E_6, so Fh_6 is contained in Ann(E_6) = Fh_5, against growth.
So the pairing of the two one-dimensional quotients is nonzero. QED

## 3. Section 2 of the notes: normalization, steps (i)-(iii), corollary [P]

**Normalization.** Let j be the first index with e_j != 0. C e = e gives c_i = 1 on the support of e. Let T be the matrix whose j-th column is e and whose other columns are unit vectors. T is lower triangular and invertible, and it commutes with C: C e = e = c_j e, whatever the number of stages with node 1.
Put A' = T^-1 A T, eta' = T^-1 eta, b' = b T, C' = C. Then A' is strictly lower triangular, A' eta' = C eta', b' w' eta' = b w eta for all words, and column j of A' is T^-1 A e = 0.
Move stage j to the end and keep the order of the others. The entries a'_{ij}, i > j, are zero, so the result is again strictly lower triangular. It is a generalized tableau with the same n, so it is again minimal, and the minimality lemma gives eta_1 != 0, c_1 = 0, b_n != 0 directly for it. (j != 1 because c_1 = 0.)
E_k, F_k, Eh_k, Fh_k and h are transformed by T and a permutation, so their dimensions and h != 0 are unchanged. Now A e_n = 0 and c_n = 1.

**After transposing and reversing.** D = I-C, z = b^T, A for A^T, all in reversed order, with A -> J, D -> t. Stage 1 is the old stage n: d_1 = 0, the first row of A is zero, z_1 = b_n != 0. So A w z and D w z vanish at stage 1, and a pair (x,P) in S_k has x_1 = P(0) z_1. All defects, including del = Az - Dz, vanish at stage 1.
All words span K^n and the words of positive length lie in {x : x_1 = 0}, so they span it. Words in A and D = I-C of length <= k span the same spaces as words in A and C.

*Suppose dim F_5 = 5.* dim F_1 = 1 and F_1 < F_2 < ... < F_5 strictly (growth, j <= 4 <= p-2), so dim F_j = j for j <= 5.

**(i)** Let u be on stages 2..r with uA = 0 at stages >= 2, uD = d u, and u F_2 = 0. (uD = d u holds at all stages, since D is diagonal and u_1 = 0; uA may have an entry at stage 1.) Dz vanishes at stage 1, so uADz = 0. From 2ADz - D^2 z in F_2, d uDz = uD^2 z = 0. If d != 0, uDz = 0; if d = 0, uDz = d uz = 0.
From del in F_1, uAz = uDz = 0. (This is the only place where uAz occurs, and the missing entry of uA at stage 1 is not needed for it.) A word of length >= 2 is A w'z or D w'z with |w'| >= 1 and w'z zero at stage 1, so uAw'z = 0 and uDw'z = d uw'z = 0 by induction. So u kills {x : x_1 = 0}, and u = 0.

**(ii)** The unit row at stage 2 satisfies the first two conditions of (i), so some element of F_2 is nonzero at stage 2. If del_2 = 0, the elements of F_2 that vanish at stage 2 form a space of dimension 2-1 = 1, which is K del. A del and D del have polynomial 0 and length 2, so they are in F_2;
(A del)_2 = a_21 del_1 = 0 and (D del)_2 = d_2 del_2 = 0. So A del = la del with la = 0 (nilpotency) and D del = d del. These hold at all stages. In the original notation hA = 0 and hC = (1-d) h. Also h eta = bA eta - b eta + bC eta = 1/2 - 1 + 1/2 = 0. So h w eta = 0 for all words, and h = 0, a contradiction.

**(iii)** r = 1 is (ii) with dim F_1 = 1. Let 1 <= r <= 4, and let u be on stages 2..r+2 with u F_{r+1} = 0. For x in F_r: Ax, Dx and x are in F_{r+1}, so (uA)x = 0 and u(D - d_{r+2})x = 0. uA lives on stages 1..r+1 and u(D - d_{r+2}) on 2..r+1. Since x_1 = 0, the entry of uA at stage 1 does not contribute, so the restrictions to
stages 2..r+1 are orthogonal to the restriction of F_r, which is everything. So they are zero, and u = 0 by (i), as F_2 is contained in F_{r+1}. So F_{r+1} takes all values on the r+1 stages 2..r+2, and the restriction is an isomorphism because dim F_{r+1} = r+1.
*Consequence (U).* For 1 <= j <= 5 the rows on stages 2..j+2 that kill F_j form a space of dimension (j+1) - j = 1. If u_j != 0 is one of them, its entry at stage j+2 is not zero, since otherwise it would live on 2..j+1 and vanish. (Stages up to 7 are needed, and n >= 7.)

**Corollary.** p = 2q, q >= 6, h != 0.
1. dim E_q = q+1 + dim F_q uses visibility of polynomials in S_q, 2q <= p. dim F_q >= q uses the fifth-defect corollary (p >= 8, 5 <= q <= p-1). So dim E_q >= 2q+1.
2. dim Fh_{q-1} >= 6 + (q-1-5) = q uses the lemma and growth from 5 to q-1 (j <= q-2 <= p-2); it needs q-1 >= 5.
3. Fh_{q-1} E_q = 0: total length 2q-1 = p-1.

So n >= 3q+1. For q = 6, n >= 13 + 6 = 19. No property of the end column is used in the count. **So n = 18 at order 12 forces h = 0.**

## 4. Step (iv) written out in full [P]

The setting is that after (iii): dim F_j = j for j <= 5, F_j is determined by its entries at stages 2..j+1, and u_j (1 <= j <= 5) is as in (U). "=" between rows below means equality at stages >= 2, except for equations with D, which hold at all stages. Put nu_k(u) = u D^k z / k!. **Only k >= 1 is used, where D^k z vanishes at stage 1.**

### 4.1 "Opening" with shifted stages

*Statement.* d_5 = d_6 =: d != 0, u_4 D = d u_4, and after scaling u_4 f(D)z = f(d) for deg f <= 4, u_3 f(D)z = int_0^d f for deg f <= 3, for all f with f(0) = 0. Here u_3 is on stages 2..5 and u_4 on stages 2..6.

*Relations.* For j = 3, 4: u_j A (without stage 1) and u_j(D - d_{j+2}) live on stages 2..j+1 and kill F_{j-1}. By (U) for j-1,

    u_j A = al_j u_{j-1},   u_j (D - d_{j+2}) = be_j u_{j-1}.                                   (1)

At stage j+1 the second equation is (u_j)_{j+1} (d_{j+1} - d_{j+2}) = be_j (u_{j-1})_{j+1}, and (u_{j-1})_{j+1} != 0. So

    d_{j+1} = d_{j+2}  implies  be_j = 0.                                                       (2)

For k >= 1, (k+1) A D^k z - D^{k+1} z is in F_{k+1}. If k+1 <= j, u_j kills it; D^k z vanishes at stage 1, so (1) may be applied to it. Dividing by (k+1)! and k!, for 1 <= k <= j-1,

    nu_{k+1}(u_j) = al_j nu_k(u_{j-1}),   (k+1) nu_{k+1}(u_j) - d_{j+2} nu_k(u_j) = be_j nu_k(u_{j-1}).     (3)

The case k = 0 of the first equation would need the entry of u_j A at stage 1, because z_1 != 0. It is not used. Put a_k = nu_k(u_3), k = 1, 2, 3.

*Step 1: neither a_1 = a_2 = 0 nor a_2 = a_3 = 0.* For i = 1, 2, 3 let y_i = D^i z - (the element of F_3 that agrees with D^i z at stages 2, 3, 4), which exists by (iii). Then (y_i, t^i) is in S_3, y_i vanishes at stages 1..4 (at stage 1 since i >= 1), and i! a_i = u_3 y_i = (u_3)_5 (y_i)_5.
Suppose a_i = a_{i+1} = 0, i = 1 or 2. As (u_3)_5 != 0, y_i and y_{i+1} vanish at stages 1..5. The columns D y_i - y_{i+1} and D y_{i+1} - (i+2) A y_{i+1} are in S_4 with polynomial t^{i+1} - t^{i+1} = 0 and t^{i+2} - t^{i+2} = 0, so they are in F_4, and they vanish at stages 1..5 (A lowers the support).
F_4 is determined by its entries at stages 2..5, so both are zero. From y_{i+1} = D y_i, y_{i+1} vanishes wherever d = 0. With D^+ the diagonal matrix that inverts the nonzero d_i, y_{i+1} = D^+ D y_{i+1} = (i+2) D^+ A y_{i+1}, and D^+ A is nilpotent, so y_{i+1} = 0. So (0, t^{i+1}) is in S_3.
In the original tableau this is the pair (zero row, weight (1-t)^{i+1}) in Sh_3. Pairing with C^a eta, a <= 3, has length at most 6 <= p-1, and gives a contradiction. **This is the only use of visibility. It has degree i+1 <= 3 and needs p >= 7** (p >= 6 if a factor 1-t of the weight is used: the weight is (1-t) ka with deg ka <= 2, and a <= 2 is enough).

*Step 2: al_3 != 0 and al_4 != 0.* If al_3 = 0, (3) with j = 3, k = 1, 2 gives a_2 = a_3 = 0. If al_4 = 0, (3) with j = 4, k = 1, 2, 3 gives nu_2 = nu_3 = nu_4 = 0 for u_4, and the second equation for k = 2, 3 gives be_4 a_2 = be_4 a_3 = 0, so be_4 = 0 by Step 1.
Then u_4 A = 0 at stages >= 2, u_4 D = d_6 u_4, and u_4 kills F_4, which contains F_2. By (i) u_4 = 0, a contradiction. (The old proof used the case k = 1 and a separate argument; (i) includes it, and (i) also covers the word Az, which in the old setting was the same as Cz.)

*Step 3: d_5 = d_6.* Put th = be_4/al_4 and th' = be_3/al_3. For k = 1, 2: the second equation of (3) with j = 4 and k+1 in place of k, with nu_{k+2}(u_4) = al_4 a_{k+1} and nu_{k+1}(u_4) = al_4 a_k, and the second equation with j = 3, with a_{k+1} = al_3 nu_k(u_2), give

    (k+2-th) a_{k+1} = d_6 a_k,   (k+1-th') a_{k+1} = d_5 a_k     (k = 1, 2).                        (4)

(The indices used are nu_2, nu_3, nu_4 of u_4, nu_1, nu_2 of u_2, and a_1, a_2, a_3: all k >= 1.) Subtracting, (1-th+th') a_{k+1} = (d_6-d_5) a_k. Suppose d_5 != d_6. If 1-th+th' = 0, then a_1 = a_2 = 0, against Step 1. Otherwise a_{k+1} = rho a_k for k = 1, 2, with rho != 0. a_1 != 0, since otherwise a_2 = 0 as well.
So a_2 != 0, and (4) gives (3-th) rho = d_6 = (4-th) rho, so rho = 0, a contradiction. **Distinctness of other nodes is not used.**

*Step 4.* d_5 = d_6 = d. By (2) with j = 4, be_4 = 0, so u_4 D = d u_4 and th = 0. (4) becomes (k+2) a_{k+1} = d a_k. If d = 0, a_2 = a_3 = 0; so d != 0. If a_1 = 0, a_2 = 0; so a_1 != 0. Then 1! a_1 : 2! a_2 : 3! a_3 = d^2/2 : d^3/3 : d^4/4, which are the numbers int_0^d t^k.
nu_2(u_4) = al_4 a_1 != 0 and u_4 D^2 z = d u_4 D z, so u_4 D z != 0; scale it to d. Then u_4 D^k z = d^k for k >= 1. QED

### 4.2 "Six stages" with shifted stages

*Statement.* A row v on stages 2..7 that kills F_5 is zero. So dim F_5 >= 6.

*Proof.* vA (without stage 1) and v(D - d_7) live on stages 2..6 and kill F_4. By (U) for j = 4, vA = ka u_4 and v(D - d_7) = rho u_4. Put n_k = v D^k z, k >= 1. For 1 <= k <= 4, (k+1) A D^k z - D^{k+1} z is in F_{k+1}, contained in F_5. So n_{k+1} = (k+1) ka d^k and n_{k+1} - d_7 n_k = rho d^k. Here u_4 D^k z = d^k is used for k <= 4 only.
For k = 2 and k = 3, insert n_2 = 2 ka d, n_3 = 3 ka d^2, n_4 = 4 ka d^3 and divide by d^{k-1} != 0:

    3 ka d - 2 ka d_7 = rho d,   4 ka d - 3 ka d_7 = rho d.

The difference is ka (d - d_7) = 0. If ka != 0, then d_7 = d = d_6 and rho = ka != 0; but at stage 6 the equation v(D - d_7) = rho u_4 reads v_6 (d_6 - d_7) = 0 = rho (u_4)_6, and (u_4)_6 != 0, a contradiction. So ka = 0, and then rho d = 0 gives rho = 0.
Thus vA = 0 at stages >= 2, vD = d_7 v, and v kills F_5, which contains F_2. By (i), v = 0. So F_5 takes all values on the six stages 2..7, dim F_5 >= 6, against dim F_5 = 5. QED

### 4.3 What the proof uses

| Item | Where | Requirement |
|---|---|---|
| growth of Fh_j, j = 1..4 | dim F_j = j | p >= 6 |
| h eta = 0 | (ii) | p >= 2 |
| visibility of weights of degree <= 3 | Step 1 | p >= 7, or p >= 6 with the end column |
| at least 7 stages | (U), 4.2 | n >= 7, true for p >= 6 |
| z itself (word of length 0) | z_1 != 0 and the word Az in (i); nowhere in moments | |
| stage 1 | dropped entries of uA always meet columns that vanish at stage 1 | |
| D diagonal | uD has no entry at stage 1; D^+; implication (2); stage 6 in 4.2 | |
| characteristic 0 | integers up to 5, and the Gram argument in Step 1 | |

In the case without an end column, the last lemma of the document uses visibility of degree 2 and growth up to j = 3, so it also holds for p >= 6. So the lemma of the notes holds for p >= 6. The hypothesis p >= 9 is sufficient and not sharp.

## 5. Section 3 of the notes (n = 18, h = 0) [P]

**5.1 Ann(F_6), m, and the one-dimensional space.** End columns form a line, because b e != 0 for each of them; so e = e_18/b_18. dim Eh_5 = 6+5 = 11 (visibility, 10 <= 11), and Eh_5 F_6 = 0 (length 11). l kills F_6. If l were in Eh_5, it would have a weight of degree <= 5 in Sh_6, but its only weight there has degree 6. So Eh_5 + K l has dimension 12 = 18 - 6 and is Ann(F_6).
By the prefix lemma F_6 takes all values on stages 2..6, so m >= 7. On the seven stages 2..8 a six-dimensional space is killed by some nonzero row, so m <= 8. No assumption on dim F_4 is needed. V e = 0 and l e = 0 give om(1) = 0. By minimality of m, F_6 takes all values on stages 2..m-1 and V_m != 0.
F_5 has codimension 1 in F_6, so its restriction has codimension at most 1, and the rows on 2..m-1 that kill F_5 form a space of dimension at most 1.

**5.2 Equation (*).** VA and V(C - c_m) kill F_5 and live on stages 1..m-1 and 2..m-1. So VA = al u and V(C - c_m) = be u modulo K l. *(al,be) != (0,0)* (not justified in the notes): otherwise VA = 0 at stages >= 2 and VC = c_m V, and V kills F_2, so V = 0 as in the prefix lemma.
Since lA = 0 and lC = 0, VA = vA and V(C - c_m) = v(C - c_m) - mu c_m l, both in Eh_6. So be vA - al v(C - c_m) is a multiple of l. Taking weights, which are unique in Eh_6, be W - al (t - c_m) om = const (1-t) L'. With om = -W' this is (*).
If om != 0 and al = 0, then be W = const (1-t) L'. The left side has a double zero at 1, and L'(1) != 0, so const = 0, W = 0, om = 0, a contradiction. So al != 0. Correct.

**5.3 Error: "W is determined, up to a factor, by c_m and th".** Put c = c_m and (1-t) L' = sum_k r_k(c) (t-c)^k, k = 0..6. The operator W -> (t-c) W' + th W multiplies (t-c)^k by k+th. If th = -k for some k in {0,...,6}, it is not invertible on P_6, and W, if it exists, is determined only up to adding multiples of (t-c)^k.
*Repair (complete).* Let the right side be nonzero, scaled to (1-t) L'.
- c != 1. Otherwise, the left side has a double zero at 1 (W has one) and the right side a simple zero.
- th != -6 and deg W = 6, by the coefficient of t^6.
- If th is not in {0,-1,...,-5}, W = sum_k r_k (t-c)^k/(k+th), and W(1) = 0 is the relation.
- If th = -k with 0 <= k <= 5, (*) is solvable only if r_k(c) = 0. This is then the relation, and the free multiple of (t-c)^k is fixed by W(1) = 0, because (1-c)^k != 0.
- Both cases are contained in one polynomial equation R(c,th) = sum_k r_k(c) (1-c)^k prod_{i != k} (i+th) = 0, since R(c,-k) is a nonzero multiple of r_k(c) (1-c)^k. R has the factor c-1, which can be removed. [X, `sections13.py`, Q3]

So in all cases R(c_m,th)/(c_m - 1) = 0, and W is determined up to a factor by c_m, th **and W(1) = 0**. Any later argument that divides by k+th must treat th = 0,...,-5 separately. (At order 8 the case th = 0 is the one that occurs.)

**5.4 New: the zero right side is impossible.** The notes derive c_m = 1, W = (1-t)^j up to a factor, 2 <= j <= 6; this is correct. ((t-c) W' = -th W has only the polynomial solutions (t-c)^j, j = -th, and the double zero at 1 gives c = 1, j >= 2.) Then om = j (1-t)^{j-1}.
The row be vA - al v(C-1) is a multiple of l with weight 0, so it is zero, and with th = -j this says j vA = v(I-C) exactly. Since v = V - mu l lives on stages 1..m and m <= 8, restrict A, C, eta to these stages. Since v is in Eh_5 and 5+6 = 11, v w eta = <om (w.1)> for |w| <= 6. Count in K^m, with lengths measured from v and eta:
- Let G_k be the rows sum of v w, |w| <= k, with weight 0. With z = v(I-C), of weight j (1-t)^j, z(I-C) - (j+1) zA is in G_2. If G_i = G_{i+1} for i = 1 or 2, the growth argument gives z in G_i; but G_i eta = 0 and z eta = j/(j+1). So dim G_3 >= 2.
- Let E' be the restriction of E_3 to stages 1..m. If (0,P) occurs with P in P_3, then P = tQ, and pairing with v C^a, a <= 2, gives <(1-t)^{j-1} t Q t^a> = 0, so Q = 0. The restriction of F_3 has dimension >= 2 by the prefix lemma. So dim E' >= 4+2 = 6.
- The unit column e_m of K^m has A e_m = 0 (restricted) and C e_m = e_m, and v_m = V_m != 0. A row of weight (1-t)^{j-1} ph(t) has the value ph(1) v_m at e_m (induction on words), so G_3 e_m = 0. If e_m were in E' with polynomial P = tQ, then <om t^a P> = v_m for a = 0..3; differences give <(1-t)^j t Q t^a> = 0 for a <= 2, so Q = 0 and v_m = 0, a contradiction.
- G_3 kills E' (3+3 = 6) and e_m. So m >= 6+1+2 = 9, against m <= 8. QED

**5.5 New: om = 0 is impossible.** Let om = 0. Then v is in Fh_5, and v != 0, since V is not a multiple of l. v lives on stages 1..m and kills E_6 (5+6 = 11). Let d_k be the dimension of the restriction of E_k to stages 1..m. d_0 = 1, and d_k grows strictly until it is m, because d_k = d_{k+1} makes the restricted space invariant, and all words span.
- If m = 7, then d_6 = 7, so v = 0, a contradiction.
- If m = 8, then d_6 <= 7 because v kills E_6, so d_5 <= 6. The elements of the restricted E_5 that vanish at stage 1 form a space of dimension d_5 - 1 <= 5 (eta_1 != 0). It contains the restriction of F_5. Now F_6 takes all values on the six stages 2..7 and has dimension 6, so F_6 is determined by its entries there, and F_5, of dimension 5, restricts injectively.
  So for i = 1, 2 there is an element of F_5 that agrees with C^i eta at stages 1..8. Let y_i be the difference: (y_i, t^i) is in S_5 and y_i vanishes at stages 1..8. C y_1 - y_2 and C y_2 - 3 A y_2 are in F_6 and vanish at stages 1..8, so they are zero. As in Step 1 of "Opening", y_2 = 0. So (0,t^2) is in S_5, against visibility (10 <= 12). QED

**What remains.** By 5.4 and 5.5, om != 0 and the right side of (*) is not zero. So c_m != 1, deg om = 5, al != 0, R(c_m,th)/(c_m - 1) = 0, and the same holds for the reflection. 5.4 and 5.5 were derived by me alone and need a second reader.

**5.6 The three equations vX = vAX = vCX = 0.** Correct. The reflected support is stages 11..17, plus a multiple of e_18. v (stages 1..8) and X, AX, CX (stages >= 11) are disjoint, and the lengths are at most 5+1+5 = 11. Let g be the polynomial of the column in E_5 and G = Jg; g(0) = 0 is the reflection of om(1) = 0.
Pair (*) with g, of degree <= 5: <(1-t) L' g> = -g(0) = 0. This gives al (-<t om g> + c_m <om g>) + be <om Jg> = 0, a linear relation among the three numbers. The reflection of (*) gives another. So at most one of the three equations is new, unless the two relations are dependent.

**5.7 Comparison with order 8, and finite fields.** For p = 8, n = 10 (minimal, h = 0): dim F_3 = dim Fh_3 = 2, dim F_4 = dim Fh_4 = 3, E_4 = Ann(Fh_3), Eh_4 = Ann(F_3), and Ann(F_4) = Eh_3 + K l has dimension 7. The first row V is on stages 2..5 (here m = 5 is forced), u = u_3, and c_4 = c_5 gives be = 0. v lives on stages 1..5, so om = (sigma^2)' and W = J* om = -sigma^2.
(*) becomes 4 (t-c)(1-t)(t-c')(t-(1+c')/2) = const (1-t) L_4', and L_4' = 280 (t-1/2)(t^2-t+1/7). This is the cubic Q of `order8/PROOF.md` (Step 5 (iii), where om = (1-t) kap) and pi_3 of the document. Correct.
*Finite fields.* The 10-stage data of order 8 over F_79, F_1613, F_23 have index 2, 3, 4, that is, the functional <(1-t)^m f>/m! with m > 0. For ordinary tableaux (index 0) the decisive number is 1600 = 2^6 5^2, so none exists over F_P with P > 8. "As at orders 8, 9 and 10" should read "as at orders 9 and 10, and at order 8 for the functionals with index m > 0".

## 6. Tests

**`openings_end.cpp`** [F]. Complete systems (A, D, z) with 6 and 7 stages, d_1 = 0, z_1 = 1, del_2 != 0, without order conditions. F_k, spanning and hidden polynomials are computed from the words. "Generic" means neither a_1 = a_2 = 0 nor a_2 = a_3 = 0. Claims tested: (U) and dim F_j = j (assertions); consecutive zeros put t^{i+1} in the hidden polynomials of S_3 (Step 1);
generic systems satisfy the conclusion of 4.1; no generic system has a seventh stage with v != 0 (4.2). Mode `brute` uses none of the derived relations: it adds random stages and keeps those for which a row killing F_j exists. Mode `enum` goes through all generic chains u_1,...,u_5 by the relations (1), (3) and re-checks each result from the words.

| Run | 6 stages, generic: 4.1 holds / fails | 6 stages, consecutive zeros: Step 1 holds / fails | 7 stages, v != 0: generic / consecutive zeros |
|---|---|---|---|
| `brute 7 3000 1` | 84 / 0 | 826 / 0 | 0 / 803 |
| `brute 11 3000 2` | 12 / 0 | 539 / 0 | 0 / 533 |
| `enum 7 0 1 1 7 i`, i = 0..6: all generic chains over F_7 (588882 with 5 stages) | 3023888 / 0 | not followed | 0 / not followed |
| `enum 7 0 100`: 1 in 100 of the 3-stage starts | 12411 / 0 | 7742 / 0 (sample) | 0 / 16569 (sample) |
| `enum 13 0 300`: 1 in 300 of the 3-stage starts | 264940 / 0 | 88954 / 0 (sample) | 0 / 479501 (sample) |
| `enum 7 1 200`: **control**, D not diagonal | 9604 / **27538** | 5073 / 0 (sample) | **313502** / 10805 (sample) |

"All" means up to rescaling of the stages and of t, with del_2 = 1 (the relations do not contain del_2). In the brute runs an existing seventh stage can be missed, since at most 60000 random rows are tried.

In the control, D may have one entry below the diagonal at the newest stage, so that (2) fails. The test then reports violations of 4.1 and 4.2, as it should. Chains with consecutive zeros do have seven-stage rows v != 0, so Step 1 cannot be dropped.
Limits: with 6 or 7 stages S_3 has at least 7 dimensions, so this does not test visibility in a full tableau. It tests the linear algebra of (i), (iii), (iv).

**`modify_b.cpp`** [F]. The 14-stage tableaux of order 10 over F_73, F_463, F_1231 have an end column. b is replaced by b' = b + (row that kills E_{p-1}), which gives exact tableaux of order p = 6, 7, 8 with h != 0 and an end column (word conditions asserted on a sample). For F_73, p = 6, all 73^3 = 389017 b'; for F_463, p = 7, all 463^2 = 214369.
No violation of dim Fh_5 >= 6. The smallest value found is 9, with dimensions 1 3 5 7 9, so this test is not sharp either.

**`sections13.py`** [F, X]. Q1: the analogues at order 10 (q = 5, 14 stages, three fields) of (b), (c), (d), of the decomposition of E_6 used for (d), and of Ann(F_6) = Eh_5 + K l. Q2: the 10-stage data of order 8 and index 2, 3, 4: Ann(F_4) = Eh_3 + K l, V ends at stage 5, VA and V(C - c_5) are proportional modulo l, be = 0, and (*) holds with the weight of l on the right, which is not zero.
Q3: the formulas of 5.3, the cubic of 5.7, and <(1-t) L_6' g> = -g(0). Q5: the weights and Gram determinants used in 5.4. Q4: the normalization e = e_n on random systems over F_101 with three or more stages of node 1. All pass.
No example exists on which Section 3 itself (q = 6, n = 18) or 5.4 and 5.5 could be tested.

**Scripts of the notes, rerun.** `test_equality.py` gives the stated results. `test_dims.py` [N]: all 112 readable files in `search/solutions` have |h| <= 1.3e-10, as stated. `test_h_nonzero.py` [N]: 308 cases (220, 74, 14 for p = 7, 8, 9), all with an end column, smallest dim Fh_5 = 10, as stated.
One file, `s18_p11_nsgeo_lob18_k.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md), contains only a header. `test_dims.py` stops on it, and `test_h_nonzero.py` catches the exception and skips it with a message.

## 7. Remarks on the text of the notes

- "be" means b times e in Section 1 and the coefficient beta in Sections 2 and 3; "m" and "L" are used similarly close to "mu" and "l". A final version needs other letters.
- (i) should say that uD = d u holds at all stages and uA = 0 only at stages >= 2, as the document does.
- (iv) must be written out before the lemma is used in a paper; Section 4 can serve.
- 1(b) should contain the argument for visibility in Eh_6, because the lemma in the document stops at 2k <= p-1.

## 8. Files and commands

`c++ -O2 -std=c++17 -o openings_end openings_end.cpp`; `./openings_end brute 7 3000 1`; `./openings_end brute 11 3000 2`; `./openings_end enum P control part` as in the table.
`c++ -O2 -std=c++17 -o modify_b modify_b.cpp`; `./modify_b ../order10_short/tableau_F73_PP_exceptional.txt 73 6 400000`; `./modify_b ../order10_short/tableau_F463_PZ.txt 463 7 220000`. `python3 sections13.py`. Output in `logs/`. The longer runs were made on the workstation, one core each, with a memory cap of 4 GB (about 4 MB used).
