# Order p >= 11 needs ceil(3p/2) stages already for the caterpillar conditions. Cat(11,16) is empty

Date: 2026-12-07. Status: **complete proof by hand [P]; no computer algebra is used. Checked independently (`realization/checks/order11/CHECK_ORDER11.md`: correct) and by the supervisor; corrections included. A version for m = 0 and c = A1 is in `writeup/proof/short_proofs.tex`.**
Tests on methods and over finite fields are in `NOTES.md`; the proof does not depend on them.

**Current status (2026-12-12):** the remark on sharpness at the end of the proof is the state of 2026-12-07. For the caterpillar conditions the minimum is now known at p = 12 and 13: 19 and 22 stages (FINDINGS 46, 63; 49, 60), so the bound ceil(3p/2) = 18, 20 is not attained there.

K is a field of characteristic 0. ell_m(f) = int_0^1 (1-t)^m f(t) dt / m! (formal, on polynomials), m >= 0. J f = int_0^t f. P_k = polynomials of degree <= k.
A strictly lower triangular, C diagonal. For a word w in A, C, the operator w^ on polynomials replaces A by J and C by multiplication by t. |w| is the length.

**Theorem 1.** Let p >= 11, m >= 0, A in K^{s x s} strictly lower triangular, C = diag(c), and let b be a row with b w 1 = ell_m(w^ 1) for all words with |w| <= p-1.
Then the last nonzero index of b is at least **ceil(3p/2)**: 3q+2 if p = 2q+1, and 3q if p = 2q. (c = A1 is not assumed.)

**Corollary.** Cat(11,16) is empty (p = 11, m = 0, c = A1). So order 11 needs at least 17 stages for linear non-autonomous and for nonlinear problems.

*Idea.* The three-halves note bounds the dimension of the space of defects of degree <= 5 from below by 5, for the columns. The same is true for the rows, with one degree less if the first relation
(m+1)bA = b(I-C) fails and no column u != 0 satisfies Au = 0, Cu = u (if such a u exists, it supplies the missing dimension). Using this on both sides adds one to the count.

## 1. Minimal realizations

A *realization* is (A, C, eta, b) on K^n: A strictly lower triangular, C diagonal, eta a column, b a row, b w eta = ell_m(w^ 1) for |w| <= p-1. A tableau as in Theorem 1, restricted to the stages up to the last nonzero index of b, is one (eta = 1).
Let n be minimal for the given K, p, m, over all realizations (eta arbitrary). We show n >= ceil(3p/2).

**Minimality gives:** (M1) the columns w eta span K^n; (M2) the rows b w span the dual of K^n.
*Proof.* Let W be invariant under A and C, and Fl_r the columns vanishing at coordinates 1..r. A maps W ∩ Fl_r into W ∩ Fl_{r+1}. C preserves W ∩ Fl_r and is diagonalizable on W, so W has a basis of C-eigenvectors with distinct first nonzero indices; ordered
by these, A is strictly lower triangular and C diagonal. The same holds for K^n/W (images of the Fl_r). Apply this to W = span of the w eta, and to the quotient by W' = {x : b w x = 0 for all w}: both give realizations, since b and eta restrict or descend. So W = K^n, W' = 0. QED

## 2. Data, defects, separation

A *datum of shift m* is (A, D, z) on K^n: A strictly lower triangular, D = diag(d_1,...,d_n), z a column, such that the words in A, D applied to z span K^n. Its model is
 A -> J_m, J_m x^i = x^{i+1}/(m+i+1); D -> multiplication by x.
S_k = span of the pairs (w z, w^ 1), |w| <= k. E_k = first components. F_k = {v : (v,0) in S_k}. If (v,P) is in S_k, then (Av, J_m P) and (Dv, xP) are in S_{k+1}. So A F_k + D F_k is in F_{k+1}. (P(D)z, P) is in S_k for P in P_k.
w^ 1 is a multiple of x^{|w|}. *Separated through k*: (0,P) in S_k implies P = 0. Then dim E_k = k+1+dim F_k.

*Type:* F_1 is spanned by (m+1)Az - Dz. The type is eps = 1 if this vector is 0, and eps = 0 otherwise. So dim F_1 = 1 - eps.
*Exceptional row:* lambda != 0 with lambda A = lambda D = 0. Then lambda z != 0 (the words span), and **lambda v = P(0) lambda z for (v,P) in S_k**. (E)
(For a nonempty word both sides are 0.) In particular lambda kills all F_k.
*First coordinate:* z_1 != 0, since e_1^T w z is a multiple of z_1. **Type 1 implies that e_1^T is exceptional**: coordinate 1 of (m+1)Az = Dz is d_1 z_1 = 0.
So in type 1 the words of positive length vanish at coordinate 1, they span {v : v_1 = 0}, and F_k vanishes at coordinate 1.

**The two data of a minimal realization.** *Left:* (A, C, eta), shift 0, x = t. *Right:* (A^T, I-C, b^T) with the coordinates in reversed order, shift m, x = 1-t. Its spaces are written S'_k, E'_k, F'_k and consist of rows; E'_k = span{b w : |w| <= k}.
(M1), (M2) say that both are data.
**Pairing.** For (v,f) in S'_k and (y,P) in S_l with k+l <= p-1: **v y = ell_m(f(1-t) P(t))**. (1)
Indeed b w w' eta = ell_m(w^ w'^ 1), and the operators move to the left factor by ell_m((1-t)^i JP) = ell_m((1-t)^{i+1} P)/(m+i+1) (integration by parts; the boundary terms vanish), which is J_m in x = 1-t.
So F'_k kills E_l and E'_k kills F_l when k+l <= p-1.

*Gram argument:* for the weight t^i(1-t)^j on [0,1] the Gram matrix of 1,...,t^k has a positive rational determinant. So Q in P_k with int t^i(1-t)^j t^a Q = 0 for 0 <= a <= k is 0, over K.

**Separation.** Both data are separated through k if 2k <= p-1. A datum that has an exceptional row is also separated through k when 2k = p. (2)
*Proof.* If (0,P) is in S_k, then ell_m(t^a P) = 0 for a <= p-1-k by (1) with the rows bC^a. If p-1-k >= k, then P = 0. If 2k = p and lambda is exceptional, then P(0) = 0 by (E), P = tQ, deg Q <= k-1, and a <= k-1 gives Q = 0. The right datum is the same with
the columns (I-C)^a eta. QED

**Lemma 1 (growth).** If a datum is separated through j >= 1, then F_j != F_{j+1}. So dim F_k >= k - eps if it is separated through k-1.
*Proof.* Suppose U = F_j = F_{j+1}. U is invariant under A and D, and contains (m+2)A y - D y, where y = Dz. Let D^+ invert the nonzero entries of D and be 0 elsewhere. It is a polynomial in D, so D^+U is in U, and D^+D y = y. Hence y = (m+2) D^+A y modulo U.
D^+A is strictly lower triangular, so y is in U. Then (Dz,0) and (Dz,x) are in S_j, and (0,x) is in S_j, a contradiction. QED

## 3. The surplus

**Theorem 2.** Let a datum be separated through 4+eps. If eps = 0, suppose that it has no exceptional row. Then dim F_{4+eps} >= 5.
(Type 1: dim F_5 >= 5. This is the surplus lemma of the three-halves note if m = 0. Type 0: dim F_4 >= 5.)

Proof. Let g = 3+eps. By Lemma 1, dim F_{g+1} >= 4. **Suppose dim F_{g+1} = 4.** Then dim F_j = j - eps for 1 <= j <= g+1. Also n >= dim E_{g+1} = g+6.
All rows u below are supported on coordinates eps+1, ..., r for some r. ("Coordinate 1 is ignored" in type 1, where e_1^T kills all F_k and all words of positive length.)

**Lemma 2.** Let 1 <= r <= g+1. A row u supported on eps+1..r that kills F_r is 0. So F_r restricts isomorphically to the coordinates eps+1..r.
*Proof.* Induct on r. Put d = d_r. u(D-d) and uA are supported on 1..r-1 and kill F_{r-1} (if r >= 2).
*Type 1.* r = 1 is empty. Let r >= 2. By induction u(D-d) = 0 (its entry 1 is 0) and uA = tau e_1^T. Now 0 = u((m+2)ADz - D^2 z) = tau(m+2)(Dz)_1 - d^2 uz = -d^2 uz. So d = 0 or uz = 0, and u D z = d uz = 0.
Then u kills every word of positive length: u D w' z = d u w' z, u A w' z = tau (w'z)_1 = 0 if w' is not empty, and (m+1) u A z = u D z = 0; induct on the length. These words span {v_1 = 0}, so u = 0.
*Type 0.* uA = 0 and u(D-d) = 0: by induction if r >= 2, and because A, D are triangular if r = 1. 0 = u((m+1)Az - Dz) = -d uz. If d = 0 and u != 0, then u is exceptional, which is excluded. If uz = 0, then u kills all words, so u = 0.
The last sentence: the restriction is onto, and dim F_r = r - eps. QED

**The rows u_j.** For eps <= j <= g+1 let u_j != 0 be supported on eps+1..j+1 and kill F_j. These are j+1-eps coordinates and dim F_j = j-eps, so by Lemma 2 u_j is unique up to a factor and **its entry at j+1 is not 0**. (For j = eps, F_eps = 0 and u_eps is a multiple of e_{eps+1}^T.) Let x_j = d_{j+1} and
 mu_k(u_j) = u_j D^k z, nu_k(u_j) = mu_k(u_j)/(m+k)!, eps <= k <= j.
(a) *Not all of these moments are 0.* Otherwise u_j kills all words of lengths eps..j (modulo F_j they are multiples of the D^k z). On coordinates eps+1..j+1 these words span everything, because the spans by length are nonzero at length eps and
grow strictly until they are constant. So u_j = 0, a contradiction.
(b) For j >= eps+1, as in Lemma 2 there are scalars with u_j A = al_j u_{j-1} (+ a multiple of e_1^T in type 1), u_j (D - x_j) = be_j u_{j-1}. Since (m+k+1) A D^k z - D^{k+1} z is in F_{k+1}, for eps <= k <= j-1:
 (3) nu_{k+1}(u_j) = al_j nu_k(u_{j-1}),   (4) (m+k+1) nu_{k+1}(u_j) - x_j nu_k(u_j) = be_j nu_k(u_{j-1}).
 If al_j != 0, put th_j = be_j/al_j; then (5) (m+k+1-th_j) nu_{k+1}(u_j) = x_j nu_k(u_j). If al_j = 0, then nu_k(u_j) = 0 for k >= eps+1.
(c) **x_j = x_{j-1} implies be_j = 0.** Coordinate j of u_j(D-x_j) = be_j u_{j-1} is (x_{j-1}-x_j)(u_j)_j = be_j (u_{j-1})_j, and (u_{j-1})_j != 0. (Here D diagonal is essential.)

**Step 1. Among nu_eps, ..., nu_{eps+3} of u_g, no two adjacent ones are both 0.**
Suppose nu_i = nu_{i+1} = 0, eps <= i <= g-1. For l = i, i+1 let y_l = D^l z - (the element of F_g with the same entries at eps+1..g) (Lemma 2). Then (y_l, x^l) is in S_g, y_l vanishes on 1..g (in type 1 also at 1, since l >= 1), and u_g y_l = mu_l(u_g) = 0, so
y_l vanishes at g+1. The vectors D y_i - y_{i+1} and D y_{i+1} - (m+i+2) A y_{i+1} are in F_{g+1} and vanish on 1..g+1, so they are 0 by Lemma 2. Hence y_{i+1} = D y_i is in the range of D, and y_{i+1} = (m+i+2) D^+A y_{i+1}.
D^+A is nilpotent, so y_{i+1} = 0, and (0, x^{i+1}) is in S_g, against separation.

**Step 2. u_g D = x u_g with x = x_g != 0, and nu_k(u_g) != 0 for eps <= k <= g.**
Write nu_k for nu_k(u_g), x = x_g, th = th_g, and nu'_k, x', th' for u_{g-1}. al_g != 0, since otherwise nu_{eps+1} = nu_{eps+2} = nu_{eps+3} = 0. So nu'_k = nu_{k+1}/al_g.
- *x = 0.* By (5) at most one of nu_{eps+1}, nu_{eps+2}, nu_{eps+3} is nonzero; by Step 1 it is nu_{eps+2}, and (5) with k = eps+1 gives th = m+eps+2. So nu'_eps = 0, nu'_{eps+1} != 0, nu'_{eps+2} = 0. Hence al_{g-1} != 0, and (5) for u_{g-1}, k = eps+1, gives
 0 = x' nu'_{eps+1}. So x' = 0 = x, be_g = 0 by (c), th = 0, a contradiction.
- *x != 0.* By (5), nu_{k+1} = 0 implies nu_k = 0. By Step 1, nu_{eps+1}, nu_{eps+2}, nu_{eps+3} != 0. So all nu'_k != 0 and al_{g-1} != 0. Let rho_k = nu_{k+1}/nu_{k+2}, k = eps, eps+1. (5) for u_{g-1} at k and for u_g at k+1:
 x' rho_k = m+k+1-th', x rho_k = m+k+2-th. Subtracting the two values of k, x'(rho_{eps+1}-rho_eps) = 1 = x(rho_{eps+1}-rho_eps). So x' = x, and be_g = 0 by (c). Then u_g D = x u_g, and mu_{eps+1} = x mu_eps gives nu_eps != 0.

**Step 3. Contradiction with u* = u_{g+1}.** Write nu*_k, x*, al*, be*, th* for u*, and nu_k, x for u_g. By Step 2, (5) for u_g is (m+k+1) nu_{k+1} = x nu_k, eps <= k <= g-1.
- *al* != 0.* nu*_{k+1} = al* nu_k. (5) for u* at k+1 gives (m+k+2-th*) nu_{k+1} = x* nu_k, for eps <= k <= g-1. With r_k = nu_k/nu_{k+1}: x r_k = m+k+1 and x* r_k = m+k+2-th*. Differences for two consecutive k give x* = x, so be* = 0 by (c), th* = 0, and
 m+k+1 = m+k+2, a contradiction.
- *al* = 0.* Then nu*_k = 0 for k >= eps+1. (4) with k = eps+1 gives be* nu_{eps+1} = 0, so be* = 0 and u*D = x* u*. (4) with k = eps gives x* nu*_eps = 0, and nu*_eps != 0 by (a). So x* = 0 and u*D = 0. In type 1, mu*_1 = u*Dz = 0, that is nu*_eps = 0, a contradiction.
 In type 0, u*A = 0 = u*D, so u* is exceptional, which is excluded.
So dim F_{g+1} >= 5. QED

**Corollary 3.** Let f_k = dim F_k, q >= 5, and let the datum be separated through q. Then f_q >= q, and f_q >= q+1 if it has no exceptional row.
*Proof.* Type 1 has an exceptional row, and f_q >= 5 + (q-5) by Theorem 2 and Lemma 1. Type 0: f_q >= q by Lemma 1; without an exceptional row f_4 >= 5, so f_q >= 5 + (q-4). QED

## 4. The count

Take a minimal realization, with f_k, f'_k for the left and right data. An exceptional row of the left datum is a row lambda != 0 with lambda A = 0 = lambda C. An exceptional row of the right datum is a **column u != 0 with Au = 0, Cu = u**. By (E), bu != 0, and F'_k u = 0.

**p = 2q+1, q >= 5.** Both data are separated through q by (2). F'_q kills E_q (q+q = p-1). So n >= dim E_q + dim F'_q = q+1 + f_q + f'_q.
- If lambda or u does not exist, Corollary 3 gives n >= q+1 + 2q+1 = **3q+2**.
- If both exist, f_q + f'_q >= 2q. F'_q also kills u, and **u is not in E_q**: let (u,P) be in S_q. lambda u = lambda C u = 0, so P(0) = 0 by (E), P = tQ, deg Q <= q-1. By (1), ell_m(t^a P) = b C^a u = bu for 0 <= a <= q. Subtracting consecutive values,
 ell_m((1-t) t^{a+1} Q) = 0 for 0 <= a <= q-1. So Q = 0 by the Gram argument, and then bu = 0, a contradiction. Hence n >= dim E_q + 1 + dim F'_q >= **3q+2**.

**p = 2q, q >= 6.** F'_{q-1} kills E_q, and f'_{q-1} >= q-1 by Corollary 3 ((2) with 2(q-1) <= p-1). So it suffices that dim E_q >= 2q+1.
- If lambda exists, the left datum is separated through q by (2), and dim E_q = q+1+f_q >= 2q+1.
- If not, f_{q-1} >= q by Corollary 3 and f_q >= q+1 by Lemma 1. The space {P : (0,P) in S_q} has dimension at most 1, since its elements satisfy ell_m(t^a P) = 0 for a <= q-1. So dim E_q >= dim S_q - 1 = q+1+f_q-1 >= 2q+1.

This proves Theorem 1. QED

*For a minimal realization of a tableau with c = A1 at p = 11* (here s and e_s refer to the minimal realization): lambda = e_1^T always exists and dim E_5 >= 11. Case D (bA = b(I-C)): u = e_s, dim F'_5 >= 5, so s >= 11+1+5. Case N (bA != b(I-C)): dim F'_5 >= 6, so s >= 11+6; or a column u exists, and s >= 11+1+5. Always s >= 17.

## 5. What the argument gives in general

| p | Result of the count | Remarks |
|---|---|---|
| 2q+1, q >= 5 | 3q+2 = ceil(3p/2): 17, 20, 23, ... | Theorem 1, all m, all c |
| 2q, q >= 6 | 3q = ceil(3p/2): 18, 21, 24, ... | Theorem 1, all m, all c |
| 10 | 14; and 15 unless both data have type 1 | the remaining case (m = 0, c = A1) is `cat10_theory/NOTES.md` |
| 9 | 12; and 13 unless both data have type 1 | the remaining case (m = 0, c = A1) is `order9/PROOF.md` |

*Proof of the last two rows.* p = 10: if the left type is 1, dim E_5 >= 11 and f'_4 >= 4 - eps' (eps, eps' = left and right type). If the left type is 0 and the right type is 1, use n >= dim E'_5 + f_4 >= 11 + 4 (the right datum is separated through 5, as in (2), by u = e_n).
If both types are 0, dim E_5 >= 11 as in Section 4 (f_5 >= 6 or lambda exists), and f'_4 >= 4. p = 9: n >= 5 + f_4 + f'_4, plus 1 if lambda and u both exist. f_4 >= 4 - eps, and f_4 >= 5 if lambda does not exist; same for f'_4.
If one of lambda, u is missing, n >= 5+5+3. If both exist, n >= 5 + (4-eps) + (4-eps') + 1, which is 13 unless eps = eps' = 1. QED

So with the two other proofs, **s >= ceil(3p/2) for all p >= 10** for tableaux with c = A1 and m = 0. At p = 9 the formula would be 14, and 13 is attained; so 10 is the first order from which it holds.
It is attained at p = 10 (Stepanov) and p = 11 (Zhang). I know of nothing on sharpness at p = 12 and above for the caterpillar conditions; Zhang states 19 at order 12 for real methods, with all trees.

**Comparison with Zhang** (revision 142293ce; `ai-generated/lower-bounds/paid-beta/` 06, 07, 08 read, 01 read in part; proofs not checked). He states the same bound ceil(3r/2) for effective order r >= 11 and every weight (1-x)^m/m!, over fields with (m+r)! != 0 and, for m = 0, over nonzero commutative rings.
His hypothesis is exactness on *all* rooted trees, and his spaces E_g, F_g are closed under the componentwise product; the proof uses his grade-five surplus (with the square of the quadratic defect) and his dense-width theorem. Here only words in A and C are used, so the bound
holds for a smaller set of conditions (2^{p-1} of them when c = A1). Conversely, his coefficient rings are more general. His proof starts from the same count, separates the cases h_1 = 0 and h_1 != 0, and notes c_s != 1 at equality in the second case; then it analyzes equality on the last stages.
The proof here replaces that analysis by Theorem 2 for the rows. Parts of his argument use only word identities; I did not determine whether it can be rewritten for caterpillars alone.

**Other trees and c != A1.** If c != A1, the hypotheses of Theorem 1 are conditions on all 2^p - 1 words of length <= p-1, with A1 and C1 distinct. They are the order conditions for y' = M(t)y for such tableaux (comparison of coefficients as in `writeup/proof/proof.tex`, Theorem "linear", which is
stated there for c = A1; I did not write out the other case).

**Where diagonal C is used:** the eigenbases in Section 1, the operator D^+ (Lemma 1, Step 1), (c) in Steps 2 and 3, and, in type 1, the fact that u(D-d) has no entry at coordinate 1 (Lemma 2 and (b)).

**What is taken from elsewhere:** nothing is quoted; the proof is self-contained. Sources of ideas: the count, the test rows and the growth lemma are Zhang's, in the form of the three-halves note; reflection and the surplus for rows, `cat10_theory/NOTES.md`; minimal realizations were found independently in
`order8/` and `order9/`; Steps 1 and 3 in type 1, m = 0, are Lemmas A and B of `order9/SHARED.md` (Step 3 replaces Zhang's lemma on represented abscissae).
