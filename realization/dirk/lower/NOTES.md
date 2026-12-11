# Lower bounds for diagonally implicit methods

2026-12-08. Proofs by hand by one agent. **Checked independently (`../../checks/dirk_lower/CHECK.md`: no error found); not peer reviewed, not formalized.** Labels: [P] proved here; [C] computed exactly; [Q] quoted, not checked here; [O] open.
Only the caterpillar conditions (order conditions for y' = M(t)y) are used, over any field K of characteristic 0. *DIRK*: A lower triangular, any diagonal.

**Update 2026-12-11:** the open question "[O] p = 14: 20 or 21; p = 15: 23 or 24" (end of the note) is answered: 20 (FINDINGS 70) and 23 (FINDINGS 75). Theorem 11 is improved from order 26 on (FINDINGS 157, 165; `../lower3/`): 51, 55, 57, 60, 63, 66, 69, 72 at orders 26-33 and 75, 78, 81, 84, 87, 90, 93 at orders 34-40; all values in `../lower3/dirk_bounds.txt`.

## 0. Results

| | statement | status |
|---|---|---|
| Thm 10 | at least 1, 1, 2, 3, 4, 5, 7, 8, 10, 11, 13 stages for p = 1..11; in general 3q-4 (p = 2q >= 6), 3q-2 (p = 2q+1 >= 5) | [P]; same numbers as Zhang's table |
| **Thm 11** | **at least 5q-15 stages for p = 2q >= 12 and 5q-12 for p = 2q+1 >= 13** | [P]; larger than Zhang's char. 0 table for 14 <= p <= 20 |
| Thm 6 | all a_ii != 0: at least q(q+1)/2 stages for p = 2q, q+1+2 floor(q^2/4) for p = 2q+1 | [P], but **already in Zhang's repository** with the same short proof, also that it is attained at every even order |
| Cor 6' | the same with q replaced by q-z in the quadratic part, z = number of zero diagonal entries | [P]; the inequality behind it is also Zhang's |
| Thm 9 | j+1 <= Delta^2+3 Delta+1 for every DIRK method, so at least about p^{3/2}/(3 sqrt 2) stages | [P]; same exponent and constant as for explicit methods |

| p | 11 | 12 | 13 | 14 | 15 | 16 | 17 | 18 | 19 | 20 |
|---|---|---|---|---|---|---|---|---|---|---|
| count (Thm 10) | 13 | 14 | 16 | 17 | 19 | 20 | 22 | 23 | 25 | 26 |
| Zhang, lower, char. 0 [Q] | 13 | 15 | 18 | 19 (ordered fields 20) | 21 | 22 | 24 | 25 | 27 | 29 |
| **here (Thm 11)** | 13 | 15 | 18 | **20** | **23** | **25** | **28** | **30** | **33** | **35** |
| Zhang, methods [Q] | 14 | 15 | 18 | 21 | 24 | 27 | 30 | 34 | 38 | 42 |

For p = 21..40: 38 40 43 45 48 50 53 55 58 60 63 65 68 70 73 75 78 80 83 85 (`bounds.py`). Thm 9 improves this from p = 62 on.

**Corrections to `../LEADS.md`.**
- Lead 3 (p^2/8 stages if A is invertible) is right but not new. D. K. Zhang, `dzhang314/RKResearch`, `ai-generated/lower-bounds/characteristic-zero/nonsingular-two-sided-quadratic.md` and `central_commutator_and_odd_dirk_20261122.md` (dated 2026-11-22), has the bound, the version with the number of zero diagonal entries, and the remark that extrapolation of the midpoint rule attains it at even orders. His SDIRK lower bounds for p = 1..5 and 9..20 are exactly these numbers. His proof is shorter than the one by blocks in lead 3: CA-AC-A^2 has the diagonal entries -a_ii^2, so it is invertible.
- For the count, "+1" is available at odd orders if both ends have an explicit stage (Lemma 3(c)), not if only the last one is of this kind. This does not change the result.

## 1. Set-up

J = integration from 0, J* = integration from t to 1, <f> = integral over [0,1], P_k = polynomials of degree <= k, words w in two letters as in `short_proofs.tex`.

**Tableau.** (A, C, eta, b): A lower triangular n x n, C = diag(c_1..c_n), eta a column, b a row, with b w(A,C) eta = <w(J,t)1> for |w| <= p-1. *A eta = C eta is not assumed*, so the bounds also hold without c = A1.
E_k = span of w eta, |w| <= k; F_k = the columns with an expression of length <= k whose polynomial is 0; d_k = dim F_k. For rows: Eh_k, Fh_k, dh_k (hats in the tex file), with weights. (Row of weight omega in Eh_k) times (column of polynomial P in E_l) = <omega P> if k+l <= p-1. AF_k + CF_k is contained in F_{k+1}, and (j+1)AC^j eta - C^{j+1}eta is in F_{j+1}, j >= 0.

**Lemma 1 [P].** *Among all tableaux of order p whose diagonal entries a_ii form a sub-multiset of a given finite multiset, take one with the fewest stages. Then the w eta span K^n and the bw span the rows.*
Proof. As lem:min. If U = span(w eta) != K^n, U has a basis of eigenvectors of C with distinct first nonzero positions. If x starts at i, then Ax vanishes before i and has the entry a_ii x_i at i. So A is lower triangular in this basis, ordered by first position, with diagonal entries a_ii for the first positions i. Rows in the same way. QED
So a reduction never creates new diagonal entries: "all a_ii != 0", "all a_ii = gamma" and "at most z zeros" are inherited. From now on the tableau is minimal in this sense (for general DIRK: minimal among all DIRK tableaux).

**Both sides together.** Let (A, D, z) be either (A, C, eta) or the transposed and reversed tableau (Pi A^T Pi, Pi(I-C)Pi, Pi b^T). Then E_k, F_k denote either the column spaces or the transposed row spaces, and polynomials of the second are weights in the variable 1-t.

**Lemma 2, origin rows [P].** *An origin row is a row u != 0 with uA = 0, uD = 0. If there is one, a change of basis makes it e_1^T: then a_11 = d_1 = 0 and z_1 != 0, and all w z with |w| >= 1 and all F_k vanish at stage 1.*
Proof. uz != 0, since otherwise u annihilates all wz. Let l be the last stage with u_l != 0. All stages in the support of u have d_i = 0. Let T be the identity with row l replaced by u. T is lower triangular and commutes with D. In the new basis row l of A is uAT^{-1} = 0, so stage l can be moved to the front. A column in F_k has an expression with polynomial 0, so the empty word has coefficient 0 in it. QED

**Type O**: there is an origin row, normalized as in Lemma 2. *Relevant stages*: 2..n. **Type N**: there is none; all stages are relevant. Put o = 1 for O, o = 0 for N. In type O, rows are supported on the relevant stages, are compared there only, and are applied only to columns that vanish at stage 1. A method has a type at each end. (What changes compared with explicit methods: these always have type O at the beginning.)

**Lemma 3 [P].** (a) *If 2k <= p-1, or type O and 2k <= p, then polynomials in E_k are unique and dim E_k = k+1+d_k.* (b) *In type N with p = 2q, dim E_q >= q + d_q.* (c) *Let the beginning have type O and p >= 2q+1. If e != 0 is a column with Ae = 0, Ce = e (an origin row of the other end), then Fh_q e = 0 and e is not in E_q.*
Proof. Let the zero column have the polynomial P in E_k. Pairing with bC^a gives <P t^a> = 0 for a <= p-1-k. If 2k <= p-1 this gives P = 0. In type O also P(0) = 0, so P = tQ with deg Q <= k-1, and a <= k-1 is enough. In (b), P in P_q is orthogonal to P_{q-1}, which leaves at most one dimension. (The transposed case is the same with eta.) (c) is lem:end(b),(c): v e = omega(1) be for each row v of weight omega; be != 0; e_1 = 0 because c_1 = 0, so a polynomial P of e has P(0) = 0, and <t^a P> = be for a <= q gives P = 0 and be = 0. QED

**Lemma 4 [P].** (a) *If y in F_k, k <= p-1, Ay = ka y and Dy = la y, then y = 0.* (b) *Let u be a row on the relevant stages with uA = ka u, uD = la u there, orthogonal to F_3 (type O) or F_2 (type N). Then u = 0.* (c) *For 0 <= l <= p-1 the zero column does not have the polynomial t^l.* (d) *If F_j != 0 and j <= p-1, then d_{j+1} >= d_j + 1.* (e) *F_2 != 0 in type N. F_3 != 0 in type O if n >= 2.* So d_k >= k-1 in type N (1 <= k <= p), d_k >= k-2 in type O (2 <= k <= p, n >= 2).
Proof. (a) b w y is a multiple of by = 0, so y = 0 by Lemma 1 (transposed: the same with eta). (b) Type N: u annihilates Az-Dz and 2ADz-D^2z, so ka uz = la uz and 2 ka la uz = la^2 uz. If uz != 0, then ka = la = 0 and u is an origin row, which does not exist. If uz = 0, u annihilates all wz, and u = 0.
Type O: let m = uDz. From F_2 and F_3: 2 ka m = la m and 3 ka la m = la^2 m. If m != 0, then la = 2 ka and 6 ka^2 = 4 ka^2, so ka = la = 0; but then uD = 0 (D is diagonal and u_1 = 0) and m = 0. So uDz = 0, and uAz = uDz = 0 because Az-Dz is in F_1. Hence u annihilates all wz with |w| >= 1. These span {y: y_1 = 0}, so u = 0.
(c) Pairing with b (or eta) gives 1/(l+1) != 0. (d) If F_{j+1} = F_j = U, then U is invariant and orthogonal to b, so bwU = 0 and U = 0. (e) The unit row of the first relevant stage is an eigenrow of A and D there. If F_2 = 0 (F_3 = 0), it would be 0 by (b). QED

**Pivots.** A pivot of a space of columns is the first nonzero position of one of its elements. The number of pivots is the dimension; the number of pivots <= s is the dimension of the restriction to stages <= s. piv(U) is the set of pivots. Gamma_j = piv(E_j) \ piv(F_j) has j+1 elements if polynomials in E_j are unique.

## 2. Growth rate

**Lemma 5 (Zhang) [P].** *Let R = CA-AC-A^2 and let Z be the set of stages with a_ii = 0. Then R E_j is contained in F_{j+2}. R is lower triangular with diagonal -a_ii^2. So* **piv(E_j) \ Z is contained in piv(F_{j+2})**, *and for 2j <= p-1: d_{j+2} >= d_j + (j+1) - |Gamma_j cap Z|.*
Proof. tJ-Jt = J^2. CA-AC has zero diagonal. If x starts at i and a_ii != 0, Rx starts at i. So the j+1-|Gamma_j cap Z| elements of Gamma_j \ Z are pivots of F_{j+2} but not of F_j. QED (The same for the transposed tableau. The pivot form contains lead 3: no element of Gamma_j \ Z lies in a block without new pivots.)

**Theorem 6 (Zhang) [P].** *Let all a_ii != 0. Then d_k >= floor(k^2/4) for k <= floor((p-1)/2)+2, and the same for rows. The number of stages is at least* **q(q+1)/2 = p(p+2)/8 if p = 2q, and q+1+2 floor(q^2/4) = ceil((p+1)^2/8) if p = 2q+1.**
Proof. d_0, d_1 >= 0 and d_{j+2} >= d_j + j+1 for 2j <= p-1 give the first claim. p = 2q+1: Fh_q is orthogonal to E_q, so n >= q+1+2 floor(q^2/4). p = 2q: by Lemma 3(b), n >= q + floor(q^2/4) + floor((q-1)^2/4) = q + q(q-1)/2. (For d_q, Lemma 5 is used with j = q-2 only.) QED

- *So the leading term is p^2/8, for every p at least p(p+2)/8.* This is the best possible for this class at **every even order**: extrapolation of the implicit midpoint rule with 1,2,...,q steps has a_ii = 1/(2m) != 0, q(q+1)/2 stages, and order 2q also for nonlinear problems (classical, since the rule is symmetric). [C] for q <= 4 (caterpillars through order 8, all rooted trees through order 8; `test_tableaux.py`).
- *One degree instead of two cannot give more:* since equality holds in n, midpoint extrapolation has d_k = floor(k^2/4) for k <= q; computed for q <= 5.
- If h = bA-b(I-C) != 0, then dh_1 >= 1 and dh_2 >= 2, so dh_k >= floor(k^2/4)+1 for 1 <= k <= floor((p-1)/2), and the bound increases by 1 for p >= 3. Equality therefore needs h = 0. [P]
- Compared with Zhang's SDIRK table: equal for p = 1..5 and 9..20. His table has 7, 9, 11 for p = 6, 7, 8, where Theorem 6 gives 6, 8, 10. At p = 6 and 8 this cannot come from a_ii != 0 alone (midpoint extrapolation has 6 and 10 stages): equal diagonal entries have to be used. I did not find a short proof of 7, 9, 11. His SDIRK methods have as many stages as his lower bound for p <= 9, and 17 (p = 10) to 59 (p = 20) against 15 to 55. [Q]
- Is the leading term p^2/8 attained by SDIRK methods (one common diagonal entry)? Yes: `../upper/NOTES.md`. [O] What is the minimum at odd orders for a_ii != 0? (It is at most the value at p+1; by Zhang's table the bound is attained at p = 3, 5, 9.)

**Corollary 6' [P].** *With z zero diagonal entries and m = max(q-z, 0):* n >= q+1+2 floor(m^2/4) if p = 2q+1, n >= q+m(m-1)/2 if p = 2q.
Proof. d_{j+2} >= d_j + max(j+1-z, 0); the sum (m-1)+(m-3)+... is floor(m^2/4). For p = 2q use floor(m^2/4)+floor((m-1)^2/4) = m(m-1)/2 (m >= 1). z does not increase in Lemma 1. QED
Consequently a DIRK method of order 2q+1 with n stages has **at least q - sqrt(2(n-q)) stages with a_ii = 0**. A family with O(p^{3/2}) stages has at least p/2 - O(p^{3/4}) of them, and an SDIRK or any method with o(p) zero diagonal entries needs (1/8 - o(1))p^2 stages.

**Theorem 9 [P].** *Let polynomials in E_{j+2} be unique (2(j+2) <= p-1, or type O and 2(j+2) <= p) and Delta = d_{j+2}-d_j. Then j+1 <= Delta^2+3 Delta+1. The same for rows. With q' = floor((p-1)/2) >= 2, every DIRK method of order p has at least (2/3)(q'-2)^{3/2} - q'/2 + 1 stages, to leading order p^{3/2}/(3 sqrt 2) = 0.236 p^{3/2}.*
Proof. The proof of Theorem 1 in `../../superlinear/PROOF.md` uses strict triangularity only to know that A is nilpotent on the quotient T of a block. Here: CA-AC = A^2 on T, with C diagonalizable. For i >= 0, tr A^{i+2} = tr(A^i CA) - tr(A^{i+1}C) = 0. If the distinct nonzero eigenvalues of A on T are l_s with multiplicities m_s, then sum m_s l_s^2 l_s^i = 0 for all i >= 0, so m_s l_s^2 = 0 (Vandermonde), impossible in characteristic 0. So A is nilpotent and A^2 = 0 by the Lemma there.
The other steps do not use the diagonal of A: the restriction of Ax to a block depends only on the diagonal block of A if x vanishes before it (Step 2); Steps 3 to 6 use polynomials, pivots and that C is diagonalizable. The sum gives d_k >= (k-2)^{3/2}/3 - 3k/4 for 2k <= p-1, also for rows; insert k = q' in n >= q'+1+d_{q'}+dh_{q'} (valid for order 2q'+1 <= p). QED
By Lemma 5, the elements of Gamma_j in blocks all lie in Z. The exponent 3/2 is the best possible for DIRK methods, because explicit methods with O(p^{3/2}) stages (`../../nonlinear/PROOF.md`) are DIRK methods.
(Moenius's lower bound argument also extends to DIRK methods: `../../checks/moenius/CHECK.md`, Section 4 [Q].)

## 3. Low orders

**Theorem 10 [P].** *A DIRK method of order p has at least 1, 1, 2, 3, 4, 5, 7, 8, 10, 11, 13 stages for p = 1..11; 3q-4 for p = 2q >= 6; 3q-2 for p = 2q+1 >= 5.*
Proof. Let the types at (beginning, end) be given, and use Lemma 3, Lemma 4 and orthogonality.

| types | p = 2q+1 | p = 2q |
|---|---|---|
| O, O | (q+1) + d_q + dh_q + 1 | (q+1) + d_q + dh_{q-1} |
| one O, one N | (q+1) + d_q + dh_q | (q+1) + (dim of degree q at the O end) + (dim of degree q-1 at the N end) |
| N, N | (q+1) + d_q + dh_q | q + d_q + dh_{q-1} |

The "+1" is Lemma 3(c): Fh_q is orthogonal to E_q and to e. For one O in even order use the side with type O for the space of dimension q+1+(...): E_q is orthogonal to Fh_{q-1}, Eh_q to F_{q-1}. With d_k >= max(0,k-2) in type O and d_k >= k-1 (k >= 1) in type N:
p = 2q+1: for q >= 2 the rows give 3q-2, 3q-2, 3q-1; for q = 1: 3, 2, 2. p = 2q: for q >= 3: 3q-4, 3q-3, 3q-3; for q = 2: 3, 3, 3; for q = 1: 2, 2, 1. (n >= 2 in type O if p >= 2, since a single explicit stage has bC eta = 0.) QED

All these values for p <= 9 are the minimal numbers according to Zhang's tables of methods [Q]; at p = 10 he states that 11 is attained over the reals and that rational methods need 12; at p = 11 Zhang's table says 14, but his archive has a real 13-stage method (`research/dirk11-thirteen-k3-short-flag/REAL-ORDER11.md`, 2026-11-29), so 13 is attained over the reals [Q] (corrected 2026-12-11, `realization/zhang_review/DIRK.md`, checked twice).

## 4. Moderate orders

**Lemma 7 [P].** *Let 3 <= k <= p-2 (type N: 2 <= k <= p-2), F_k != 0 and d_{k+1} = d_k+1. Then F_k restricts isomorphically to the first d_k relevant stages and F_{k+1} to the first d_k+1.*
Proof. Let tau be the last pivot of F_k and y in F_k start there. (A-a_{tau,tau})y and (D-d_tau)y are in F_{k+1}, start after tau, and are not both 0 (Lemma 4(a)). So F_{k+1} has exactly one new pivot tau', and tau' > tau. Let W be the space of rows on the relevant stages < tau' that are orthogonal to F_k. F_k and F_{k+1} have the same pivots there, so W is orthogonal to F_{k+1}, hence invariant under A and D. If W != 0, let u in W, u != 0, have the earliest last stage i. Then u(A-a_ii) and u(D-d_i) are in W and end earlier, so they are 0, and u = 0 by Lemma 4(b). So W = 0: all relevant stages < tau' are pivots of F_k. QED

**The rows r_1, r_2, ... .** Let growth be by one at k as in Lemma 7, m = o+d_k. Let r_1 != 0 be a row ending at stage m+1, orthogonal to F_k, and r_i (i >= 2) a row ending at stage m+i, orthogonal to F_{k+1}. They exist up to r_5 if p >= 9 and k <= p-6: the five rows bC^a, a <= 4, are independent (2*4 <= p-1) and orthogonal to F_{k+1}, and at most one combination vanishes on the relevant stages (transposed: the same with C^a eta). r_1..r_i is a basis of the rows orthogonal to F_k that end at stage <= m+i. So, with ka_i = a_{m+i,m+i} and la_i = d_{m+i}, i >= 2,
 r_i A - ka_i r_i and r_i D - la_i r_i are combinations of r_1..r_{i-1}.   (1)
*(DR)* If la_i = la_{i-1} (i >= 3), the coefficient of r_{i-1} in r_iD is 0: compare entries at stage m+i-1, D is diagonal.

*Moments.* nu_j(r) = r D^j z/j!. Type O: 1 <= j, K = k, D' = D. Type N: j >= 0 is allowed; shift the index, nu'_j = nu_{j-1}, 1 <= j, and put K = k+1, D' = D+A. Writing nu for nu' in type N, we have in both cases, for r orthogonal to F_{k+1} and 1 <= j <= K,
 nu_{j+1}(r) = nu_j(rA), (j+1) nu_{j+1}(r) = nu_j(rD').   (2)
(Type N: nu'_j(rD) = j nu'_{j+1}(r).) So **the algebra is the same, with k+1 in place of k in type N**. Only (DR) is different: if la'_i, be'_{i,i-1} are the coefficients for D' and al_{i,i-1} those for A, then la_i = la'_i - ka_i and be_{i,i-1} = be'_{i,i-1} - al_{i,i-1} in type N. A row with rA = ka r, rD' = la' r is zero by Lemma 4(b); we call this "(E)".

**Lemma 8, zero rule [P].** *No three consecutive ones of a_j = nu_j(r_1), 1 <= j <= K, are zero.*
Proof (unshifted index). Let y_l be D^lz minus the column in F_k that agrees with it on the relevant stages <= m. It has the polynomial t^l, vanishes on all stages <= m, and also at m+1 if a_l = 0. Let a_l = a_{l+1} = a_{l+2} = 0. The columns Dy_l-y_{l+1}, (l+2)Ay_{l+1}-y_{l+2}, Dy_{l+1}-y_{l+2}, (l+3)Ay_{l+2}-Dy_{l+2} are in F_{k+1} and vanish up to stage m+1, so they are 0 by Lemma 7. y_{l+1} != 0 by Lemma 4(c). Let i be its first nonzero position. y_{l+1} = Dy_l gives d_i != 0. Dy_{l+1} = (l+2)Ay_{l+1} gives d_i = (l+2)a_ii. y_{l+2} = Dy_{l+1} also starts at i, so d_i = (l+3)a_ii. Hence a_ii = 0 = d_i, a contradiction. QED
(For explicit methods two consecutive zeros are excluded. Here they are possible.)

### 4.1 The row r_2
r_2A = ka r_2 + al r_1, r_2D' = la r_2 + th r_1, x_j = nu_j(r_2), 1 <= j <= K+1 (la, th with respect to D').

*Case al = 0.* Then x_{j+1} = ka x_j, th a_j = ((j+1)ka - la)x_j. th != 0 by (E). For K >= 4, Lemma 8 gives ka != 0 and x_1 != 0. So, up to scaling, x_j = ka^{j-1}, a_j = ((j+1)ka-la)ka^{j-1}/th.

*Case al = 1* (scaling r_1). Then, with **xi = la - th ka**,
 (j+1-th) x_{j+1} = xi x_j, a_j = x_{j+1} - ka x_j (1 <= j <= K).   (3)
x != 0 by Lemma 8. If xi != 0: either all x_j != 0, or th is an integer s in [2,K+1], x_j = 0 for j < s and x_j != 0 for j >= s. Then a_1 = ... = a_{s-2} = 0, so **s <= 4**.

### 4.2 Adding a row: the general step
*Situation (S).* Rows X^0, X^1,..., X^M among combinations of r_1..r_{i-1}, spanning all of them, with moments (1 <= j <= K) nu_j(X^t) = X_{j+t}, where X_1, X_2, ... satisfies for an integer or non-integer sigma and xi != 0
 (j-sigma) X_{j+1} = xi X_j (1 <= j <= K+M-1),   (4)
and X_j != 0 for all 1 <= j <= K+M (then j != sigma for the j in (4)), or sigma is a positive integer, X_j = 0 for j <= sigma and X_{sigma+1} != 0. New row r = r_i with rA = ka r + mu X^0, rD' = la r + sum_{t=0}^M B'_t X^t.

**Lemma A [P].** *Let the number of integers j with max(1, sigma-M) <= j <= K-1 (1 <= j <= K-1 if no X_j is 0) be at least M+3. Then ka = 0, mu != 0, la = xi and rD' = xi r + (sigma+2)mu X^0.*
Proof. Put T = j-sigma, v_j = nu_j(r), e = (sigma+1)ka-la, B_0 = B'_0-(sigma+1)mu, B_t = xi^t B'_t for t >= 1, Pi = T(T+1)...(T+M-1), and
 N(T) = (B_0 - mu T)Pi + sum_{t>=1} B_t Pi/(T(T+1)...(T+t-1)), a polynomial of degree <= M+1.
By (2), v_{j+1} = ka v_j + mu X_j and (j+1)v_{j+1} = la v_j + sum B'_t X_{j+t}; eliminate v_{j+1}. Where X_j != 0 put v_j = g(T)X_j. Then
 (ka T+e) Pi g(T) = N(T) (1 <= j <= K), xi g(T+1) = T(ka g(T)+mu).   (5)
Combining (5) for j and j+1 and dividing by Pi(T) != 0:
 xi N(T+1)(ka T+e) = [ka N + mu Pi (ka T+e)](T) (T+M)(ka T+ka+e).   (6)
Both sides have degree <= M+2 (the terms of degree M+1 in the bracket cancel).

*(6) also holds for j = sigma-t, 0 <= t <= M, j >= 1, in the case with zeros.* Scale X_{sigma+1} = 1, so X_{sigma+1+i} = xi^i/i!. For j = sigma-t we have v_{j+1} = ka v_j and (e-ka t)v_j = psi_t := sum_{i>t} B'_i X_{j+i}, and N(-t) = (M-1-t)! xi^{t+1} psi_t for t <= M-1; psi_M = 0.
1 <= t <= M-1: psi_{t-1} = (e-ka t+ka)ka v_j, and both sides of (6) are ka (M-t)! xi^{t+1}(e-ka t)(e-ka t+ka)v_j. t = M: the right side is 0 and the left side contains psi_{M-1}(e-ka M) = (...)(e-ka M)v_j = (...)psi_M = 0. t = 0 (M >= 1): v_{sigma+1} = ka v_sigma = g(1), so N(1) = M!(ka+e)ka v_sigma, and both sides are ka M! xi e(ka+e)v_sigma.
So (6) holds for at least M+3 values of T and is a polynomial identity.

*ka = 0.* Suppose ka != 0. At T = -1-e/ka: N(-e/ka) = 0. So N = (ka T+e)Q, and (6) becomes xi Q(T+1) = (T+M)(ka Q + mu Pi_M), Pi_M = Pi. T = -M gives Q(1-M) = 0 if M >= 1. So Q = (T+M-1)Q_1, Pi_M = (T+M-1)Pi_{M-1}, and Q_1 satisfies the same identity with M-1. After M steps xi Q(T+1) = T(ka Q+mu) with deg Q <= 0, so Q = 0 and mu = 0. Then N = 0, all B_t = 0, and (E) gives r = 0, a contradiction.

*Then* v_{j+1} = mu X_j, so g(T) = (T-1)mu/xi for j >= 2 with X_j != 0, and by (5) xi N(T) = e mu (T-1)Pi(T). For j = sigma-t >= 2, 0 <= t <= M-1, it also holds: v_j = mu X_{j-1} = 0, so psi_t = 0 and N(-t) = 0. These are at least M+2 values (j from max(2,sigma-M+1) to K), so it is an identity. mu = 0 would give N = 0 and (E). The coefficient of T^{M+1} gives e = -xi, that is la = xi. Then N = -mu(T-1)Pi gives B_0 = mu and B_t = 0 for t >= 1. QED

The new row can be added to the list: r =: mu X^{-1}, and by (2) its moments satisfy (4) with sigma+1 in place of sigma (and vanish for j <= sigma+1 if sigma+1 is a positive integer).

### 4.3 The rows r_3, r_4, r_5
**r_3, case al = 0, K >= 5: impossible [P].** Write w_j = nu_j(r_3) = ka^{j-1}W_j, u = j+1, and scale r_1 such that a_j = (u-l)ka^{j-1}, l = la_2/ka. With r_3A = ka'r_3+al_1r_1+al_2r_2, r_3D' = la'r_3+be_1r_1+be_2r_2: (ka'u-la')W = N(u) := (be_1-al_1u)(u-l)+be_2-al_2u and ka W(u+1) = ka'W(u)+M(u), M = al_1(u-l)+al_2. So
 ka N(u+1)(ka'u-la') = [ka'N+M(ka'u-la')](ka'u+ka'-la') for K-1 >= 4 values of u; the bracket is (ka'be_1-la'al_1)(u-l)+ka'be_2-la'al_2. Degree <= 3, so it is an identity.
If ka' != 0: the coefficient of u^3 gives al_1 = 0, and u = la'/ka'-1 gives N(la'/ka') = 0. So N = (ka'u-la')c with a constant c, W = c except possibly for one u, and then ka c = ka'c+al_2. If ka' = 0: -la'M(u-1)/ka = N(u) for u = 3..K+1 gives al_1 = 0, be_1 = al_2 and, with c = al_2/ka, again W = c for j >= 2.
In both cases r = r_3-c r_2 satisfies rA = ka'r, so its moments are geometric with ratio ka', and they vanish for some (ka' != 0) or all (ka' = 0) j >= 2; so nu_j(r) = 0 for all j >= 1 if ka' != 0, for j >= 2 if ka' = 0. Then nu_j(rD') = 0 for j >= 1, and rD'-la'r is a combination of r_1, r_2 with zero moments for j >= 2, so it is 0, because the sequences a_j and x_j are independent on j >= 2. (E) gives r = 0, a contradiction. QED

**r_3, case al = 1, xi != 0, K >= 5 (K >= 6 if th = 4).** Subtracting a multiple of r_2 from r_3 we have r_3A = ka_3r_3+mu r_2. This is situation (S) with X^0 = r_2, X^1 = r_1+ka r_2, M = 1, sigma = th-1. The number of j in Lemma A is K-1 (K-2 if th = 4), and M+3 = 4. So **ka_3 = 0, la'_3 = xi, r_3D' = xi r_3 + (th+1)mu r_2**. Scale mu = 1.

**r_4, case xi != 0, K >= 6 (K >= 7 if th = 4).** Subtracting multiples of r_3 and r_2 (from r_3A = r_2, r_2A = ka r_2+r_1) we have r_4A = ka_4r_4+mu r_3. (S) holds with X^0 = r_3, X^1 = r_2, X^2 = r_1+ka r_2, M = 2, sigma = th; the number of j is K-1 (K-2 if th = 4), and M+3 = 5. So ka_4 = 0, la'_4 = xi, r_4D' = xi r_4+(th+2)mu r_3. By (DR) for r_3, r_4 (ka_3 = ka_4 = 0, so la_3 = la_4 = xi): be_43 = 0, that is **th = -2 in type O, th = -1 in type N**. In particular th = 1, 2, 3, 4 are impossible.
(Type O: r_4, r_3, r_2 act on f with f(0) = 0 as f(xi), int_0^xi f, the double integral, and r_1 is the triple integral minus ka times the double one.)

**r_5, case xi != 0, K >= 7: impossible.** As before, (S) with X^0 = r_4, M = 3, sigma = th+1 = -1 or 0, so no X_j is 0; K-1 >= 6 = M+3. So ka_5 = 0, la_5 = xi = la_4, and the coefficient of r_4 in r_5D' is (th+3)mu, in r_5D it is mu in both types. (DR): contradiction.

**Case al = 1, xi = 0.** By (3) x_j = 0 except for x_1 =: g and x_s, s = th an integer in [2,K+1]. So a_j = 0 except for j in {1, s-1, s}. If x_s = 0 or no such s exists, then a_2 = a_3 = a_4 = 0. Lemma 8 gives s <= 5 and K <= s+2, so **K <= 7**. Scale x_s = 1. Equations for r_3 (r_3A = ka'r_3+mu r_2, r_3D' = la'r_3+be r_2+ga r_1, be* = be-ga ka, w_j = nu_j(r_3)):
 w_{j+1} = ka'w_j+mu x_j, (j+1)w_{j+1} = la'w_j+be*x_j+ga x_{j+1}, 1 <= j <= K.
- *s = 5, K = 6 or 7.* j = 2, 3: w_3 = ka'w_2, 3w_3 = la'w_2, w_4 = ka'w_3, 4w_4 = la'w_3 imply w_3 = 0 (if w_2 != 0, then la' = 3ka', ka'w_3 = 0, ka' = 0). Then w_4 = w_5 = 0, ga = 0, w_6 = mu, be* = 6mu. mu != 0 by (E). j = 6: la' = 7ka'. j = 1: w_2 = ka'w_1+mu g, 2w_2 = 7ka'w_1+6mu g. If ka' != 0, then w_2 = 0 (from w_3 = 0), and the two equations give g = 0. If ka' = 0, then 2mu g = 6mu g and g = 0. So a_1 = a_2 = a_3 = 0, a contradiction to Lemma 8.
- *s = 4, K = 6.* j = 5, 6: w_5 = 0 or ka' = la' = 0. If w_5 = 0 and (ka',la') != 0: mu = -ka'w_4, be* = -la'w_4. If w_2 = 0, then w_3 = w_4 = 0, ga = mu = be* = 0, against (E). If w_2 = 1, then la' = 3ka' by j = 2 (ka' = 0 would give la' = 0), w_4 = ka'^2, mu = -ka'^3, be* = -3ka'^3, and j = 1 gives w_2 = ka'w_1-ka'^3g, 2w_2 = 3w_2, a contradiction. So ka' = la' = 0; then w_3 = w_4 = 0, ga = 0, w_5 = mu != 0, be = 5mu, and j = 1 gives g = 0.

So for K = 7 and K >= 8 the case xi = 0 is impossible, and for K = 6 only s = 4 is left, with x_j = 0 for j != 4, ka_3 = la'_3 = 0 and r_3D' = 5mu r_2. This is the same as (3) and 4.3 (r_3) with th = 4, xi = 0.

**Lemma B [P].** *(i) If 7 <= k <= p-6 (type O) or 6 <= k <= p-6 (type N), p >= 12, then d_{k+1} >= d_k+2. (ii) If K = 6 and growth is by one, then al = 1 and either (S1) th = 4, nu_j(r_2) = xi^{j-4}/(j-4)! (0 for j < 4), xi arbitrary, or (S2) th = -2 (type O), -1 (type N), xi != 0. In both cases ka_3 = 0, la'_3 = xi, r_3D' = xi r_3+(th+1)mu r_2. In type O, ka = ka_2 != 0.*
The last claim: la_2 = xi+th ka, la_3 = xi; if ka = 0, (DR) would give th+1 = 0. QED

### 4.4 Growth by one at two consecutive degrees
**Lemma C [P].** *Let growth be by one at k-1 and at k, with K >= 5. Let t be the row r_1 for k-1; the row r_2 for k-1 is r_1 for k. Then al = 1 and ka_2 = 0. Moreover r_1A = ka_1r_1+al_1t, r_1D' = la_1r_1+th_1t with al_1 != 0, and after scaling al_1 = 1: xi_1 := la_1-th_1ka_1 = xi; and th_1 = th-1. If xi = 0, then nu_j(r_1) = 0 for j <= K except for j = th-1. For K = 4 the same holds, except possibly if th = 4 or xi = 0.*
Proof. For 1 <= j <= K-1 we have a_{j+1} = ka_1a_j+al_1t_j, (j+1)a_{j+1} = la_1a_j+th_1t_j, where t_j = nu_j(t). So either (al_1 = 0) a_{j+1} = ka_1a_j, or (al_1 = 1) (j+1-th_1)a_{j+1} = xi_1a_j.
*al = 0:* a_j = const (u-l)ka^{j-1}, u = j+1. al_1 = 1: ka(u-th_1)(u+1-l) = xi_1(u-l) for K-1 >= 3 values of u, impossible (degree 2). al_1 = 0: ka(u+1-l) = ka_1(u-l), impossible.
*al = 1, xi != 0.* T = j+1-th, a_j = x_j(xi-ka T)/T where x_j != 0, T != 0. al_1 = 1: with tau = th-th_1
 (T+tau) xi (xi-ka-ka T) = xi_1(T+1)(xi-ka T).   (7)
If th = s in {2,3,4}, (7) also holds for j = s-1 (T = 0: a_{s-1} = x_s, a_s = (xi-ka)x_s) and, if s >= 3, for j = s-2 (T = -1: a_{s-2} = 0 != a_{s-1}, so th_1 = s-1 and tau = 1). So (7) holds for K-1 values of T, K-2 if s = 4; at least three if K >= 5, or K = 4 and s != 4. So it is an identity. If ka != 0, the coefficient of T^2 gives xi_1 = xi, that of T gives tau = 0, and T = 0 gives xi^2 = 0, a contradiction. So ka = 0, tau = 1, xi_1 = xi. al_1 = 0: xi(xi-ka-ka T) = ka_1(T+1)(xi-ka T) in the same way (s >= 3 is impossible, as a_1 = 0 would give a = 0; for s = 2, T = 0 is included); ka_1 != 0 by Lemma 8, so ka = 0, and then xi = ka_1(T+1), a contradiction.
*al = 1, xi = 0, K >= 5.* a_j = 0 except for j in {1,th-1,th}. al_1 = 0 would give a_j != 0 for all j. Let al_1 = 1. If xi_1 != 0, a_{j+1} = 0 implies a_j = 0, so a_j != 0 for j >= j_0, j_0 <= 3 by Lemma 8; then a_3, a_4, a_5 != 0, impossible. So xi_1 = 0 and a_j = 0 except for j in {1,th_1}. If ka != 0: for 3 <= th <= K, a_{th-1} and a_th are not 0, impossible; for th = 2, a_3 = a_4 = a_5 = 0; for th = K+1, a_2 = a_3 = a_4 = 0. So ka = 0, a_j = x_{j+1}, which is not 0 only for j = th-1 (x_{th} != 0 by Lemma 8), and (j+1-th_1)a_{j+1} = 0 gives th_1 = th-1 (if th = 2, then a_2 = a_3 = a_4 = 0, impossible). QED

**Lemma D [P].** *p >= 12. (i) Growth by one at both K = 5 and K = 6 is impossible. (ii) Type O: growth by one at k = 3, 4 and 5 is impossible.*
Proof. (i) ka_2 = 0 by Lemma C (K = 6), so la'_2 = la_2 = xi. By Lemma B, la_3 = xi and the coefficient of r_2 in r_3D is (th+1)mu (type O) or th mu (type N). In (S1) and (S2) it is not 0. This contradicts (DR).
(ii) Let the dimension at k = 3 be d, and let s_1, s_2, s_3 be the rows r_1 for k = 3, 4, 5 and s_4, s_5 the rows r_2, r_3 for k = 5. So s_i ends at stage o+d+i. Each of s_2, s_3, s_4 is the r_2 with respect to its predecessor. Write ka(i), la(i), th(i) for the parameters of s_i.
Lemma C with K = 5 (t, r_1, r_2 = s_2, s_3, s_4): ka(4) = 0, la(4) = xi, th(3) = th(4)-1, xi(3) = xi.
Let xi != 0. Then th(4) is not 5, since in the case with zeros th(4) <= 4. So th(3) != 4, and Lemma C with K = 4 (s_1, s_2, s_3) gives ka(3) = 0, la(3) = xi = la(4). (DR) gives th(4) = 0. Now 4.3 (r_3, K = 5, th = 0) gives for s_5: ka(5) = 0, la(5) = xi, and the coefficient of s_4 in s_5D is (th(4)+1)mu = mu != 0, against (DR).
Let xi = 0. By Lemma C, nu_j(s_3), j <= 5, is not 0 only for j = th(4)-1, and Lemma 8 gives th(4)-1 = 3. So th(4) = 4, th(3) = 3, and nu_j(s_2) = nu_{j+1}(s_3)-ka(3)nu_j(s_3) = 0, 1, -ka(3), 0 for j = 1..4 (up to scaling). From s_2 and s_1: (j+1-th(2))a_{j+1} = xi(2)a_j, j <= 3, for this sequence (the alternative a_{j+1} = ka(2)a_j is impossible because a_1 = 0). j = 1: th(2) = 2. j = 2: xi(2) = -ka(3). j = 3: 0 = ka(3)^2. So ka(3) = 0, la(3) = xi(3)+th(3)ka(3) = 0 = la(4), and (DR) gives th(4) = 0, a contradiction. QED

### 4.5 The dimensions
**Lemma E [P].** *Let p >= 12 and k <= floor(p/2). Type O: d_3 >= 1, d_4 >= 2, d_5 >= 3,* **d_6 >= 5, d_7 >= 7, d_k >= 2k-7 for k >= 6.** *Type N: d_5 >= 4,* **d_k >= 2k-6 for k >= 6.**
Proof. *Type N.* d_4 >= 3 by Lemma 4. Growth by one at k = 4 and k = 5 (K = 5, 6) is impossible by Lemma D(i). So d_6 >= d_4+3 >= 6. Then Lemma B(i).
*Type O.* d_3 >= 1, and d_6 >= d_3+4 >= 5 by Lemma D(ii) (Zhang states the inequality f_6 >= f_3+4 in `dirk_universal_grade_six_surplus_...md`, for the conditions of all trees; not used here). From k = 7 on use Lemma B(i). It remains to show d_7 >= 7. If d_6 >= 6, this is Lemma 4(d). **Suppose d_6 = 5 and d_7 = 6.** Then d_3 = 1. Growth at k = 5 is not by one (Lemma D(i)), so (d_3,...,d_7) = (1,2,3,5,6).
By Lemma 7 for k = 3, 4, 6, the spaces F_4, F_5, F_6, F_7 are determined by the first 2, 3, 5, 6 relevant stages, and take all values there. Let s_1, s_2 be the rows r_1 for k = 3, 4; s_3, s_4 the rows r_2, r_3 for k = 4 (orthogonal to F_5, ending at the 4th and 5th relevant stage); r_1, r_2, ... the rows for k = 6 (r_1 ends at the 6th). Rows orthogonal to F_5 that end at the 6th relevant stage or before are spanned by s_3, s_4, r_1. So, with ka_1, la_1 the diagonal entries of A, D at the 6th,
 G = r_1(A-ka_1) and H = r_1(D-la_1) are in <s_3, s_4>.   (8)
Moments of G, H, s_3, s_4 are determined for 1 <= j <= 5, and s_3, s_4 satisfy (2) for j <= 4. As in Lemma C (K = 4; the case al = 0 is impossible), (j+1-th)nu_{j+1}(s_3) = xi_3nu_j(s_3) for j <= 4.   (9)
We use Lemma B(ii) for k = 6.

*(S2)* Scale t such that xi = 1. Let U_i be the sequence 1/(j+i)!. Up to scaling r_2 = U_2, r_1 = U_3-ka U_2, ka != 0. Then, from U_i(A) = U_{i+1} and U_i(D) = U_i-iU_{i+1},
 G = U_4-(ka+ka_1)U_3+ka ka_1U_2, H = -3U_4+(1-la_1+2ka)U_3-(1-la_1)ka U_2.
H = -3G would give 1-la_1 = 3ka_1 and then ka = 0. So G and H are independent and <s_3,s_4> = <G,H> is contained in <U_2,U_3,U_4>. Let nu_j(s_3) = Q(j)/(j+4)!, deg Q <= 2. By (9) Q(j+1)(j+1-th) = xi_3Q(j)(j+5) for j = 1..4, degree <= 3, so it is an identity. Hence xi_3 = 1 and Q is a multiple of (j+3)(j+4), j+4 or 1; that is, s_3 = U_2, U_3 or U_4 with th = -2, -3, -4. By Lemma C (K = 4) ka(s_3) = 0, so la(s_3) = 1, and s_2 = s_3A.
Subtracting a multiple of s_3 from s_4 we have s_4A = ka's_4+mu s_3. Let s_4 = y_2U_2+y_3U_3+y_4U_4. Since U_2,...,U_5 are independent on j = 1..4, y_2U_3+y_3U_4+y_4U_5 = ka'(y_2U_2+y_3U_3+y_4U_4)+mu s_3. So y_4 = 0 and: s_3 = U_2 gives s_4 = 0 (y_3 = ka'y_4 = 0, y_2 = ka'y_3 = 0); s_3 = U_3 gives ka' = 0, s_4 ~ U_2; s_3 = U_4 gives ka' = 0, s_4 ~ U_3. (s_4 is not 0 on j <= 5, since <G,H> has dimension two.) In the last two cases s_4D = s_4-2s_3 or s_4-3s_3 up to a factor, so la(s_4) = 1 = la(s_3), against (DR).

*(S1)* Let V_i be the sequence xi^{j-i}/(j-i)! (0 for j < i). Then r_2 = V_4, r_1 = V_3-ka V_4, ka != 0, V_i(A) = V_{i-1}, V_i(D) = xi V_i+iV_{i-1}. So
 G = V_2-(ka+ka_1)V_3+ka ka_1V_4, P := H-3G = (3ka_1+xi-la_1-ka)V_3-ka(3ka_1+xi-la_1)V_4 != 0.
So <s_3,s_4> = <G,P>. All its elements have nu_1 = 0.
If nu_2(s_3) = 0, then nu_2(s_4) != 0. But nu_2(s_4) = nu_1(s_4A) is a combination of nu_1(s_4) = 0, nu_1(s_3) = 0 and nu_1(s_2) = nu_2(s_3)-ka(s_3)nu_1(s_3) = 0 (up to scaling), a contradiction.
So scale nu_2(s_3) = 1. By (9) th = 2 and nu_j(s_3) = rho^{j-2}/(j-2)!, rho = xi_3. Subtracting a multiple of s_3, let s_4 = P, with moments 0, 0, y_3, y_4, y_5. Let s_4A = ka's_4+mu s_3+mu's_2, s_4D = la's_4+be s_3+ga s_2, nu_1(s_2) = 1. j = 1: mu' = ga = 0. j = 2: y_3 = mu, 3y_3 = be. mu = 0 would give P = 0 by j = 3, 4. So mu = 1. j = 3: y_4 = ka'+rho = (la'+3rho)/4. j = 4: y_5 = ka'y_4+rho^2/2, 5y_5 = la'y_4+3rho^2/2. With la' = 4ka'+rho this gives 5ka'^2 = 4ka'^2. So ka' = 0, la' = rho, and P = (0,0,1,rho,rho^2/2).
P is in <V_3,V_4>: y_4 = xi+c, y_5 = xi^2/2+xi c, so (rho-xi)^2 = 0, rho = xi and P = V_3, s_3 = V_2. So the coefficient of V_4 in P is 0: la_1 = xi+3ka_1, and G in <V_2,V_3> gives ka_1 = 0. Hence la_1 = xi = la' = la(s_4), and H = 3V_2-4ka V_3 = 3s_3-4ka s_4 (with s_4 scaled to V_3). Compare entries of r_1(D-xi) = 3s_3-4ka s_4 at the 5th relevant stage: the left side is 0, since the node there is la(s_4) = xi, and s_3 is 0 there. So ka = 0, a contradiction. QED

**Theorem 11 [P].** *A DIRK method of order p has at least 5q-15 stages if p = 2q >= 12 and at least 5q-12 stages if p = 2q+1 >= 13.*
Proof. Lemma B is used for k+1 <= q, and q-1 <= p-6. Insert Lemma E in the table in the proof of Theorem 10.
p = 2q+1: O,O: (q+1)+2(2q-7)+1 = 5q-12. One O: (q+1)+(2q-7)+(2q-6) = 5q-12. N,N: (q+1)+2(2q-6) = 5q-11.
p = 2q, q >= 7: O,O: (q+1)+(2q-7)+(2q-9) = 5q-15. One O: (q+1)+(2q-7)+(2q-8) = 5q-14. N,N: q+(2q-6)+(2q-8) = 5q-14. For q = 6: 7+5+3 = 15, 7+5+4 = 16, 6+6+4 = 16. QED

This is 4 stages less than the bounds 5q-11, 5q-8 for explicit methods.

## 5. Tests

1. `chains.cpp` [C], exhaustive over F_11, F_13, F_17, F_19 (F_11: 7 s on the laptop; the others on the workstation, under 4 GB; built and run as stated in the file). It uses only (1), (2), (DR), (E) and Lemma 8, not the hand solution, and solves the linear equations for each pair of diagonal entries. Result: at K = 6 exactly the families S1, S2 reach r_4; no chain reaches r_5 for k = 7 (O), k = 6 (N); no chain for Lemma D; for the dimensions 1,2,3,5,6 the rows s_3, s_4 and r_1 can be matched only for P-1 chains (one up to scaling t), and these violate (DR). This is S1 with xi = 0, as in the hand proof. It is a test over finite fields, not a proof in characteristic 0.
2. `chains 11 20` [C]: openings (all rows from the first stage on, D diagonalizable) over F_11 whose dimensions, recomputed from the definition, are 0,1,2,3,5,7,9 for F_2..F_8 in type O and 0,1,2,3,5,7 for F_1..F_6 in type N. So in type O, Lemma E cannot be improved for k <= 8 by arguments about the first stages alone (over F_11). In type N it probably can (2k-5), but this does not help the theorem.
3. `test_tableaux.py` [C], 9 s: extrapolated midpoint, implicit Euler and trapezoidal methods, built exactly: order conditions, Lemma 3(a), Lemma 5, Theorems 6 and 9, for columns and rows. Lemmas 5 and 7 on more than 20000 random lower triangular systems modulo 10007 (4010 cases of growth by one, both types).
4. `bounds.py` [C]: the tables; asserts that no bound exceeds the number of stages of a known method (Zhang's table [Q]). At p = 12 and 13 they are equal.

*Update:* the check computed the dimensions of Zhang's methods of orders 12 and 13; they are the ones predicted here (`../../checks/dirk_lower/CHECK.md`). Before the check this was open: the dimensions d_k of an actual DIRK method of order 12 or 13 with 15 or 18 stages. If the methods are right, Theorem 11 forces O,O, (d_6, dh_5) = (5,3) or the reflected count, and d_6 = dh_6 = 5 at order 13. This would be a good test of Lemma E.

## 6. What failed, open questions

- One degree instead of two in Theorem 6: no gain is possible for d_k (see the remark there). The relation CA-AC = A^2 needs two degrees.
- [O] Short proofs of 7, 9, 11 for SDIRK at p = 6, 7, 8; any improvement of Theorem 6 for SDIRK at p >= 10.
- [O] At K = 6 growth by one is not excluded by the rows of one degree alone: S1 and S2 are consistent. Only the lower stages exclude it, and only when d_6 = 5.
- [O] p = 14: 20 or 21; p = 15: 23 or 24. A next step is the analogue of the arguments at orders 8 to 10 for explicit methods (both ends together) in the case of equality.
