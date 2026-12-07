# Cat(8,10) is empty over every field of characteristic 0: a short proof

Date: 2026-12-07. Status: proved by hand, written out in full; checked independently (`realization/checks/order8/CHECK_ORDER8.md`: correct; its corrections are included), Section 1 also by the supervisor. Labels: [P] proved here; [X] computed exactly;
[F] exhaustive over a finite field; [N] numerical, 90 digits; [Q] quoted. The proof in Section 1 uses no computer algebra.

## 1. The proof [P]

K is a field of characteristic 0; J f = int_0^t f; J* f = int_t^1 f; <f> = int_0^1 f (formal, on polynomials), so <(J*f) g> = <f (Jg)>; P_k = polynomials of
degree <= k. *Gram fact:* if f in P_k and <t^i (1-t)^j f h> = 0 for all h in P_k, then f = 0 (the Gram determinant is a positive rational number).

**Data.** A *datum* of size s is (A, C, eta, b): A strictly lower triangular, C = diag(c_1,...,c_s), eta a column with A eta = C eta, b a row, and
b w eta = <w^ 1> for all words w in A, C of length |w| <= 7, where w^ replaces A by J and C by multiplication by t. A tableau in Cat(8,s) is a datum with eta = (1,...,1)^T
(if Cat(8,s) is defined by the nonempty words only, first change b_1 so that b eta = 1; nonempty words vanish at stage 1).

**Theorem 1.** There is no datum of size s <= 10. In particular Cat(8,10) is empty.

Suppose there is one, and let s <= 10 be the smallest size that occurs.

**Step 0 (minimality).** *The columns w eta (all words) span K^s, and the rows b w span the dual space.* Let U be the span of the columns. A and C map U to itself. Let U_r be the
elements of U that vanish on stages 1..r-1. C U_r is in U_r and A U_r is in U_{r+1}. C is diagonalizable, so U_{r+1} has a C-invariant complement in U_r, of dimension at most 1.
In the basis of U formed by these eigenvectors, (A, C, eta, b) restricted to U is a datum of size dim U. So U = K^s. For the rows, pass in the same way to the quotient by {x : b w x = 0 for all w}.

Consequences: eta_1 != 0 (else every w eta vanishes at stage 1), so c_1 = 0 from A eta = C eta; b_s != 0. For r <= s, the spans of the w eta, |w| <= k, restricted to stages 1..r, grow
strictly with k until they are constant, so **(1) the words of length <= r-1 give all of K^r**, and those of length 1..r-1 give all columns that vanish at stage 1.

**Step 1 (spaces and dimensions).** S_k = span of the pairs (w eta, w^ 1), |w| <= k; E_k = its first components; F_k = {x : (x,0) in S_k}.
S'_k = span of the pairs (b w, w* 1), |w| <= k, where w* 1 is the polynomial with <(w* 1) f> = <w^ f> for all f; T_k = its first components; F'_k = {v : (v,0) in S'_k}. Write Y = I - C.
If (v,om) is in S'_k, (x,P) in S_l and k + l <= 7, then **(2) v x = <om P>**. So F'_k kills E_{7-k}, and T_k kills F_{7-k}. Also (x,P) in S_k implies x_1 = P(0) eta_1; so F_k vanishes at stage 1.

*Growth: dim F_k >= k-1 and dim F'_k >= k-1 + [h != 0] for 1 <= k <= 4, where h = bA - bY.* F'_1 = <h>, so it is enough that F_j != F_{j+1} and F'_j != F'_{j+1} for j = 1, 2, 3. If F_j = F_{j+1} =: U, then U is invariant
under A and C and contains AC eta - C^2 eta/2. Let z = C eta, and let C^+ invert the nonzero entries of C; C^+ is a polynomial in C, so it preserves U. Then z - 2C^+A z is in U, C^+A is nilpotent, so z is in U. But bU = 0 and b z = 1/2.
For the rows, the same argument with z = bY and zY - 2zA in F'_2 gives z in U, but U eta = 0 and z eta = 1/2.

*dim E_k >= 2k for k <= 4.* If (0,P) is in S_k then P = tQ, Q in P_{k-1}, and (2) with b C^a, a <= 3, gives <t Q t^a> = 0; so Q = 0. Hence dim E_k = k+1 + dim F_k.

*D(1).* F'_3 kills E_4, so 10 >= s >= dim E_4 + dim F'_3 >= 8 + 2 + [h != 0]. Hence s = 10 and h = 0: **bA = bY**, and at stage s, c_s = 1 (since b_s != 0).

*Reflection.* So (A^T, Y, b^T, eta^T), with the stages in reverse order, is again a datum (with t -> 1-t), and Step 0 and (1) hold for it. Its spaces S_k, E_k, F_k are S'_k, T_k, F'_k. In particular dim T_3 >= 6, and (v,om) in S'_k
has v_s = om(1) b_s. Every statement below has a reflected version.

**Step 2 (the cut 5|6).** dim T_3 >= 6 and dim E_3 >= 6. So there are v != 0 in T_3 supported on stages 1..5, with weight om, and x != 0 in E_3 that vanishes on stages 1..5, with polynomial g.
 om = (1-t) kap and g = t lam with kap, lam in P_2, by the values at stages s and 1. om != 0: otherwise v kills E_4, which is all of K^5 on stages 1..5 by (1). Likewise g != 0.
 vA is supported on stages 1..4, so v x = 0 and vA x = 0, and (2) gives
 **(3) <om g> = 0, <om Jg> = 0.**
 Put M_k = <om t^k> = v C^k eta, k = 1..4.

**Step 3 (rows on a prefix).** Below, rows act on columns that vanish at stage 1 (C^k eta with k >= 1, F_k, and their images under A, C), so we ignore their first entry.
 **(4) A row u on stages 2..r that kills F_r is 0 (1 <= r <= 5).** Induct on r; r = 1 is trivial. uA and u(C-c_r) are on stages 2..r-1 and kill F_{r-1}, so they are 0. Then u C^2 eta = 2 uAC eta = 0, and u C^2 eta = c_r u C eta, so c_r = 0 or u C eta = 0; in both cases
 u C eta = 0 (if c_r = 0 then uC = 0). So u C^k eta = 0 for all k >= 1, and u kills all words of length 1..r. By (1), u = 0.
 Consequently, rows on 2..r that kill F_{r-1} form a space of dimension <= 1, and a nonzero one has a nonzero entry at stage r.

**Step 4 (moments).** *One of the following holds:*
 (i) M_3 = M_4 = 0;  (ii) M_2 = M_3 = 0;  (iii) M_{k+1} = c M_k for k = 1,2,3, with c = c_5.
 *Proof.* Not all of M_2, M_3, M_4 are 0: otherwise <t^2 (1-t) kap h> = 0 for h in P_2, and kap = 0. v kills F_4 by (2), so p := vA and v(C-c_5) are rows on stages 2..4 that kill F_3.
 Since C^{k+1} eta - (k+1) A C^k eta is in F_{k+1}, p C^k eta = M_{k+1}/(k+1) for k = 1,2,3. So p != 0, and by Step 3 p_4 != 0 and v(C-c_5) = th p for some th in K. Therefore
  (5) (k+1-th) M_{k+1} = (k+1) c_5 M_k (k = 1,2,3),  and at stage 4: v_4 (c_4 - c_5) = th p_4.
 Suppose (i) and (ii) fail. Then r := pA, a row on stages 2,3 that kills F_2, is not 0, since r C^k eta = M_{k+2}/((k+1)(k+2)) for k = 1,2. So p(C-c_4) = ph r for some ph in K, which gives
  (6) (k-ph) M_{k+1} = (k+1) c_4 M_k (k = 2,3).
 *Claim: c_4 = c_5.* If M_k != 0 = M_{k+1} for k = 2 or 3, then c_5 = c_4 = 0. Otherwise M_3 M_4 != 0, because (ii) fails. Put X = 3M_2/M_3, Z = 4M_3/M_4. By (5) and (6),
 c_5 X = 3-th, c_5 Z = 4-th, c_4 X = 2-ph, c_4 Z = 3-ph, so c_5 (Z-X) = 1 = c_4 (Z-X). This proves the claim. By the second part of (5), th = 0 (this uses that C is diagonal), and (5) becomes (iii). QED

**Step 5 (conclusion).** Let Q(t) = (t - 1/2)(t^2 - t + 1/7). Up to a factor it is the only cubic orthogonal to P_2 for the weight t(1-t) (with y = 2t-1: weight 1-y^2, Q = y(y^2 - 3/7)/8).
In terms of kap, the three cases say: (i) kap is orthogonal to P_1 for t^3(1-t); (ii) the same for t^2(1-t); (iii) (t-c) kap is orthogonal to P_2 for t(1-t), that is, (t-c) kap is a multiple of Q.
- *In each case deg kap = 2 and kap(1) != 0.* In (iii) this holds because deg Q = 3 and Q(1) != 0. In (i), (ii): if deg kap <= 1, then kap = 0; if kap = (1-t) f, then f in P_1 is orthogonal to P_1 for t^j (1-t)^2, so f = 0.
 By reflection, deg lam = 2 and lam(0) != 0. So g = g_1 t + g_2 t^2 + g_3 t^3 with **g_1 != 0 and g_3 != 0**.
- *(i) and (ii) are impossible.* By (3), 0 = <om Jg> = g_1 M_2/2 + g_2 M_3/3 + g_3 M_4/4. In case (i) this gives M_2 = 0, in case (ii) M_4 = 0; then M_2 = M_3 = M_4 = 0, which was excluded.
- So (iii) holds for om, and by reflection lam also divides Q. In (iii), M_k = c^{k-1} M_1 with c != 0 and M_1 != 0, since M_2, M_3, M_4 are not all 0. So (3) says **g(c) = 0 and int_0^c g = 0**. Write g = g_3 t(t-c)(t-e). Then
 int_0^c t(t-c)(t-e) dt = c^3 (2e-c)/12, so e = c/2.
- So c and c/2 are two different roots of Q. The roots of Q are 1/2 and two numbers with sum 1 and product 1/7. If c = 1/2: Q(1/4) != 0, since 1/16 - 1/4 + 1/7 = -5/112. If c/2 = 1/2: Q(1) != 0.
 Otherwise c + c/2 = 1, c = 2/3, and c * c/2 = 2/9 is not 1/7. This contradiction proves Theorem 1. QED

## 2. The same proof for all even orders, all weights, and without c = A1 [P]

Let q >= 4, m >= 0 integers, l_m(f) = <(1-t)^m f>/m!. Now a datum of *order 2q and index m* is (A, C, eta, b) with A strictly lower triangular, C diagonal, and b w eta = l_m(w^ 1) for |w| <= 2q-1. **A eta = C eta is not assumed.**

**Theorem 2.** Every datum of order 2q >= 8, of any index m, has size s >= 3q-1.

So ceil(3p/2)-1 stages are needed at every even order p >= 8. For p >= 10 and A1 = c this is the bound of the three-halves note; the proof here does not use the degree-five surplus lemma. Theorem 1 is q = 4, m = 0.

**Corollary (Butcher 1985, and for any c).** A datum of order p >= 8 and index 0 has at least p+3 stages. *Proof.* l_m(Jf) = l_{m+1}(f), and bA vanishes at the last stage. So replacing b by bA and deleting the last stage p-8 times gives
a datum of order 8, index p-8 and size s-(p-8). QED

*Changes in the proof.* Suppose s <= 3q-2 is minimal. Step 0 is unchanged except that c_1 = 0 comes later. Rows: b has weight (1-t)^m/m!, and T_k has weights in (1-t)^m P_k. Lengths in (2) must satisfy k + l <= 2q-1.
- *Growth.* Put h = A eta - C eta, h' = (m+1) bA - bY. Then F_1 = <h>, F'_1 = <h'>, and dim F_k >= k-1 + [h != 0], dim F'_k >= k-1 + [h' != 0] for k <= q, by the same argument (for the rows, z = bY and zY - (m+2) zA in F'_2; b C eta = l_m(t) and bY eta = l_m(1-t) are not 0).
- *h = h' = 0.* (a) h != 0 and h' != 0: if (0,P) is in S_q, P is orthogonal to P_{q-1} for (1-t)^m, so these P form a space of dimension <= 1 and dim E_q >= q + dim F_q >= 2q. With dim F'_{q-1} >= q-1, s >= 3q-1.
 (b) h = 0 != h': c_1 = 0, and as in Step 1 dim E_q = q+1 + dim F_q >= 2q, dim F'_{q-1} >= q-1: s >= 3q-1. (c) h' = 0 != h: stage s of h' = 0 gives c_s = 1, so every (v,om) in S'_k with om = (1-t)^m f/m! has v_s = f(1) b_s. If (0,om) is in S'_q, then f = (1-t) f_1 with f_1 in P_{q-1}, and (2) with C^a eta, a <= q-1, gives f_1 = 0. So dim T_q = q+1 + dim F'_q >= 2q.
 T_q kills F_{q-1}, and dim F_{q-1} >= q-1: s >= 3q-1.
- *Cut.* Now dim E_q >= 2q and dim F'_{q-1} >= q-2 give s = 3q-2. Since dim T_{q-1} >= 2q-2 and dim E_{q-1} >= 2q-2, there are v != 0 in T_{q-1} that vanishes on the last 2q-3 stages, so v is on stages 1..q+1, and x != 0 in E_{q-1} that vanishes on stages 1..2q-3.
 **2q-3 >= q+1 exactly when q >= 4.** So v x = vA x = 0, and (3) holds (lengths 2(q-1)+1 = 2q-1). om = (1-t)^{m+1} kap, g = t lam, with kap, lam in P_{q-2} (up to constant factors). om != 0 since E_q is everything on stages 1..q+1 and (q-1)+q = 2q-1; likewise g != 0.
- *Moments.* To treat both sides at once, let A eta = C eta/(mu+1), where the model starts with t^mu (mu = 0 for the columns, mu = m for the reflected datum). For the reflected datum, A, C, eta, b, c_i stand for A^T, I-C, b^T, eta^T, 1-c_{s+1-i}, and M_k for <(1-t)^{m+k} g>/m!; so c = c_{q+1} = c_q there means 1-c_{2q-2} = 1-c_{2q-1}. In type (iii), (t-c_{2q-2}) lam is orthogonal
 to P_{q-2} for the same weight t(1-t)^{m+1}. Then C^{k+1} eta - (mu+k+1) A C^k eta is in F_{k+1}. (4) is unchanged (u C^2 eta = (mu+2) uAC eta). Not all of M_2..M_q are 0, by the Gram fact. Step 4 becomes:
 (i) M_3 = ... = M_q = 0; (ii) M_2 = ... = M_{q-1} = 0; (iii) M_{k+1} = c M_k (1 <= k <= q-1), c = c_{q+1} = c_q. In the proof,
 (5) (mu+k+1-th) M_{k+1} = (mu+k+1) c_{q+1} M_k (1 <= k <= q-1), v_q (c_q - c_{q+1}) = th p_q; (6) (mu+k-ph) M_{k+1} = (mu+k+1) c_q M_k (2 <= k <= q-1).
 If M_k != 0 = M_{k+1} for some k in 2..q-1, then c_q = c_{q+1} = 0. Otherwise M_{q-1} M_q != 0 because (ii) fails, and (5), (6) for k = q-2 and k = q-1 (here q >= 4 is needed) give c_q = c_{q+1} as before. So th = 0.
- *(i), (ii) are impossible.* kap is orthogonal to P_{q-3} for t^3(1-t)^{m+1} or t^2(1-t)^{m+1}, or (t-c) kap is orthogonal to P_{q-2} for t(1-t)^{m+1}. *Gram fact, second form:* the polynomials of degree <= k orthogonal to P_{k-1} for t^i(1-t)^j form a line, and a nonzero one has degree k and no zero at 0 or 1. (Otherwise divide by t or 1-t, or use that the degree is < k, and apply the Gram fact.) Apply it with k = q-2 in (i), (ii) and with k = q-1 to (t-c) kap in (iii): deg kap = q-2 and kap(1) != 0; reflected, deg lam = q-2 and lam(0) != 0; and <om Jg> = sum g_k M_{k+1}/(k+1) = 0 excludes (i) and (ii) for om.
 (For g by reflection: <om Jg> = <(J* om) g> and J*(1-t)^{m+k} = (1-t)^{m+k+1}/(m+k+1).) So (iii) holds for om and for g.
- *(iii) is impossible for q >= 5.* Use the point itself (mu = 0), M_k = c^k. Let p = vA, r = pA, y = rA; they are on stages 2..q, 2..q-1, 2..q-2, and kill F_{q-1}, F_{q-2}, F_{q-3}. Their moments are
 c^{k+1}/(k+1), c^{k+2}/((k+1)(k+2)), c^{k+3}/((k+1)(k+2)(k+3)), so they are not 0. p(C-c_q) is a multiple of r; comparing moments, p(C-c) = -r. r(C-c_{q-1}) = ps y; comparing moments, c(k+1) - c_{q-1}(k+3) = ps c for 1 <= k <= q-3. Two values of k give c_{q-1} = c.
 Then stage q-1 of p(C-c) = -r reads 0 = -r_{q-1}, but r_{q-1} != 0 by Step 3. Contradiction. (This is the nonexistence of q-stage methods of order q >= 5, in moment form.)
- *q = 4.* As in Step 5, c and c/2 are two different roots of the cubic orthogonal to P_2 for t(1-t)^{m+1}, which is Q_m = 24 - 36n t + 12n(n+1) t^2 - n(n+1)(n+2) t^3, n = m+6. With a = 1/c, the roots of the reciprocal cubic are a, 2a, b:
 3a + b = 3n/2, 2a^2 + 3ab = n(n+1)/2, 2a^2 b = n(n+1)(n+2)/24. The resultant is [X]
 Res_c(Q_m(c), 8 Q_m(c/2)) = 13824 (m+6)^3 (m+7)^2 (m+8) (17m^3 - 5m^2 - 680m - 1600).
 Modulo 17 the last factor is -5m^2 - 2, which vanishes only if m^2 = 3 mod 17; 3 is not a square modulo 17. So the resultant is not 0 for any integer m >= 0. QED

The cubic 17n^3 - 5n^2 - 680n - 1600 is the one at which Butcher's Case 0 ends [Q, Butcher 1985, p. 530, read]. I found it from the resultant above before looking at that page. His Case 0 also has c_4 = c_5, c_6 = c_7 equal to two zeros of the same orthogonal cubic Q_m: it is the case (iii) for both om and g.

## 3. What fails for (8,11), (6,7) and (10,14)

- **(8,11).** dim T_3 = 6 gives a row v only on stages 1..6 = q+2. Then vA and v(C-c_6) lie in the space of rows on 2..5 that kill F_3, which is two-dimensional, so they need not be proportional, and Step 4 has no analogue. For the Cooper-Verner method all else holds [X, modulo a 61-bit prime]: D(1), the growth lemma, the
 reflection, a clean cut 6|7, and <om g> = <t om g> = <om Jg> = 0; dim T_3 = 6 and no element of T_3 is supported on 1..5. The moments of v are all nonzero and not geometric, and c_5 != c_6: none of (i)-(iii) holds. (Also, the count does not force D(1) at 11 stages.)
- **(6,7)** is q = 3, s = 3q-2. Both supports have 4 of 7 stages and meet at stage 4, so <om g> != 0 (<om Jg> = 0 still holds), and Step 4 needs k = q-2 >= 2. Both uses of q >= 4 fail, and the method exists.
 (6,6) is already excluded by the count: s >= 3q-2 = 7.
- **(10,14)** is s = 3q-1, one stage more than Theorem 2 excludes. There v is on q+2 = 7 stages, and vA, v(C-c_7) lie in the space R_4(6) of rows on 2..6 that kill F_4, which has dimension 2 instead of 1 (NOTES uses the surplus lemma to get dim F_4 = 3), which is why NOTES needs its Lemmas 4, 5 and Section 6.
 So the two proofs have the same skeleton (count, reflection, middle cut, opening), but this short ending does not carry over.

## 4. Length

| | Length |
|---|---|
| Section 1 | about one and a half pages, no computer algebra; proves what it uses |
| Butcher 1985 [Q] | 20 pages, a sequence of cases starting from Case 0 |
| `writeup/proof/proof.tex` | quotes Butcher for (8,10) (its Theorem "Butcher 1985"); Section 2 above proves the statement quoted there, for every n |

The main savings: the growth lemma applied to rows as well as columns gives D(1) and both dimension counts at once; minimality among data (not tableaux) makes the point and its reflection irreducible together; the relation vAx = 0 removes the sparse cases.

## 5. Tests

- `test_methods.py` (log `test_methods.log`): growth, separation, (4), F'_k E_{p-1-k} = 0, existence of v and x, and (3) where the supports allow it, for Butcher (6,7), Cooper-Verner (8,11), Stepanov (10,15) [X, modulo a prime] and 11 points of Cat(5,6), Cat(6,7), Cat(7,9) [N], and for the reflections when D(1) holds. All assertions pass.
 Step 4 is met nontrivially: the reflections of Cooper-Verner and Stepanov have a row on stages 2..5 that kills F_4, of type (iii).
- `alternatives.c` (log `alternatives.log`): the moment alternatives and (4), from the definitions, for all irreducible data on q+1 stages over F_P with c_2 = 1 and eta_i in {0,1}, for which every prefix of r stages, 3 <= r <= q, has a nonzero row on 2..r killing F_{r-1}. (No case is lost: if u != 0 is on stages 2..r+1 and kills F_r, then uA and u(C-c_{r+1}) are not both 0, by the argument for (4), so stages 2..r carry a nonzero row that kills F_{r-1}.) (o) means M_2 = ... = M_q = 0, which Gram excludes in the proof. [F]

  | q | field | mu | C | (o) | (i) only | (ii) only | (iii) | outside the list |
  |---|---|---|---|---|---|---|---|---|
  | 4 | F_5 | 0 | diagonal | 6 | 48 | 54 | 544 | 0 |
  | 4 | F_7 | 0 | diagonal | 60 | 240 | 300 | 1836 | 0 |
  | 4 | F_7 | 1 | diagonal | 60 | 240 | 300 | 1836 | 0 |
  | 4 | F_5 | 0 | C may have an entry at (5,4) | 96 | 240 | 336 | 544 | 1216 |
  | 4 | F_11 | 0 | diagonal | 504 | 1440 | 1944 | 8440 | 0 |
  | 4 | F_11 | 2 | diagonal | 504 | 1440 | 1944 | 8440 | 0 |
  | 5 | F_7 | 0 | diagonal | 120 | 720 | 840 | 0 | 0 |
  | 5 | F_7 | 1 | diagonal | 120 | 720 | 840 | 0 | 0 |

  The last column must be 0 for diagonal C, and (iii) must be 0 for q = 5. The run with nondiagonal C is the control. A control run for q = 5 was stopped before it finished.
- `check_poly.py` (log `check_poly.log`): for m = 0..6 and all nine pairs of types, om and g computed from their moment conditions never satisfy <om g> = <om Jg> = 0; and the resultant above. [X]

## 6. Remarks

- *Where diagonal C is used:* in Step 0 (eigenbasis), in the growth lemma (C^+), and in Step 4 (c_4 = c_5 implies th = 0). The last one cannot be dropped from this argument: if c_4 = c_5 is kept but th is
 left free on both sides, om and g with <om g> = <t om g> = <om Jg> = 0 exist, in a family of dimension 1 (one component over Q), while th = 0 on both sides gives the unit ideal [X] (`relaxed_step4.py`, Singular over Q, log `relaxed_step4.log`). So, as at (10,14), there may be
 triangular, nondiagonalizable C that satisfy all 128 conditions with 10 stages. I did not construct one.
- *Why the statement is for data.* The reflection of a tableau has eta = b^T, which may have zero entries, so the lemmas are needed in this generality anyway.
- dim F_3 = 2 and T_4 = annihilator of F_3 are true but not needed. <t om g> = 0 also holds and is not needed.
- *Earlier versions of the lemmas.* (4) and the moment alternatives for mu = 0, including the impossibility of (iii) for q >= 5, are in `writeup/proof/proof.tex` (Lemma "weights above the stage count", Propositions "cut relation", "moment supports" and the one before it) and, for five stages, in Lemma "Prefix weights" of the three-halves note. New here are
 the shift mu and the version for data.
- *Characteristic.* The resultant can be replaced by a hand computation (`CHECK_ORDER8.md`, Section 4). When a prime P > m+8 divides 17m^3 - 5m^2 - 680m - 1600, 10-stage tableaux of order 8 and index m exist over F_P; the checker constructed them for (m,P) = (2,79), (3,1613), (4,23).
- *Overlap with `order9/SHARED.md`* (read after the proof was found): its Lemma A shows that, under dim F_j = j-1 and separation through 4, only type (iii) occurs; here (i), (ii) are excluded by <om Jg> = 0 instead. Its Lemma B (no row on six stages kills F_5) is related to the case q = 5 in Section 2. Found independently.

## 7. Failed or abandoned

No failed attempt at order 8: the route of lead 3 worked directly. For general q, I first tried to show that int_0^c t Q(t)/(t-c') dt != 0 for all pairs of roots c, c' of the orthogonal polynomial Q of degree q-1 (an off-diagonal entry of a Lobatto-type collocation matrix). I have no proof of that, and it is not needed, because (iii) is impossible for q >= 5.

## 8. Commands

`python3 test_methods.py`; `python3 check_poly.py`; `python3 relaxed_step4.py`, then `Singular -q relaxed_step4.sing`; `cc -O2 -o alternatives alternatives.c && ./alternatives P mu q relaxed` (q = 4, P = 5, 7: seconds, local; the others on the workstation).
