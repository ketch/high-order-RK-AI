# General lemmas from the (9,12) work, for use at other orders

2026-12-07. Labels: [P] proved here (by hand; not yet checked by anyone else when this was written; corrected 2026-12-11: this file and `PROOF.md` were checked in `../checks/order9/CHECK_ORDER9.md`, FINDINGS 40). Notation of `cat10_theory/NOTES.md`,
Sections 0 and 3: datum (A, C, eta), S_k, E_k, F_k, separated, irreducible; C^+ inverts the nonzero entries of C.
Rows "on stages 2..r" ignore column 1. "Functional of u": f -> u f(C) eta on polynomials with f(0) = 0.
tP_k = polynomials of degree <= k+1 that vanish at 0.

**Lemma A (opening) [P].** Let the datum be irreducible, separated through 4, with dim F_j = j-1 for j <= 4. Then
- c_4 = c_5 =: c, c != 0;
- the rows on stages 2..5 that kill F_4 are the multiples of one row u, with u_5 != 0, uC = cu, and functional f -> f(c) on tP_3;
- the rows on stages 2..4 that kill F_3 are the multiples of one row p, with p_4 != 0 and functional f -> int_0^c f on tP_2
  (u and p suitably scaled).

So only case (G) of Lemma 3 of NOTES occurs. **At (10,14) the cases G2-G5 and X2-X5, that is, parts (a) and (b) of Section 6 of NOTES, are not needed.**

*Proof.* Let w be the row on stages 2,3 that kills F_2, and let m_k (k<=4), s_k (k<=3), w_k (k<=2) be the moments of u, p, w. As in NOTES, Section 4
(u_5, p_4, w_3 != 0, no moment vector is 0):
uA = l1 p, u(C-c_5) = l2 p, pA = n1 w, p(C-c_4) = n2 w;
m_{k+1} = (k+1) l1 s_k, m_{k+1} - c_5 m_k = l2 s_k (k<=3); s_{k+1} = (k+1) n1 w_k, s_{k+1} - c_4 s_k = n2 w_k (k<=2).

(*) *Neither s_1 = s_2 = 0 nor s_2 = s_3 = 0.* Let y_i = C^i eta minus the element of F_3 with the same entries at stages 2,3 (i <= 3). Then (y_i, t^i) is in S_3,
y_i vanishes on stages 1,2,3, and p_4 (y_i)_4 = s_i. Suppose s_j = s_{j+1} = 0, j = 1 or 2. Then C y_j - y_{j+1} and C y_{j+1} - (j+2) A y_{j+1} are in F_4 and vanish on stages 1..4,
so they are 0 (F_4 restricts isomorphically to stages 2..4). So y_{j+1} = C y_j is supported where c != 0, and y_{j+1} = (j+2) C^+ A y_{j+1}. C^+A is nilpotent, so y_{j+1} = 0,
and (0,t^{j+1}) is in S_3: not separated.

n1 != 0 by (*). l1 != 0: otherwise m = (m_1,0,0,0) and l2 s = -c_5 (m_1,0,0), so l2 = 0 by (*), c_5 = 0, uC = 0, m_1 = 0, a contradiction. With th = l2/l1, th' = n2/n1:
 (E) (k+2-th) s_{k+1} = (k+1) c_5 s_k,  (E') (k+1-th') s_{k+1} = (k+1) c_4 s_k,  k = 1,2.
Suppose c_4 != c_5. Subtracting, al s_{k+1} = (k+1) be s_k with be = c_5 - c_4 != 0. If al = 0, or if s_1 = 0, then s_1 = s_2 = 0, against (*). So s_1,s_2,s_3 != 0 and
s_{k+1} = (k+1) ga s_k, ga != 0; then (E) says (k+2-th) ga = c_5 for k = 1,2, impossible. Hence c_4 = c_5 = c. Stage 4 of u(C-c_5) = l2 p reads
u_4(c_4-c_5) = l2 p_4, so l2 = 0 and uC = cu: here C diagonal is used. So m_k = c^{k-1} m_1 with m_1 != 0. c = 0 would give m_2 = m_3 = 0, so s_1 = s_2 = 0.
Scale m_k = c^k; then s_k is proportional to c^{k+1}/(k+1). QED

**Lemma B (no row on six stages kills F_5) [P].** Under the hypotheses of Lemma A (irreducible through stage 6), a row on stages 2..6 that kills F_5 is 0. So F_5 restricts
onto K^5 at stages 2..6, and dim F_5 >= 5.

*Proof.* Let v be such a row, z = c_6, n_k = v C^k eta (k <= 5). vA and v(C-z) live on stages 2..5 and kill F_4, so vA = ka u, v(C-z) = rho u. For k <= 4:
n_{k+1} = (k+1) ka c^k and n_{k+1} - z n_k = rho c^k. For k = 2,3 this gives 3 ka c - 2 ka z = rho c = 4 ka c - 3 ka z, so ka(c-z) = 0.
If ka != 0: z = c, rho = ka, but stage 5 gives rho u_5 = v_5(c_5-c_6) = 0, a contradiction (diagonal C again). So ka = rho = 0: n_k = 0 for k >= 2 and z n_1 = 0.
If z = 0 then vC = 0 and n_1 = 0 too. So v kills F_5 and all C^k eta, 1 <= k <= 5, hence all words of length 1..5, which span the columns on stages 2..6. v = 0. QED

*Consequence:* a second proof of the surplus dim F_5 >= 5 of the three-halves note, without its lemma on abscissae: if dim F_4 >= 4 use strict growth, if dim F_4 = 3 use Lemma B.

**Lemma C (h_1 = 0) [P].** Let p = 2q+1, b w eta exact for |w| <= 2q, T_k = span{b w : |w| <= k}. If j + k = 2q, k > j, then T_j kills F_k, e_1^T is not in T_j, and dim T_j >= 2j + [h_1 != 0], so
 **dim F_k <= s - 1 - 2j - [h_1 != 0].**
*Proof.* Let v in T_j have weight om (degree <= j), so v x = <om P> for (x,P) in S_k. If v is in K e_1^T, then <om t^i> = 0 for 1 <= i <= j+1 <= k,
so om in P_j is orthogonal to P_j for the weight t. The Gram matrix is nonsingular, so om = 0, v eta = <om> = 0 and v = 0. Weights of T_j fill P_j (rows bC^i), the rows of weight 0 contain V_{j-1}, of dimension >= j-1+[h_1 != 0]. QED
- (9,12): j = 3, k = 5: dim F_5 <= 5 - [h_1 != 0], and dim F_5 >= 5. So h_1 = 0. **Case N is closed at (9,12).**
- (11,16): j = 4, k = 6: dim F_6 <= 7 - [h_1 != 0]. So h_1 = 0 follows as soon as dim F_6 >= 7 is shown. (Strict growth gives only dim F_6 >= 6. I have not tried to prove 7.)

**Lemma D (the element of E_3) [P].** Under the hypotheses of Lemma A there is x != 0 in E_3 that vanishes on stages 1..5 (dim E_3 = 6). Its polynomial is, up to a factor, the derivative of t^2(t-c)^2,
since p x = u x = 0 and these are the functionals int_0^c and evaluation at c. (It is not 0 because F_3 is injective on stages 2,3.) Reflected version, when h_1 = 0 and the reflection has the same dimensions: the row v in T_3 that vanishes on
the last five stages has weight the derivative of (1-t)^2(t-c')^2, c' = c_{s-3} = c_{s-4}. So v A A x, whenever the supports make it 0 and 8 <= p-1, gives
int_0^1 t^2(1-t)^2(t-c)^2(t-c')^2 dt = 0, impossible over an ordered field.

**Irreducibility for free.** If a stage count is proved for data with output row (not only for tableaux), then a datum with the minimal number of stages is irreducible: restrict to the span of all w eta, in a basis of
C-eigenvectors with distinct first indices. The same holds for the reflected datum, so Section 2.4 of NOTES and the eigenbasis in Section 2.3 become unnecessary. The count in 2.3 is still needed: equality at (10,14) gives dim F'_5 = 5 for the reflected datum, so dim T_5 = 11, and T_5 kills F_4, so dim F_4 <= 3.

**(8,10) in a few lines [P]** (m = 0 only; `order8/` proves more). Data with |w| <= 7. The count gives s >= 10; at s = 10: h_1 = 0, dim F_j = j-1 (j <= 4), irreducible, and the same for the reflection. So Lemmas A and D hold on both sides, with c = c_4 = c_5 and
c' = c_7 = c_6. The row v in T_3 that vanishes on the last five stages is on stages 1..5 and kills F_4 (3+4 = 7), so v = ka u at stages 2..5 and its weight (1-t)(t-c')(t-(1+c')/2) acts on tP_3 as a multiple of evaluation at c. With f = t(t-c)r, r in P_2:
(t-c)(t-c')(t-(1+c')/2) is orthogonal to P_2 for the weight t(1-t), so it is pi_3 = T^3 - (3/28)T, T = t-1/2. Reflected: (t-c)(t-c')(t-c/2) = pi_3. So c = 1+c'; with c' = a the zeros in T are a+1/2, a-1/2, a/2, their sum is 0, so a = 0 and
pi_3 = T^3 - T/4, a contradiction.

**Tests.** `test_methods.py` [N]; `openings_test.c` [F], exhaustive over F_7 for Lemmas A and B; see `PROOF.md`, Part III. The complete proof for (9,12) is in `PROOF.md`.
