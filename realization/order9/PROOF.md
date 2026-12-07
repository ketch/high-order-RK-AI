# Cat(9,12) is empty over every field of characteristic 0: a short proof

Date: 2026-12-07. Status: **complete proof by hand [P]; no computer algebra is needed. Checked independently (`realization/checks/order9/CHECK_ORDER9.md`: correct) and by the supervisor; the checker's corrections are included. A fuller exposition is in `writeup/proof/short_proofs.tex`.** The one elimination (end of Step 6) is also
verified exactly over Q by `final_step.py` [X]. Labels: [P] proved here; [X] computed exactly in characteristic 0; [F] exhaustive over a finite field; [N] numerical or modulo a large prime; [Q] quoted.
"(3/2)" means `writeup/three_halves/caterpillar_stage_bound.tex`.

**Theorem.** Let K be a field of characteristic 0. No explicit 12-stage tableau over K with c = A1 satisfies the 256 caterpillar conditions through order 9.

# Part I. Proof

## 0. Notation

<f> = int_0^1 f dt (formal, on polynomials); Jf = int_0^t f; P_k = polynomials of degree <= k; tP_k = t*P_k.

**Datum** (A, C, eta, b) with s stages: A strictly lower triangular, C = diag(c_i), A eta = C eta, eta_1 != 0, and b w eta = <w^ 1> for every word w in A, C of length |w| <= 8, where w^ replaces A by J and
C by multiplication by t. A tableau satisfying the conditions is a datum with eta = 1. Other entries of eta may vanish. Stage 1 of A eta = C eta gives c_1 = 0.
Restricting a datum to the stages up to the last nonzero entry of b gives a datum.

S_k = span{(w eta, w^ 1) : |w| <= k}; E_k = its first components; F_k = {v : (v,0) in S_k}. If (v,P) is in S_k, then (Av,JP) and (Cv,tP) are in S_{k+1}, and v_1 = P(0) eta_1. So F_k vanishes at stage 1, and
A F_k + C F_k is in F_{k+1}. For f in P_k, (f(C)eta, f) is in S_k.

T_k = span{b w : |w| <= k}. A row b w has a *weight* om in P_{|w|}, defined by <om P> = <w^ P> for all polynomials P (A acts on weights by om -> int_t^1 om, C by om -> t om). If v in T_j has weight om, then
 (1) v x = <om P> for (x,P) in S_k, j + k <= 8. In particular T_j kills F_k.

Rows are often considered only at stages 2..r: columns f(C)eta with f(0) = 0, and all F_k, vanish at stage 1. Such a row u has *moments* u C^k eta, k >= 1; if u kills F_k then u x = u P(C)eta for (x,P) in S_k.

*Gram argument:* for the weights t, t(1-t) on [0,1], the Gram matrix of 1,...,t^k has positive rational determinant, so an element of P_k orthogonal to P_k is 0 over K.

## Step 1. The count

**Lemma 1.** A datum has at least 12 stages. If it has exactly 12, then b_12 != 0, dim F_j = j-1 for j = 1,2,3,4, (0,P) in S_4 implies P = 0 ("separation"), dim E_k = k+1+dim F_k for k <= 4, and
the columns w eta span K^12. Then the words of length 1..r-1 span the columns on stages 2..r, for every r <= 12 ("irreducibility").

*Proof.* The lemmas "Separation and strict growth" and "Zhang's count" of (3/2), with p = 9, q = 4, m = 0, use only A eta = C eta (for F_1 = 0), v_1 = P(0)eta_1 with eta_1 != 0, b w eta = <w^ 1>, and b_s != 0 at the last stage. They never divide by an entry of eta, so they hold for data after replacing 1 by eta and c^j by C^j eta (written out in `CHECK_ORDER9.md`, Section 2). They give
separation, the dimension formula, 0 = F_1 < F_2 < F_3 < F_4 (strict), and s >= 12 + dim F_4 - 3 for the last nonzero index s of b. This proves all but the last two sentences.
Let E be the span of all w eta. It is invariant under A and C. Let Fl_r be the columns that vanish on stages 1..r. Since C is diagonalizable on E and preserves E ∩ Fl_r, E has a basis of C-eigenvectors with distinct first
nonzero indices. In this basis, ordered by that index, A is strictly lower triangular, C is diagonal, and the first coordinate of eta is nonzero, so (E, A, C, eta, b) is a datum with dim E stages. So dim E >= 12.
On stages 1..r the words of positive length therefore span {v_1 = 0}; their spans by length start with dimension <= 1 and grow strictly until they are constant, so length r-1 is enough. QED

From now on the datum has 12 stages.

## Step 2. Prefixes

**Lemma 2.** For 2 <= r <= 4, F_r restricts isomorphically to stages 2..r.
*Proof.* dim F_r = r-1, so we show for 1 <= r <= 4 that a row u on stages 2..r killing F_r is 0. Induct on r (r = 1 is empty). With x = c_r, uA and u(C-x) are on stages 2..r-1 (column 1 ignored) and kill F_{r-1}, so they are 0. So u_i = 0
unless c_i = x, and u C^2 eta = 2 u A C eta = 0. If x = 0, then uC = 0; if x != 0, then x^2 u eta = 0 (u taken 0 at stage 1). In both cases all moments of u vanish, so u kills all words of length 1..r, and u = 0 by irreducibility. QED

So, up to factors, there is exactly one row w on stages 2,3 killing F_2, one row p on stages 2,3,4 killing F_3, and one row u on stages 2,...,5 killing F_4; and w_3, p_4, u_5 != 0. None of them has all its
moments (k <= 2, 3, 4 respectively) equal to zero, again by irreducibility.

## Step 3. The first five stages

**Lemma 3.** c_4 = c_5 =: c != 0 and uC = cu. After scaling, u f(C)eta = f(c) for f in tP_3, and p f(C)eta = int_0^c f for f in tP_2.
*Proof.* Let m_k (k <= 4), s_k (k <= 3), w_k (k <= 2) be the moments of u, p, w. As in Lemma 2, uA and u(C-c_5) kill F_3 and are on stages 2..4, and similarly for p. So uA = l1 p, u(C-c_5) = l2 p, pA = n1 w, p(C-c_4) = n2 w, and
 m_{k+1} = (k+1) l1 s_k, m_{k+1} - c_5 m_k = l2 s_k (k = 1,2,3);  s_{k+1} = (k+1) n1 w_k, s_{k+1} - c_4 s_k = n2 w_k (k = 1,2).

(a) *Neither s_1 = s_2 = 0 nor s_2 = s_3 = 0.* For i <= 3 let y_i be C^i eta minus the element of F_3 that agrees with it at stages 2,3. Then (y_i,t^i) is in S_3, y_i vanishes on stages 1,2,3, and p_4 (y_i)_4 = s_i.
Suppose s_j = s_{j+1} = 0. Then C y_j - y_{j+1} and C y_{j+1} - (j+2) A y_{j+1} are in F_4 and vanish on stages 1..4, so they are 0 by Lemma 2. So y_{j+1} = C y_j is supported where c_i != 0, and
y_{j+1} = (j+2) C^+ A y_{j+1}, where C^+ inverts the nonzero entries of C. C^+ A is nilpotent, so y_{j+1} = 0, and (0,t^{j+1}) in S_3 contradicts separation.

(b) By (a), n1 != 0. If l1 = 0, then m_2 = m_3 = m_4 = 0 and l2 (s_1,s_2,s_3) = (-c_5 m_1, 0, 0); so l2 = 0 by (a), m_1 != 0, c_5 = 0, uC = 0 and m_1 = 0, a contradiction. So l1 != 0. With th = l2/l1, th' = n2/n1, for k = 1,2:
 (k+2-th) s_{k+1} = (k+1) c_5 s_k,  (k+1-th') s_{k+1} = (k+1) c_4 s_k.
Suppose c_4 != c_5. The difference is al s_{k+1} = (k+1)(c_5-c_4) s_k with al independent of k. If al = 0 or s_1 = 0, then s_1 = s_2 = 0, against (a). So s_{k+1} = (k+1) ga s_k with ga, s_1, s_2 != 0, and the first relation
reads (k+2-th) ga = c_5 for k = 1 and k = 2, impossible. Hence c_4 = c_5 = c. Stage 4 of u(C-c_5) = l2 p is u_4(c_4-c_5) = l2 p_4, so l2 = 0 and uC = cu. So m_k = c^{k-1} m_1, m_1 != 0. If c = 0, then
m_2 = m_3 = 0 and s_1 = s_2 = 0, against (a). Scale to m_k = c^k; then s_k is proportional to c^{k+1}/(k+1). QED

**Lemma 4.** A row v on stages 2..6 that kills F_5 is 0.
*Proof.* Let z = c_6 and n_k = v C^k eta, k <= 5. vA and v(C-z) are on stages 2..5 and kill F_4, so vA = ka u, v(C-z) = rho u, and for k <= 4: n_{k+1} = (k+1) ka c^k, n_{k+1} - z n_k = rho c^k.
For k = 2, 3: 3 ka c - 2 ka z = rho c = 4 ka c - 3 ka z. So ka (c-z) = 0. If ka != 0, then z = c and rho = ka; but stage 5 gives rho u_5 = v_5 (c_5-c_6) = 0, a contradiction. So ka = rho = 0. Then n_k = 0 for
k >= 2 and z n_1 = 0; if z = 0, then vC = 0 and n_1 = 0 as well. So v kills F_5 and all C^k eta, 1 <= k <= 5, hence all words of length 1..5, and v = 0 by irreducibility. QED

## Step 4. bA = b(I-C)

**Lemma 5.** bA = b(I-C), c_12 = 1, and e_1^T is not in T_3.
*Proof.* If v in T_3 is a multiple of e_1^T, its weight om in P_3 has <om t^k> = 0 for 1 <= k <= 5 by (1), so om = 0 (Gram argument, weight t), v eta = <om> = 0 and v = 0. So e_1^T is not in T_3.
T_3 + K e_1^T kills F_5, and dim F_5 >= 5 by Lemma 4, so dim T_3 <= 12 - 5 - 1 = 6. On the other hand the weights of the rows b C^i, i <= 3, span P_3, and the zero row has only the weight 0 (as just shown). The rows h_1 = bA - b(I-C), h_2 = 2b(I-C)A - b(I-C)^2 and the spaces V_j of (3/2) consist of rows of weight 0,
V_2 is contained in T_3, and dim V_2 >= 2 + [h_1 != 0] by (3/2). So 6 >= dim T_3 >= 4 + 2 + [h_1 != 0]. Hence h_1 = 0. Its last entry is -b_12(1-c_12), so c_12 = 1. QED

**Reflection.** Since bA = b(I-C) and b_12 != 0, the transposed matrices (A^T, I-C, b^T, eta^T), with the stages in reversed order, form a datum: the substitution t -> 1-t turns int_t^1 into J and t into 1-t.
It has 12 stages, so **Lemmas 1-5 hold for it too**. Its space E_k is T_k, with weights as polynomials. By Lemma 3, c_9 = c_8 =: c', c' != 1.

## Step 5. One column and one row

By Lemma 1, dim E_3 = 6. So there is x != 0 in E_3 that vanishes on stages 1..5. Let g in tP_2 be its polynomial. g != 0, since F_3 is injective on stages 2,3. u x = p x = 0 gives g(c) = 0 and int_0^c g = 0, so up to a factor
 g = (th^2)', th = t(t-c).
Reflected: there is v != 0 in T_3 that vanishes on stages 8..12, with weight om = (si^2)', si = (1-t)(t-c').

**v_7 != 0 and x_6 != 0.** If v_7 = 0, then v is on stages 1..6 and kills F_5 (3+5 = 8), so it is a multiple of e_1^T by Lemma 4, against Lemma 5. Reflect for x_6.

**(c_7-c_6) a_76 = 0.** Integration by parts gives tJg - J(tg) = J^2 g, so by (1) (lengths 3+2+3 = 8) v(CA-AC-A^2)x = 0. A^2 x vanishes on stages 1..7, so v A^2 x = 0. v(CA-AC)x = sum of v_i (c_i-c_j) a_ij x_j over
6 <= j < i <= 7, which is (c_7-c_6) v_7 a_76 x_6.

(*If K is an ordered field, the proof ends here:* 0 = v A^2 x = <om J^2 g> = -<si^2 th^2>, because om = (si^2)' and si(1) = 0. This is nonzero: f -> <f^2> is positive definite over every ordered field, because its Gram matrix on 1, t, ..., t^n is rational and positive definite.)

## Step 6. Two quartics

Let pi_3, pi_4 be the monic orthogonal polynomials of degrees 3, 4 for the weight t(1-t). With T = t - 1/2: pi_3 = T^3 - (3/28)T, pi_4 = T^4 - T^2/6 + 1/336. They have no common zero
(pi_4 = 1/336 at T = 0, and -1/294 at T^2 = 3/28).

(2) *If Q_1, Q_2 are monic quartics orthogonal to P_2 for the weight t(1-t), and both vanish at c, then Q_1 = Q_2.* Indeed Q_1 = pi_4 + la pi_3 and Q_1 - Q_2 = mu pi_3. If mu != 0, then pi_3(c) = 0 and so pi_4(c) = 0, a contradiction.

Both cases are preserved by the reflection: stage i becomes 13-i, so a_76 is mapped to itself and c_6 = c_7 = z becomes c_6 = c_7 = 1-z, while (c, c') becomes (1-c', 1-c). So each case may be used for the datum and for its reflection.

**Case a_76 = 0.** Then vA is on stages 1..5 and kills F_4, so vA = ka u at stages 2..5. By (1) and Lemma 3, <si^2 f> = -ka f(c) for f in tP_3. Take f = t(t-c)r, r in P_2:
Q_1 = (t-1)(t-c')^2(t-c) is orthogonal to P_2. Reflected: Q_2 = t(t-c)^2(t-c') is. By (2), (t-1)(t-c') = t(t-c), so c' = 0, c = 1 and Q_1 = t^2(t-1)^2. But <t(1-t) Q_1> = 1/140 != 0, a contradiction.

**Case c_6 = c_7 =: z.** Then v(C-z) is 0 at stages 6, 7 and kills F_4, so v(C-z) = rho u at stages 2..5, and <(t-z) om f> = rho f(c) for f in tP_3. Here om = -4(1-t)(t-c')(t-(1+c')/2), so with f = t(t-c)r, r in P_2:
Q_1 = (t-c)(t-c')(t-z)(t-(1+c')/2) is orthogonal to P_2. Reflected: Q_2 = (t-c)(t-c')(t-z)(t-c/2) is. By (2), c = 1+c'.
Put c' = a, Z = z - 1/2, X = a^2, R = aZ/2. Then pi_4 + la pi_3 = Q_1 = ((T-a)^2 - 1/4)(T - a/2)(T - Z), with la = -(5a/2 + Z). Comparing the coefficients of T^2, of T^0, and of T (times a):
 5R + 2X - 1/4 = -1/6,  R(X - 1/4) = 1/336,  -2XR - (X/2 + 2R)(X - 1/4) = (3/28)(5X/2 + 2R).
Inserting R = (1/12 - 2X)/5 in the other two gives 168X^2 - 49X + 3 = 0 and 231X^2 - 68X + 1 = 0. 168 times the second minus 231 times the first is -105X - 525 = 0, so X = -5; but 168*25 + 49*5 + 3 = 4448 != 0.
This contradiction proves the Theorem. QED

# Part II. Remarks

**The two cases of the plan.** Case N (h_1 != 0) is excluded by Lemma 5, a dimension count that needs only Lemma 4. Case D is Steps 5-6. `order11/SHARED.md`, item 2, excludes case N at (9,12) by a different argument (I read the statement, not the proof).

**What is taken from (3/2):** the separation and growth lemma and Zhang's count (its Section 2). Its Sections 3 and 4 and the redundant-stage lemma of `proof.tex` are not used.

**Where diagonal C is used** (lead 4): the operator C^+ (growth, and (a) in Lemma 3); the eigenbasis in Lemma 1; block support in Lemma 2; stage 4 in Lemma 3 (c_4 = c_5 implies l2 = 0); stage 5 in Lemma 4; the commutator identity and the case c_6 = c_7.
Over an ordered field nothing is needed at stages 6, 7. I did not determine whether relaxed solutions (C triangular) exist at (9,12).

**What fails at 13 stages.** The count leaves one spare dimension. (i) dim F_4 = 3 is no longer forced on both sides: in the five (9,13) methods tested it is 3 on one side and 4 on the other, so Lemmas 3 and 4 apply to one side only. (ii) Lemma 5 gives only
dim T_3 <= 7. (iii) v reaches stage 8, so v and x overlap in three stages and v A^2 x = v_8 a_87 a_76 x_6 need not vanish.

**Consequences for other orders** (details in `SHARED.md`).
- Lemma 3 shows that only type (G) occurs in Lemma 3 of `cat10_theory/NOTES.md`, so parts (a), (b) of its Section 6 are not needed.
- Lemmas 3, 4 give a second proof of the surplus dim F_5 >= 5 of (3/2).
- (8,10): the same lemmas give a proof in a few lines (`SHARED.md`). `order8/` has its own proof of a more general statement.

**Characteristic 0 is needed:** the theorem is false in characteristic 139. There is a 12-stage tableau over the field with 139^2 elements (`checks/order9/tableau_F139sq.txt`); only the last line of Step 6 fails for it.

**Not covered:** the weighted systems Cat_m(9,12), m >= 1 (the reflection needs m = 0), and tableaux with c != A1.

**Length.** Part I has about 2300 words, against about 8700 for `writeup/proof/proof.tex` (`wc`, with markup). The comparison is not like for like: `proof.tex` treats all weights (1-t)^m, proves s >= p+4 for all p >= 9, and is self-contained, while Part I
uses Section 2 of (3/2) (about one page) and covers (9,12) only. With (3/2), which gives s >= 14 at p = 10 and s >= p+4 for p >= 10, it gives s >= p+4 for all p >= 9.

# Part III. Tests

- `final_step.py` (log `final_step.log`) [X]: pi_3, pi_4, 1/140, the two quadratics, and, independently of the hand elimination, a Groebner basis over Q of the three orthogonality conditions for Q_1 with c = 1+c': the unit ideal.
- `test_methods.py` (log `test_methods.log`) [N]: existing methods and their reflections. Lemmas 3, 4 and the formula for g are asserted whenever the hypotheses hold (irreducible, separated through 4, dim F_1..F_4 = 0,1,2,3). This happens in eight data:
  one side of each of five (9,13) methods, both sides of Zhang's (11,17), and the reflection of Stepanov's (10,15). No assertion fails. The inequality behind Lemma 5 (general form, Lemma C of `SHARED.md`) holds at (5,6), (7,9), (9,13), (11,17); it is an equality at (7,9) and at the
  (5,6) point with h_1 != 0, so it does not exclude them. On the (11,17) method, v A^2 x agrees with -<si^2 th^2> to at least 15 digits, with both polynomials normalized by their leading coefficients.
- `openings_test.c` [F]: all six-stage data over F_7 (entries of eta in {0,1}, c_2 = 1) with dim F_2, F_3, F_4 = 1, 2, 3. There are 29700 (log `openings_test_F7.log`), counting eta_i = 0 and eta_i = 1 separately when c_i = 0; 22932 are distinct, in agreement with `checks/cat10/`.
  S_3 is separated on the six stages in 7860 of them, and these are exactly the ones with c_4 = c_5 != 0, uC = cu, u C eta != 0 (Lemma 3); in all 7860, F_5 is onto stages 2..6 (Lemma 4). So over F_7 every opening of sparse type (NOTES, Lemma 3, cases (a1), (a2), (b)) is non-separated, as (a) in Lemma 3 says.
- The lemmas do not exclude existing methods: (5,6), (6,7), (7,9), (8,11) have dim F_4 = 4, outside the hypotheses of Lemmas 3, 4; for the others see above.

Commands (from this directory): `python3 final_step.py`; `python3 test_methods.py`; `cc -O3 -o openings_test openings_test.c && ./openings_test 7`.

# Part IV. Attempts that were replaced

- Case D was first approached with the cut suggested in the plan (row of T_4 on stages 1..5 against column of E_4 on stages 8..12). It gives one equation between c and c' (a Christoffel-Darboux kernel vanishes at (c,c')). The pair T_3, E_3 is stronger because two letters fit in between.
- The sparse types (a1), (a2), (b) of `cat10_theory/NOTES.md` were first followed separately; (a) in Lemma 3 excludes them together.
- Case N was first treated by following the row of T_3 on stages 1..6 through its weight; Lemma 4 and the count replace that.
