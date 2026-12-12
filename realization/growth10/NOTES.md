# Two consecutive steps of growth two are impossible from degree 9 on

Date: 2026-12-08. One AI agent. Not peer reviewed, not formalized.

**Current status (2026-12-12):** (a) The formula 6q-19 / 6q-16 below is superseded: 6q-18 for p = 2q >= 18, and 6q-14 (q even) or 6q-15 (q odd) for p = 2q+1 >= 19 (FINDINGS 163, 164; `../growth12/`), with more from order 32 on (FINDINGS 161, 173, 205); current values in `../../figures/lower_bounds.txt`. (b) The open question (b), d_10 >= 17, is proved in `../growth12/NOTES.md`, Theorem 1 (FINDINGS 163). (c) Section 9: the bound m1 = 7 assumed there is false for functionals (`../growth11/NOTES.md`, Status).

**Checked twice, separately:** `../checks/growth10/CHECK.md` (an agent) and `../../cgpt/growth10-proof-check/README.md` (ChatGPT). The theorem and the bounds are correct, **but two steps written here were wrong or not proved. Both checkers found the same two, and each closed them:**
1. *Lemma 4 (ii), spaces spanned by monomials.* "All later nodes are 0, also the last one" is false for the last node. x <= 4 is true. Two different proofs: CHECK.md, Section 2.1; README of ChatGPT, "Lemmas 3 and 4".
2. *Section 6, deg U <= 8.* Not proved. The additional planes with deg U = 9 have no solution either (two separate exact computations: `planes10.py` and `planes.py` there). CHECK.md, Section 2.2, also has a proof by hand that makes Section 6 unnecessary; it was read and found correct by one more agent.

The places are marked **[corrected]** below. In all statements the tableau has the fewest stages for its order (or is first reduced to a minimal one, see the README of ChatGPT).

**Status.** d_k = dim F_k.
- **Theorem 1 [P], for k = 9 also [X]:** *d_(k+2) >= d_k+5 for every k >= 9 with 2(k+1) <= p*, at every end, over every field of characteristic 0. For k >= 10 the proof is by hand; for k = 9 one subcase needs a small exact computation (Section 6).
- With d_9 >= 14 this gives **d_11 >= 19** (p >= 20), d_12 >= 21, d_13 >= 24, d_14 >= 26, ... This is candidate (a) of the task.
- Before: the same statement for k >= 14 (`../superlinear/step_two/NOTES.md`, Theorem A).
- **Lower bounds that follow [X]** (`count10.py`, Section 8): nothing new up to order 21; **47, 51, 53, 56, 59, 63, 65, 68, 71 at orders 22 to 30** (now 46, 49, 51, 54, 56, 59, 61, 64, 66).
- In formulas: at least 6q-19 stages for p = 2q >= 18 and 6q-16 for p = 2q+1 >= 19, one more if q is odd (equal to the count below up to order 40, smaller later).
- **Open:** d_10 >= 17 (b) and growth >= 3 in every single step from k = 8 or 9 on (c). Section 9 says what is missing for (c).

The first stages are not used, and no faithfulness is assumed. The argument follows the spaces of polynomials that are still to be killed, and shows that little can be left once a row acts as 0.

Labels: [P] proved by hand here; [X] exact over Q; [M] modulo a prime; [N] numerical; [Q] quoted.
[S2] = `../superlinear/step_two/NOTES.md` (checked in `../checks/step_two/CHECK.md`); [G9] = `../growth9/NOTES.md` (checked twice).

## 1. Notation

As in [S2], the triple (A, C, eta) is the method (C = diag(c_i), eta the starting column), or its transposed and reversed form when the rows bw are studied (types II, III there, where C is called D and eta is called z). So the theorem holds at both ends.
J: integral from 0; t: multiplication by t; tJ-Jt = J^2. V_k: polynomials of degree <= k that vanish at 0. P_m: polynomials of degree <= m.
Q_1(W) = W+tW+JW, Q_2(W) = Q_1(Q_1(W)), and so on.
R_k(s): rows on the stages <= s (without stage 1 for the method) orthogonal to F_k. r in R_k acts on f in V_k by r(f) = r f(C)eta. For r in R_(k+1): rA and rC are in R_k, and they act as f -> r(Jf), r(tf).
X(s): the rows of R_k(s) that act as 0 on V_k. U_j(s): the f in V_j killed by R_j(s), that is, the polynomials of the columns of E_j that vanish on the stages <= s (modulo F_j).
Q_1(U_j(s)) is contained in U_(j+1)(s). U_j(n) = 0 for 2j <= p ([S2], "N >= min(k,p-k)").
*Order* of a stage: the largest j such that it is not a pivot of F_j. For fixed k:
- *alpha*: stage of order exactly k; *beta*: of order exactly k+1; *rho*: of order >= k+2. Pivots of F_k change nothing below.
- There are d_(k+1)-d_k stages alpha and d_(k+2)-d_(k+1) stages beta. F_j is *exhausted at s* if all its pivots are <= s.

**Assumption from here on:** d_(k+2) <= d_k+4, k >= 5. By lem:two there are exactly two alpha and two beta.

x(s) = dim U_k(s), b(s) = dim U_(k+1)(s)-dim U_k(s). At the start x = k, b = 1; at the end x = 0. If x > 0 then b >= 1. A stage does one of the following ([S2], Section 1; b = kappa+1 there):

| stage | x | b |
|---|---|---|
| alpha, new | -1 | +1 |
| alpha, old (then X != 0 from here on) | 0 | 0 |
| beta or rho, new | -1 | 0 |
| beta or rho, *down* | 0 | -1 |
| beta or rho, without effect (only if X != 0 already) | 0 | 0 |

Quoted from [S2]:
- **(Q1)** If X(s-1) = 0 and X(s) != 0, then s is an old alpha or a down stage. Before the first alpha R_k(s) = 0. The first stage of R_(k+1) is a beta.
- **(Q2)** X(s) = 0 and one beta <= s: dim R_(k+1)(s) <= 2. If there is a second row rho, with beta-row g, then after scaling rho A = g, rho C = xi rho, gC = xi g-gA.
- **(Q3)** X(s) = 0 and one alpha <= s: dim R_k(s) <= 3. If the rows are alpha, beta, rho, then rho acts as a multiple of f -> f(xi), xi != 0 (Lemma 4, case (a)).
- **(Q4)** If W is a space of polynomials that vanish at 0, W != 0 and dim Q_1(W) = dim W+1, then W = t^dP_m (Lemma 2). While b = 1 and no alpha comes, at most one stage is new.
- **(Q5)** Let no stage in (s1,s2] be alpha or down. Then t acts on U_k(s1)/U_k(s2) = U_(k+1)(s1)/U_(k+1)(s2), and this action is diagonalizable, with the nodes of the new stages as eigenvalues (with multiplicity).
- **(Q6)** For f in R_(k+2)(s), X(s) = 0: fCA = fAC+fA^2, as rows. A is injective on R_(k+1)(s).

## 2. States with b = 2

Let W = U_k(s), W1 = U_(k+1)(s), x = dim W >= 1, dim W1 = x+2, and let the next new stage be beta or rho, with node c. Its row gives a functional f on W1 that is not 0 on W, with

    f(Jw) = 0,  f((t-c)w) = 0  for w in W.                                                             (2.1)

Phi_c(W): the functionals on W1 with (2.1). Afterwards W and W1 are replaced by their intersections with ker f. *Sigma(W)*: the c for which Phi_c(W) contains some f != 0 on W.
Either dim Q_1(W) = x+1, then W = t^dP_(x-1) and Sigma(W) = {0} (JW = tW, so c f = 0 on W); or W1 = Q_1(W). **"Regular" means W1 = Q_1(W).** Then every f != 0 in Phi_c(W) is not 0 on W.

**Lemma 1 [P].** *Let W be regular, x >= 2.* (i) *For c != c', nonzero elements of Phi_c(W) and Phi_c'(W) are linearly independent on W.* (ii) *Sigma(W) has at most two elements, and 0 is one of them; the functional f_0: "coefficient of t^o", o the lowest order in W, is in Phi_0(W).* (iii) *If dim Phi_0(W) = 2, then W is spanned by monomials.*

*Proof.* (i) Let f in Phi_c, f' in Phi_c' with f = la f' on W. Then h = f-la f' kills W and JW, and h(tw) = (c-c')f(w). h != 0, since f, f' would otherwise vanish on W.
So W+JW != W1, dim(W cap JW) = x-1, and W = <p, Jp, ..., J^(x-1)p> (the spaces {w: w, ..., J^iw in W} lose one dimension in each step, since no finite-dimensional space is mapped to itself by J). J^xp is in W1, and the elements of W1 killed by h are <p, ..., J^xp>.
h(tJp) = (c-c')f(Jp) = 0. So tJp is a combination of p, Jp, ..., J^xp. Their orders at 0 are different, and so are their degrees. The order of tJp excludes p and Jp, the degree excludes J^ip for i > 2. So tJp = const J(Jp), Jp is a monomial, W = t^dP_(x-1), and dim Q_1(W) = x+1. Contradiction.
(ii) The functionals on W1 that kill JW form a space of dimension 2. If three nodes occur, f_3 = al f_1+be f_2, and (2.1) gives (c_3-c_1)al f_1+(c_3-c_2)be f_2 = 0 on W, against (i). f_0: JW and tW have orders > o.
(iii) dim(JW+tW) = x, so JW = tW, and w -> (Jw)/t maps W to itself. It multiplies t^i by 1/(i+1), so W is spanned by monomials. QED

**Lemma 2 [P].** *Let W be regular, x >= 3, c in Sigma(W), c != 0, f in Phi_c(W), W' = W cap ker f. Then Sigma(W') is contained in {0,c}.*

*Proof.* Let c' be in Sigma(W'), c' != 0, c, with g on W1 cap ker f, and extend g to W1. Then g(Jw) = la f(w), g((t-c')w) = mu f(w) on W.
By Lemma 1 (ii) and c != 0, Sigma(W) = {0,c}. If la = 0: h = g-mu f/(c-c') is in Phi_c'(W) = 0, so g is 0 on W1 cap ker f, a contradiction. So we may take la = 1, and, after subtracting a multiple of f, mu = 0.
JW cap (t-c')W has dimension >= x-2 >= 1. Take z = Jw = (t-c')z1 in it, w, z1 in W, and y = z1'. Then g(z) = 0, so f(w) = 0. Also Jy = z1 and (t-c')y = w-z1 are in W, and y(0) = 0.
*Case 1: all these y are in W.* f(z1) = f(Jy) = 0, so 0 = f(w) = f(z1)+f((t-c')y) = (c-c')f(y), and f(y) = 0. Then y, Jy, ty are in W'. The y form a space Y of dimension >= x-2 with Q_1(Y) in W', dim W' = x-1. So Y = t^dP_(x-3), W' = t^dP_(x-2) by (Q4), and Sigma(W') = {0}. Contradiction.
*Case 2: some y is not in W, but in W1.* Then W+<y> has dimension x+1 and Q_1(W+<y>) = W1 has dimension x+2. So W+<y> = t^dP_x =: Pi, W1 = t^dP_(x+1), and W is a hyperplane of Pi. This case is done below.
*Case 3: some y is not in W1.* Let W~ = W+<y>. Q_1(W~) = W1+<y> has dimension (x+1)+2, so W~ is regular. The functional that is 0 on W1 and 1 at y is in Phi_c'(W~), and W is its kernel in W~. The degree of y is smaller than the largest degree in W, so W~ is contained in the same V_D.
By downward induction on x (inside V_D) the lemma holds for W~ and c'. So c is in {0,c'}. Contradiction.

*Case 2.* Put F_i = f(t^i), G_i = g(t^i). f is not a multiple of f_0, so om = f(J .) is not 0 on Pi, and W = ker om. So on Pi, i.e. for y = t^i, d <= i <= d+x: f((t-c)y) = ka om(y); and, after subtracting a multiple of f from g, g(Jy) = f(y), g((t-c')y) = mu f(y)+nu om(y):
 (1-ka/(i+1))F_(i+1) = c F_i,  G_(i+1) = (i+1)F_i,  G_(i+1)-c'G_i = mu F_i+nu F_(i+1)/(i+1).
By the first equation F_(i+1) = 0 implies F_i = 0. Let j be the first index with F_j != 0. For i in I = {max(j-1,d+1), ..., d+x} insert F_i = F_(i+1)(i+1-ka)/((i+1)c) and F_(i-1) = F_i(i-ka)/(ic):
 (i+1-ka)[(i+1)-(c'/c)(i-ka)-mu] = nu c.                                                               (2.2)
If j <= d+2, I has x >= 3 elements, the coefficient of i^2 is 0, and c' = c. If j >= d+3: ka = j, and i = j-1 in (2.2) gives nu = 0; then the bracket is 0 for j <= i <= d+x, and c' = c if these are at least two numbers.
Two cases remain. j = d+x+1: om is a multiple of the highest coefficient on Pi, so W = t^dP_(x-1), which is not regular. j = d+x: F_(d+x+1) = c(d+x+1)F_(d+x), W = t^dP_(x-2)+<t^(d+x)-c(d+x)t^(d+x-1)>, f is 0 on the first part and not on the second element, so W' = t^dP_(x-2) and Sigma(W') = {0}. QED

**Lemma 3 [P].** *Consider new stages while b = 2 and no alpha comes. All nodes != 0 that are used at states with x >= 2 are equal.*

*Proof.* Let X != 0 be the first one, c' the next node != 0. Only zeros are used in between. If W (at some state in between, x >= 3) is not regular or is spanned by monomials, all later nodes at states with x >= 2 are 0 (**[corrected]**: this needs the argument of CHECK.md, Section 2.1; it can fail for the last node). So suppose that this does not happen. After the use of X, Sigma is in {0,X} (Lemma 2).
If c' is used directly after X, c' = X. Otherwise the node 0 is used, by a multiple of f_0 (Lemma 1 (iii)). It is used only once (Lemma 4 (i) below, whose proof does not use this lemma). Let W be the state after X, where f_0 is used, and W' = W cap ker f_0, dim W' >= 2.
- *X in Sigma(W), with f_X.* f_X is not a multiple of f_0, so X is in Sigma(W'), if W' is regular, and Sigma(W') = {0,X}.
- *Sigma(W) = {0}.* Suppose c' != 0, X is in Sigma(W'). The proof of Lemma 2 applies with c = 0 up to the three cases (la = 0 is excluded since Phi_c'(W) = 0). Case 1 is the same. Let W_a = W+<y_a> be the state before X was used: y_a is not in W1, and Jy_a, (t-X)y_a are in W1, because the functional of X kills them.
 Case 2: W1 = t^dP_(x+1), (t-X)y_a is in it, X != 0, so y_a is in t^dP_x, which is in W1. Contradiction.
 Case 3: y' not in W1, Jy', (t-c')y' in W. If y_a, y' are independent modulo W1, put W# = W+<y_a,y'>; Q_1(W#) = W1+<y_a,y'> has two dimensions more than W#, and X, c', 0 are in Sigma(W#), against Lemma 1 (ii).
 If y_a is in W1+<y'>: y_a = eta y'+w1 with eta != 0. Put h = 0 on W1, h(y') = 1. Then h((t-X)y_a) = 0 and h((t-c')y') = 0 give, with h(tw1) from tw1 = ty_a-eta ty': h(tw1) = eta(X-c') != 0, so w1 is not in W and W# = W+<y_a,y'> still has dimension x+2, while Q_1(W#) = W1+<y'> has dimension x+3. So W# = t^dP_(x+1), Q_1(W#) = t^dP_(x+2). h kills JW# = t^(d+1)P_(x+1), so h is a multiple of the lowest coefficient, and 0 = h(ty') = c'h(y'). Contradiction. QED

## 3. At most four dimensions are left when b = 2

**Lemma 4 [P].** (i) *Let b = 2 in a part of the sequence without alpha and down stages. If the node 0 is used by two new stages, then at one of them W is spanned by monomials.* (ii) ***If b(s) = 2 and no alpha comes after s, then x(s) <= 4.***

*Proof.* (i) Otherwise both states are regular, and both functionals are multiples of the lowest coefficient (Lemma 1; also for x = 1). Let o1, o2 be the lowest orders in W at the two states, o2 >= o1+1. After the second stage U_(k+1) has only orders > o2. Let u in W (first state) have order o1.
By (Q5) u = v+sum u_la, v in the last U_k, (t-la)u_la in the last U_(k+1). For la != 0 the order of u_la is that of (t-la)u_la, so it is > o2. The order of tu_0 is > o2 >= o1+1, so the order of u_0 is > o1. v has order > o2. So u has order > o1. Contradiction.
(ii) Consider the new stages until W = 0 or until the first down stage. States with x >= 2 use the nodes 0 and X only (Lemmas 1, 3).
*A down stage comes while W != 0.* Then b = 1, W = t^dP_m, at most one more stage is new (Q4), and b stays 1. So m = 0, W = <t^d>, and E = U_(k+1) before the down stage has dimension 3 and contains t^d, t^(d+1). All new stages before had x >= 2.
 The multiplicity of X != 0 in (Q5) is at most dim{e in E: e(X) = 0}-1 = 1, because (t-X)t^d is one of these e and stands for t^d, which is 0 in the quotient. The multiplicity of 0 is at most 3-1 = 2. So x <= 2+1+1 = 4.
*No down stage before W = 0.* E = U_(k+1) at the end has dimension 2, and every multiplicity is at most 2. If some W != 0 is spanned by monomials, all later nodes at states with x >= 2 are 0, and x <= 4 (**[corrected]**: the last node can be different from 0; for this case see CHECK.md, Section 2.1). Otherwise the node 0 is used at most once by (i), and the last new stage (x = 1) may have any node: x <= 1+2+1. QED

*Sharp [M]:* x = 4 occurs for single states (`tail2.cpp`): for example nodes X, 0, X, c with c arbitrary.

**Lemma 5 [P].** ***If b(s) = 2 and F_(k+2) is exhausted at s, then x(s) <= 2.***

*Proof.* Let W = U_k(s), W1 = U_(k+1)(s), x >= 3. The columns with polynomials in W1 that vanish on the stages <= s are unique; A and C act on those of W as J and t; and the column y of w in W satisfies A^2y-CAy+ACy = 0 (it is in F_(k+2) and vanishes on the stages <= s).
*No monomial t^a is in W* ([G9], Lemma 1): for its column y and y' = Cy, Cy' = (a+2)Ay', y' is 0 at nodes 0, so y' = 0, but its polynomial is t^(a+1) and U_(k+1)(n) = 0.
So W is regular, dim Phi_0(W) = 1, and no down stage comes before W is killed (otherwise some t^dP_m is in W).
For a stage i > s let f_i on W1 be the entry at i. Then **f_i((t-c_i)w) = 0 and f_i(Jw) = g(w), g = sum over j < i of a_ij f_j, and g(Jw)+g(tw) = c_i g(w) for all w in W.**   (3.1)
The f_i span W1*, of dimension x+2 >= 5. Let Sigma(W) be {0,X} or {0}; Phi_X(W) = <f_X>. Let psi denote a functional with psi(Jw) = f_X(w), psi(tw) = X psi(w) on W (unique up to multiples of f_X, if it exists).
*Claim: all f_i are in L = <f_0,f_X,psi>.* Let this hold for the stages before i, and let S be the span of their f_j. As long as W is not killed, dim S is the number of new stages, and S is independent on W; S is spanned by some of f_0, f_X, psi, and psi comes after f_X. Let g = al f_0+be f_X+ga psi in S. (3.1) is ga f_X+X(be f_X+ga psi) = c_i(al f_0+be f_X+ga psi) on W.
 ga != 0 gives c_i = X, and then ga = 0. So ga = 0, and g = 0, or g = be f_X with c_i = X, or g = al f_0 with c_i = 0.
 - g = 0: f_i is in Phi_0(W) or Phi_X(W) (or 0).
 - g = be f_X: f_i is be psi up to a multiple of f_X.
 - g = al f_0, al = 1: f_i(tw) = 0, f_i(Jw) = f_0(w). JW+tW has dimension x+1, so G = {w in W: Jw in tW} has dimension x-1. On G f_0(w) = f_i(Jw) = 0, so G is the space of all w of order > o. For w in G, (Jw)/t is in W and has the same order as w, so it is in G. So G is spanned by monomials (as in Lemma 1 (iii)), but W contains none. Contradiction.
So W can be killed only if x = 3 and f_0, f_X, psi are independent on W. Then the same computation applies to all later stages, and the claim holds for all i. But dim L <= 3 < x+2. QED

## 4. At most seven rows before a row acts as 0

**Lemma 6 [P].** *Let X(s) = 0, and let both alpha and both beta be <= s. Then dim R_k(s) <= 7.* If it is 7, the rows have the form (4.3) below, or R_k(s) contains rows that act as f -> f(xi) and f -> (Jf)(xi), xi != 0.

*Proof.* Let M be the last of the four special stages, G = R_(k+1)(M). By (Q2), (Q3) the stages <= M that are not pivots of F_k are the four special ones and e0 <= 1 stage rho; e0 = 1 only if M is a beta.
Let q be the number of rho after M. On Q = R_(k+1)(s)/G, which has dimension q, C is diagonalizable and A is nilpotent with CA-AC = A^2, so **A^2 = 0 and AC = CA on Q** (as in [S2]).

*e0 = 1.* (Q2): rho A = g, rho C = xi rho, gC = xi g-gA. If f in R_(k+2)(s) has fA = rho, then (Q6) gives fCA = xi rho+g = (xi f+rho)A, so fC = xi f+rho. But f(C-xi) is 0 at the last stage of rho, whose node is xi. Contradiction. So {f in R_(k+2)(s): fA in G} has dimension <= 2 (A is injective, dim G = 3) and contains rho. So the kernel of A on Q has dimension <= 1, q <= 2, and dim R_k(s) <= 5+2.
 xi = 0 would give nu_j(rho) = 0 for j >= 2, and g would act as 0. So xi != 0, rho acts as a multiple of f(xi), and g of (Jf)(xi).

*e0 = 0.* dim G = 2, K1 = {f in R_(k+2)(s): fA in G} has dimension <= 2, so q <= 4. Let q >= 3. Then dim K1 = 2 and K1A = G. No g != 0 in G has gA in G (gA = fA with f in K1 would give g = f). So R_k(M) = G+GA, a direct sum, and gC = Y(g)+mu(g)A with linear maps Y, mu: G -> G.
K1 has a basis f1, f2 with f_iC = x_if_i+s_i, f_iA = l_i, s_i in G, l_i a basis of G. (Q6) gives l_iC = x_il_i+(s_i-l_i)A:

    Y(l_i) = x_il_i,   s_i = l_i+mu(l_i),   s_i is 0 at all stages with node x_i.                        (4.1)

Since q >= 3 there is f3 with f3C = x f3+s'', f3A = f1+l'', x = x_1 (eigenvectors on Q, AC = CA; the numbering is chosen so). Write l = l_1, l' = l_2, x' = x_2. (Q6) for f3, separated into G and GA:

    2l+mu(l)+(Y-x)l'' = 0,   s'' = l''+mu(l'').                                                          (4.2)

*x = x':* Y = x, mu(l) = -2l, s_1 = -l, lC = xl-2lA. The last stage of l has node x, but s_1 is not 0 there. Contradiction.
*x != x':* l'' = al+bl'. Put be = b(x'-x). mu(l) = -2l-be l', s_1 = -l-be l'. Let e, e' be the last stages of l, l'.
- e > e': lC-xl = -2lA-be l'A is 0 at e, so c_e = x, but s_1 = -l != 0 at e. Contradiction.
- e = e': c_e = x and c_e = x' in the same way. Contradiction.
- So e < e'. If be = 0, e has the node x and s_1 = -l: contradiction. So b != 0.
 c_e' = x', and with mu(l') = ul'+vl the entry of s_2 at e' gives u = -1.

If q = 4, there is also an f4 with f4A = f2+..., and the same argument with the roles of l, l' exchanged gives e' < e. Contradiction. So q <= 3, dim R_k(s) <= 7. For q = 3, after subtracting a f1 from f3 (a = 0):

    f1A = l, f2A = l', f3A = f1+bl';  f1C = xf1-l-b(x'-x)l',  f2C = x'f2+vl,  f3C = xf3+bvl.   QED       (4.3)

*Seven is reached by functionals* for every large k: v = 0, I_j(x) the j-fold integral up to x (I_0: value): I_3(x)-bI_3(x'), I_2(x'), I_2(x)-bI_2(x'), I_1(x'), I_1(x)-bI_1(x'), I_0(x'), I_0(x).

## 5. Proof of Theorem 1

Let s_X be the first stage with X != 0. k is the number of new stages (x goes from k to 0, as 2k <= p).

| before s_X | number of rows | s_X and later | k is at most |
|---|---|---|---|
| both alpha, both beta | 7 (Lemma 6) | down, b = 2, F_(k+2) exhausted: 2 (Lemma 5) | 9 |
| both alpha, one or no beta | 2+2 (Q2) | down, b = 2: 4 (Lemma 4) | 8 |
| one alpha | 3 (Q3) | old alpha, b = 2: 4 (Lemma 4) | 7 |
| one alpha | 3 (Q3) | down, b = 1: at most 1 (Q4); then alpha, old: at most 1 | 5 |
| one alpha, at most one more row | 2 | down, b = 1: 1; alpha, new: 1; b = 2: 4 | 8 |
| one alpha, two beta | 3 | down, b = 1: 1; alpha, new: 1; then F_(k+2) is exhausted: 2 | 7 |
| one alpha, beta, rho | 3 | down: W = t^dP_m; but all f in W satisfy f(xi) = 0, xi != 0 (Q3): W = 0 | 3 |
| no alpha | 0 | old alpha, b = 1: 1; alpha: 1; b = 2: 4 | 6 |

If X = 0 always, k <= 7. The rows before s_X are independent on V_k, so both alpha are new in the first two lines, and b = 3 before s_X.
So **k <= 9, and k = 9 only if there are seven rows, then a down stage, and then a plane U = U_9(s_X)**. This is excluded in Section 6. QED

Without Section 6 one gets Theorem 1 for k >= 10, completely by hand.

Range: U_(k+1)(n) = 0 is used, so 2(k+1) <= p. lem:two is used for k and k+1 <= p-5, which follows from k >= 9.

## 6. k = 9: seven rows and a plane

U = U_9(s_X), dim U = 2, W1 = U_10(s_X), dim W1 = 4, F_11 exhausted. U contains no monomial, so W1 = Q_1(U).
- **[corrected]** *The next item is not proved: the down stage gives a row of R_9(s_X) that acts as 0, not necessarily a row of R_10(s_X). So deg U = 9 has to be excluded too; see the beginning of this file. The rest of this section treats deg U <= 8.*
- *Degrees.* The down stage gives a row of R_10(s_X) that is 0 on V_9 and not on V_10 (if it were 0 on V_10, then rA and r(C-c) would act as 0 on V_9 and lie in X(s_X-1) = 0, so r = 0). It is a multiple of the coefficient of t^10. It kills W1. So deg W1 <= 9 and **deg U <= 8**.
- *Form of U.* By Lemma 3 (a) of [G9], JU = <z1,z2> with tz1' = az1-g z2, (t-X)z2' = -g'z1, X != 0, 2 <= a < n <= 9, n the degree, gg' = n(n-a). Scale X = 1. **So there are finitely many planes.**
 (z1(xi),z2(xi)) is not 0 for any xi != 0: at a regular point this is clear; at X, if z had order m >= 1, the first equation shows that z1 has order >= m+1 (z1' has order >= m), and then the second one that z2 has order >= m+1.
- *The second form in Lemma 6* and *v = 0 in (4.3)*: R_9(s_X) contains a row that acts as (Jf)(xi), xi != 0. For v = 0, f2C = x'f2, and x' = 0 would make l' = f2A act as 0. So JU vanishes at xi. Contradiction.
- *v != 0.* Scale v = 1. Put F = f3-bf2. (4.3) gives f1 = F(J .) , (T-x)F = b(x-x')f2 with (TF)(y) = F(ty), and with ka = b(x-x') != 0

      F((t-x)(t-x')y) = ka F(J^2y) for y in V_9.                                                          (6.1)

 f1, f2, f3 are in R_11(s_X) and kill U_11(s_X), which contains Q_2(U). So F kills Q_3(U). The seven rows are F, SF, (T-x)F, S^2F, S(T-x)F, S^3F, S^2(T-x)F on V_9, with (SF)(y) = F(Jy). F can be extended to V_12 so that (6.1) holds for y in V_10 (this expresses (4.3) for f1 and f2 at t^10). The rows are independent on V_9 and x != x'.
 **[X]** `seven_rows.py`: for each of the planes (2 <= a < n <= 9) no F, x, x', ka satisfy these conditions (Groebner bases over Q, so this holds over every field of characteristic 0). *Control:* without the independence of the seven rows there are solutions for most planes.
 **[M]** `front7.cpp`, second check in the other direction: all sequences F with (6.1) modulo P = 29, 43, 61 with seven independent rows; U is their common kernel. dim Q_1(U) = 4 occurs, but always with degree 10, never <= 9; dim Q_1(U) = 3 only for monomial planes.

## 7. Tests

- **Lemmas 1 to 4 [M]** (`tail2.cpp`, `logs/tail2.log`). Every state with b = 2 that is killed by one part of the sequence is built backwards from its last space E = U_(k+1) (dimension 2, or 3 with t^d, t^(d+1)): the elements are y = e/(t-c), e in E, with Jy in the space found before. All E of degree <= 6 (P = 11, 13) and <= 7 (P = 11), nodes in F_P.
 The largest x is 4. All nodes except that of the last element are 0 and one other number, as in Lemma 3. This is a test that could fail; x = 4 occurs, so the bound in Lemma 4 cannot be improved.
- **Lemma 6 [M]** (`rows7.cpp`, `logs/rows7.log`): random choices of the rows up to the last special stage, then all extensions (except for a few that were cut off). Only the facts used in the proof are imposed.
 Sequence alpha, alpha, beta, beta: seven rows are reached (20736 times for P = 3, 2822 times for P = 5), eight never. The sequences alpha beta alpha beta, alpha beta beta alpha, and alpha alpha beta rho beta: at most 6, 5 and 6 rows in the samples.
 *Control:* without the injectivity of A eight rows are reached at once. A second control, without fCA = fAC+fA^2, did not finish within the time limit and says nothing.
- **Stored methods [N]** (`states.py`, `logs/states.log`): both ends of the methods of orders 20 to 23. For all k with 2(k+1) <= p, k <= 10, and all stages the statements of Lemmas 4 and 5 hold. Under the hypothesis of Lemma 4 x = 1, 2, 3 occur; under that of Lemma 5 only x = 1.
- **No conflict with known dimensions [N].** Right ends: 5, 7, 9, 11, 14, 18, 23, ... : growth 2, 2 occurs for k = 5, 6 only. At the ends tested here d_(k+2) >= d_k+5 holds also for k = 7, 8, but this is not proved here.

## 8. Lower bounds [X]

`count10.py` is a copy of the count in `../growth9b/count9.py` with the new condition. Two programs for the old conditions and two minimizations agree; without the new condition the stored table is reproduced.

| p | 20 | 21 | 22 | 23 | 24 | 25 | 26 | 27 | 28 | 29 | 30 | 31 | 32 | 33 | 34 | 35 | 36 | 40 | 50 | 60 | 80 | 100 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| now | 41 | 44 | 46 | 49 | 51 | 54 | 56 | 59 | 61 | 64 | 66 | 69 | 72 | 76 | 78 | 81 | 84 | 96 | 129 | 166 | 240 | 328 |
| **with Theorem 1** | 41 | 44 | **47** | **51** | **53** | **56** | **59** | **63** | **65** | **68** | **71** | **75** | **77** | **80** | **83** | **87** | **89** | **101** | **135** | **172** | **246** | **334** |
| only k >= 10 (by hand) | 41 | 44 | 46 | 49 | 52 | 56 | 58 | 61 | 64 | 68 | 70 | 73 | 76 | 80 | 82 | 85 | 88 | 100 | 133 | 170 | 244 | 332 |

Degrees: columns up to q, rows up to q-1 (p = 2q) or q (p = 2q+1), so every pair used has k+2 <= q and 2(k+1) <= p-2.

## 9. Open, and the next step

- **(c), growth at least 3 in every step.** Lemma 4 needs only that no alpha comes later; the number of beta is arbitrary. So after the first row that acts as 0 at most 4 dimensions are left (at most 1+1+4 in the path with b = 1), also for a single step d_(k+1) = d_k+2.
 What is missing is a bound for the number m1 of rows before that, with two alpha and any number of beta. By (Q6) these rows form two chains under A. Seven are possible ([S2], Section 5, `example7.py`). (This section was not checked. That seven is the maximum is an assumption.) **If m1 = 7, then d_(k+1) >= d_k+3 for k >= 12**, and the bounds would be 66, 70, 73, 77, 80 at orders 28 to 32 and 108 at order 40 (`count10.py 9 12`). This is conditional.
- **(b), d_10 >= 17,** needs d_10 > d_9+2 when d_9 = 14, a single step at k = 9. The method here does not reach it, because of the seven rows.
- k = 8 in Theorem 1 would give nothing new for d_10. k = 7 is contained in d_9 >= 14 when d_7 = 9.

## 10. For a checker

1. Section 3, Lemma 5: S independent on W as long as W is not killed (no down stage), and the three cases for g.
2. Section 2, Lemma 2, Case 1 and Case 3 (the induction goes upwards in x inside a fixed V_D), and Lemma 3, Sigma(W) = {0}.
3. Section 4, the entries at e and e'.
4. Section 5: the list of cases. Section 6: deg U <= 8 is essential (the check modulo P shows planes with degree 10).

An error on the way: the first version of `seven_rows.py` did not use x != x' and the independence of the rows, and it found degenerate solutions.

## 11. Programs (laptop, one thread)

    python3 count10.py 9;  python3 count10.py 10                                logs/count10.log
    python3 seven_rows.py 9;  python3 seven_rows.py 9 nodet 6                   logs/seven_rows.log
    clang++ -O2 -std=c++17 tail2.cpp -o tail2    (build outside the repository; also front7, rows7)
    ./tail2 P D MODE  for (11,6,A), (13,6,A), (11,7,A), (13,6,M), (13,6,B), (11,7,B)          logs/tail2.log
    ./front7 29 9;  ./front7 43 9;  ./front7 61 9;  ./front7 43 10                               logs/front7.log
    ./rows7 P TYPES DROP NBASE SEED                                                             logs/rows7.log
    python3 states.py 10 FILES                                                                  logs/states.log
