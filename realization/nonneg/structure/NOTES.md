# Explicit methods with nonnegative coefficients: forced structure and lower bounds

2026-12-08. **Checked independently (`../../checks/nonneg_structure/CHECK.md`): all theorems are correct.** The corrections found there are included below. Not peer reviewed, not formalized. Labels: **[P]** proved here, **[X]** computed exactly, **[N]** numerical, **[Q]** quoted, **[C]** conjecture.

**Current status (2026-12-12):** Theorem 7 (s_+(6) >= 8) was improved to s_+(6) >= 9 (FINDINGS 69, `../order6/`) and then to s_+(6) = 10 (FINDINGS 73, `../order6b/`); so the "open splittings" with s = 8 and 9 at the end of Section 3 cannot occur.

## Summary

| | Statement | Label |
|---|---|---|
| Thm 1 | A stage at distance l from the output has order >= floor((p-1-l)/2) | P |
| Thm 3 | Positivity coefficient: gamma > 0 iff A, b >= 0 and a condition (T) on the zero pattern | P |
| Cor 4 | gamma > 0 implies p <= 5 | P |
| Prop 5 | gamma > 0 does occur at order 5, with 7 stages: exact method, 0.1602 <= gamma < 0.186 (bounds from the check) | P, X |
| Thm 6 | **s_+(5) = 7** | P, with X |
| Thm 7 | s_+(6) >= 8, and s_+(p) >= 2p-4 for p >= 7 | P |
| Thm 8 | **s_+(p) grows like p^3 log p**: lower and upper bounds of this size | P, with Q for zeros of Legendre polynomials |

| order p | 1..4 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|
| general lower bound [Q, LEADS.md] | p | 6 | 7 | 9 | 11 |
| lower bound for s_+(p) | p | **7** | 8 | 10 | 12 |
| upper bound (`../construct/`) | p | 7 [X] | 10 | 14 | 20 |

## 0. Notation

(A,b): explicit method with s stages, A >= 0, b >= 0, classical order p. c = A1, C = diag(c). s_+(p): least s.
*Reductions.* Stages that do not influence the output are removed. If c_j = 0, then a_j = 0, and stage j is merged with stage 1. So c_1 = 0, c_j > 0 for j >= 2, and every stage is reached from the output. "Node" means a value c_j; different stages may share a node.

For a rooted tree tau with k+1 vertices, Phi(tau) is its stage vector (degree k); its polynomial is (k+1) t^k/gamma(tau). E_k: formal combinations of trees of degree <= k. F_k: those with polynomial zero. Products add degrees and A raises the degree by one. The order conditions say: if v is in F_k, g in E_i, k+i+l <= p-1, then b A^l (v*g) = 0; and bA^l f(c) = int_0^1 (1-t)^l/l! f(t) dt for polynomials f of degree <= p-1-l.

Defects used below: z = Ac - c^2/2, y = Az, u = Ac^2 - c^3/3.

*Stage j has order m* if all elements of F_m vanish at j, i.e. the row a_j is a method of order m on [0,c_j]; in particular it is then a positive quadrature formula of degree m-1 on [0,c_j]. Every stage has order >= 1; stage 2 has order exactly 1 (z_2 = -c_2^2/2).
**U_l** = {j >= 2: (bA^l)_j > 0}: stages at the end of a path of length l from the output. dist(j) = least l with j in U_l.
**S1** = stages with z_j != 0 (order exactly 1). **N2** = the other stages except stage 1.

## 1. Structure

**Theorem 1 [P].** *If j is in U_l, then stage j has order >= floor((p-1-l)/2).*
Proof. Let v be in F_k with 2k+l <= p-1. Then b A^l (v*v) = 0, all terms are >= 0, and the weight of j is positive. So v_j = 0. QED

Orders forced at distance 0, 1, 2, ...:

| p | distance 0 | 1 | 2 | 3 | 4 | stages of order 1 (such as stage 2) |
|---|---|---|---|---|---|---|
| 5 | 2 | 1 | | | | b_j = 0 |
| 6 | 2 | 2 | 1 | | | b_j = (bA)_j = 0 |
| 7 | 3 | 2 | 2 | 1 | | also (bA^2)_j = 0 |
| 8 | 3 | 3 | 2 | 2 | 1 | also (bA^3)_j = 0 |

In general an order-m stage has distance >= p-2m-2. Zeros of A: a_ij = 0 whenever i is in U_l and stage j has order < floor((p-2-l)/2).
*Inside a row [P].* If stage j has order m, the same argument for a_j A^l gives order >= floor((m-1-l)/2) for each stage reached from j by a path of length l+1. (This adds something only if m is larger than Theorem 1 requires.)
*Products v*v*g with g >= 0 of positive degree* use up degree and give nothing beyond Theorem 1 at stages with c_j > 0.

**Theorem 2 (one degree more) [P].** *Let v be in F_k, 2k+l = p+r, 0 <= r <= k-1. The signed measure sum_j (bA^l)_j v_j delta_{c_j} annihilates polynomials of degree <= k-1-r. So one of these holds: v = 0 on U_l; or the measure is zero and stages of U_l with the same node have values of v of both signs; or at least k+1-r different nodes of U_l carry nonzero mass, and the signs change at least k-r times in the order of the nodes.*
Proof. Degree count, and a nonzero measure that annihilates degree <= d has at least d+2 atoms and d+1 sign changes. QED
For k = 2: the stages of S1 in U_{p-4} are none, or include two with the same node and opposite signs of z, or have at least three nodes with alternating signs of z. If S1 meets U_{p-3}, it contains both signs of z.

**Lemma A (rows of order >= 3) [P].** *A stage j of order >= 3 uses a stage i with 0 < c_i <= (2/3)c_j.*
Proof. sum_i a_ji c_i (c_i - 2c_j/3) = 0 and sum_i a_ji c_i > 0. QED

**Lemma B [P].** *If every stage of U_0 has order >= 3 (always true for p >= 7), then U_0 and U_1 together have at least p-1 different nodes.*
Proof. h = bA - b(I-C), as a measure on the nodes, annihilates degree <= p-2. By Lemma A the smallest node of U_1 is smaller than all nodes of U_0, so h is positive there. So h != 0 has at least p atoms, at most one of them at 0. QED

*First stages.* Stage 2 is an Euler step. The first stage of N2 uses, besides stage 1, only S1. So it is not in U_l for l <= p-6.

## 2. The positivity coefficient gamma

Definition (Fekete, Ketcheson, Loczi, doi:10.1007/s10915-017-0432-9) [Q, from LEADS.md]: for u_k' = q_k (u_{k-1}-u_k) the method gives sum_i P_i(xi) u_{k-i}, with independent variables xi^j_m >= 0 for stage j and cell m. gamma is the largest delta with all P_i >= 0 on [0,delta]^N.

*Extended graph.* Add a vertex 0 for the output. Edges 0 -> i if b_i != 0 and i -> j if a_ij != 0. A path is (i_0 > ... > i_r) with 0 -> i_0 -> ... -> i_r. Its weight is b_{i0} a_{i0 i1} ... .

**Lemma C (the monomials) [P; compared with the recursion itself in `gamma_check.py`, X].** *The monomials of P_n, n >= 1, correspond one-to-one to the paths cut into consecutive blocks B_0,...,B_n, where B_0,...,B_{n-1} are nonempty and B_n may be empty; the stages of B_m carry the variables of cell k-m. The coefficient is the weight of the path times (-1)^e, e = (sum_{m<n} (|B_m|-1)) + |B_n|.*
Proof. With D_m = diag(xi_m) and R_m = (I + A D_m)^{-1}, the stage equations give P_n = b D_0 R_0 (A D_1 R_1) ... (A D_{n-1} R_{n-1}) R_n 1 (cells k, k-1, ...; use R A D = A D R with R = (I+AD)^{-1}). Expand R = I - AD + ADAD - .... The set of variables determines the stages, hence the path, and the cells. So no two terms give the same monomial. QED
(P_0 = 1 - b D_0 R_0 1 is positive near 0.)

**Lemma D [P].** *gamma > 0 iff in every P_n each monomial that is minimal under inclusion of its variable set has a positive coefficient.* (P_n is multilinear.)
Proof. If a minimal monomial has a negative coefficient, set its variables to delta and all others to 0: only this monomial remains, so P_n < 0. Conversely each negative monomial is at most delta times a minimal one on [0,delta]^N, and there are finitely many. QED

**Theorem 3 [P].** *Let (A,b) be an explicit method, coefficients of any sign, all stages reached from the output. Then gamma > 0 if and only if A >= 0, b >= 0 and*
 **(T)** *for all edges h -> i -> j -> l of the extended graph (h may be the output 0): h -> j or i -> l.*
Proof. *Signs.* If some path has negative weight, put each of its stages in a block of its own, with B_n empty. No proper subset is a monomial of the same P_n, because B_0,...,B_{n-1} must be nonempty. The coefficient is the weight, so gamma = 0. So all paths have positive weight, and since every stage is reached, all coefficients are >= 0.
*(T) is necessary.* Suppose h -> i -> j -> l, but neither h -> j nor i -> l. Take a path through h, i, j that ends at l. Put i and j in one block and every other stage in its own block, with B_n empty. The coefficient is negative. A proper submonomial must omit i or j and nothing else, and neither omission leaves a path. So the monomial is minimal and gamma = 0.
*Sufficient.* Take a monomial with e >= 1. If B_n is not empty, omit the last stage: a prefix of a path is a path. Otherwise some block contains consecutive stages i, j of the path. If j is the last stage, omit it. If not, let h be the predecessor of i (possibly 0) and l the successor of j; by (T) j or i can be omitted. So a monomial with e >= 1 is never minimal, and minimal monomials are positive. QED

**Corollary 4 (order barrier) [P].** *gamma > 0 implies dist(j) <= 1 for all stages, and p <= 5.* Stages that do not influence the output do not matter.
Proof. On a shortest path of length >= 2, 0 -> i_0 -> i_1 -> i_2 violates (T). By Theorem 1 stage 2 has distance >= p-4. QED
*Actual problems [P].* If the nodes c_j are distinct, the variables xi can be prescribed independently with u_k' = q_k(t)(u_{k-1}-u_k), q_k >= 0 continuous. At a point with P_n < 0 the initial values u_{k-n} = 1, others 0, give a negative value, for arbitrarily small (step size) x max q. So for nonconfluent methods gamma = 0 means that no positive step-size restriction of this form guarantees positivity. For confluent methods this argument does not apply to q_k(t), but with q = q(u) the same holds for every method without equal rows of A (proved in the check). So no explicit method of order >= 6 preserves positivity for all these problems under a positive step-size restriction of this form.
This proves again that a negative coefficient implies gamma = 0 (their Theorem 3). RK4 violates (T) at 4 -> 3 -> 2 -> 1, which agrees with their gamma = 0.

**Proposition 5 [P, X]: gamma > 0 is possible at order 5.**
(a) *If b >= 0, b1 = 1 and all a_ij with i > j are positive, then gamma >= 1/(4 rho max c), rho = max(1, max a_lm/a_im over m < l < i)*, provided max c >= 1/4. Direct proof, independent of Theorem 3: let kappa = 2 rho, delta = 1/(4 rho max c), and let W be the set of w >= 0 with w_l <= kappa w_i for l < i. If w is in W and v = A D (w - v), then by induction over the stages 0 <= v_m <= c_m delta kappa w_m <= w_m/2. So w_m - v_m lies between w_m/2 and w_m, and v_l <= 2 rho v_i for l < i: v is in W. The column R1 has entries in [1/2, 1], so it is in W. Since P_n = b D (w - v) with such w, P_n >= 0. P_0 >= 1 - delta >= 0. QED
(b) `order5_example.py` gives a rational 7-stage method of order 5 (all 17 conditions exact) with all a_ij > 0 (smallest 1/200) and b_2 = b_4 = 0, c = (0, 2/5, 1/5, 2/5, 19/25, 22/25, 11/25). By (a), gamma >= 0.0044. Numerically gamma is between 0.15 and 0.2 for this method (no effort to optimize): P_2 < 0 occurs at 0.2; at 0.15 no negative value was found (complete enumeration for n <= 2, descent for n = 3..7) **[N]**.
This method is confluent (c_2 = c_4). With 8 stages all-positive methods with different nodes were found numerically, smallest a_ij about 1e-4 **[N]**.
By Theorem 6, 7 is the least number of stages for gamma > 0 at order 5. So the largest order with gamma > 0 is 5.

## 3. Order 6 and above: counting

**Theorem 7 [P].** *s_+(6) >= 8 and s_+(p) >= 2p-4 for p >= 7.*

*p >= 7.* For l <= p-7 the stages of U_l have order >= 3, so min c(U_{l+1}) <= (2/3) min c(U_l) (Lemma A). Lemma B gives p-1 nodes in U_0 and U_1, and the minima of U_2,...,U_{p-6} are p-7 further nodes. So V = U_0 + ... + U_{p-6} (union) has at least 2p-8 stages. The stages of U_0,...,U_{p-5} have order >= 2, so S1 and the first stage of N2 (Section 1) are outside V.
If |S1| >= 2: s >= 1 + (2p-8) + 1 + 2 = 2p-4.
If S1 = {2}: bA^l z = 0 for l <= p-3, so 2 is not in U_l for l <= p-3. Each stage k of N2 uses one of 2,...,k-1, so 3, 4, 5 are not in U_l for l <= p-4, p-5, p-6. Then 2,...,5 are outside V and s >= 2p-3. QED

*p = 6.* U_0 has at least three nodes (b has degree 5: test t(t-x)^2(t-x')^2). If S1 = {2}, then as above 5 is not in U_0, so s >= 5 + 3 = 8.
Let |S1| >= 2. S1 does not meet U_0 and U_1. The first stage of N2 uses S1, so it is not in U_0, and |N2| >= 4. If |N2| = 4, then U_0 consists of three stages with different nodes, and b(v*g) = 0 for v in F_3 and deg g <= 2 gives v = 0 there: order 3. By Lemma B, U_0 and U_1 have 5 nodes, all in N2, a contradiction. So |N2| >= 5 and s >= 1+5+2 = 8. QED

*What remains at order 6.* [N] (`layers6.py`, with the proved zeros imposed): solutions exist with 3 stages of order 1, two stages of N2 with b_j = 0 and four with b_j > 0 (s = 10). No solution was found with |N2| = 5, for up to 7 stages of order 1 placed first, nor for the tested pattern with |S1| = 2, |N2| = 6. Not all interleavings were tried. **[C]** |N2| >= 6 and s_+(6) = 10. (An earlier version also conjectured |S1| >= 3. This is false: `../construct/methods/s22_p6_chain_rational.txt` has S1 = {2}.) A proof of |N2| >= 6 would give s_+(6) >= 9.
Open splittings (|S1|,|N2|): s = 8: (2,5). s = 9: (3,5), (2,6), (1,7). (With S1 = {2} and s = 8, U_0 = {6,7,8} has order 3, and Lemma B needs 5 nodes in {5,...,8}: impossible.)

## 4. Order 5 needs 7 stages

**Theorem 6 [P, with one-variable inequalities verified exactly].** *s_+(5) = 7.*
Upper bound: Section 2 (stated before, without a tableau, by Fekete, Ketcheson and Loczi 2018; see LEADS.md for the comparison with Ruuth and Spiteri). s >= 6 is known [Q]. Let s = 6. All identities marked (X) below are in `check_order5_lower.py`.

*Setting.* beta = bA; m_k = sum over S1 of beta_j c_j^k. b_j = 0 on S1. The remaining conditions are the quadrature conditions and
 beta z = beta C z = 0, b y = b C y = beta y = 0, b u = b C u = beta u = 0, beta c^k = 1/((k+1)(k+2)), k <= 3.
h = beta - b(I-C) annihilates degree <= 3, so it is zero as a measure or has >= 5 atoms. Positive quadrature of degree 4 needs two nonzero nodes, and with exactly two they are the Radau nodes rho1 = (6-sqrt6)/10 and rho2 = (6+sqrt6)/10 (b_1 = 1/9). With three nonzero nodes n1 < n2 < n3 and positive weights, n1 < rho1 < n2 < rho2 < n3 (standard: the weights are positive iff the nodes interlace the zeros of q). beta needs two nonzero nodes (degree 3). Stage 6 is in N2, b_6 > 0. So |N2| >= 2. Write q(t) = 3-12t+10t^2 (zeros rho1, rho2), K(t) = 1-4t+5t^2.

**4.1 |S1| = 1.** S1 = {2}; beta_2 = (beta A)_2 = 0. Since a_32 > 0: beta_3 = b_3 = 0. So beta_4, beta_5 > 0, hence a_42 = a_52 = 0, a_43 > 0, b_4 = 0. So b lives on {1,5,6} (Radau), u_5 = u_6 = 0, stage 5 uses {1,4}, and c_4 = (2/3)c_5. h has at most 4 locations, so it is zero as a measure. b_6(1-c_6) != 0 must be compensated, so c_4 = c_6 = (2/3)c_5. The Radau nodes do not have this ratio.

**4.2 |S1| = 3.** N2 = {i,6}, Radau nodes x = c_i and c_6. Two nodes: y = u = 0 at i and 6. Row i must use stages of both signs of z, so i >= 4. Let tau = beta_i. Then m_1 = 1/6 - tau x, m_2 = 1/12 - tau x^2, m_3 = 1/20 - tau x^3. On the two coordinates {2,3} the rows that annihilate z form a line, since z_2 != 0.
*i = 4, S1 = {2,3,5}.* The rows a_4 and r = beta_3 a_3 + beta_5 a_5, restricted to {2,3}, are nonnegative and annihilate z, and a_4 != 0 there. So r = psi a_4, psi >= 0. With omega = beta_5 a_54: r c = m_2/2 - omega x = psi x^2/2, r c^2 = m_3/3 - omega x^2 = psi x^3/3. Hence omega x^2 = m_3 - x m_2 = 1/20 - x/12 >= 0, so x = rho1, and m_2/2 >= omega x gives x/24 >= 1/20 - x/12, x >= 2/5 > rho1. Contradiction.
*i = 5, S1 = {2,3,4}.* beta is not zero on S1 (row 5 uses S1). On {2,3}, r = beta_3 a_3 + beta_4 a_4 and beta(C-c_4) annihilate z, with r c = m_2/2 > 0, r c^2 = m_3/3. So they are proportional, and c_4 Delta = m_2 m_3 with Delta = 3m_2^2 - 2m_1m_3; so Delta > 0. If beta_4 = 0, then beta, beta C and r are proportional on {2,3}, so c_2 = c_3 = g, m_3 = g m_2 and m_3/3 = g m_2/2, a contradiction. So let theta = a_54/beta_4. The row a_5 - theta beta on {2,3} also annihilates z, which gives theta Delta = x^2(x m_2 - m_3) = x^2(x/12 - 1/20). theta >= 0 forces x = rho2. Since beta_4 = b_5a_54 + b_6a_64, b_5 theta <= 1. But b_5 x^2(x/12-1/20) = 0.005485 > Delta for all admissible tau: Delta is convex in tau, 0 <= tau <= tau_max where m_1m_3 = m_2^2 (Cauchy-Schwarz), and at the ends it is 1/240 and 0.0017 (X). Contradiction.

**4.3 |S1| = 2, beta = 0 on S1.** N2 = {i < j < 6}. beta_i, beta_j > 0. Stage i uses S1, so b_i = 0. b lives on {1,j,6} (Radau), row j uses {1,i}, u_j = 0, c_i = (2/3)c_j, and the contradiction is the one of 4.1.

**4.4 |S1| = 2, beta != 0 on S1.** S1 = {2,o}. beta z = beta C z = 0 forces c_2 = c_o = g, z_o > 0, beta_2, beta_o > 0. G = beta_2 + beta_o.
*o = 5.* N2 = {3,4,6}. y_3 = a_32z_2 < 0, y_4, y_5 <= 0, beta y = 0: so beta_3 = 0 and beta_4y_4 = 0. If beta_4 = 0, beta has one nonzero node. Otherwise y_4 = 0, a_42 = 0, a_43 > 0, so b_4 = 0 (beta_3 = 0), b is Radau on {1,3,6}, and y_3 = 0, a contradiction.

*Common computation for o = 3, 4.* Let e be the node of the first stage f of N2 (f = 4 if o = 3, f = 3 if o = 4), x = c_5, d = c_6, w = c(c-g) (zero on stage 1, S1), and
 r1 = (1-2g)/12, r2 = (8-15g)/120, r3 = (3-5g)/60, r4 = (2-5g)/120.
(Aw)_f = 0, A5 := (Aw)_5 = a_5f w_f, A6 := (Aw)_6. omega := 0 if o = 3, omega := beta_4a_43 if o = 4. The conditions give
 b_5A5 + b_6A6 = r1, x b_5A5 + d b_6A6 = r2, beta_f w_f + beta_5 w_5 = r1, e beta_f w_f + x beta_5 w_5 = r3, omega w_f + beta_5A5 = r4.
 Let N(a,a') = int t(t-a)(t-a'); b_5 x(x-e)(x-d) = N(e,d) and x N(e,d) = int t^2(t-e)(t-d). Then (X)
 (F) N(e,d)(x-g)(r4 - beta_5A5) = (1-d)(2K(g)e - g)/1440,
 (S) S N(e,d) = -(1-d)q(e)/720, where S = int (1-t)t(t-e)(t-x) = G g(g-e)(g-x).
 Also rho(g) := r2/r1, rho'(g) := r3/r1, beta_5 w_5 (x-e) = r3 - e r1, beta_f w_f (x-e) = x r1 - r3, b_5A5 (d-x) = d r1 - r2,
 and (beta_f - b_5a_5f) w_f = b_6a_6f w_f.
*d = 1 is impossible if e, x, g are different:* h_6 = 0, so h has 4 locations, h = 0 and G = 0.

**4.5 o = 3** (N2 = {4,5,6}, e = c_4, f = 4). From beta z = 0: beta_2u_2+beta_3u_3 = Gg^3/6, beta_3y_3 = -Gg^3/4. So
 beta_4u_4+beta_5u_5 = -Gg^3/6, beta_4y_4+beta_5y_5 = Gg^3/4. (1)
Row 4: (sigma_4 = a_42+a_43) sigma_4 g = e^2/2 and sigma_4 <= e, so **e <= 2g**; u_4 = e^2(3g-2e)/6. For rows k of N2: -sigma_k g^2/2 <= y_k <= sigma_k g^2/2 (since 0 < z_3 <= g^2/2), sigma_k = a_k2+a_k3.

*(I) Three different nodes e, x, d, all b > 0.* u and y on N2 are orthogonal (with weights b) to 1 and c, a one-dimensional space; by (1) y = -(3/2)u on N2, and the signs of u alternate in the order of the nodes or u = 0; u = 0 contradicts (1).
 With M = a_54 e, row 5 (which uses stage 1, S1 and stage 4) gives sigma_5 g = x^2/2 - M, 0 <= M <= x^2/2, and the two bounds for y_5 become
 (Y1) M(3e/2 - g) <= x^2(x-g)/2, (Y2) M(3e-4g) >= x^2(x-2g). From (Y1), x >= min(g, 3e/2).
 *e = g:* A5 = 0, so r4 = 0, g = 2/5, beta_5w_5 = r1 = r3, x = 1, and d r1 = r2 gives d = 1 = x. Contradiction.
 *x = g:* S = 0, so d = 1 by (S) (q(e) = 0 contradicts strict interlacing). b_5A5(1-g) = r1-r2 = r4 = beta_5A5. h = 0 at g: G + beta_5 = b_5(1-g). If r4 != 0, then G = 0. If r4 = 0, then g = 2/5, e = r3/r1 = 1 = d. Contradiction.
 *Otherwise* d != 1 and **e = g/(2K(g))** by (F). e <= 2g means g <= 3/10 or g >= 1/2; so r4 != 0, beta_5 > 0, a_54 > 0. r3 - e r1 = (2-5g)q(g)/(120K) (X), not zero. Signs: w_4 has the sign of 2-5g; x(x-g)(x-e) has the sign of (2-5g)q(g). The first gives (e > g iff 10g^2-8g+1 < 0) g in (0.155, 3/10] or g > 0.6449.
 - *g <= 3/10.* Then e > g, r1 > 0, r3 > e r1, rho(g) < 1, and x > e or x < g. So G > 0 and (S) give (x-d)(d-1)q(e) > 0. A5 > 0 gives (d-rho)/(d-x) > 0. Note e <= 3/5 < rho2, and e > rho1 iff e > 3g/2 iff g > g0 := (2/3)rho1.
   - d < x: then d < rho < 1, so q(e) < 0, e = n2, d = n1, x = n3 > rho2. a_64 >= 0 reads (x-rho)/(x-d) >= (rho'-e)/(x-e) > 0, so x > rho(g). (Y1) with M = Kex(x-g)(x-e)/(q(g) e(e-g)) gives (x-e)F <= x, F = (3T/2-1)/(T(T-1)q(g)), T = e/g. On [g0, 3/10], F > 1 and eF/(F-1) < rho(g) (X). Contradiction.
   - d > x, d < 1: q(e) > 0, e < rho1, e = n1. d > rho. a_64 >= 0: (rho-x)/(d-x) >= (rho'-e)/(x-e), the left side is < 1, so x > rho'(g) > 3/5 (rho'(g) = 3/5 + g/(5-10g)). But x > 2g, so (Y2) needs 3e > 4g and, with M <= x^2/2, x <= 3e/2 < 0.54. Contradiction.
   - d > x, d > 1: q(e) < 0, e = n2, x = n1 < e, so x < g, and x >= min(g, 3e/2) fails.
 - *0.6449 < g, g != rho2* (q(g) = 0 gives beta_5 = 0, r4 = 0). Now e < g, r1 < 0.
   - g < rho2: e in (rho1, 0.6449), e = n2, q(e) < 0, and x > g or x < e. (S) gives (x-d)(d-1) > 0. x > g: x = n3 and d = n1 < 1, so x-d > 0 > d-1, contradiction. x < e: x < min(g, 3e/2), contradiction to (Y1).
   - g > rho2: e < rho1, e = n1, e < x < g, q(e) > 0, and (S) gives (x-d)(d-1) > 0. d < x would need d > 1, but d = n2 < 1. So x = n2, d = n3 < 1. a_64 >= 0: (rho-x)/(d-x) >= (rho'-e)/(x-e) > 0, with d > rho2 > 3/4 > rho. So rho' < x < rho. sigma_5 >= 0 reads g(g-x)(x-e) <= e x q(g)(g-e). For g <= 101/100 the difference of the two sides is concave in x and has the wrong sign at x = rho' and at x = rho (X). For g >= 101/100, d > rho2 gives (rho-x)(x-e) > (rho'-e)(rho2-x), whose quadratic in x has negative discriminant (X). Contradiction.

*(II) b has only two nonzero nodes, rho1 and rho2.* b_6 > 0.
 (F) also holds if b_4 = 0, or if c_4 = c_6 (then b_5 is the Radau weight and the formulas with e = d are valid).
 - *b_4 = 0, e different from x, d:* u_5 = u_6 = y_5 = y_6 = 0; by (1) u_4 < 0, e > 3g/2. The cases e = g, x = g, d = 1 do not occur (e > g; x = g gives S = 0, so q(e) = 0, e = rho_i, not allowed here; d < 1). So e = g/(2K) as in (I), g in (g0, 3/10], x > d as there, x = rho2, and x > rho(g) is needed. rho is increasing and rho(g0) = rho2 (X). Contradiction.
 - *c_4 = c_6, with b_4 >= 0:* y_5 = u_5 = 0, so u_4 < 0 by (1), 3g/2 < e <= 2g. (F) gives 2K(g)e = g with e = rho_i: for rho1, g = (2/3)rho1 or rho2; for rho2, g = (2/3)rho2 or rho1. So e/g is 3/2, < 1, or > 2. Contradiction. (If x = g, then (F) gives the same equation.)
 - *c_4 = c_5:* e r1 = r3, so (e,g) = (rho1,rho2) or (rho2,rho1); e <= 2g leaves the first. If b_4 = 0, then u_4 < 0, but e < g. If b_4 > 0: if b_5 = 0, then u_4 = y_4 = 0, but u_4 > 0; if b_5 > 0, then b_4u_4 + b_5u_5 = 0, so u_5 < 0, but row 5 uses only the nodes x and g > x, so u_5 >= x^3/2 - x^3/3 > 0. Contradiction.
 - *b_5 = 0 or c_5 = c_6, with c_4 the other Radau node:* u_4 = y_4 = 0, e = 3g/2, w_4 > 0, and d r1 = r2 in both cases. e = rho2: g > 2/5, r4 < 0, but beta_5A5 >= 0. e = rho1: g = g0 and d = rho2. S = (1/12-e/6)(rho'(e)-x) with rho'(rho1) = rho2, and G > 0 gives g < x < rho2, so c_5 != c_6. beta_5 > 0 gives x > e, beta_4 >= 0 gives x >= rho'(g0) = 0.69, y_5 = -(3/2)u_5 by (1), and (Y2) gives x <= 3e/2 = 0.54. Contradiction.

**4.6 o = 4** (N2 = {3,5,6}, e = c_3, f = 3). y_3 = -e^2g/4 < 0, u_3 = e^2(3g-2e)/6. With omega = beta_4a_43 >= 0, beta z = 0 gives beta_4a_42 g = Gg^2/2 - omega e >= 0 and
 beta_3u_3+beta_5u_5 = -Gg^3/6 + omega e(g-e), beta_3y_3+beta_5y_5 = (g/2)(Gg^2/2 - omega e) >= 0. (2)
*If (u_3,u_5) and (y_3,y_5) are proportional:* (2) gives **G g^2(g-e) = omega e^2**, so e <= g, and with the inequality 2g/3 <= e <= g. In particular u_3 > 0.
*(I) Three different nodes, all b > 0:* proportional.
 *e = g:* omega = 0, w_3 = 0, and the contradiction is that of 4.5.
 *x = g:* S = 0, d = 1, r3 = e r1. For g < 1/2, e = rho'(g) > 3/5 > g. For g > 1/2, e >= 2g/3 means 20g^2-25g+9 <= 0, impossible (X). (g = 1/2: r1 = 0 != r3.)
 *Otherwise* (F), (S) and G g^2(g-e) = omega e^2 give, for d != 1 and T = e/g, (2T-3)(T-2+8e-10e^2) = 0 (X). So T = 2K(e), **g = e/(2K(e))**, and 2/3 <= T < 1 gives e in (0.155, g0] or e in [(2/3)rho2, 0.6449).
 - *e <= g0:* g <= rho1, e = n1, r1 > 0. beta_3 >= 0 and w_3 < 0: x <= rho'(g) <= rho'(rho1) = rho2. So x = n2, d = n3. A5 <= 0: d <= rho(g) < 1. beta_5 >= 0 gives x > g, so G > 0 means S < 0. But N(e,d) < 0, q(e) > 0, and (S) gives S > 0. Contradiction.
 - *e >= (2/3)rho2:* e = n2, g <= rho2. If x < rho1: row 5 uses only nodes >= e > x, so u_5 >= x^2(e/2-x/3) > 0; but x < e < d and u_3 > 0 force u_5 < 0. If x > rho2: d < rho1, G > 0 gives S < 0, but N(e,d) > 0, q(e) < 0, d < 1 and (S) give S > 0. Contradiction.
*(II) Two nonzero nodes of b.* b_3 > 0 with c_3 different from c_5 and c_6 (or b_5 = 0 and c_3 != c_6) gives y_3 = 0, impossible.
 - *c_3 = c_5, b_3, b_5 > 0:* y_6 = u_6 = 0 and (b_3,b_5) is orthogonal to both pairs, so they are proportional, e <= g, u_3 > 0, u_5 < 0. But row 5 uses only nodes >= x. Contradiction.
 - *Otherwise b_3 = 0, or c_3 = c_6 with c_5 the other node:* u_5 = y_5 = 0. (If b_3 = 0 and c_3 = c_5, also.) (2): beta_3 = 0, omega e = Gg^2/2, e = 2g/3. So a_53 = a_63 = 0, A5 = 0, d r1 = r2, x r1 = r3. x = rho'(g) in {rho1,rho2} gives g = rho2 or rho1, and then rho(g) = 0.68 or 0.92 is not a Radau node. Contradiction.
 - *c_3 = c_6 and b_5 = 0:* then b has one nonzero node. Contradiction. QED

*Cross-checks.* The two families of 4.5 (I) and 4.6 (I), signs ignored, were built exactly: 140 members, all of order 5, all with a negative coefficient **[X]** (`check_order5_families.py`). Formulas of 4.2 (i = 5) agree with 3387 numerically computed members **[N]**. A direct minimization over nonnegative coefficients with 6 stages (1625 starts) always stopped at a largest residual >= 0.0070 **[N]**.

## 5. Large p: s_+(p) is of order p^3 log p

**Lemma E (nodes of positive rows) [P].** *Let stage j have order m >= 2n-1, n >= 2, and x = c_j.*
(a) *Let xi_1 < ... < xi_n be the Gauss-Legendre nodes on [0,1]. For each k < n, row j uses a stage with node in [x xi_k, x xi_{k+1}].*
(b) *Row j uses a stage i with (1-eps)x <= c_i < x, where 1-eps is the largest zero of the orthogonal polynomial of degree n-1 for the weight 1-t on [0,1].*
Proof. Scale to x = 1; the row is a positive measure mu that is exact up to degree 2n-2. (a) f = P_n^2/((t-xi_k)(t-xi_{k+1})) has degree 2n-2 and integral 0 (Gauss formula), and f >= 0 outside the interval. If mu has no atom in the closed interval, all its atoms are among the other n-2 zeros of P_n; then the integral of the square of a polynomial of degree n-2 would vanish. (b) For v < 1-eps there is r of degree n-2 with int (t-v)(1-t)r^2 > 0. This polynomial has degree 2n-2 and is <= 0 outside (v,1). So mu has an atom in (v,1). There are finitely many atoms; let v tend to 1-eps. QED
*Estimates.* Let V = 2n+1 and psi = pi/V. Bruns' inequalities for Legendre zeros [Q, Szego, Orthogonal Polynomials, Section 6.21; from memory, checked numerically for n <= 60, 101, 201]: xi_k lies in (sin^2((k-1/2)psi), sin^2(k psi)). The polynomial in (b) is proportional to (P_{n-1}-P_n)/(1-s) in s = 2t-1; by interlacing its largest zero is at least the second largest zero of P_n. So **eps <= sin^2(2 psi) <= 4 psi^2**.

**Theorem 8, lower bound [P, Q for Bruns].** *For every odd V >= 37 with R = floor(p+3-17V/8) >= 1,*
 **s_+(p) >= R * (V(V-36)/144) * (1/2)log2(V/(8 pi)).**
*With V about 5p/16 this is about 10^{-4} p^3 log2(p/80).*
Proof. A stage at distance <= lambda has order >= 2n-1 if lambda <= p+3-2V (Theorem 1). Below, rows are used at distances <= R + V/8 only, so Lemma E applies.
*Base stages.* x_0 is a stage of U_0, and x_{r+1} is a stage used by x_r with node in [xi_1,xi_2]c(x_r), r+1 < R. Then c(x_{r+1}) <= sin^2(2 psi) c(x_r), dist(x_r) <= r.
*Scales.* For even i >= 0 with 2^{-i-1} >= 4 psi, the angles arcsin sqrt(t) for t in [4^{-i-1},4^{-i}] fill an interval of length >= 2.5 psi, which contains [(k-1/2)psi,(k+1)psi] for some integer k. By (a) x_r uses a stage x_{r,i} with node in [4^{-i-1},4^{-i}]c(x_r). There are at least (1/2)log2(V/(8 pi)) such i.
*Windows.* Let X be the node of x_{r,i}. For integers a with (3a-2)psi >= pi/6 and (3a+1)psi <= pi/3 (at least V/18-2 of them) x_{r,i} uses a stage with node in X[sin^2((3a-1/2)psi), sin^2((3a+1)psi)]. Between consecutive windows there is a gap of at least X*1.5 psi*sin(2 pi/3) >= 1.29 X psi.
*Chains.* From each such stage apply (b) T = floor(V/8) times. The nodes decrease strictly, in total by at most T*4psi^2*(3/4)X <= (3 pi/8) psi X < 1.29 X psi. So chains from different windows are disjoint, each has T+1 >= V/8 stages, and all their nodes are in [X/4, 3X/4].
*Disjointness of scales.* For (r,i) the nodes are in (4^{-i-2}, 4^{-i})c(x_r): disjoint for different even i. They are > 4^{-i-2}c(x_r) >= (2 psi)^2 c(x_r) >= c(x_{r+1}), and everything found from x_{r+1} is below c(x_{r+1}).
The last row used has distance <= (R-1)+2+(T-1) = R+T <= p+3-2V. Multiply: R * (1/2)log2(V/(8 pi)) * (V/18-2)(V/8). QED

| p | 200 | 300 | 500 | 1000 |
|---|---|---|---|---|
| Theorem 8 (`bound_large_p.py`) | 690 | 4152 | 30977 | 378167 |
| 0.236 p^{3/2} (all explicit methods, leading term) | 668 | 1226 | 2639 | 7463 |

**Theorem 8, upper bound [P].** *s_+(p) <= C p^3 log p for p >= 2, with an absolute constant C.*
Proof. *Positive formulas on fine grids.* Let nodes t_i = x sin^2(phi_i/2), 0 = phi_0 < ... < phi_M < pi, with all gaps (including pi - phi_M) <= 1/(2(d+1)). Then there is a nonnegative formula on these nodes, exact on [0,x] for degree d. By Farkas' lemma it suffices that a polynomial f of degree d with f(t_i) >= 0 has integral >= 0. G(phi) = f(x sin^2(phi/2)) sin(phi) is a trigonometric polynomial of degree d+1, int_0^x f = (x/2) int_0^pi G. Comparing each cell with the value at its left end, and using Bernstein's inequality in L^1 (|G| is even), both int G and int |G| differ from the sums by at most (1/2) int |G|. The sums agree because G(phi_i) >= 0. So int G >= 0.
*Grid.* Group Q (Q = 1,...,p-1): stages with nodes in geometric progression with ratio 1+1/(16(Q+1)^2), from Y_Q to Y_{Q+1} = 64(Q+1)^2 Y_Q, where the last group ends with the node 1/(1+1/(16p^2)) and begins at or below 1/(64p^2) (choose Y_1 small enough). Group 1 consists of Euler steps. A stage of group Q >= 2 at x has order Q: it uses stage 1 and all earlier stages of the groups Q-1 and Q, which have order >= Q-1. In the variable phi the gaps are <= 1/(2Q): the first because Y_{Q-1}/x <= 1/(64Q^2), the others because the gap between t and t(1+kappa) <= x is at most 2 sqrt(kappa). The output is a formula of degree p-1 on group p-1. Group Q has O(Q^2 log(Q+1)) stages. QED

So s_+(p) lies between two positive multiples of p^3 log p for large p. The constants are far apart.

## 6. Fewer sign conditions, and the SSP barrier

- **Only b >= 0 [P].** Theorem 1 survives for l = 0 only: stages with b_j > 0 have order >= floor((p-1)/2), so b_2 = 0 for p >= 5. Nothing is forced on A. Growth p^{3/2}: by `../../nonlinear/PROOF.md` [Q] dense output of order p-1 costs at most (2 sqrt2/3)p^{3/2} + O(p) stages; evaluating f at its values at the ceil(p/2) Gauss nodes gives an output with positive weights, of order p. At order 5 Butcher's 6-stage method has b >= 0 and c >= 0 (order verified [X]), so there the minimum is 6, as without sign conditions.
- **b >= 0 and c >= 0.** Same structure as for b >= 0. Whether the dense-output construction can always be done with c >= 0 was not checked.
- **Only A >= 0 [P].** Extrapolated Euler steps (k steps of size 1/k, k = 1..p) have A >= 0, weights b of both signs, and p(p-1)/2+1 stages. So the growth p^3 log p needs b >= 0 and A >= 0 together. Lemma E still holds for each row of given order, but no order is forced.
- **SSP.** A positive SSP coefficient (radius of absolute monotonicity) requires, after reduction, A >= 0, b > 0 and that the zero patterns satisfy Inc(A^2) <= Inc(A), Inc(bA) <= Inc(b) (Kraaijevanger 1991, doi:10.1007/BF01933264) [Q, from memory and LEADS.md; paper not read]. Then all distances are 0, and Theorem 1 (distance of stage 2 >= p-4) gives p <= 4. Three levels, by the distance from the output: SSP needs distance 0 (p <= 4); gamma > 0 needs distance <= 1 and (T) (p <= 5); nonnegativity alone allows every order.

## 7. Files

| File | Content |
|---|---|
| `order5_example.py` | exact 7-stage method of order 5 with all a_ij > 0 |
| `gamma_check.py` | Theorem 3 against the polynomials P_n; size of gamma for the example |
| `check_order5_lower.py`, `check_order5_families.py` | identities and inequalities of Section 4; the two families |
| `check_structure.py` | Theorem 1, Lemmas A, B, E on RK4, Heun, the example, and the recursive construction at orders 5, 6, 7 (37, 116, 289 stages, exact) |
| `bound_large_p.py` | bound of Theorem 8, numerical check of the zero estimates |
| `nnsolve.py`, `layers6.py` | numerical feasibility with prescribed zeros (order 6) |
| `tmp/` | scratch |

Each script runs with `python3 <name>` in this directory; `layers6.py` takes seconds and patterns, e.g. `python3 layers6.py 12 111aa0000`.
