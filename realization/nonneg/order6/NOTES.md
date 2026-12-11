# Order 6: how many stages does a nonnegative explicit method need?

2026-12-08. Checked independently: `../../checks/nonneg_order6/CHECK.md` confirms s_+(6) >= 9 and Proposition 11, and argues further that four of the six remaining patterns (I, IIa, IIb, IIc) are impossible (that part has not been checked by anyone else). Labels: **[P]** proved here by hand, **[I]** proved here with inequalities verified by computer in interval arithmetic with outward rounding, **[X]** computed exactly, **[N]** numerical, **[Q]** quoted, **[C]** conjecture.

**Update 2026-12-11:** superseded: s_+(6) = 10 is proved; all six patterns of Proposition 11 are excluded in `../order6b/`, checked in `../../checks/nonneg_order6b/CHECK.md` (FINDINGS 73). The statements below that s_+(6) is 9 or 10, that s_+(6) = 10 is not proved and that (C) is open are the state before that.

| | Statement | Label |
|---|---|---|
| Thm 8 | The stages at distance 0 and 1 from the output, without stage 1, are at least six: abs(W) >= 6 | I |
| Cor 9 | **s_+(6) >= 9**, so s_+(6) is 9 or 10 | I, upper bound Q |
| Prop 11 | A method with 9 stages must have one of six zero patterns (Section 5) | I |
| | No method with 9 stages was found in these patterns | N |
| | s_+(6) = 10 | **C, not proved** |

Known before: 8 <= s_+(6) <= 10 [Q, `../structure/` Theorem 7 (checked), `../construct/` Theorem 5]. Nothing here assumes abs(S1) >= 3 (that part of an earlier conjecture is false, see `../../checks/nonneg_structure/CHECK.md`).

## 1. Notation

Explicit method (A,b), A >= 0, b >= 0, order 6, reduced: c_1 = 0, c_j > 0 for j >= 2, all stages reached from the output.
beta = bA, gamma = bA^2, beta' = bCA (C = diag c). U_0 = {j >= 2: b_j > 0}, U_1 = {j >= 2: beta_j > 0}.
Defects z = Ac - c^2/2, y = Az, u = Ac^2 - c^3/3, v = Ac^3 - c^4/4.
**S1** = stages with z != 0, **N2** = the other stages >= 2. **W** = U_0 + U_1 (union), **R** = W \ U_0.
b = beta = 0 on S1 [Q, Theorem 1 of `../structure/`], so z = 0 on W. Rows of U_0 use only stage 1 and U_1. So y = 0 on U_0.
Conditions used (all are combinations of order conditions with at most 6 vertices):
- b c^k = 1/(k+1), k <= 5; beta c^k = 1/((k+1)(k+2)), k <= 4;
- b C^j u = b C^j y = 0, j <= 2; b C^j v = 0, j <= 1; beta C^j u = beta C^j y = 0, j <= 1; beta v = 0; beta' u = beta' y = 0;
- gamma z = gamma C z = 0, gamma u = gamma y = 0.

h = beta - b(I-C), as a measure on the nodes, annihilates polynomials of degree <= 4. So h = 0 or h has at least 6 atoms; with exactly the atoms 0, n_1, ..., n_5 it is kappa times the divided difference, with alternating signs.

## 2. Reduction

**Lemma 1 [P].** *The first stage of W is in R. So R is not empty.* (In U_0 it would use stage 1 only, and (Ac)_j = 0.)

**Lemma 2 [P].** *U_0 has at least three different nodes. If it consists of three stages, then u = 0 on U_0, W has at least five different nodes, and the smallest node of W is at most 2/3 of the smallest node of U_0.*
(b C^j u = 0 for j <= 2; then Lemmas A and B of `../structure/`.)

**Theorem 3 (reduction) [P].** *Suppose |W| >= 6 for every method. Then s_+(6) >= 9, and a method with 9 stages has S1 = {2,o} and W = N2 with six stages, c_2 = c_o = g, z_o > 0, gamma_2, gamma_o > 0.*
Proof. s >= 1 + |S1| + |W| >= 8.
If S1 = {2}: bA^l z = 0 for l <= 3, so stage 2 is not in U_0,...,U_3. Stage 3 uses 2, so it is not in U_0, U_1, U_2; stage 4 uses 2 or 3, so it is not in U_0, U_1. So W is in {5,...,s} and s >= 10.
If |S1| >= 3, s >= 10. If |S1| = 2 and s <= 9, then |N2| <= 6, so W = N2 has six stages and s = 9. The first stage f of N2 uses S1. It is in W, and not in U_0 (its row would meet U_1 in S1), so it is in U_1 and gamma is not zero on S1. gamma z = gamma C z = 0 with z_2 < 0 then gives z_o > 0, both gammas positive and c_2 = c_o. QED

**Lemma 4 [P].** *In the situation of Theorem 3, y is not zero on W.*
Proof. Suppose y = 0 on W. y_f = 0 and z_2 != 0 show that f uses both stages of S1, so o = 3. Then gamma y = gamma_3 a_32 z_2 = 0. But z_3 > 0 requires a_32 > 0. Contradiction. QED

**Corollary 5 [P].** *In the situation of Theorem 3 one of the following holds.*
(i) *|U_0| = 4, and the two stages of R have the same node.*
(ii) *|U_0| = 3, and the three stages of R have exactly two different nodes.*
(iii) *|U_0| = 3, and the three stages of R have three different nodes; beta_i y_i on R is a nonzero multiple of the divided difference on these nodes, and so is beta_i u_i or it is zero.*
Proof. beta y = beta C y = 0, y = 0 on U_0, beta > 0 on R, y != 0 on R. So |R| >= 2, and for |R| = 2 the nodes agree. For |R| = 3 the nodes of R are not all equal, since W has at least five nodes. In (iii) u = 0 on U_0. QED

So s_+(6) = 10 follows from three statements:
- **(A)** |U_0| = 3 and R on exactly two nodes is impossible. (Contains |W| = 5 with |U_0| = 3, and (ii).)
- **(B)** |U_0| = 4 and R on one node is impossible. (Contains |W| = 5 with |U_0| = 4, and (i).)
- **(C)** (iii) is impossible for |S1| = 2.

(A) and (B) are proved in Sections 3 and 4. (C) is **open**; Section 5 reduces it.
(A) and (B) give |W| >= 6: |U_0| >= 3 and |R| >= 1; |U_0| = 3 needs two nodes in R; so |W| <= 5 leaves exactly |U_0| = 3, |R| = 2 and |U_0| = 4, |R| = 1.

## 3. Three stages with b > 0: case (A)

*Mean and variance.* For a row i in W and the stages k >= 2 it uses, the numbers a_ik c_k/(Ac)_i are the weights of a probability measure on nodes; (Ac)_i = c_i^2/2. Let E_i be its mean, Var_i its variance, E_i[t^2] its second moment. Then
 u_i = (c_i^2/2)(E_i - 2c_i/3), v_i = (c_i^2/2)(E_i[t^2] - c_i^2/2), and sum_k a_ik <= c_i gives c_i <= 2E_i (Jensen).
So u_i = 0 means E_i = 2c_i/3, and then v_i = (c_i^2/2)(Var_i - c_i^2/18).
If all nodes used lie in [a,a'], then Var_i <= (a'-E_i)(E_i-a). If no node used lies strictly between two nodes a <= E_i <= a', then Var_i >= (a'-E_i)(E_i-a).

*The quadrature formula.* Let U_0 have three stages with nodes x1 < x2 < x3 (different by Lemma 2). Let J_ij = int_0^1 t(t-x_i)(t-x_j)dt. Then b_i x_i prod(x_i-x_k) = J_jk, so J_12 > 0, J_13 < 0, J_23 > 0. Exactness for degree 5 means int t pi = int t^2 pi = 0 with pi = prod(t-x_i). So x1, x2 are functions of w = 1/x3, and x3 >= (5+sqrt15)/10 (test (x3-t)s(t)^2, deg s = 2; here b_1 >= 0 is used).
b v = b C v = 0 gives: **x1 J_23 (Var_1 - x1^2/18) = x2 J_13 (Var_2 - x2^2/18) = x3 J_12 (Var_3 - x3^2/18).** Since Var_1 >= 0:
 Var_3 >= K3 := x3^2/18 - x1^3 J_23/(18 x3 J_12), Var_2 <= K2 := x2^2/18 + x1^3 J_23/(18 x2 |J_13|). (1)

**Lemma 6 [I].** *Let |U_0| = 3 and let eps be the smallest node of W. It is impossible that all nodes of R lie in [eps,2eps], except possibly one further node nu.*
Proof. Let m_i = 2x_i/3 = E_i. eps <= 2x1/3 (Lemma 2). Interval arithmetic on 0 <= w <= 1.1271 (`lemma_V.py`) verifies the signs of J, 4x1/3 < m_2, and (i)-(iii) below.
(i) *Row x3 uses only nodes <= x2.* Then x2 >= m_3 and Var_3 <= (x2-m_3)(m_3-eps) < (x2-m_3)m_3. But K3 > (x2-m_3)m_3. Contradiction. So nu > x2.
(ii) *nu >= x3.* Row x2 uses no node between max(2eps,x1) <= 4x1/3 < m_2 and x3 (it cannot use its own stage). So Var_2 >= (x3-m_2)(m_2-4x1/3) > K2. Contradiction.
(iii) *x2 < nu < x3.* Row x3: nu >= m_3 + max(K3,0)/(m_3-eps). Row x2: nu <= m_2 + K2/(m_2-max(2eps,x1)). Contradiction for all 0 < eps <= 2x1/3. QED
Smallest margins: 0.014, 0.027, 0.018 after scaling by powers of w. Nothing is used about the order of the stages except that a stage does not use itself. Nodes of R may coincide with nodes of U_0.

(A) is the case R on {eps, nu}.

## 4. Four stages with b > 0: case (B)

R lies on one node e; beta_e > 0 is the total weight there.
*Two nodes of U_0 equal.* h has at most 5 atoms, so h = 0 and e is a node of U_0. U_0 has three different nodes, and b C^j u = 0 makes the b-weighted sum of u at each node zero. But a stage at the smallest node of W uses only nodes >= its own, so E_i >= c_i and u_i > 0. Contradiction.
*Four different nodes.* b_i u_i = lambda/Pi_i with Pi_i = prod_{k != i}(x_i-x_k). Suppose e is not a node of U_0. Then h_e = beta_e > 0, so h_i = kappa/(x_i(x_i-e)Pi_i) with kappa != 0. beta(C-e)u = 0 and b(I-C)(C-e)u = 0 give sum over U_0 of h_i(x_i-e)u_i = 0, that is
 kappa lambda sum_i 1/(b_i x_i Pi_i^2) = 0, so lambda = 0.
If e is a node of U_0, h has at most 5 atoms and h = 0; lambda = 0 would give order 3 on U_0 and five different nodes in W (Lemma B), which is false. So there are two cases:
**(B1)** u = 0 on U_0, e is not a node of U_0; **(B2)** h = 0, lambda != 0, e is a node of U_0.

**(B1) is impossible [P].** e is the smallest node. Let p, q, r, l denote the stages of U_0 in their order, and also their nodes. p uses only e: e = 2p/3. The other nodes are >= 3e/2 = p, so > p. q uses e, p: 2q/3 <= p. r uses e, p, q: r <= 3q/2 <= 9p/4. p is the smallest node of U_0, so p <= rho = (6-sqrt6)/10 (test t(t-p)(t-rho')^2, rho, rho' the zeros of 10t^2-12t+3). So p, q, r < 0.8 and l >= (5+sqrt15)/10 is the largest node.
v_p < 0 (variance 0). With q = sp, 18(Var_q - q^2/18)/p^2 = 20s - 12 - 9s^2 < 0, so v_q < 0. sum b_i v_i(l-x_i) = 0 gives v_r > 0: (q-m)(m-e) > m^2/8 with m = 2r/3. With q <= 9e/4: 9(m/e)^2 - 26(m/e) + 18 < 0, so r < 1.7385p.
So p, q, r lie in [p, 1.7385p]. The weights b_i x_i(l-x_i)^2 on p, q, r have the moments 0, 1, 2 of the density t(l-t)^2 on [0,1]. Their variance is at most (0.36925 rho)^2 < 0.0172, but the variance of this density is > 0.0172 for every real l (a polynomial of degree 4 without real zeros, `checks.py` [X]). QED

**(B2) is impossible [I].** Let x1 < ... < x4 be the nodes of U_0. Since h = 0, all x_i <= 1. If e is not the node of the last stage l, then beta_l = 0 gives c_l = 1 = x4. If e = c_l, then c_l < 1.
Let J_i = int t prod_{k != i}(t-x_k)dt = b_i x_i Pi_i, of sign (-1)^i. Then **x_i J_i (E_i - 2x_i/3) = Lam** for all i. The stage at x1 uses nodes >= x1, so Lam < 0. The first stage p uses only e: E_p = e, so Lam is known. q uses the nodes {e,p}, r {e,p,q}, l {e,p,q,r}. Necessary conditions:
- int t prod(t-x_i) = 0 (three free parameters), b > 0, b_1 >= 0;
- E_i between the smallest and the largest node available to stage i; x_i <= 2E_i;
- sum_i b_i v_i(x_K-x_i) = 0 for K = 4 and K = 3, with E_i[t^2] >= (a+a')E_i - aa' for neighbors a, a' among the available nodes, and <= for the two extreme ones; E_p[t^2] = e^2.

There are 24 orders of the stages with e = c_l, and 6 x 3 = 18 cases with c_l = 1, e in {p,q,r}. `case_B2.py` excludes all 42 by branch and bound in (x1,x2,x4) (x3 is a rational function of them): x1 in [0, 0.3551], x4 in [0.8872, 1]; 817790 boxes, 15 s; log in `case_B2.log`. QED

**Theorem 8 [I].** *|W| >= 6 for every nonnegative method of order 6.*
**Corollary 9 [I].** *s_+(6) >= 9.* (Theorem 3.)

## 5. What remains for nine stages

By Theorem 3, Corollary 5, (A) and (B), a method with nine stages has S1 = {2,o}, c_2 = c_o = g, three stages of U_0 (nodes x1 < x2 < x3; p, q, l in the order of the stages) and R with three different nodes eps < mu < nu. Let f be the first stage of N2. u = theta y on R with a number theta, and y != 0 alternates in sign on eps, mu, nu. By Lemma 6, **mu > 2 eps**. Also mu < x2 (otherwise Var_2 >= (x2/3)(m_2-x1) > K2, `lemma_V.py`).

**Lemma 10 (effective nodes) [P].** *Let n_k = c_k for k in W, n_2 = g + theta g/2, n_o = g - theta z_o/g. For every stage i in W and for i = o, the mean of n_k with the weights a_ik c_k/(Ac)_i is 2c_i/3.*
Proof. Let chat = c^2 - theta z, so chat_k = c_k n_k. u - theta y = A chat - c^3/3 vanishes on W. gamma(u - theta y) = 0 leaves the terms of 2 and o: gamma_o((A chat)_o - g^3/3) = gamma_2 g^3/3 = (2g/3) gamma_o z_o, because gamma_2 g^2/2 = gamma_o z_o. So (A chat)_o = (2g/3)(g^2/2+z_o) = (2g/3)(Ac)_o. QED
If o = 3: n_2 = 2g/3, theta = -2/3, n_o <= 4g/3 (since a_32 <= g). If o > 3: f = 3 uses only stage 2, n_2 = 2c_f/3, theta = 4c_f/(3g) - 2.

**f is the stage with node eps.** o = 3: the row of eps needs some n_k <= 2eps/3, so g <= eps; then c_f <= 2g <= 2eps < mu. o > 3: suppose c_f > eps. The stages of W before o have nodes >= c_f (induction, n_2 = 2c_f/3). The row of eps needs n_o <= 2eps/3 < n_2, so theta > 0 and g < 2c_f/3. But the row of o needs some n_k <= 2g/3 < 4c_f/9. Contradiction.

**Proposition 11 [I].** *A method with nine stages has one of these orders of stages (after a permutation of stages that do not use each other). Stage 1 is omitted.*

| | order of stages 2,...,9 | U_0 | further information |
|---|---|---|---|
| I | 2, o, f, p, mu, nu, q, l | p = x1 = 3eps/2 | g <= eps, 2eps < mu <= 9eps/4 |
| IIa | 2, f, o, mu, p, q, nu, l | l = x3 | eps <= g <= 3eps/2, mu < 2.68 eps |
| IIb | 2, f, o, mu, p, nu, q, l | p != x3 | as IIa |
| IIc | 2, f, o, mu, nu, p, q, l | | as IIa |
| IIIa | 2, f, p, o, mu, q, nu, l | p = x1 = 3eps/2, q = x2, l = x3 | eps <= g <= 9eps/4 |
| IIIb | 2, f, p, o, mu, nu, q, l | p = x1 = 3eps/2 | as IIIa |

Proof. If a stage p of U_0 has only f from R before it, it uses only f (if it is the first), so p = 3eps/2 <= x1, p = x1. A second such stage has q <= 3p/2 < x2, impossible. Let i be the first stage of R after f.
*o = 3.* Without p before i, c_i <= (3/2)(4/3)eps = 2eps, impossible. So p is before i, and c_i <= (3/2)p = 9eps/4 = 3x1/2 < x2. If i = nu, row x3 uses only nodes <= x2, impossible by (i) of Lemma 6. So i = mu. If q came before nu, it would use eps, p, mu only, and q <= (3/2)(3x1/2) = 9x1/4 < x2. This is I.
*o > 3.* W before o has nodes >= eps, so g >= eps and theta <= -2/3. y_f = a_f2 z_2 < 0, so y_mu > 0 > y_nu, and mu uses o. Suppose nu came before mu. Let N = eps, or N = p = x1 if p is before nu; N is the largest node of W before nu. If o is after nu, the row of nu uses n_2 = 2eps/3 and nodes <= N, so nu <= 3N/2. If o is before nu, then g <= 3N/2 by Lemma 10 for o; in the row of nu, the part of S1 has mean of n at most g, because sum over S1 of a chat = g^2 sum a - theta y_nu and theta y_nu > 0; so nu <= 9N/4. In all cases mu < nu <= 9x1/4 < x2, impossible by (i). So the order in R is eps, mu, nu. If no stage of U_0 is before mu: II, with g <= 3eps/2; the bound for mu follows from n_o/eps <= t + (t-2/3)(2/(1+2(t-1)^2) - 1) < 1.784, t = g/eps [X, `checks.py`]. Otherwise: III (if o is before p, they can be exchanged: p does not use S1, and o did not use p). A stage x3 before nu would use only nodes <= x2 (mu < x2), impossible by (i); this gives the entries for U_0. QED

In all patterns the rows of U_0 use W only. Further conditions not yet exploited in a proof: beta'y = 0, which says that (bCA)_i/(bA)_i is an affine function of the node on R; gamma y = 0; beta v = 0; b A c^4 = 1/30. In I and III, Var_1 = 0, so equality holds in (1): Var_2 = K2, Var_3 = K3.

*Search in the six patterns [N]* (`numerics/fr.py`, `numerics/fg.py`): start from nodes for which the rows of U_0 are nonnegative, minimize the violation of the linear program described below, then bounded least squares (coefficients >= 0) on all 37 order conditions with the zero pattern. Residual: largest |gamma(t) b Phi_t - 1|.

| pattern | I | IIa | IIb | IIc | IIIa | IIIb |
|---|---|---|---|---|---|---|
| refinements | 165 | 31 | 24 | 20 | 19 | 11 |
| smallest residual | 1.3e-3 | 1.1e-3 | 9.2e-4 | 1.4e-3 | 6.7e-4 | 6.2e-4 |

In IIa, IIb and IIIb at least three runs ended at the same smallest value, so these look like true positive minima. The program was not calibrated on a case with solutions (10 stages). This is evidence, not a proof. Commands (in `numerics/`): `python3 fr.py 840 7 3`, `python3 fg.py 900 77` (seconds, seed, and for `fr.py` the number of the pattern).

*Why the method of Sections 3 and 4 does not finish the proof.* There the conditions on U_0 alone are contradictory, with at most three parameters. Here they are not: the conditions on U_0 have solutions with mu/eps > 2.23 [N]. [Correction from the check: for the patterns II they are contradictory, once the bounds on mu and nu are added.] The contradiction, if there is one, comes from all rows together. With the nodes, g, z_o, one weight of beta and the affine function as parameters (6 to 8 of them) the rest is a linear program. Its smallest scaled violations found were about 0.018 for I and 0.004 to 0.015 for II and III [N, the minimization was not converged]. So a branch and bound needs further elimination first.

## 6. Checks made

- `checks.py` (3): the identities of Sections 3 and 5 (V relation, u = theta y, effective nodes, value of theta) on four methods of order 6 with nine stages, some coefficients negative, with the zero patterns of Section 5: deviations < 1e-10 [N]. So the patterns are consistent for coefficients of any sign; only the signs are in question.
- `checks.py` (2): the 10-stage method has |W| = 7.
- `test_case_B2.py`: random boxes excluded by `case_B2.py`, compared with direct evaluation by other formulas.
- Linear programs for (A), (B1), (B2) over random nodes, made before the proofs, found no feasible point either [N, scripts not kept].

## 7. Failed attempts

- z3 on (A) and (B2) with pairs of inequalities chosen by sampling: most cases ran out of time, and one pair did not terminate in arbitrarily small boxes. Replaced by the mean and variance form.
- First charts for (B2) (x1,x2,x3 as parameters) did not terminate near x1 = 0, (x2,x3) = Gauss nodes for the weight t^2, where x4 is undetermined.
- Orders 7 and 8 were not treated.

## 8. Files

| File | Content |
|---|---|
| `lemma_V.py` | inequalities of Lemma 6 and Section 5 (2 s) |
| `case_B2.py`, `case_B2.log` | (B2): `python3 case_B2.py all 3e6` (15 s) |
| `interval.py` | interval arithmetic: double precision, each operation widened by one unit in the last place |
| `checks.py`, `test_case_B2.py` | Section 6 |
| `numerics/` | searches of Section 5 |
