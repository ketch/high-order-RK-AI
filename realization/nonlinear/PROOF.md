# Nonlinear problems: explicit methods of order p with at most (2/3) p^{3/2} + 3p stages

Date: 2026-12-08; linear term 3p, step 3' and the exact count (step 7) added 2026-12-15 (FINDINGS 268). Proof by hand. Not peer reviewed. Formalized in Lean 4 (library `RKGen`, `lean/RKGen/`, theorem `general_bound_floor`; FINDINGS 273).

**Theorem.** *Let a(p) be the least number of stages of an explicit Runge-Kutta method of classical order p (all rooted trees), with rational coefficients. Then*
 **a(p) <= floor((2/3) p^{3/2} + 3p) for p >= 3.**
*Methods with polynomial dense output of uniform order n need at most F(n) + 3n - 3 <= (2 sqrt2/3)(n+1/6)^{3/2} + 3n - 3 stages* (F as in step 4).

With the lower bound, 0.236 p^{3/2} - O(p) <= a(p) <= 0.667 p^{3/2} + O(p). The constant 2/3 is the one we have for linear problems (`../quadratic/construct/`).

| Part | Found by | Checked by |
|---|---|---|
| Theorem, longer proof | agent, `build/NOTES.md`, Sections 1 to 3 | independent checker, `../checks/nonlinear/CHECK.md` |
| the short proof below, with explicit constants | the independent checker | supervisor, every step by hand |
| linear term 3p (exact block sums in step 4, free stages only at triangular fronts in step 3'), exact count (step 7) | ChatGPT (`../checks/cgpt_count_bound/CLAIM.md`); step 3' from the note `cgpt/lower-bound-slack-constructions.md` | two independent checks, `../checks/cgpt_count_bound_a/`, `../checks/cgpt_count_bound_b/` (FINDINGS 268) |

**Sources.** Linearization about a dense predictor, the lift and the adjoint endpoint correction: M. Moenius, doi:10.5281/zenodo.24887326, who proves a(p) <= (4/3) p^{3/2} + O(p^{5/4}). Applying a linear method directly to the nonlinear correction: note in `cgpt/` (`nonlinear-asymptotic-exponent.md`), and independently the agent. The pipeline and the joining: `../quadratic/`.

**Where the constant comes from.** In a step from dense order q to dense order K'+1 <= 2q+2, q+1 evaluations at points of the predictor already represent all functionals on polynomials of degree <= q, with stage errors O(h^{q+1}). Only squares of these errors are neglected. So the orders up to q need not be built again, and the costs of the steps add up without overlap.

**Fewer auxiliary stages** (step 3'; from the note in `cgpt/`, `lower-bound-slack-constructions.md`): inside a generation a free stage is needed only at fronts that are triangular numbers, because at every other front the rows already built contain a null row. With a free stage at every front (step 3 as written, the first version of this file) the computation of step 6 gives a(p) <= floor((2/3)p^{3/2} + (7/2)p).

**Tests** (in the check, own implementation): all rooted trees for p = 3..13 modulo a prime and p = 3..11 over Q; power series for a nonlinear system at orders up to 100; the limits K' <= 2q+1 and e <= n are sharp in the tests. With step 3' (two further implementations, FINDINGS 268): all rooted trees for p = 3..13 modulo a prime, over Q for p = 3..12 and p = 3..20 (spancheck), power series up to p = 100 and at p = 120, 150, 200; every method built has exactly the number of stages counted in step 7.

LOWER, CONSTRUCT and ORDINARY are the files `../quadratic/lower/NOTES.md`, `../quadratic/construct/NOTES.md` and `../quadratic/construct/ORDINARY.md`. P_j: polynomials in t of degree <= j. J: integral from 0. T(m) = m(m+1)/2. r_i: the least integer with T(r_i) >= i. D(n): least number of stages for dense order n (step 4).

## Proof

K is a field of characteristic 0, for example Q. P_j, J, T, r_i as above; <F> is the integral over [0,1]; Delta(q,K') = sum_{i=q+1}^{K'} r_i + T(r_{K'}-1).
y' = h f(y), y(0) = y0, 0 <= t <= 1, as formal power series in h. So [h^m] y is a multiple of t^m. Stages U_s = y0 + sum_{i<s} a_si k_i, k_i = h f(U_i), c = A1, C = diag(c), stage errors e_s = U_s - y(c_s) with valuation v_s. Stage 1 is U_1 = y0.

**1. Rows.** A row r (of coefficients on the stages) has order j and functional nu in P_j^* in one of two senses.
- *Linear:* r w(A,C)1 = nu(w(J,t)1) for all words w with |w| <= j.
- *Nonlinear:* (R1) r C^d 1 = nu(t^d) for d <= j; (R2) r C^l e = 0 mod h^{j+1-l} for l <= j; (R3) 2v_s >= j+1 on the support of r.

In the nonlinear sense r k = nu(y') mod h^{j+2}. (1)
Proof: k_s = y'(c_s) + h f'(y(c_s)) e_s + O(h e_s^2), and [h^m] h f'(y(t)) is a matrix times t^{m-1}. The three parts are treated by (R1), (R2), (R3).
In both senses the unit row delta_1 has every order, with the functional f(0), and sums and restrictions to lower order are clear.

**2. Adding a stage.** *Let j >= 1, nu in P_j^*, and let x differ from the nodes of the rows used. Let g and m' be rows of order j-1 with the functionals nu(J f) and -nu((t-x)f). In the nonlinear sense let 2v_s >= j+1 on the support of m'. Let m = m'(C-x)^{-1} and z = nu(1) + m1 != 0. The new stage s with the row (g+mA)/z has node x, and r = z delta_s - m has order j and functional nu. In the nonlinear sense v_s >= min(j+1, v_i on supp m').*
Proof. Linear: Lemma 1 of LOWER, scaled to z = 1. Nonlinear: g1 + mc = nu(t) + x m1 + m'1 = xz, so c_s = x. Note r(C-x) = -m'. (R1): r1 = nu(1), and r C^{d+1}1 = x r C^d 1 - m'C^d 1. (R2), l = 0: z U_s - mU = nu(1) y0 + gk = nu(y) mod h^{j+1} by (1) for g, and r applied to y(c) is nu(y) mod h^{j+1} by (R1); so re = 0 mod h^{j+1}. For l >= 1, r C^l e = x r C^{l-1}e - m'C^{l-1}e. Finally z e_s = me + re. QED

**3. Pipeline.** *Let S be a set of stages that contains stage 1, with distinct nodes, and 0 <= q < K'. Suppose that (a) all functionals on P_q belong to rows of order q on S, (b) for every v in S some row of order q is nonzero at v, (c) if q >= 1, there is a row eps != 0 of order q with functional 0 on S. In the nonlinear sense let v_s >= q+1 on S and K' <= 2q+1. Then Delta(q,K') + K' - q stages can be added to S such that (a), (b), (c) hold with K' instead of q.*
Proof. In the nonlinear sense all stages used below have v_s >= q+1 by 2, and 2(q+1) >= j+1 for all orders j <= K'. So 2 always applies if z != 0.
Let h' = K' + r_{K'} - 1, nu a generic functional on P_{h'}, psi_n = nu J^{h'-n} on P_n, f_q = q, f_n = max(q, #{i >= 1: i+r_i-1 <= n}). i+r_i increases strictly, so f_n <= f_{n-1}+1, and f_{h'} = K'.
For n = q+1, ..., h' add layer n: stages i = f_{n-1}+1, ..., n with new nodes x_i, order min(i,K') and functional psi_n p_i, p_i = product of (t-x_u) over i < u <= n. If f_n = f_{n-1}+1 = f, add afterwards one *free stage* of order f (below).
Claim: after layer n, (a) holds with f_n instead of q.
- *m'.* We need the functional psi_n p_{i-1}. If i-1 = f_{n-1}, the claim for n-1 gives a row rho. Otherwise take the row r_{i-1} of stage i-1.
- *g.* If i-1 = f_{n-1}, use the claim for n-1. Otherwise p_i J = sum_{u>=0} J^{1+u} p_i^{(u)}, so psi_n p_i J is a sum of psi_{n'} p_i^{(u)} with n' = n-1-u >= i-1 > q. Layer n' contains the stages i' = i-1, ..., n', whose polynomials are monic of degrees n'-i' = 0, ..., n-i-u and whose orders are >= min(i,K')-1.
- *Claim for n, if f_n = i = f_{n-1}+1.* Then T(n-i+1) >= i, and the layers i, ..., n contain rows of order i for psi_n J^l a, l + deg a <= n-i. With f(0) they span P_i^* for generic nu, by Lemma 3 of LOWER.

*Free stage at the front f.* Let m' be a generic row of order f-1, x a new node, beta a number. There is nu' in P_f^* with nu'(1) = beta and nu'((t-x)f) = -m'(f) on P_{f-1}. By (a) for f-1, g exists. z = beta + m'(C-x)^{-1}1 is nonzero for all but one beta. The new row r is nonzero at the new stage and where m' is. An older row has the same functional; the difference is nonzero at the new stage. This is (c) for f.
(b) for f: by r_i = z_i delta_i + r_{i-1}(C-x_i)^{-1}, the last row of a layer is nonzero at all stages of the layer. So the rows of order f-1 are not all zero at any older stage, a generic m' is nonzero at all of them, and r is nonzero everywhere.

*z != 0 in layer n.* If q = 0 and n = 1, then z = psi_1(t)/x_1 != 0. Otherwise, by (c) at the front f_{n-1}, rho may be replaced by rho + theta*eps. Let r'_u and z'_u be the derivatives with respect to theta, u = f_{n-1}+1, ..., and phi(x) = eps(C-x)^{-1}1, which is not the zero function, because the nodes are distinct. From r'_u 1 = 0 and r'_u(C-x_u) = r'_{u-1} we get r'_{u-1}(C-x)^{-1}1 = (x-x_u) r'_u(C-x)^{-1}1, so
 z'_u = -r'_{u-1}(C-x_u)^{-1}1 = -phi(x_u)/product_{v<u}(x_u-x_v).
Choose the nodes with phi(x_u) != 0, then rho, then theta. All but finitely many theta give z_u != 0.

*Count.* Stage i < K' occurs in the r_i layers i, ..., i+r_i-1; the stages with i >= K' number T(r_{K'}). QED

**3'. Refined pipeline.** *Under the hypotheses of 3, Delta(q,K') + tau(q,K') stages can be added to S such that (a) holds with K' instead of q. Here tau(q,K') is the number of triangular numbers f with q < f < K'.*
Proof. Run 3, but add the free stage at a front f only if f is triangular. In 3, (a) is proved from the layers alone, and (b) is used only to prove (b) again; so (b) is not needed. (c) is used only in "z != 0 in layer n", at the front f = f_{n-1}, and q <= f_{n-1} < K', because f_n = K' only for the last layer n = h'. At f = q, (c) is a hypothesis; at a triangular f the free stage gives it, as in 3. Let q < f < K' be a front that is not triangular, and let n = f + r_f - 1 be the layer after which the front first equals f. Each layer m = f, ..., n contains the stages i = f, ..., m, of order >= f: T(r_f) stages in all. The row r_i of stage i is z_i delta_i minus a row on earlier stages, with z_i != 0, so these T(r_f) rows and delta_1 are linearly independent. Restricted to order f, their functionals lie in P_f^*, of dimension f + 1 < T(r_f) + 1. So a nonzero combination eps has functional 0. It is a row in the nonlinear sense: (R1) and (R2) are linear in the row, and every stage involved has v_s >= q+1, with 2(q+1) >= f+1. It exists after layer n, before any layer that starts at the front f. The argument for z != 0 uses only that eps != 0 and that the nodes are distinct. QED

**4. Dense order.** A method has dense order n if there is Y = y0 + sum b_i(t) k_i, b_i polynomials of degree <= n that vanish at 0, with Y = y mod h^{n+1}. Then [h^m] Y has degree <= min(m,n).
*Let q >= 1 and q < K' <= 2q+1. Dense order q with s0 stages gives dense order K'+1 with s0 + (q+1) + Delta(q,K') + tau(q,K') stages.*
Proof. Add stages U_s = Y(x_s) at q+1 distinct nodes x_s != 0. They have v_s >= q+1, so delta_s has order q, with the functional f(x_s). Let S consist of them and stage 1. (a), (b) are clear, and eps is the divided difference on the q+2 nodes. Apply 3' in the nonlinear sense. If B_d is the row of order K' for the coefficient of t^d, then Y = y0 + J sum_{d<=K'} t^d B_d k has dense order K'+1, by (1). QED
*Hence D(n) <= F(n) + 3n - 3 <= (2 sqrt2/3)(n+1/6)^{3/2} + 3n - 3 for n >= 1*, where F(m) = r_1 + ... + r_m and U(m) = T(r_m - 1) <= m - 1 (U(0) = 0). First, F(m) = m r_m - (r_m^3 - r_m)/6 = max over integers j >= 0 of g(j) = jm - (j^3 - j)/6: g(j+1) - g(j) = m - T(j), which is > 0 exactly for j < r_m. The maximum of g over real j >= 0 is at j^2 = 2(m + 1/6), so F(m) <= (2 sqrt2/3)(m+1/6)^{3/2}. Now let E(n) = D(n) - F(n); E(1) = 0, E(2) = -1. For n >= 3 take K' = n-1, q = ceil(n/2)-1 <= (n-1)/2. Then D(n) <= D(q) + q + 1 + F(n-1) - F(q) + U(n-1) + tau(q,n-1). The triangular numbers below n are T(1), ..., T(r_n - 1), so tau <= r_n - 1, and F(n-1) = F(n) - r_n. Hence E(n) <= E(q) + q + n - 2 <= 4q + n - 5 <= 3n - 7 by induction. (With K' - q free stages, as in step 3, the same computation gives E(n) <= 4n - 4 - r_n.)

**5. Endpoint.** *Let 0 <= e <= n, n >= 1. Then a(n+e+2) <= D(n) + n + 1 + Delta(0,e) + e* (Delta(0,0) = 0).
*Second system.* Apply 3 in the linear sense with q = 0, S = {stage 1}, K' = e (nothing to do for e = 0). Call the result (At,Ct), with nodes different from 1, and n2 = 1 + Delta(0,e) + e stages. Let x_1 = 0, x_2, ..., x_{n+1} be distinct, pi(t) = product of (t-x_i), psi(f) = <pi(t) f(1-t)>.
There is a row rho of order e for psi with rho_s != 0 for all s, for generic x_i. Indeed, if all rows of order e with functional 0 vanish at s, then by (b) rho_s = psi(g_s) with a fixed g_s != 0 in P_e. The products of n linear factors span P_n, so psi(g_s) = 0 for all x_i would give <t a(t) g_s(1-t)> = 0 for all a in P_n, and a = g_s(1-t) gives a contradiction over Q; so the pairing is nondegenerate over every K. Choose the x_i also different from the numbers 1-ct_s.
*Method.* Y is the dense output of a method with D(n) stages. Let F = h f(Y) - Y', M = h f'(Y). Evaluate f at Y(x_i), i = 2..n+1; this gives F(x_i) for all i. Let F_pi be the interpolant of degree <= n of these values. Let A2 = At transposed, with the stages in reverse order; X2 = 1-Ct, rho and the weights b2 = (1,...,1) are reversed too. Let Bt_d be the row of order e for the coefficient of t^d. For a polynomial a let y(a) be the column sum_{d<=e} <(1-t)^d a> Bt_d, reversed. The order of the rows, read backwards, says: for words u in A2, X2,
 b2 u y(a) = <u(J,t) a> if |u| <= e; b2 u rho = <u(J,t) pi> if |u| <= e. (2)
Let z_s = rho_s/pi(X2_s) and, for s = 1..n2,
 U_s = Y(X2_s) + w_s/z_s, G_s = z_s (k_s - Y'(X2_s) - F_pi(X2_s)), w = y(J F_pi) + A2 G; y1 = Y(1) + <F_pi> + b2 G.
This is explicit and has D(n) + n + n2 stages.
*Order.* Let p = n+e+2 and compute modulo h^{p+1}; p+1 <= 2n+3. F, w and Z = y-Y are O(h^{n+1}), so Z' = F + MZ, Z(0) = 0, and k_s - Y'(X2_s) = F(X2_s) + M(X2_s) w_s/z_s. [h^m] of F and of M has degree <= m-1. So [h^m](F - F_pi) = pi Q_m with deg Q_m <= m-n-2, and Q_{n+1} = 0. With P = M(X2)w,
 G = P + Q(X2)rho, w = y(JF) + A2 P - xi, xi = y(J pi Q) - A2 Q(X2) rho, y1 = Y(1) + <F> + b2 P - (<pi Q> - b2 Q(X2) rho).
The last bracket is 0 by (2), since deg Q_m <= p-n-2 = e.
Insert w repeatedly in b2 P. A term with the factors h^{i_1}t^{l_1}, ..., h^{i_k}t^{l_k} of M, l <= i-1, and [h^m] of F or xi contains b2 u y(J F_m) or b2 u xi_m with u = X2^{l_1} A2 X2^{l_2} ... A2 X2^{l_k}, |u| <= sum i - 1 <= p-m-1 <= e. By (2), b2 u y(J F_m) = <u(J,t) J F_m>, the same term in <MZ>. And b2 u xi_m = 0, because the words u A2 X2^i, i <= m-n-2, have length <= (p-m-1) + 1 + (m-n-2) = e.
So y1 = Y(1) + <F + MZ> = y(1) mod h^{p+1} for all f, which is classical order p. QED

**6. Result.** *a(p) <= floor((2/3)p^{3/2} + 3p) for p >= 3.* For p = 3 the count is 3. For p >= 4 take n = floor((p-1)/2) >= 1 and e = p-n-2, so 1 <= e <= n. By 5 and 4 (Delta(0,e) = F(e) + U(e)), a(p) <= F(n) + 3n - 3 + n + 1 + F(e) + U(e) + e <= F(n) + F(e) + 4n + 2e - 3. Since n + 1/6 <= p/2 and e + 1/6 <= p/2, F(n) + F(e) <= 2(2 sqrt2/3)(p/2)^{3/2} = (2/3)p^{3/2}; and 4n + 2e - 3 = 2n + 2p - 7 <= 3p - 8. QED (With a free stage at every front: a(p) <= floor((2/3)p^{3/2} + (7/2)p).)

**7. Exact count.** Let n = floor((p-1)/2), e = p-n-2, n_j = floor((n+1)/2^j) - 1 for j = 0, 1, ..., and J the first j with n_j <= 2 (J = 0 if n <= 2). The construction of steps 3', 4 and 5 has
 N(p) = n_J + sum_{j<J} [n_{j+1} + 1 + F(n_j - 1) - F(n_{j+1}) + U(n_j - 1) + tau(n_{j+1}, n_j - 1)] + n + 1 + F(e) + U(e) + e
stages (for e = 0, that is p = 3, drop F(e) + U(e) + e). This is `construction(p)` in `figures/stage_bounds.py`: 39, 85, 155, 241, 429, 896 stages at p = 12, 20, 30, 40, 60, 100. With tau replaced by n_j - 1 - n_{j+1} (a free stage at every front) it gives 40, 90, 163, 253, 449, 932.

*Earlier lemmas used:* LOWER Lemma 1 (adding a stage, linear) and LOWER Lemma 3 (the functionals span). Theorem 1 of CONSTRUCT, (1) in the proof of Theorem 2 of CONSTRUCT, and ORDINARY are included in steps 3 and 5. The notion of a k-row is not needed: every g in step 3 is a row in the sense of step 1. The linearization about a dense predictor and the adjoint endpoint correction are due to Moenius.
