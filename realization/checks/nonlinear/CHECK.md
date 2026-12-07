# Check of `nonlinear/build/NOTES.md`: a(p) <= (2/3) p^{3/2} + O(p)

Date: 2026-12-08. Independent check by an AI agent; not a review by a human specialist, not formalized.
Version checked: the file dated 2026-12-08 00:32 (copy: `tmp/NOTES_copy.md`). Comparison with the version at the end of the check: see the last section.
Labels: [P] proved by hand (rederived here); [mod P] computed exactly modulo the prime P = 2147483629; [Q-exact] computed over the rationals; [Q] quoted.
A nonzero residue modulo P proves that a condition fails. A zero residue is strong evidence, not a proof, for characteristic 0.
Notation as in the notes: a(p), least number of stages of an explicit method of classical order p; D(n), the same for dense order n; T(m) = m(m+1)/2; r_i, the least integer with T(r_i) >= i; LOWER, CONSTRUCT, ORDINARY, the three files in `quadratic/`.

## Verdict

**The bound a(p) <= (2/3) p^{3/2} + O(p), with rational coefficients, is correct [P].** Theorems 1, 2, E and 3 and the lemmas are correct. I found no error, and no gap that needs a new idea. One definition should be completed (remark 1).
An explicit form follows from the same proof [P]: **a(p) <= (2/3) p^{3/2} + 4p for p >= 3**, and D(n) <= (2 sqrt2/3) n^{3/2} + (9/2) n + 2.

The claim on which the constant depends, that the orders up to q need not be built again, is correct. Reason: after the q+1 evaluations U_s = Y(x_s) = y(x_s) + O(h^{q+1}), the unit rows at these stages already represent *all* functionals on P_q. They meet every requirement that Lemma A makes for orders up to 2q+1, because only the square of a stage error, O(h^{2q+2}), is neglected. So the pipeline can start at the front q, as if a linear system admissible at q were present. The stages of earlier generations enter only through Y.

A shorter complete proof is below. It needs only Lemmas 1 and 3 of LOWER from the earlier files.

## Step by step

| Step | Verdict | What was checked [P] |
|---|---|---|
| k-rows, good rows | correct | Both kinds form linear spaces for each order, the functional is linear in the row, a row of order j has order j-1, and adding stages changes nothing. y' mod h^{j+2} has degree <= j in t. |
| Lemma 0 | correct | k_s = y'(c_s) + h f'(y(c_s)) e_s + O(h e_s^2). [h^m] h f'(y(t)) = (matrix) t^{m-1}, because [h^m] y is a multiple of t^m. Valuations of the three parts: j+2; m + (j+1-(m-1)) = j+2; 1 + 2v >= j+2. Terms with m-1 > j have valuation >= j+2 without any condition. |
| Lemma A, node | correct | g1 = nu(t) (from f = const), mc = m'1 + x m1, m'1 = -nu(t) + x nu(1). Sum: xz. |
| Lemma A, (R1), (R2) | correct | z U_s - mU = nu(1) y0 + gk: the rows of A cancel, so g needs only g k = nu(J y') mod h^{j+1}. This is why g may use every stage. For l >= 1, (R2) of m' at l-1 gives h^{(j-1)+1-(l-1)} = h^{j+1-l}. |
| Lemma A, (R3) | correct | z e_s = me + re, so v_s >= min(j+1, v_i on supp m'). m' needs (R3) at order j, not only at j-1; this is a hypothesis of the lemma. Nodes must differ from x only on supp m'. |
| Lemma B | correct | Also: [h^m] Y has degree <= min(m,n). This is used in Theorem E. |
| Theorem 1 (a), pool | correct | v_s >= q+1. With node 0 there are q+2 distinct nodes, any q+1 of which give P_q^*. New stages have orders >= q+1 and m' on the pool, stage 1 and new stages, so v >= q+1. 2(q+1) >= j+1 holds exactly for j <= 2q+1, so for every order <= K. |
| Theorem 1 (b), m' | correct | First stage of a layer: order f+1 <= K, needs order f, available. Later stages: min(i-1,K) >= min(i,K)-1. |
| Theorem 1 (b), g | correct | pJ = sum_u J^{1+u} p^{(u)}. If i-1 > f_{n-1} and u <= n-i, then n' = n-1-u >= i-1 >= q+1, so layer n' exists, and it starts at order f_{n'-1}+1 <= i-1. Its p_{i'}, i' = i-1..n', are monic of degrees 0..n-i-u. Their orders min(i',K) are >= min(i,K)-1. |
| Theorem 1 (b), front | correct | Front i <= K, n-i+1 = r_i, layers i..n contain the orders >= i. Lemma 3 of LOWER applies to psi_n on P_n with D = i. psi_n(t^d) is a nonzero multiple of nu(t^{d+h-n}). The finitely many conditions concern nu only, not the nodes, so one nu is enough. |
| Theorem 1, count | correct | Stage i is in layer n iff i <= n <= i+r_i-1 (i <= K), or i <= n <= h (i > K). |
| Theorem 1 (c), z != 0 | correct | The null row at the front q is the divided difference on the q+2 nodes. The change of z_u with theta is computed directly below. Free stages: order f <= 2q+1, so Lemma A applies. The nodes of one generation must be distinct; nodes of earlier generations may be repeated. |
| Theorem 2 | correct | q >= 1 and q+1 <= K <= 2q+1 for n >= 3. The next generation uses r_i with i <= q-1, this one i >= q+1. T(r_K-1) <= K-1. q <= (n-1)/2, so the terms 2n-1 add up to at most 4n. r_i <= 1/2 + sqrt(2i-7/4). D(1) = 1, D(2) = 2. |
| Theorem E, F and M | correct | F = O(h^{n+1}); [h^m] of F and M has degree <= m-1; the remainder is O(h Z^2) = O(h^{2n+3}), negligible iff p <= 2n+2, that is, e <= n. |
| Theorem E, y(q) | correct | b2 u y(q), read backwards, is a row of order e applied to a word in At, 1-Ct. Its functional is f -> integral of f(s) q(1-s) ds on P_e. This is allowed for q of any degree. |
| Theorem E (i) | correct | A word with k factors M has length k-1+sum l <= sum i - 1 <= p-m-1 <= e, since m >= n+1. Order of the matrix factors agrees on both sides. |
| Theorem E (ii) | correct | I = 0: deg Q_m <= a-1, a = m-n-1. z_s pi(X2_s) = rho_s turns the interpolation error into rho Q. Last bracket: i <= a-1 <= e. xi: the word u A X^i has length <= (e-a)+1+(a-1) = e. So rho of order e is exactly enough. |
| Why n+1 interpolation nodes suffice | correct | [h^m] F has degree <= m-1 <= n for m = n+1; for larger m the error pi Q is integrated exactly by the second part, because rho represents integration against pi. |
| Theorem E, I > 0 | correct | Read and rederived (degrees I-1+a; (H1) for i >= I, (H2) for i < I). Not needed for 2/3 and not implemented. |
| Explicitness | correct | Transposing and reversing keeps At strictly lower triangular; w_s uses G_i, i < s, the pool and Y. The coefficient of y0 in U_s and y1 is 1. |
| Theorem 3, (H3) | correct | For fixed s either a null row is nonzero at s, or rho_s = psi(g_s) with a polynomial g_s != 0 of degree <= e, by (U). If psi(g_s) = 0 for all nodes, then <t a(t) g_s(1-t)> = 0 for all a in P_n (products of n linear factors span P_n), so g_s = 0, because e <= n. |
| Theorem 3, count | correct | p = 2n+1: e = n-1; p = 2n+2: e = n. 2 (2 sqrt2/3)(p/2)^{3/2} = (2/3) p^{3/2}. |
| Rational coefficients | correct | All choices avoid proper algebraic subsets over Q. No equation has to be solved except linear ones. |

## A short complete proof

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

**4. Dense order.** A method has dense order n if there is Y = y0 + sum b_i(t) k_i, b_i polynomials of degree <= n that vanish at 0, with Y = y mod h^{n+1}. Then [h^m] Y has degree <= min(m,n).
*Let q >= 1 and q < K' <= 2q+1. Dense order q with s0 stages gives dense order K'+1 with s0 + (q+1) + Delta(q,K') + (K'-q) stages.*
Proof. Add stages U_s = Y(x_s) at q+1 distinct nodes x_s != 0. They have v_s >= q+1, so delta_s has order q, with the functional f(x_s). Let S consist of them and stage 1. (a), (b) are clear, and eps is the divided difference on the q+2 nodes. Apply 3 in the nonlinear sense. If B_d is the row of order K' for the coefficient of t^d, then Y = y0 + J sum_{d<=K'} t^d B_d k has dense order K'+1, by (1). QED
*Hence D(n) <= (2 sqrt2/3) n^{3/2} + (9/2)n + 2.* D(1) = 1, D(2) = 2. For n >= 3 take K' = n-1, q = ceil(n/2)-1. Since T(r_{K'}-1) < K', D(n) <= D(q) + sum_{i=q+1}^{n-1} r_i + 2n-1. The ranges of i in the recursion are disjoint, q <= n/2, and r_i <= sqrt(2i) + 1/2.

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

**6. Result.** *a(p) <= (2/3)p^{3/2} + 4p for p >= 3.* Take n = floor((p-1)/2), e = p-n-2. For e >= 1, 1 + Delta(0,e) + e <= (2 sqrt2/3)(e+1)^{3/2} + (5/2)e, and D(n) + n <= (2 sqrt2/3) n^{3/2} + (11/2)n + 2. Both n and e+1 are <= p/2, and 2(2 sqrt2/3)(p/2)^{3/2} = (2/3)p^{3/2}. The linear terms are at most 4p - 3. For p = 3 the count is 3. QED

*Earlier lemmas used:* LOWER Lemma 1 (adding a stage, linear) and LOWER Lemma 3 (the functionals span). Theorem 1 of CONSTRUCT, (1) in the proof of Theorem 2 of CONSTRUCT, and ORDINARY are included in steps 3 and 5. The notion of a k-row is not needed: every g in step 3 is a row in the sense of step 1. The linearization about a dense predictor and the adjoint endpoint correction are due to Moenius.

## Tests

My own code, `build.py` (the construction) and `verify.py` (tests that use only A, b and the dense weights), written from the text. I did not read the author's programs. "Proof" is the construction exactly as in Theorems 1 to 3: q+1 pool stages, rho + theta*eps, a free stage at every new front, all rho_s != 0. "Plain" leaves out the extra pool stage and the free stages, and treats unit columns by the second case of (H3).
Inside the construction the code uses the combinations named in the proof and asserts orders, functionals, ranks, row sums and z != 0.

| Test | Result |
|---|---|
| `run_trees.py 13` [mod P] | p = 3..13, proof and plain: all rooted trees through order p hold, conditions of order p+1 fail (12486 trees of order 13, 32973 of order 14). Dense order K+1 of every generation, on all trees. Stage counts equal the formulas. |
| `run_rational.py p` [Q-exact] | proof: p = 3..11 with 3, 5, 7, 11, 17, 20, 24, 30, 36 stages; plain: p = 8, 9 with 15, 18 stages. All trees through order p hold over Q, order p+1 fails. |
| `run_series.py ...` [mod P] | power series in h for a three-dimensional system with exponentials, quadratic and cubic terms: order exactly p for p = 5, 8, 11, 14, 16, 20, 21, 30, 31, 40, 60, 80, 100, proof and plain; dense order in every generation; smallest valuation of the new stage errors exactly q+1. |
| `grid.py 8 12` [mod P] | Theorem 1 for all q <= 8 and all K from q+1 to 2q+1 (proof and plain, 88 cases); Theorem E (I = 0) for all e <= n <= 12 (90 pairs): order exactly n+e+2. p = 20, 30 also with systems of dimension 1, 2, 4, 6. |

The dense order cannot exceed K+1 in these tests, because Y has degree K+1; so there only "at least" is tested. RK4 was used to calibrate both order tests.

Stages: proof 90, 163, 253, 449, 684, 932 and plain 73, 137, 216, 393, 607, 836 at p = 20, 30, 40, 60, 80, 100. The author's log has the same plain counts at p = 20, 30, 40. At some small orders he has one stage less, with another sequence of generations.

**Negative tests** (`negative.py`, [mod P]):
- K = 2q+2 instead of 2q+1, q = 1..7: dense order 2q+2 instead of 2q+3. So the limit is sharp in all cases.
- e = n+1 and n+2, n = 1..8: order 2n+2 in all cases, instead of 2n+3 and 2n+4.
- One pool stage with valuation q instead of q+1, q = 2..5: dense order 2q instead of 2q+2.
- No pool, old stages used in m': the wanted dense order is missed in all five cases.
- One stage of order n = 4..7 with g on the old stages: correct if m' is on the pool. With m' on the old stages it fails for n = 4, 6 and holds for n = 5, 7, exactly as 2v_s >= n+1 predicts.
- Two entries of one row changed, row sum kept: the order drops to 2.

## Numbers

`bounds.py`. Counts are exact integers from the formulas. The closed bounds of steps 4 and 6 were asserted for all n <= 50000, p <= 100000. Lower bound: closed form (2/3)(q-3)^{3/2} - q/2, q = floor(p/2), of `superlinear/PROOF.md`; the recursion there gives 267 at p = 100 and 7487 at p = 1000 [Q].

| p | 100 | 1000 | 10^4 | 10^5 |
|---|---|---|---|---|
| lower bound | 190 | 7137 | 232991 | 7427890 |
| count in Theorem 3 (proved) | 932 | 24347 | 700930 | 21429442 |
| the same divided by p^{3/2} | 0.932 | 0.770 | 0.701 | 0.678 |
| plain count (z != 0 and (H3) not proved) | 836 | 23351 | 690933 | 21329446 |
| (2/3)p^{3/2} + 4p | 1067 | 25082 | 706667 | 21481851 |
| (4/3)p^{3/2}, leading term of Moenius | 1333 | 42164 | 1333333 | 42163702 |

The leading constants of the upper and lower bounds differ by the factor 2 sqrt2 = 2.83. The proved count is below (p^2-2p+8)/4 for all even p from 20 to 10^5 (evaluated), and beyond that by the closed bound.

## Remarks for the author

1. *Define dense order.* Theorem E uses that [h^m] Y has degree <= min(m,n). This holds for the Y of Lemma B, but not for every polynomial dense output with Y = y mod h^{n+1}. Require degree <= n in the definition. Nothing is lost: the coefficients of t^d, d > n, are O(h^{n+1}) and can be dropped.
2. In Theorem 1 only (N) is needed, not (U). So the free stage may be an evaluation stage (m' = 0), and K-q-1 of them suffice, since no layer starts at the front K. (U) matters only for the second system in Theorem E.
3. State the order of the choices: nu first (its conditions do not involve nodes), then for each layer nodes, rho, theta.
4. "Only q evaluations are needed" (Result 2) is the plain construction; the proof uses q+1.
5. The distinction between g and m' (k-rows and good rows) is correct but is not needed for the constant 2/3: after the pool every g can be taken from good rows. It matters for the savings in Section 4.
6. The explicit bound (2/3)p^{3/2} + 4p could be stated in Theorem 3.

## Not checked

Section 4 (Lemmas C and D, pairs), Section 5, the table of optimized stage counts (for example 22 stages at order 12) and the files in `methods/`; Theorem E with I > 0 by computation (the proof was read); the constants quoted for [G] and LEADS; whether z != 0 holds in general without the extra stages; the size of the coefficients (max |a_ij| is 8.5e9 in my rational example of order 11, nothing was optimized).
The order for p >= 14 was tested only with power series for particular random systems, modulo one prime.

## Commands

One core; the longest takes about 25 s, at most 0.2 GB.

    python3 run_trees.py 13
    python3 run_series.py 5 8 11 14 16 20 21 30 31 40 60 80 100
    python3 run_rational.py 11            # also 3..10; "run_rational.py 9 plain"
    python3 grid.py 8 12
    python3 negative.py
    python3 bounds.py

## Version

At the end of the check (2026-12-08, 00:55) `nonlinear/build/NOTES.md` was byte for byte identical to the copy taken at the start (00:45). Sections 1 to 3 had not changed. The file refers to a Section 6 that it does not yet contain, so it is still unfinished.
