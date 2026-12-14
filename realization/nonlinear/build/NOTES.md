# Explicit Runge-Kutta methods of classical order p with about (2/3) p^{3/2} stages

Date: 2026-12-08. Status: **Sections 1 to 3 checked independently in `../../checks/nonlinear/CHECK.md` (no error found); a shorter version of the proof is `../PROOF.md`.** Section 4 (Lemmas C, D) and the search were not checked. Stage counts: the supervisor verified the files in `methods/` (orders 10 to 14, all rooted trees, own program, modulo two primes) and, with the checker's independent series test, the methods of the table at p = 8, 10, 12, 14 to 20, 24, 30. Not peer reviewed, not formalized.

**Current status (2026-12-12):** the stage counts in this file are those of this construction; the best known methods at moderate orders have far fewer stages, for example 47 at order 20 (`../../../README.md`).

Labels: [P] proved here; [X] computed exactly modulo P = 2147483579 (see "What [X] means" in Section 6); [Q-exact] computed over the rational numbers; [N] numerical; [Q] quoted; [C] conjecture or open.

**Sources.** The idea of linearizing about a dense predictor, the lift and the adjoint endpoint correction are from M. Moenius, doi:10.5281/zenodo.24887326 ([M], Section 4 and Lemma "endpoint correction"). Applying the linear tableau directly to the nonlinear correction, so that no interpolant of h f(Y) is needed, is from the note in `cgpt/` (`nonlinear-asymptotic-exponent.md`, below [G]). The pipeline, its ordinary form and the joining are from `../../quadratic/` (LOWER = `lower/NOTES.md`, CONSTRUCT = `construct/NOTES.md`, ORDINARY = `construct/ORDINARY.md`).

## Results

1. **[P] a(p) <= (2/3) p^{3/2} + O(p)** (Theorem 3), for rational coefficients. This is the constant that we have for linear problems. Before: 4/3 [M], 1.18 [G], 0.85 (`../LEADS.md`, not proved there).
2. **[P] Dense output of uniform order n costs at most (2 sqrt2/3) n^{3/2} + O(n) stages** (Theorem 2), again the constant of the linear problem. Before: 1.886 [M], 1.459 [G].
   Reason for both: in a step from dense order q to 2q+2 the correction has valuation q+1, so the orders up to q do not have to be built again. Only q evaluations are needed there, not N(q) stages. With this the costs of the doubling steps telescope.
3. [X] Methods built and tested for every order up to 100 (Section 6; over Q for p = 10..14, modulo a prime otherwise). Examples: **22 stages at order 12, 26 at 13, 29 at 14, 37 at 16, 55 at 20, 111 at 30, 180 at 40, 261 at 50, 769 at 100.** He and Huang's count is 32, -, 44, 58, 92, 212, 382, 602, 2452. There are fewer stages than in all general constructions we know from p = 8 on; at p <= 11 the special methods in the literature are better by 1 to 3 stages, and at p = 12, ..., 20 D. K. Zhang states explicit methods with 20, 23, 26, 31, 34, 38, 42, 46, 51 stages [Q, `ai-generated/upper-bounds/README.md` in `dzhang314/RKResearch`, read 2026-12-08, not checked]. **These are fewer than here (22, 26, 29, 34, 37, 41, 45, 50, 55).**
4. [Q-exact] **Rational methods of order 10, 11, 12, 13, 14 with 17, 20, 22, 26, 29 stages** (`methods/`), all order conditions verified over Q by a separate program.
5. By-product for linear problems [X]: systems admissible at k with 8, 11, 14, 18, 22, 27, 31, 36, 42, 47, 52 stages, k = 4..14 (CONSTRUCT: 9, 12, 15, 20, 26, 31, 36, 41, 47, 53, 59), Section 5.

## 1. Good rows

K: a field of characteristic 0. f: a formal vector field; y' = h f(y), y(0) = y0, t in [0,1], so the coefficient of h^m in y is a constant times t^m. "O(h^m)" and valuations refer to formal power series in h, for all f in all dimensions. P_j: polynomials in t of degree <= j. J: integral from 0.
A method has stages U_s = y0 + sum_{i<s} a_{si} k_i, k_i = h f(U_i), and nodes c = A1, C = diag(c). **Stage error:** e_s = U_s - y(c_s); v_s is its valuation. Stage 1 is U_1 = y0 (c_1 = 0, e_1 = 0, v_1 = infinity).

A row g is a *k-row* of order j with functional mu in P_j^* if g k = mu(y') mod h^{j+2}. (mu acts on the coefficients of y' up to h^{j+1}, which have degree <= j. With f = const this gives g1 = mu(1).)
A row r is *good* of order j with functional nu in P_j^* if
 (R1) r C^d 1 = nu(t^d), 0 <= d <= j; (R2) r C^l e = 0 mod h^{j+1-l}, 0 <= l <= j; (R3) 2 v_s >= j+1 for all s in its support.

**Lemma 0 [P].** *A good row is a k-row of the same order with the same functional. If v_s >= q+1, then delta_s is good of order q with the functional f(c_s); delta_1 is good of every order.*
*Proof.* k_s = y'(c_s) + h f'(y(c_s)) e_s + O(h e_s^2). The coefficient of h^m in h f'(y(t)) is a constant matrix times t^{m-1}. So r k has three parts. First, sum over m of h^m (constant) r C^{m-1}1, which is nu(y') mod h^{j+2} by (R1). Second, terms h^m (matrix) r C^{m-1}e, of valuation >= m + (j+1-(m-1)) = j+2 by (R2). Third, terms of valuation >= 1 + 2 min v_s >= j+2 by (R3). For delta_s: (R2) holds since e_s = O(h^{q+1}), and 2(q+1) >= q+1. QED

**Lemma A (adding a stage) [P].** *Let j >= 1, nu in P_j^*, x in K. Let g be a k-row of order j-1 for nu(J.), and let m' be a good row of order j-1 for f -> -nu((t-x)f), with c_s != x and 2v_s >= j+1 on its support. Put m = m'(C-x)^{-1}, z = nu(1) + m1, and suppose z != 0. Add the stage s with the row (g + mA)/z. Then c_s = x, v_s >= min(j+1, v_i for i in supp m'), and r = z delta_s - m is good of order j with functional nu.*
*Proof.* Note r(C-x) = -m'. Row sum: g1 + mc = nu(t) + x m1 + m'1 = nu(t) + x m1 - nu(t) + x nu(1) = xz.
(R1): r1 = nu(1), and r C^{d+1}1 = x r C^d 1 - m'C^d 1 = x nu(t^d) + nu((t-x)t^d) = nu(t^{d+1}) for d <= j-1.
(R2), l = 0: z U_s - mU = nu(1) y0 + g k = nu(1)y0 + nu(J y') = nu(y) mod h^{j+1}, since g has order j-1. By (R1), z y(x) - m y(c) = nu(y) mod h^{j+1}. The difference is r e = 0 mod h^{j+1}. For l >= 1: r C^l e = x r C^{l-1}e - m'C^{l-1}e, and both terms vanish mod h^{j+1-l}, by induction and since m' has order j-1.
z e_s = m e + r e gives the statement on v_s. (R3) follows from the hypotheses. QED
*This is Lemma 1 of LOWER. What is new is the distinction between g, which may use every stage, and m', which may only use stages with small errors.* If m' = 0, then nu is a multiple of the evaluation at x: the stage has U_s = y(x) + O(h^{j+1}) (*evaluation stage* of order j) and needs only the integral over [0,x] as a k-row of order j-1. Equal nodes are allowed outside the support of m'.

**Lemma B [P].** *If all functionals on P_{n-1} belong to k-rows of order n-1 ("the front is n-1"), then the method has dense order n: Y(t) = y0 + J sum_{d<n} t^d B_d k has degree <= n, Y(0) = y0, and Y = y mod h^{n+1}; here B_d is the k-row for the coefficient of t^d.* Immediate from the definition.

**LEADS, item 1 [P].** For V' = M(t)V with M graded, a system admissible at k gives V' = MV modulo h^{k+2} as a polynomial, so V modulo h^{k+2}. The claim in LEADS is right.
**LEADS, item 3.** The exact range is n <= 2k+2 (linearization error h^{2k+3}). The interpolant S is not needed, as also shown in [G].

## 2. One generation

r_i = least integer with T(r_i) >= i, T(m) = m(m+1)/2. Delta(q,K) = sum_{i=q+1}^{K} r_i + T(r_K - 1).

**Theorem 1 [P].** *Let a method with s0 stages have dense order q >= 1, and let q+1 <= K <= 2q+1. Then there is a method of dense order K+1 that contains it and has at most s0 + (q+1) + Delta(q,K) + (K-q) stages.*
*Proof.* (a) *Pool.* Add q+1 evaluation stages of order q at new distinct nodes (U_s = Y(x_s), so v_s >= q+1). Together with stage 1 the rows delta_s are q+2 good rows of order q; any q+1 of them give all functionals on P_q. From now on only stages with v_s >= q+1 enter in m'. So all new stages have v_s >= q+1 by Lemma A, as long as the orders are >= q, and (R3) holds for all orders <= 2q+1.
(b) *Pipeline.* Let h = K + r_K - 1, nu a generic functional on P_h, psi_n = nu J^{h-n} on P_n for n = q+1..h. f_q = q, and f_n = max(q, number of i with i + r_i - 1 <= n). Layer n has the stages i = f_{n-1}+1..n with new nodes x_i, **order min(i,K)** and functional psi_n p_i, p_i = product of (t-x_u), i < u <= n. The claim of CONSTRUCT, Theorem 1 ("after layer n all functionals on P_{f_n} belong to good rows of order f_n") holds for n = q by (a). The induction step is the one given there, with Lemma A instead of Lemma 1:
 - the good row for psi_n p_{i-1} is -m', from the claim if i-1 = f_{n-1}, else from stage i-1 (its order min(i-1,K) is >= min(i,K)-1);
 - psi_n p_i J = sum of psi_{n'} q_u, n' = n-1-u, deg q_u <= n-i-u. If i-1 > f_{n-1} and q_u != 0, then n' >= i-1 >= q+1, so layer n' exists, and its rows of order >= min(i,K)-1 include those with i' >= i-1. Their polynomials p_{i'} span degree <= n'-i+1 = n-i-u.
 - front i = f_n > f_{n-1}: T(n-i+1) >= i, and the layers i..n contain the order i (they exist since i >= q+1). Lemma 3 of LOWER applies to generic nu.
 The cap at K is new. It keeps all orders <= 2q+1. Order i in q+1..K-1 occurs in r_i layers, and the stages with i >= K number r_K + T(r_K - 1). This is Delta(q,K).
(c) *z != 0.* As in ORDINARY. The pool has q+2 good evaluations, so there is a null row eps of order q (the divided difference), with all entries nonzero. So (N) and (U) of ORDINARY hold at f = q. After each front f = q+1..K add one free stage of order f <= K with a generic m' among the good rows of order f-1. The proofs of (N), (U) and "all z_u != 0" are then those of ORDINARY; they use only Lemma 1 (here Lemma A), distinct nodes, and that the old z are nonzero (here equal to 1 after scaling). These are at most K-q stages. QED

**Theorem 2 [P].** *D(n) <= (2 sqrt2/3) n^{3/2} + 5n + 2 for the least number D(n) of stages of an explicit method of dense order n, with rational coefficients.*
*Proof.* D(1) = 1, D(2) = 2. For n >= 3 take K = n-1 and q = ceil(n/2) - 1, so q >= 1 and K <= 2q+1 and K >= q+1. T(r_K - 1) < K. So D(n) <= D(q) + sum_{i=q+1}^{n-1} r_i + (q+1) + K + (K-q) = D(q) + sum r_i + 2n - 1. The sums over the generations are over disjoint ranges, and q <= n/2, so the terms 2n-1 add up to at most 4n. r_i <= sqrt(2i) + 1/2, and the sum of r_i over i < n is at most (2 sqrt2/3) n^{3/2} + n/2. QED

*Comparison with [G]:* there one step costs N(n-1) = Delta(0,n-1) + 1, the full linear system. Here the part of the sum up to q is replaced by q+1.

## 3. The endpoint

<F> = integral over [0,1]. A *linear system* (At,Ct,zt): At strictly lower triangular, Ct diagonal, At zt = Ct zt. For it, a row has order j and functional nu if row * w(At,Ct) zt = nu(w(J,t)1) for |w| <= j (LOWER).

**Theorem E [P].** *Let a method have dense order n >= 1, and let x_1 = 0, x_2, ..., x_g be distinct nodes; some of them (the node 0 always) belong to existing stages with v >= n+1, the other g' are new. Let I = n+1-g >= 0, pi(t) = product of (t-x_i), psi(f) = integral over [0,1] of pi(1-s) f(s) ds. Let (At,Ct,zt) be a linear system with n2 stages, admissible at e <= n, with a row rho such that*
 (H1) rho Ct^i has order e and functional psi(t^i .) for 0 <= i <= I; (H2) it has order e+1 for 0 <= i <= I-1;
 (H3) *for every stage s: rho_s != 0 and 1-ct_s is not one of the x_i, or rho_s = 0 and 1-ct_s is one of them.*
*Then there is an explicit method of classical order p = n+e+2 with s0 + g' + n2 stages.* (For I = 0: g = n+1, and rho is any row of order e for psi.)

*Construction.* Choose the predictor Y with Y(x_i) = U_i for the existing stages used. This is possible: add to Y the sum over these i of l_i(t)(U_i - Y(x_i)), with polynomials l_i of degree < g <= n+1 that vanish at 0 and at the other nodes; this is O(h^{n+1}). Evaluate k_i = h f(Y(x_i)) at the new nodes.
F = h f(Y) - Y'. F_pi: the interpolant of the values F(x_i) = k_i - Y'(x_i). Reverse the second system: A2 = At transposed with the stages in reverse order, X2 = 1-Ct reversed, b2 = zt reversed, rho reversed. Let z_s = rho_s/pi(X2_s), and z_s = 1 if rho_s = 0. (The proof works with any nonzero z_s where rho_s = 0, but the tableau depends on the choice, and on the scaling of the linear system's stages in which z_s = 1 is set. The 266-stage method of order 50 (FINDINGS 263) sets it with zt equal to the stage values of the Lemma A construction (unit diagonal in the signed rows); with the normalized system, zt = 1, one gets a different rational method of the same order (`realization/checks/cgpt_order50_a/CHECK.md`, remark R1; `realization/checks/cgpt_order50_b/CHECK.md`, E4).)
y(q): the column on the second part with b2 u(A2,X2) y(q) = <u^, q> for |u| <= e, for polynomials q (CONSTRUCT, (1)); y(q)_s = sum_{d<=e} <(1-t)^d q> (Bt_d)_s, reversed.
Stages s of the second part, in order: U_s = Y(X2_s) + w_s/z_s, G_s = z_s(k_s - Y'(X2_s) - F_pi(X2_s)), w = y(J F_pi) + A2 G. Output y1 = Y(1) + <F_pi> + b2 G. All this is explicit, with coefficients in K.

*Proof.* M = h f'(Y). As in [M], the coefficient of h^m in Y has degree <= min(m,n), so the coefficients of h^m in F and M have degree <= m-1, and F = O(h^{n+1}). Z = y - Y = O(h^{n+1}) satisfies Z' = F + MZ + O(h^{2n+3}), and 2n+3 >= p+1. All equations below are mod h^{p+1}.
*(i) With exact data.* Let w* = y(JF) + A2 P*, P* = M(X2) w*. Then Z(1) = <F> + b2 P*. Expand both sides in M: a term with factors h^{i_1}t^{l_1}, ..., h^{i_k}t^{l_k} of M, l <= i-1, and the part h^m F_m of F gives on the right b2 u(A2,X2) y(JF_m) with u = X^{l_1} A X^{l_2} ... A X^{l_k}, |u| = k-1 + sum l <= sum i - 1 <= p-m-1 <= e. So it equals <u^, JF_m>, the term on the left.
*(ii) The actual data.* By induction w = O(h^{n+1}), so k_s - Y'(X2_s) = F(X2_s) + M w_s/z_s. Write F_m = (F_pi)_m + pi Q_m with deg Q_m <= m-1-g = I-1+a, a = m-n-1 >= 0. With P = M(X2)w we get G = P + rho Q(X2), also where rho_s = 0, because there pi = 0. Hence
 w = y(JF) + A2 P - xi, xi = y(J pi Q) - A2(rho Q(X2)); y1 = Y(1) + <F> + b2 P - (<pi Q> - b2(rho Q(X2))).
*Last bracket:* b2 X2^i rho = <pi t^i> is needed for i <= I-1+a, a <= p-n-1 = e+1, so i <= I+e. Reversed this is rho(1-Ct)^i zt, and it follows from (H1), because Ct^i = Ct^I Ct^{i-I} with i-I <= e.
*xi:* its contribution to b2 P is a sum of terms b2 u xi_m (times products of matrices) with |u| <= p-m-1 = e-a. So we need b2 u A2 X2^i rho = <u^, J(pi t^i)> for i <= I-1+a, |u| <= e-a, 0 <= a <= e. Reversed: the row rho(1-Ct)^i At applied to a word of length |u|. For i <= I-1 the word that starts with At has length <= e+1-a <= e+1, and (H2) applies. For I <= i <= I-1+a (so a >= 1), split off Ct^I; the remaining word has length <= (a-1) + 1 + (e-a) = e, and (H1) applies.
So y1 = Y(1) + Z(1) = y(1) mod h^{p+1} for all f, which is classical order p (the elementary differentials are independent). QED
*Remarks.* With I = 0 and g = n+1 this is the endpoint correction of [M] with n+1 (n new) instead of p evaluations and with p up to 2n+2: the values of F at the second part's own nodes supply the rest of the interpolation. **This answers the question whether the p evaluations can be shared.** (H3) also says how to treat unit columns in F_e: their nodes must lie in the pool.

**Theorem 3 [P].** *a(p) <= (2/3) p^{3/2} + O(p), with rational coefficients.*
*Proof.* n = floor((p-1)/2), e = p-n-2 <= n. Use Theorem 2 for the first part, I = 0 with n new nodes, and for the second part the system of ORDINARY with at most N1(e) + e stages, all zt != 0, distinct nodes and no unit column in F_e.
(H3): pi = t times a polynomial of degree n. The pairing (a,b) -> <t a b> on P_n x P_e is nondegenerate in b, so for n generic nodes x_i the functional psi on P_e is generic. rho = (row of order e for psi) + (generic null row of order e). For each s some row of order e is nonzero at s (property (U)), so rho_s != 0 for all s for generic choices. The x_i also avoid the finitely many numbers 1-ct_s; 1-ct_s = 0 is avoided by scaling the second system (hAt, hCt) first.
Count: D(n) + n + N1(e) + e, n, e = p/2 + O(1), and 2 (2 sqrt2/3)(p/2)^{3/2} = (2/3)p^{3/2}. QED

*Test of Theorems 1-3 [X]:* `theorem_test.py` builds the plain construction (without the extra pool stage and the free stages, whose only purpose is z != 0, and which were never needed) for every order 3..40; the number of stages is D(q) + q + Delta(q,K) per generation and D(n) + n + 1 + Delta(0,e) at the end; the order is exactly p in all cases. Unit columns in F_e (0 to 5 of them) were treated by (H3). Column "plain" of the table.

## 4. Savings in the lower-order terms

Let U_j be the polynomials in P_j killed by all available functionals of order j (LEADS item 5, CONSTRUCT Section 1). A stage of order j with node x and functional nu is possible iff nu vanishes on J U_{j-1} (k-rows) and on (t-x)U_{j-1} (good rows).

- **Lemma C (reusable stages) [P].** *Front K-1, w = dim U_K, 2m <= w. The front K can be reached with w stages, the last m of which are evaluation stages of order K+1 (v >= K+2) at prescribed nodes x_1..x_m, provided the evaluations are independent on the space U' below.* Proof: the polynomials u in U_K whose integrals over [0,x_i] vanish for all i form a space of dimension >= w-m >= m. Choose U' in it with dimension m. Any functional is allowed at order K, so w-m stages can cut U_K down to U'. Now the integrals over [0,x_i] are k-rows of order K. QED. These m stages belong to the next pool, or to the x_i of Theorem E.
- **Lemma D (I > 0) [P].** *Linear system with front e-1, w = dim U_e >= 2I+1. Let psi be a functional, x_1..x_I new nodes, p_i = product of (t-x_u), u > i. The front e can be reached with w stages such that (H1), (H2) hold for the row rho of the last stage, if the psi p_i, i >= 1, are independent on U'.* Proof: U' in {u in U_e: psi(p_0 u) = 0, psi(p_i J u) = 0, i = 1..I}, of dimension I. Cut U_e down to U' with w-I stages. Then stages i = 1..I of order e+1 with functionals psi p_i are possible, with m' = -(row of stage i-1). The rows satisfy rho_i(Ct - x_i) = rho_{i-1}, and the bottom row has order e. So rho_I Ct^i has order e+1 for i <= I-1 and order e for i = I. QED. Each unit of I saves one evaluation.
- **Pairs.** A stage with functional "integral over [0,X]" of order o, followed by the evaluation at X of order o+1. If dim U_{o-1} = 1, spanned by u, then X must be a root of J^2 u, and x is determined. Example: dense order 5 with 8 stages (the number of Owren and Zennaro [Q]): order 4 on [0,X] with Simpson's weights and b_2 = 0, evaluation at X, then three stages.
- If some functionals of order K-1 are still missing (dim U_{K-1} = 1 in most sequences), Lemmas C and D were applied after or during the first single stage; that this works is [X], not proved.

## 5. Sequences

`search.py` looks for short sequences of layers (o1,tau,w) (orders o1, o1+1, ..., tau, ..., tau; w stages; the functional psi from the linear equations above) and pairs. Every step is carried out with random parameters modulo P. It is Dijkstra's algorithm on the vector of dimensions dim U_j, with a heuristic dominance rule, so **the counts are upper bounds and not claimed to be optimal.** Steps that need a root of a polynomial are used only if exactly one root is left after removing the old nodes. So all parameters are rational functions of free parameters. (Allowing other roots gave the same counts for k <= 20.)
The sequences found start with pairs and short layers and continue with a pipeline (layers f+1..f+r, real top rising by one).

## 6. Stage counts and tests

A method of order p consists of: dense order n = floor((p-1)/2) by generations (D(n) stages), n+1-I-(reused stages) evaluations, and a linear system admissible at e = p-n-2 (N(e) stages).

| k | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 16 | 18 | 20 | 25 | 30 | 35 | 40 | 45 | 49 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| N(k) | 2 | 4 | 6 | 8 | 11 | 14 | 18 | 22 | 27 | 31 | 36 | 42 | 47 | 52 | 65 | 78 | 91 | 128 | 170 | 214 | 261 | 314 | 355 |
| D(k) | 1 | 2 | 4 | 6 | 8 | 11 | 15 | 19 | 23 | 28 | 33 | 38 | 44 | 49 | 62 | 76 | 89 | 129 | 174 | 221 | 273 | 330 | 377 |

| p | lower bound | **here** | plain (Thm 3) | D(q)+S_lin(p) | D(n)+p+N(p-n-2) | He-Huang | Gragg | [M], finite | [M], sharper | best known |
|---|---|---|---|---|---|---|---|---|---|---|
| 3 | 3 | 3 | 3 | 4 | 5 |  | 5 |  |  | 3 |
| 4 | 4 | 4 | 4 | 5 | 7 | 4 | 5 | 14 |  | 4 |
| 5 | 6 | 6 | 6 | 8 | 9 |  | 10 | 21 |  | 6 |
| 6 | 7 | 8 | 9 | 10 | 12 | 8 | 10 | 52 |  | 7 |
| 7 | 9 | 10 | 12 | 14 | 15 |  | 17 | 58 |  | 9 |
| 8 | 11 | 12 | 14 | 16 | 18 | 14 | 17 | 76 |  | 11 |
| 9 | 13 | 15 | 18 | 20 | 21 |  | 26 | 101 |  | 13 |
| 10 | 15 | 17 | 23 | 22 | 24 | 22 | 26 | 113 |  | 15 |
| 11 | 17 | 20 | 28 | 27 | 27 |  | 37 |  |  | 17 |
| 12 | 19 | 22 | 31 | 30 | 31 | 32 | 37 | 200 |  | 25 (20) |
| 13 | 22 | 26 | 36 | 36 | 35 |  | 50 |  |  | 35 (23) |
| 14 | 24 | 29 | 39 | 39 | 40 | 44 | 50 |  |  | 35 (26) |
| 15 | 27 | 34 | 44 | 47 | 44 |  | 65 |  |  |  |
| 16 | 29 | 37 | 51 | 51 | 49 | 58 | 65 | 323 |  |  |
| 17 | 32 | 41 | 59 | 59 | 54 |  | 82 |  |  |  |
| 18 | 34 | 45 | 63 | 63 | 59 | 74 | 82 |  |  |  |
| 19 | 37 | 50 | 69 | 72 | 64 |  | 101 |  |  |  |
| 20 | 39 | 55 | 73 | 76 | 70 | 92 | 101 | 522 |  |  |
| 21 | 42 | 61 | 78 | 86 | 76 |  | 122 |  |  |  |
| 22 | 44 | 65 | 82 | 90 | 82 | 112 | 122 |  |  |  |
| 23 | 47 | 71 | 89 | 100 | 87 |  | 145 |  |  |  |
| 24 | 49 | 76 | 98 | 105 | 93 | 134 | 145 |  |  |  |
| 26 | 54 | 87 | 113 | 121 | 106 | 158 | 170 | 792 |  |  |
| 28 | 59 | 99 | 126 | 138 | 119 | 184 | 197 |  |  |  |
| 30 | 64 | 111 | 137 | 153 | 133 | 212 | 226 | 1058 |  |  |
| 32 | 69 | 124 | 149 | 172 | 146 | 242 | 257 |  |  |  |
| 40 | 94 | 180 | 216 | 251 | 207 | 382 | 401 |  |  |  |
| 48 | 109 | 245 | 286 | 342 | 277 | 554 | 577 |  | 600 |  |
| 50 | 114 | 261 | 301 | 364 | 293 | 602 | 626 | 2441 |  |  |
| 60 | 139 | 348 | 393 | 488 | 387 | 872 | 901 |  |  |  |
| 64 | 149 | 387 | 436 | 542 | 428 | 994 | 1025 |  | 948 |  |
| 70 | 164 | 440 | 487 | 618 | 486 | 1192 | 1226 |  |  |  |
| 80 | 189 | 545 | 607 | 768 | 596 | 1562 | 1601 |  |  |  |
| 90 | 214 | 651 | 705 | 921 | 711 | 1982 | 2026 |  |  |  |
| 96 | 229 | 725 | 792 | 1024 | 786 | 2258 | 2305 |  | 1783 |  |
| 100 | 326 | 769 | 835 | 1087 |  | 2452 | 2501 |  |  |  |

Columns. *Lower bound:* `stage_bounds.md` [Q]; `table.py` asserts that no count is below it. *Plain:* the construction of Section 3 without optimized sequences. *D(q)+S_lin(p):* one joined linear method applied to the correction, as in [G], with our D and N (one more stage may be needed in the joining). *D(n)+p+N(p-n-2):* the endpoint correction of [M] as printed, with our D and N, n = floor(p/2). *He-Huang:* (p^2-2p+8)/4, stated by them for even p [Q, not checked; see `stage_bounds.md`]. *Gragg:* ceil(p/2)^2+1, as given in [M]. *[M], finite* and *[M], sharper:* the counts printed in [M] for its two constructions (an unproved variant there has 501 and 798 stages at p = 48 and 64). *Best known:* `stage_bounds.md`; in parentheses the numbers stated by D. K. Zhang [Q, not checked here].

**Tests.**
- [X] p <= 12: all rooted trees up to order p+1 (20299 trees for p = 12): all conditions up to order p hold, and order p+1 fails (`build_small.py`, log). Dense output: all trees up to order n for n = 2..12, same script.
- [X] every order p = 3..100 (all counts: `table.log`): power series in h for a random nonlinear system in dimension 3 (`series.py`): all polynomial terms of degree <= 3, 1/(1+y1+2y2), and 1/((1+y1+2y2)(1+y3)), so vertices with any number of children occur. The first wrong power of h is h^{p+1}, for two random systems. Controls: Stepanov's method gives order 10; after a change of two entries with the row sum kept the order drops to 2. This is a test with one random combination of the conditions of each order, not a check of every tree.
- [X] the same for p = 3..40 with the prime 2147483629 and other random numbers (`build_large_prime2.log`).
- [Q-exact] p = 10, 11, 12, 13, 14 (17, 20, 22, 26, 29 stages): rational coefficients in `methods/`, all conditions over Q (53,272 trees for p = 14), by `verify_file.py`, which does not use the code that builds the methods and generates trees in another way.
- [X] *Negative controls* (`negative.py`): K = 2q+2 in Theorem 1 fails for exactly 1, 3, 10 trees of order 2q+3 for q = 1, 2, 3. This is the number of pairs of trees of order q+1, as expected from the term f''(e,e). In Theorem E, e = n+1 gives order 2n+2 only. So both ranges are sharp for this construction.

**What [X] means.** All random numbers are residues of integers, and every step is a linear solve or the choice of an element of a solution space. The conditions "not zero" and "independent" carry over from residues to the rational construction. A solution space could be larger modulo P than over Q by accident; this is improbable for random parameters (and it would have to happen for both primes), but it is not excluded rigorously. For p = 10..14 the rational coefficients settle the matter. For the plain construction existence over Q is proved. **So for p >= 15 the counts in the column "here" are computed modulo a prime, not proved in characteristic 0.**

**Over the reals [N]** (`convergence.py`, high precision, 4 to 64 steps). The method of order 12 in `methods/order12.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) has all nodes in [0,1], max |a_ij| = 2.1e3, max |b_i| = 314 (the second smallest max |a_ij| among about 30 random choices of small rational parameters; no optimization). Observed orders on two nonlinear problems: 12.38, 12.27, 12.12, 11.99 (Jacobi elliptic functions) and 12.58, 12.29, 12.15, 12.07. In double precision (16 digits) the error stagnates near 3e-15. The other methods have larger coefficients (2.2e5 at order 11, 2.7e9 at order 13).

## 7. LEADS.md, item by item

1. Correct. 2. Correct as a count, but p evaluations are not needed: n+1-I-(reused) suffice, and p may be 2n+2. 3. Correct for n <= 2k+2, S is not needed, and N(n-1) can be replaced by q + Delta(q,n-1). 4. 0.85 becomes 2/3. 5. (a) yes, Theorem E; (b) yes, Theorem 1; (c) 8 stages at dense order 5 are reproduced; (d) the optimum is close to q = n/2 (stored in `dense_plans.json`); (e) the reusable stages of Lemma C.

## 8. What failed or is open

- [C] Optimality. D(n) exceeds N(n-1) by 0, 0, 1, 1, 1, 1, 2, 2 for n = 5..12, so for these methods the nonlinear problem costs hardly more than the linear one. A better constant now needs better linear systems, or an idea beyond joining.
- At p <= 11 the construction is 1 to 3 stages above the known minimum from p = 6 on. I = 1 for e = 3, 4 without an extra stage fails (the linear equations have only the trivial solution). It would give 11 stages at order 8.
- A first version of the search used nodes that coincide with a node in the support of m'. Those sequences are invalid; the builder rejected them. The search now excludes them.
- Dense order 5 with 8 stages and two reusable stages: the condition for the second one has only complex roots (6t^2 - 15Xt + 10X^2) in the variant tried.
- Size of the coefficients for large p: not studied.

## 9. Files and commands

Run in this directory with `PYTHONPATH=.`; one core, under a minute each, except `search.py` and `dp.py` for K >= 33 (up to about 5 minutes per K, under 200 MB; run on the workstation with NLTMAX=9).

    python3 search.py 0 0 1 24          # sequences for linear systems; appends to sequences_0.jsonl
    python3 dp.py 22 4                  # generations; dense_plans.json, sequences_<q>.jsonl
    python3 build_small.py 3 12 13      # all trees
    python3 build_large.py 3 58         # series test (59..100 took a few minutes on the workstation); appends to results.jsonl
    python3 theorem_test.py 3 40        # the proved construction
    python3 -O negative.py              # negative controls
    python3 series.py                   # controls of the series test, cross-check with ../../quadratic/construct/tools.py
    python3 linear_systems.py 22        # linear systems and joins, tested with the same tools.py
    NLBITS=2203 python3 rational.py 12 5600 methods/order12.txt (removed 2026-12-12; see realization/cleanup/METHODS.md) 8 --test
    python3 -I verify_file.py methods/order12.txt (removed 2026-12-12; see realization/cleanup/METHODS.md) 12
    python3 convergence.py methods/order12.txt (removed 2026-12-12; see realization/cleanup/METHODS.md) 60; python3 convergence.py methods/order12.txt (removed 2026-12-12; see realization/cleanup/METHODS.md) 45 2
    python3 table.py

`game.py`: polynomial spaces, layers, pairs. `nl.py`: Lemmas A, C, D, Theorem E, tree tests. `plans.py`: whole methods. `methods/order10.txt` and `order11.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md): NLBITS=4423, seed 0, denominators up to 7; `order13.txt` and `order14.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md): NLBITS=9689, seed 0, 29. `tmp/` is scratch and can be deleted.
