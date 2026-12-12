# Diagonally implicit methods with few stages

Date: 2026-12-08. Status: proofs by hand and exact computations. **Checked independently in `../../checks/dirk_upper/CHECK.md`: all theorems correct, no wrong stage count found among 104 rebuilt entries.** That file has a shorter proof of the SDIRK theorem with the better bound p^2/8 + 15p/8, and says which table rows are proved over Q or the reals and which only modulo a prime (all rows for general DIRK methods are of the last kind). Not peer reviewed, not formalized.
Labels: [P] proved here; [X] computed exactly modulo P = 2147483579 (Section 8 says what this proves); [Q] quoted; [H] heuristic.
Sources: the linearization about a dense predictor and the endpoint correction are due to M. Moenius (doi:10.5281/zenodo.24887326). PROOF = `../../nonlinear/PROOF.md`, CONSTRUCT = `../../quadratic/construct/NOTES.md`, LOWER = `../../quadratic/lower/NOTES.md`, BUILD = `../../nonlinear/build/NOTES.md`. Zhang: D. K. Zhang, `dzhang314/RKResearch`, revision c225b7b0, tables as in `../LEADS.md`; AI-generated, not checked here.

**Current status (2026-12-12):** the DIRK counts in this note (the tables of Section 7 and the paragraph "Added after the check" in Section 9) are those of its construction. The best DIRK methods now have 20, 23, 26, 29, 32, 36, 39 stages at orders 14-20, below Zhang's explicit counts there (FINDINGS 70, 75, 79, 88, 94, 104, 125; `../../../README.md`).

Notation. A is lower triangular, c = A1, C = diag(c). P_j: polynomials in t of degree <= j. J: integral from 0. A word w(A,C) of length |w| acts on polynomials by A -> J, C -> t; w^ = w(J,t)1. <f>: integral over [0,1]. *Linear problems:* y' = M(t)y, that is, b w(A,C)1 = <w^> for |w| <= p-1. *Nonlinear problems:* all rooted trees. A row r has *order j* and functional nu in P_j^* if r w(A,C)1 = nu(w^) for |w| <= j. A is *admissible at k* if every functional on P_k belongs to a row of order k. *Invertible:* all a_ii != 0. *SDIRK:* all a_ii = gamma != 0. A stage is implicit if a_ii != 0.

## 1. Results

1. **[P] Invertible diagonal, even order.** Order 2q needs at least q(q+1)/2 stages, already for linear problems. The extrapolated implicit midpoint rule has order 2q with exactly q(q+1)/2 stages, also for nonlinear problems (classical; also listed by Zhang). **So the minimum is q(q+1)/2 = p(p+2)/8.** For order 2q-1 the lower bound is ceil(q^2/2).
2. **[P] SDIRK, nonlinear problems.** *For every rational gamma != 0 and every p >= 3 there is an SDIRK method of classical order p with diagonal gamma, rational coefficients and at most p^2/8 + 17p/8 stages.* With 1., **p^2/8 is the right leading term for SDIRK and for invertible DIRK, for linear and for nonlinear problems.**
3. [P] The least number of stages of an invertible system admissible at k is floor((k+2)^2/4). For SDIRK systems this number is attained for k <= 19 [X]; over Q we prove floor((k+1)^2/4) + k.
4. [P] **General joining (Theorem 3).** Two systems can be joined to order p if and only if two families of polynomials are orthogonal. This contains Theorem 2 of CONSTRUCT, holds for lower triangular matrices, and saves up to 5 stages in the tables.
5. [P] **General DIRK:** an implicit stage can be replaced by two explicit ones (Theorem 8), so implicit stages lower the number of stages of admissible systems by at most a factor of 2. In our constructions the gain does not grow: for admissible systems it is 2 or 3 at k = 7..12 and 1 at k = 14, 16, 18, 20. **We found no improvement of the constant 2/3, and no proof that it is impossible.**
6. [X] Tables for p <= 40, Section 7.

## 2. Useful orders, and the lower bound for an invertible diagonal

Let U_s(j) be the set of polynomials sum a_w w^, |w| <= j, for which sum a_w w(A,C)1 vanishes at the stages 1..s. By duality a functional on P_j belongs to a row of order j supported on the stages <= s if and only if it vanishes on U_s(j). Stage s is *useful* at j if U_s(j) != U_{s-1}(j); the dimension then drops by one.

**Lemma 1 [P].** *The useful orders of a stage s form an interval. If a_ss != 0, it has at most two elements.*
Proof. Consider the combinations of words of length <= j whose columns vanish before s. s is useful at j if and only if the value at s is not zero for all of them, but zero for those with polynomial 0. The first property is preserved if j increases, the second if j decreases. Let H be the largest useful order. The value at s defines nu on U_{s-1}(H), and for u in U_{s-1}(H-1): nu(Ju) = kappa nu(u), nu(tu) = x nu(u), kappa = a_ss, x = c_s. If s is useful at H-2, take u in U_{s-1}(H-2) with nu(u) != 0. From tJ - Jt = J^2, 0 = nu((tJ-Jt-J^2)u) = -kappa^2 nu(u). So kappa = 0. QED (This is lead 3 of `../LEADS.md` in a direct form.)

**Theorem 2 [P]** (part (b) and its attainment at even orders are already in Zhang's repository, see `../lower/NOTES.md`). *Let all a_ii != 0. (a) A system admissible at k has at least floor((k+2)^2/4) stages. (b) Order 2q needs at least q(q+1)/2 stages, order 2q-1 at least ceil(q^2/2), for linear problems.*
Proof. Let u_j be the number of stages useful at j and g_j the number of those whose first useful order is j. By Lemma 1, u_j <= g_j + g_{j-1}. So the number of stages with a useful order <= k is at least u_k + u_{k-2} + ... (*).
(a) u_j = j+1 for j <= k, and (k+1) + (k-1) + ... = floor((k+2)^2/4).
(b) Let n be the number of stages. If sum a_w w^ is in U_n(j), it is orthogonal to P_{p-1-j}. So U_n(j) = 0 for 2j <= p-1, and dim U_n(q) <= 1 if p = 2q. Stages with a useful order <= k are pivots of E_k (the columns w(A,C)1, |w| <= k), so (*) bounds dim E_k.
p = 2q: dim E_q >= q + (q-1) + (q-3) + ... = q + floor(q^2/4). The rows b w(A,C), |w| <= q-1, have dimension >= floor((q+1)^2/4) by the same argument for the transposed and reversed method, and those with polynomial 0 have dimension >= floor((q+1)^2/4) - q. They are orthogonal to E_q. The sum is floor(q^2/4) + floor((q+1)^2/4) = q(q+1)/2.
p = 2q-1: the same with E_{q-1} gives 2 floor((q+1)^2/4) - q = ceil(q^2/2). QED
(From p = 9 on these are the lower bounds in Zhang's SDIRK column; at p = 6, 7, 8 his bounds are larger by one.)

**The bound (a) is attained [P]: midpoint chains.** On a chain with step h, nodes t_i = (i-1/2)h and A_h f(t_i) = h(sum_{j<i} f(t_j) + f(t_i)/2), let Sf be the polynomial with Sf(t+h/2) - Sf(t-h/2) = h f(t), Sf(0) = 0. Then A_h f = (Sf(t+h/2) + Sf(t-h/2))/2, which is even in h. So w(A_h,C)1 = sum_i h^{2i} q_i(t), q_0 = w^, deg q_i <= |w|-2i. Take g = floor(k/2)+1 step sizes with different squares and more than k stages in each chain. E_k is contained in the span of the columns (h_l^{2i} t^d)_l, 2i+d <= k; their number is floor((k+2)^2/4). If a combination vanishes, then q_0 = 0 (Vandermonde), so the chains are admissible at k. The compression of `cgpt/asymptotic-stage-growth.md` (earliest independent rows) keeps the diagonal entries of the selected stages. QED

dim E_k, k = 0..9, for extrapolation with the step sizes 1, 1/2, ..., 1/g, g as small as possible and long chains [X, `families.py`]:

| | dim E_k | step sizes needed for k |
|---|---|---|
| implicit Euler | 1 2 4 7 11 16 22 29 37 46 = 1+k(k+1)/2 | k |
| implicit midpoint | 1 2 4 6 9 12 16 20 25 30 = floor((k+2)^2/4) | floor(k/2)+1 |
| trapezoidal rule | 1 2 3 5 7 10 13 17 21 26 = 1+floor((k+1)^2/4) | ceil(k/2) |

The trapezoidal rule needs less because its one explicit stage, with the functional f(0), is useful at all orders. For SDIRK the midpoint chains cannot be used, since their diagonal entries h/2 differ.

## 3. Adding a stage with a diagonal entry; joining

**Lemma 2' (adding a stage) [P].** *Let j >= 1, nu in P_j^*, kappa and x numbers, x different from the nodes in the support of m'. Let g and m' be rows of order j-1 with the functionals nu((J-kappa)f) and -nu((t-x)f). Let m = m'(C-x)^{-1} and z = nu(1) + m1 != 0. The new stage s with the row*
 A_s = kappa delta_s + (g + m(A-kappa))/z
*has node x, and r = z delta_s - m has order j and functional nu. Nonlinear sense (rows as in PROOF, step 1, v_i = valuation of the stage error e_i): if 2v_i >= j+1 on supp m', then r has order j in that sense and v_s >= min(j+1, v_i on supp m').*
Proof. rA = kappa r + g and r(C-x) = -m' by definition. Row sum: z c_s = kappa z + g1 + mc - kappa m1 = nu(t) + mc = xz, as in PROOF. Linear sense: r A w 1 = kappa nu(w^) + nu((J-kappa)w^) = nu(Jw^), and r C w 1 = nu(t w^), by induction on |w|.
Nonlinear sense. (R1) is as in PROOF. rU = nu(1)y0 + rAk = nu(1)y0 + kappa rk + gk, and gk = nu((J-kappa)y') mod h^{j+1}. Since r y(c) = nu(y) mod h^{j+1}, re = kappa(rk - nu(y')) mod h^{j+1}. (1)
Let re = O(h^i), 1 <= i <= j (true for i = 1). Then rC^l e = x rC^{l-1}e - m'C^{l-1}e = O(h^{min(i,j+1-l)}), and z e_s = me + re gives v_s >= min(v_i on supp m', i). In rk - nu(y') the linear terms h^a(matrix) rC^{a-1}e are O(h^{min(i+1,j+2)}), and the quadratic terms are O(h^{min(j+2,2i+1)}). So (1) gives re = O(h^{i+1}). After j steps re = O(h^{j+1}), which is (R2) for l = 0; l >= 1 and the bound for v_s follow. QED
The first stage has x = kappa. For kappa != 0 it has order 1, the functional f(kappa) and v = 2; for kappa = 0 all orders and the functional f(0).

*In terms of the spaces U(j):* a move (j,x,kappa,nu) is possible if nu vanishes on S = (J-kappa)U(j-1) + (t-x)U(j-1), and it replaces U(i) by its intersection with the kernel of nu for i <= j.

**Theorem 3 (joining) [P].** *Let z1 != 0 and let (A1,C1,z1) be a system with A1 lower triangular, C1 diagonal, A1 z1 = C1 z1, and U(j) the polynomials sum a_w w^, |w| <= j, with sum a_w w(A1,C1)z1 = 0. Let (A2,C2,b2) be a second system, A2 lower triangular, C2 diagonal without a node of C1. For a word u let u^ be its row polynomial, <u^ f> = <u(J,t)f>, and let V(i) be the set of sums sum a_u u^, |u| <= i, with sum a_u b2 u(A2,C2) = 0. There are A = [[A1,0],[B,A2]], weights b = (b1,b2) and z = (z1,z2) with Az = Cz of order p for linear problems if and only if*
 (O) <fg> = 0 for f in U(j), g in V(i), i+j = p-1.
Proof. *Necessary:* let f and g come from combinations v and u. The column vz is zero on the first block, the row bu is zero on the second. So <gf> = b u v z = 0.
*Sufficient:* let W_j be the span of the words of length <= j in the free algebra, K(j) the kernel of v -> v(A1,C1)z1 on W_j, H(u,v) = <u^ v^>, L = A or C, L_i the blocks. We construct a linear map sigma: K(p-1) -> K^{n2} with
 (i) sigma(Lv) = L_2 sigma(v) for v in K(p-2); (ii) b2 u(A2,C2) sigma(v) = H(u,v) for v in K(j), |u| <= p-1-j.
Let sigma be defined on K(j). On K(j) + AK(j) + CK(j) it is given by (i). This is consistent: if v0 + Av1 + Cv2 = 0, then v1 and v2 have length <= j-1, and (i) was used for them. (ii) holds there because H(u,Lv) = H(uL,v). On a complement in K(j+1) choose sigma(v) as a solution of (ii) for |u| <= p-2-j; it exists by (O). For v = A-C in K(1), whose polynomial is 0, choose sigma = 0.
Extend sigma to any linear map on W_{p-1}. By (i), sigma(Lv) - L_2 sigma(v), v in W_{p-2}, depends only on v(A1,C1)z1. So there are matrices R_L with sigma(Lv) = R_L v(A1,C1)z1 + L_2 sigma(v). With L' = [[L_1,0],[R_L,L_2]] and z' = (z1,sigma(1)) we get v(A',C')z' = (v(A1,C1)z1, sigma(v)) for |v| <= p-1. By (ii) with u = 1, <w^> - b2 sigma(w) depends only on w(A1,C1)z1, |w| <= p-1; this defines b1. A'z' = C'z' because sigma(A-C) = 0. C1 and C2 have no common node, so a block change of coordinates makes C' diagonal. It keeps the diagonal blocks of A'. QED
- If the systems are admissible at e and e', then U(j) = 0 for j <= e and V(i) = 0 for i <= e', and (O) holds for p = e+e'+2. This is Theorem 2 of CONSTRUCT.
- For an ordinary tableau all z_s must be nonzero; this was verified in all entries of the tables, not proved. [X]
- `joining.py` carries out the proof. Test: the extrapolated midpoint rules with 3, 6 and 10 stages were cut at every stage (two cuts have a common node) and joined again: the order is 2q, and for order 2q+1 condition (O) fails.

**Matched joining.** For e+e'+3 = p only U(e+1) and V(e'+1) must be orthogonal. If some functionals f -> <gf>, g in V(e'+1), are already used for stages useful at e and e+1, fewer stages are needed at the end. In the last level of an SDIRK system with a stages, about the last a/2 stages can be chosen in this way by linear equations. This gives the column "linear" in the SDIRK table, at most 5 stages above the lower bound for p <= 40.

## 4. SDIRK systems with about k^2/4 stages

Fix gamma != 0 in a field K of characteristic 0. *Level k* starts with U(k-1) = 0, U(k) = U, U(j) = P_j for j > k. First *single* stages of order k are added; any functional on P_k is possible. They cut U down to a subspace Y. Then a = dim Y *double* stages of order k+1, useful at k and k+1, are added. Each needs a node x and nu in P_{k+1}^* that vanishes on
 S_x(Y) = (J-gamma)Y + (t-x)Y and not on Y, for the present Y.
Then Y and U(k+1) lose one dimension each, and at the end dim U(k+1) = k+2-a. Since dim S_x(Y) <= 2 dim Y, the equations leave a solution nu as long as 2 dim Y < dim U(k+1), and this persists.

**Lemma 4 [P].** *Let D_k = {j : 1 <= j <= k, j = k mod 2}, |D_k| = ceil(k/2). For suitable c_{k,j} (c_{k,1} = 0) let*
 u_{k,j} = t^j - gamma j^2 t^{j-1} + c_{k,j}, Y_k = span(u_{k,j}, j in D_k), W_{k+1} = span(1) + Y_{k+1}.
*Then level k can lead from Y_k to U(k+1) = W_{k+1}: the stages j in D_k, in decreasing order, with nodes x = (2j+1)gamma. Before the stage j, Y = span(u_{k,i}, i <= j), and dim S_x(Y) = 2 dim Y.*
Proof. The degrees show that P_{k+1} = Y_k + W_{k+1} is a direct sum. Modulo W_{k+1} and lower u_{k,i}: t u_{k,j} - u_{k+1,j+1} = gamma((j+1)^2-j^2) t^j + ..., so t u_{k,j} = (2j+1)gamma u_{k,j}. In the same way J u_{k,j} - u_{k+1,j+1}/(j+1) = gamma(j+1-j)t^j + ..., so J u_{k,j} = gamma u_{k,j}. Let nu be the coordinate of u_{k,j} in this decomposition. It vanishes on S_x(Y) and on W_{k+1}, not on Y.
*Dimension.* Put d_i = (i+1)(J-gamma)u_{k,i} - (t-x)u_{k,i}. The coefficient of t^i in d_i is x-(2i+1)gamma. For i < j it is not 0, so (J-gamma)u_{k,i} and d_i have the degrees i+1 and i. All these degrees are different. They span a space Z in P_{j-1} with the degrees 1..j-1 (k odd) or 2..j-1 (k even). (J-gamma)u_{k,j} has degree j+1. Finally d_j = -gamma^2 j^3 t^{j-1} + j c_{k,j}(t+gamma) for j >= 2. It remains to choose c_{k,j} such that d_j is not in Z; this excludes at most one value of c_{k,j} if t+gamma is not in Z. For k even t+gamma has degree 1 and is not in Z. For k odd and j >= 3, Z is the kernel in P_{j-1} of a functional zeta with zeta(1) = 1, and d_1 = (x-3gamma)t - gamma(x-2gamma) gives zeta(t) = gamma(2j-1)/(2j-2) != -gamma. For j = 1, Z = 0 and d_1 = -gamma^2. QED

**Lemma 5 (generic choices) [P].** *For level k = 1 with U = span(t-gamma), for level k >= 2 with one single stage, and for a level that starts with U(k) = P_k, k >= 2, with k+1-ceil(k/2) single stages, followed by any number of levels of the second kind: the nodes can be chosen pairwise different and all z_s nonzero, with rational parameters if gamma is rational.*
Proof. *Irreducibility.* Consider all sequences of choices (functionals of single stages, nodes of the last single stage of each level, pairs (x,nu) for double stages) for which dim S_x(Y) = 2 dim Y at every double stage, nu is nonzero on Y, and (2) below holds. For given earlier choices the pairs (x,nu) with dim S_x(Y) = 2 dim Y form a vector bundle over an open set of x. So step by step the set of sequences is an open subset of a vector bundle over an open subset of (earlier set) x (line). It is irreducible, with dense K-points, and it is not empty: Lemma 4 gives a point (a single stage cuts W_k = span(1) + Y_k down to Y_k). The special point has equal nodes, but nodes do not matter for the polynomial spaces. Hence the choices can be made successively; at each step all choices outside a proper closed subset can be continued to the end, and x can avoid any finite set.
 (2): if y is in U but not in Y (U: before the last single stage of the level, with node x_v), then (t-x_v)y is not in S_{x_v}(Y), and dim S_{x_v}(Y) = 2 dim Y.
At the special point y = 1 and x_v is generic. For k even t-x_v has degree 1, and S has the degrees 2..k+1. For k odd, S is the kernel of a functional zeta with zeta(t) = gamma(x-2gamma)/(x-3gamma) zeta(1), and zeta(t-x) is a nonzero multiple of x^2-4gamma x+2gamma^2 for generic x. So (2) holds for generic x_v.
*z for single stages.* z is a linear form in nu (for a linear choice of m'), and z = 1 for nu(f) = f(x).
*z for double stages.* Let v be the stage added just before (in the same level). As a function of (x,nu), z = nu(1) + sum_i m'_i/(c_i-x). At x = c_v only the term i = v is singular. m'_v is a nonzero multiple of nu((t-c_v)y), where y is in the space Y before v but not after v: the functional of m' is -nu((t-x)f), and all other rows of order k are older than v and vanish on y. If v is a double stage, then (t-c_v)y is not in S_{c_v}(Y), because S_{c_v}(Y + Ky) has dimension 2 dim Y + 2; if v is a single stage, this is (2). So some admissible nu at x = c_v has m'_v != 0, z has a pole there, and z is not identically 0.
*Level 1.* The only double stage has nu(t)/nu(1) = gamma(x-2gamma)/(x-3gamma), and z = -gamma^2 nu(1)/((x-3gamma)(gamma-x)) != 0. QED

**Theorem 4 [P].** *For k >= 1 there is an SDIRK system with diagonal gamma, distinct nodes, z = 1, admissible at k, with N(k) = floor((k+1)^2/4) + k stages, rational if gamma is. For every stage some row of order k is nonzero there.*
Proof. First stage, level 1 (one stage), levels 2..k-1 with 1 + ceil(i/2) stages, and at level k only single stages, 1 + ceil(k/2) of them (one if k = 1). The sum is 1 + floor((k+1)^2/4) + k-1.
Last statement, by induction: let it hold for k-1. For a single stage of order k choose m' generic among the rows of order k-1, and nu(1) generic; this gives a generic nu in P_k^*. Then r = z delta_s - m'(C-x)^{-1} is nonzero at s and at all stages where rows of order k-1 are nonzero. The other stages of the levels k-1 and k have their own rows, of order >= k-1 or k. (The stages of level k-1 are covered by the statement for k-1 or by their own rows of order k.) QED

*With algebraic nodes:* if 2 dim Y = dim U(k+1) (k even), the first double stage needs a root x of the determinant of S_x(Y), a polynomial of degree <= dim Y. Then no single stages are needed before the last level, and the count is floor((k+2)^2/4), the minimum. [X] for k <= 19 (`sdirk.py`, and the systems used in the table); the roots are simple.

## 5. SDIRK methods for nonlinear problems

**Theorem 5 (dense output) [P].** *There is an SDIRK method with diagonal gamma and dense order n (PROOF, step 4) with D(n) <= n^2/4 + 5n/2 stages, rational if gamma is.*
Proof. D(1) = 1, D(2) = 2 (first stage; one single stage of order 1). Let n >= 3, K' = n-1, q = ceil(n/2)-1, so q >= 1 and q+1 <= K' <= 2q+1. Take a method with dense order q and output Y. Add q+1 stages of order q with the functionals f(x_i), by Lemma 2' with m' = 0: U_i = Y(x_i) + gamma(k_i - Y'(x_i)), v_i >= q+1. They give all functionals of order q. Now run the levels q+1, ..., K', starting with U(q+1) = P_{q+1}, in the nonlinear sense; 2(q+1) >= j+1 for all orders j <= K' <= 2q+1. Lemma 5 applies. At the end all functionals of order K' are available, and the dense order is K'+1 = n.
Count: D(n) <= D(q) + (q+1) + (q+2-ceil((q+1)/2)) + sum_{k=q+1}^{n-1} ceil(k/2) + (n-2-q) <= D(q) + (n^2-q^2)/4 + 5n/4 - q/4, and q <= n/2. Induction. QED

**Theorem 6 (endpoint) [P].** *Let 0 <= e <= n, a method of dense order n >= 1 with s0 stages, a number gamma, and a system (At, Ct = diag(At 1)), At lower triangular, with n2 stages, admissible at e, such that at every stage some row of order e is nonzero. Then there is a method of classical order p = n+e+2 with s0 + (n+1) + n2 stages. The diagonal entries of the new stages are gamma (n+1 times) and those of At.*
Proof. This is PROOF, step 5, with two changes. *Construction.* Let x_1..x_{n+1} be distinct, pi = product of (t-x_i), F = h f(Y) - Y', M = h f'(Y). Add the stages U_i = Y(x_i) + gamma G_i, G_i = k_i - Y'(x_i). Then G_i = F(x_i) + gamma M(x_i)G_i mod h^{2n+3}, so G_i = H(x_i) with H = sum_{l>=0} gamma^l M^l F. As for F, the coefficient of h^m in H has degree <= m-1, and H = O(h^{n+1}). Let H_pi be the interpolant of the G_i.
A2, X2, b2, rho, z_s = rho_s/pi(X2_s), y(a) as in PROOF. For the stages of the second part
 U_s = Y(X2_s) + w_s/z_s, G_s = z_s(k_s - Y'(X2_s) - H_pi(X2_s)), **w = y((J-gamma)H_pi) + gamma z H_pi(X2) + A2 G**, y1 = Y(1) + <H_pi> + b2 G.
Since k_s enters U_s with the coefficient (A2)_ss, the diagonal entries are those of At.
*Order*, mod h^{p+1}, p+1 <= 2n+3. Z = y-Y satisfies Z' = F + MZ, and F = H - gamma MH. With P* = Z'-H: P* = M(Z - gamma H), Z - gamma H = (J-gamma)H + J P*, Z(1) = <H> + <P*>. (3)
Let H - H_pi = pi Q; the coefficient Q_m of h^m has degree <= m-n-2. Then G = P + Q(X2)rho with P = M(X2)w', w' = w - gamma z H(X2), and
 w' = y((J-gamma)H) + A2 P - xi, xi = y((J-gamma)pi Q) - (A2-gamma)Q(X2)rho, y1 = Y(1) + <H> + b2 P - (<pi Q> - b2 Q(X2)rho).
This is the discrete form of (3). As in PROOF, b2 u y(a) = <u(J,t)a> and b2 u rho = <u(J,t)pi> for |u| <= e. So the last bracket is 0. Insert w' repeatedly into b2 P: the words before y((J-gamma)H_m) or xi_m have length <= p-m-1 <= e; the first terms are those of <P*>, and the second are 0, because the words u A2 X2^i and u X2^i, i <= m-n-2, have length <= e. QED
(rho_s != 0 for all s and generic x_i, and x_i different from the nodes X2: as in PROOF; here pi is a product of n+1 free factors, and they span P_{n+1}, which contains P_e.)

**Theorem 7 [P].** *SDIRK methods of classical order p >= 3 with any rational diagonal gamma != 0, rational coefficients and at most p^2/8 + 17p/8 stages exist.*
Proof. n = floor((p-1)/2), e = floor(p/2)-1 <= n, At from Theorem 4 with the same gamma. For p = 3 the count is 1+2+1 = 4. For p >= 4 it is at most n^2/4 + 7n/2 + 1 + (e+1)^2/4 + e, with n <= (p-1)/2 and e+1 <= p/2. QED

## 6. General DIRK: does an implicit diagonal help for large p?

**Theorem 8 [P].** *Let a system with distinct nodes be admissible at k, with n_e explicit and n_i implicit stages. Then there is an explicit system (A,C,z), Az = Cz, admissible at k, with at most n_e + 2n_i stages.*
Proof. We carry out the moves of the stages one after the other and keep U'(j) contained in U(j) for all j <= k. For an explicit stage with largest useful order H and value functional nu on U(H) (extended to P_H), the same move is possible for U', since the conditions concern U'(H-1), a subspace of U(H-1); if H > k use k. For an implicit stage nu vanishes on U(H-2) by Lemma 1. *First* explicit move: order H-1, functional nu on P_{H-1}. For u in U'(H-2): nu(Ju) = kappa nu(u) = 0 and nu(tu) = 0. *Second:* order H, functional nu. Now nu = 0 on U'(H-1), so nu(Ju) = kappa nu(u) = 0 and nu(tu) = 0. Both nodes are free. (A move of order 0 is the first stage of the explicit system, with node 0 and the functional f(0), which is available at all orders.) Distinct nodes and LOWER, Lemma 1, give the system. QED [X] for k = 3, 4, 6, 8, 10 (`tests.py`).

*What this says.* (i) With the lower bound, an implicit stage contributes at most 2 to the sum (k+1)(k+2)/2 of the numbers of useful orders. Systems with O(k^{3/2}) stages need about sqrt(k) per stage on average, so this sum is carried by explicit stages. (ii) In the pipeline of CONSTRUCT a layer of m stages has stages with 1, 2, ..., m useful orders. [H] Only the two shortest could be merged into an implicit one, which would save at most one stage per layer, O(k) in total. (iii) Even this is not possible for long layers: if a layer has rows r_2 (implicit, kappa), r_3, r_4 of the orders f+2, f+3, f+4 (f: front) with r_i(C-x_i) = r_{i-1} and r_iA = theta_i r_{i-1} modulo older rows, then tJ-Jt = J^2 gives theta_3 = kappa/(kappa+x_2-x_3), theta_4(x_4-x_3) = 0 and theta_3 - theta_4 - theta_4 theta_3 = 0, so x_4 = x_3 and C is not diagonalizable. [P for this form of layers]
So an improved constant would need systems in which a positive fraction of all stages has at most two useful orders. We have no such construction, and no proof that there is none. The upper bound for DIRK remains that for explicit methods, (2/3)p^{3/2} + 4p (PROOF).

**Moves with implicit stages that help at moderate k** (`dsearch.py`):
- ('C',o,m): functionals f -> (J^m f)(X), ..., (Jf)(X), f(X) of the orders o, ..., o+m, m <= 2. The first stage has the node X - m kappa; from J^m(tu) = tJ^m u - mJ^{m+1}u the only condition is (J^{m+1}u)(X) = kappa (J^m u)(X) on U(o-1). If U(o-1) = span(u), this gives kappa for free X. The others are explicit with node X. For m = 3 two stages with node X would be coupled.
- ('H',o): an implicit stage of order o and an explicit one of order o+1 with 3 useful orders, theta_3 as above.
- ('S',o,k): one stage, explicit or implicit.
Together with the explicit layers and pairs of BUILD, number of stages of systems admissible at k [X]:

| k | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 16 | 18 | 20 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| DIRK | 2 | 3 | 5 | 7 | 10 | 13 | 16 | 20 | 24 | 29 | 34 | 40 | 46 | 51 | 64 | 77 | 90 |
| explicit (BUILD) | 2 | 4 | 6 | 8 | 11 | 14 | 18 | 22 | 27 | 31 | 36 | 42 | 47 | 52 | 65 | 78 | 91 |

The search is a shortest-path search on the dimensions of U(j) with a heuristic rule for dropping states. The counts are not claimed to be optimal.
Nonlinear DIRK methods: the generations of BUILD with Lemma 2' (dense order 3 with 3 stages, 4 with 5, 9 with 21, 10 with 25; explicit 4, 6, 23, 28), and its Theorem E (reused evaluations, shared interpolation nodes) with a lower triangular second block. The proof of Theorem E does not use that A2 is strictly triangular; I checked this by reading it, and the methods were tested.

## 7. Tables [X]

Every method was built modulo P and tested from A and b only: linear problems by the closure of the stacked columns (all words); nonlinear problems by all rooted trees up to order p+1 for p <= 11 (1842 trees of order 11, 4766 of order 12), up to order 8 for larger p, and by power series in h for a random nonlinear system in dimension 2 (rational right-hand side, vertices with any number of children). Order p+1 fails in all cases. `table.py` asserts that no count is below Theorem 2 or Zhang's lower bounds.

**SDIRK.** "Linear" and "nonlinear": algebraic nodes; "rational": rational coefficients. "Lower bound": Theorem 2. Extrapolated midpoint (invertible, not SDIRK): q(q+1)/2, q = ceil(p/2).

| p | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 | 16 | 17 | 18 | 19 | 20 | 24 | 30 | 36 | 40 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| lower bound | 5 | 6 | 8 | 10 | 13 | 15 | 18 | 21 | 25 | 28 | 32 | 36 | 41 | 45 | 50 | 55 | 78 | 120 | 171 | 210 |
| midpoint extrapolation | 6 | 6 | 10 | 10 | 15 | 15 | 21 | 21 | 28 | 28 | 36 | 36 | 45 | 45 | 55 | 55 | 78 | 120 | 171 | 210 |
| **linear** | 5 | 7 | 9 | 11 | 14 | 17 | 20 | 23 | 26 | 30 | 34 | 38 | 43 | 48 | **53** | **58** | 81 | 124 | 176 | 215 |
| linear, rational | 6 | 8 | 10 | 13 | 16 | 19 | 23 | 27 | 31 | 35 | 39 | 44 | 49 | 54 | 60 | 66 | 91 | 137 | 192 | 233 |
| nonlinear | 7 | 9 | 12 | 14 | 17 | 20 | 26 | 29 | 34 | 38 | 44 | 48 | 53 | 58 | 65 | 70 | 98 | 145 | 202 | 245 |
| nonlinear, rational | 7 | 9 | 12 | 15 | 19 | 22 | 28 | 32 | 37 | 41 | 47 | 52 | 58 | 63 | 70 | 76 | 106 | 155 | 215 | 260 |
| Zhang, SDIRK, nonlinear [Q] | 5 | 7 | 9 | 11 | 13 | 17 | 20 | 23 | 26 | 30 | 34 | 38 | 43 | 48 | 54 | 59 | | | | |

For linear problems our counts agree with Zhang's counts for nonlinear problems except at p = 9 (one more) and p = 19, 20 (one less). For nonlinear problems his are lower by up to 11 (p <= 20).

**DIRK** (first stage explicit).

| p | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 | 16 | 17 | 18 | 19 | 20 | 24 | 30 | 36 | 40 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| **linear** | 5 | 6 | 7 | 9 | 11 | 13 | 16 | 19 | 22 | 25 | 28 | 31 | 34 | 38 | 42 | 46 | 65 | 99 | 142 | 166 |
| nonlinear | 6 | 7 | 9 | 11 | 13 | 15 | 19 | 21 | 25 | 28 | 32 | 35 | 39 | 43 | 47 | 51 | 72 | 110 | 150 | 178 |
| explicit, nonlinear (BUILD) | 6 | 8 | 10 | 12 | 15 | 17 | 20 | 22 | 26 | 29 | 34 | 37 | 41 | 45 | 50 | 55 | 76 | 111 | | 180 |
| explicit lower bound [Q] | 6 | 7 | 9 | 11 | 13 | 15 | 17 | 19 | 22 | 24 | 27 | 29 | 32 | 34 | 37 | 39 | 49 | 64 | 82 | 94 |
| Zhang, DIRK lower [Q] | 4 | 5 | 7 | 8 | 10 | 11 | 13 | 15 | 18 | 19 | 21 | 22 | 24 | 25 | 27 | 29 | | | | |
| Zhang, DIRK upper [Q] | 4 | 5 | 7 | 8 | 10 | 12 | 14 | 15 | 18 | 21 | 24 | 27 | 30 | 34 | 38 | 42 | | | | |

**Except for p = 7 (linear) our DIRK counts are above Zhang's** (at p = 20 by 4 for linear and 9 for nonlinear problems). For 5 <= p <= 11 the linear DIRK methods have fewer stages than any explicit method can have. All orders 4..40 are in `table.log`. The matched search was run for p = 7..20, 22, 24, 30 and 40 (no improvement at 40 in the time allowed); the other linear entries are plain joins.

## 8. What [X] proves

- *SDIRK, rational:* the parameters are residues of integers. The construction consists of solutions of linear systems whose matrices have the largest possible rank modulo P, and of inequalities. Both carry over to the same construction over Q. So these counts hold over Q. For "nonlinear, rational" the statement is also proved in general (Theorems 5 to 7).
- *SDIRK, algebraic nodes:* in addition simple roots modulo P are used. They lift to the P-adic integers (Hensel), and the ranks stay the same there. So the methods exist over a number field. **Whether the roots can be chosen real was not examined.**
- *DIRK sequences:* a solution space could be larger modulo P than over Q by accident. This is improbable; the runs for p <= 20 to 30 were repeated with the prime 2147483629 and other random numbers and gave the same counts (`prime2_*.log`). It is not excluded rigorously.

## 9. What failed or is open

- SDIRK with the minimum q(q+1)/2 at p = 2q: (O) then requires U(q) to be exactly the orthogonal complement of V(q-1) in P_q. These are polynomial equations in all parameters; I used only linear equations and single roots. Zhang's bounds at p = 6, 7, 8 show that the minimum is not always attained.
- Nonlinear SDIRK: the counts exceed the lower bound by 35 at p = 40, because of the n+1 extra evaluations and those at the start of each generation. Reusing evaluations as in BUILD was not tried for SDIRK. (There the predictor is changed so that it passes through the stages; with n+1 nodes different from 0 the degree would be n+1.)
- A chain method with one gamma and different step sizes: the uniform chains A = gamma + sigma S/(1-S) (S: shift) satisfy a relation [C,A] = quadratic polynomial in A that cannot be extrapolated to [C,A] = A^2, because gamma is the same in all chains. [argument on paper, not a proof of impossibility]
- DIRK methods that start with an implicit stage were not searched; they are needed for Zhang's 3, 4, 5 stages at p = 4, 5, 6.
- Matched joining also applies to explicit linear methods; not done here.
- Size of the coefficients and stability: not studied.

**Added after the check.** Explicit methods are DIRK methods, and Zhang states explicit methods with 17, 20, 23, 26, 31, 34, 38, 42, 46, 51 stages for p = 11..20. Our nonlinear DIRK counts (19, 21, 25, 28, 32, 35, 39, 43, 47, 51) are not below these. In Section 1, item 5, the nodes must be distinct, and the explicit system obtained may have some z_s = 0.

## 10. Files and commands

One core, each command under a minute and under 300 MB. Run in this directory.

    python3 families.py                       # dim E_k of simple families; midpoint extrapolation
    python3 tests.py                          # Lemma 4 for k <= 24, Lemma 1, Theorem 8, negative controls
    python3 joining.py                        # Theorem 3: cut and join again
    python3 sdirk.py 16                       # SDIRK systems, from the definition
    python3 sdirk_linear_table.py 2 40; python3 sdirk_matched.py 3 26      # and 27 29, 30 32, 33 34, ..., 39 40
    python3 sdirk_nonlinear_table.py 3 11 12; python3 sdirk_nonlinear_table.py 12 22 8      # and 23 30, ..., 39 40
    python3 dsearch.py 0 0 1 14               # sequences (stored in dseq_0.jsonl, k <= 21); python3 ddp.py 20 3: dense orders
    python3 dbuild.py 4 40                    # linear DIRK methods, plain joins
    python3 msearch.py 20 25 1; python3 mbuild.py                          # matched joins: search, build and test
    python3 dnl.py 4 11 12; python3 dnl.py 12 40 8                         # nonlinear DIRK methods
    DIRKP=2147483629 NLP=2147483629 python3 dnl.py 4 24 9                  # another prime
    python3 bounds.py                         # the counts in the proofs against the stated bounds
    python3 table.py

`core.py`: arithmetic, Lemma 2', tests from the definitions. `nonlin.py`: Theorems 5 and 6. `dsearch.py`, `dnl.py` import `game.py` and `nl.py` from `../../nonlinear/build/`.
