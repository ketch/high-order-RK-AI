# An explicit Runge-Kutta method of order 15 with 30 stages exists: proof and certificate

Date: 2026-12-08. Status: proof by hand plus interval arithmetic. Checked independently with own equations, own ball arithmetic and own tree program: `../../checks/cert15/CHECK.md` (Theorems 1 and F correct; its corrections are included here). Not peer reviewed, not formalized.
Labels: [P] proved here; [X] exact computation; [I] interval arithmetic (own code); [N] numerical; [Q] quoted; [C] open.
BUILD = `../../nonlinear/build/NOTES.md`. EXPLICIT2 = `../explicit2/NOTES.md` (the numerical method).

**Credit.** Linearization about a dense predictor and the adjoint endpoint correction: M. Moenius, doi:10.5281/zenodo.24887326. Seed of the first part: the 11-stage method of order 8 of Cooper and Verner. The use of a method of high order and its endpoint as a seed, and of marks inside the first part: D. K. Zhang (`dzhang314/RKResearch`), who states 31 stages at order 15 [Q]. Equations and starting values: `../explicit/`, EXPLICIT2.

## 1. Results

1. **Theorem 1 [P]+[I].** *There is an explicit Runge-Kutta method with 30 stages and real algebraic coefficients that has classical order 15 (all rooted trees).* Its order is exactly 15. Every coefficient is within 1e-99 of `erk15_30_cert.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md); max |a_ij| = 1688, max |b_i| = 0.82 (EXPLICIT2: 5.9e4 and 95). The method is a new one: the same zero of the equations as in `../explicit2/methods/erk15_30_b.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md), but with w and 1-X_4 exchanged, and other free parameters.
2. **Theorem F [P]** (Section 2), for general orders: a stage of the first part with the error O(h^n) instead of O(h^(n+1)) can replace a stage of the second part, if the second part has a null row of order e+1 with a nonzero last entry, e <= n-2, and the two stages have matching nodes. This proves the statement marked [C] in Section 4 of EXPLICIT2, in a direct way: **no overdetermined linear system has to be solved; the method is given by formulas.**
3. [X] The same formulas give methods over F_131 that satisfy all 141,083 order conditions exactly modulo 131 (Section 7).

Not proved: minimality of 30, or existence of a method with rational coefficients. The coefficients lie in Q(sqrt 21, z), where z is an isolated zero of 20 polynomial equations in 20 unknowns with rational coefficients. The degree of this field was not determined.

## 2. One mark of lower order

Notation as in BUILD. y' = h f(y), y(0) = y0, 0 <= t <= 1, formal power series in h. [h^m] y is a multiple of t^m. P_j: polynomials of degree <= j. J: integral from 0. <F>: integral over [0,1]. Stages U_s = y0 + sum a_si k_i, k_i = h f(U_i), nodes c_s; the stage error is U_s - y(c_s).
*Dense order n:* there is Y = y0 + sum b_i(t) k_i, b_i in P_n, b_i(0) = 0, with Y = y mod h^(n+1).
*Linear system* (At,Ct,zt), n2 stages: At strictly lower triangular, Ct diagonal, At zt = Ct zt. A row r has order j and functional nu in P_j^* if r u(At,Ct) zt = nu(u(J,s)1) for all words u with |u| <= j. A *null row* of order j is a row of order j with functional 0.

**Theorem F [P].** *Given:*
- *a method with s0 stages and dense order n >= 1; distinct numbers x_1 = 0, x_2, ..., x_g, g <= n+1 ("marks"); stages with nodes x_i and errors O(h^(n+1)) for some i, among them i = 1; g' marks have no such stage. pi(t) = prod (t-x_i), I = n+1-g;*
- *0 <= e <= n and a linear system (At,Ct,zt) such that all functionals on P_e belong to rows of order e, with a row rho such that, for psi(f) = <pi(1-s) f(s)>,*
 *(H1) rho Ct^i has order e and functional psi(s^i .) for 0 <= i <= I; (H2) it has order e+1 for 0 <= i <= I-1;*
 *(H3) for every stage s: rho_s != 0 and 1-ct_s is not a mark, or rho_s = 0 and 1-ct_s is a mark;*
- *p = n+e+2, an integer v <= n with 2v >= p, and m >= 0 stages tau_1, ..., tau_m of the first method with errors O(h^v), where tau_i has the node 1-ct of the i-th stage from the end of the linear system;*
- *(H4) null rows eps^1, ..., eps^m of order p-1-v of the linear system, where eps^i has the entry 1 at the i-th stage from the end and 0 at the other m-1 of the last m stages.*

*Then there is an explicit method of classical order p with s0 + g' + n2 - m stages. Its coefficients are rational functions of the data.*

For m = 0 the statement is contained in Theorem E of BUILD, which allows e <= n, while the hypotheses on v here force e <= n-2. (With v <= n+1 in place of v <= n the proof is unchanged and the case m = 0 is all of Theorem E; remark of the checker.) For v = n the conditions read: e <= n-2, and the null rows have order e+1. With K = n-1 this is the case "marks of order K" of EXPLICIT2.

*Construction.* Reverse the linear system: A2 = At transposed, stages in reverse order; X2 = 1-Ct, b2 = zt, rho and eps^i are reversed too. Now tau_i belongs to stage i of the second part. Read backwards (the adjoint of the integral from 0 on [0,1] is the integral to 1), the orders say, for words u:
 (1) b2 u(A2,X2) y(a) = <u(J,t)a>, |u| <= e, a a polynomial; y(a) is the column sum_{d<=e} <(1-t)^d a> Bt_d, reversed, where Bt_d is a row of order e for the coefficient of s^d;
 (2) b2 u(A2,X2) X2^i rho = <u(J,t)(pi t^i)> for i <= I, |u| <= e and for i <= I-1, |u| <= e+1;
 (3) b2 u(A2,X2) eps^i = 0 for |u| <= p-1-v.
(For (1): <a(t) g(1-t)> with g = u~(J,1-s)1, a polynomial of degree <= e, u~ = u read backwards.)
- Correct Y by sum l_i(t)(U_i - Y(x_i)) over the marks with a stage, with l_i in P_{g-1} the Lagrange polynomials of the marks. This is O(h^(n+1)). So Y(x_i) = U_i, and [h^j]Y has degree <= min(j,n). Evaluate k at Y(x_i) for the other g' marks.
- F = h f(Y) - Y'. F(x_i) = k_i - Y'(x_i) is known. F_pi in P_{g-1}: the interpolant of these values.
- z_s = rho_s/pi(X2_s), or z_s = 1 if rho_s = 0.
- For s = 1, ..., n2 in turn:
 G_s = z_s (k_s - Y'(X2_s) - F_pi(X2_s)), U_s = Y(X2_s) + w_s/z_s, where
 s <= m: the stage is tau_s, not a new one. So U_s and k_s are given, w_s = z_s(U_s - Y(X2_s)), and **eta_s := w_s - y(JF_pi)_s - (A2 G)_s**;
 s > m: w_s = y(JF_pi)_s + (A2 G)_s + eta_s, **eta_s := sum_{i<=m} eta_i eps^i_s**.
- Output y1 = Y(1) + <F_pi> + b2 G.

Each U_s with s > m uses only earlier stages, so the method is explicit. By (H4), eta = sum_{i<=m} eta_i eps^i holds at all stages, and
 w = y(JF_pi) + A2 G + eta. (4)

*Proof of the order.* All equations are modulo h^(p+1). Let M = h f'(Y), Z = y-Y.
(i) *Sizes.* F = O(h^(n+1)), Z = O(h^(n+1)). For s <= m, w_s = O(h^v), because v <= n. By induction on s all G_s, eta_i and w_s are O(h^v). [h^j]F and [h^j]M have degree <= j-1.
(ii) *Linearization.* Z' = F + MZ + O(h^(2n+3)). k_s = h f(Y(X2_s)) + M(X2_s) w_s/z_s + O(h^(2v+1)). Both remainders vanish, since 2n+1 >= 2v+1 >= p+1. Hence, with P = M(X2)w,
 G_s = z_s(F-F_pi)(X2_s) + P_s.
(iii) *Interpolation error.* [h^j](F-F_pi) = pi Q_j with deg Q_j <= j-1-g = I-1+a, a = j-n-1 (Q_j = 0 if this is negative, and for j <= n). Also z_s pi(X2_s) = rho_s in both cases of (H3). So G = P + Q(X2)rho, and
 w = y(JF) + A2 P - xi + eta, xi = y(J pi Q) - A2 Q(X2) rho,
 y1 = Y(1) + <F> + b2 P - (<pi Q> - b2 Q(X2) rho).
(iv) *The last bracket is 0.* Needed: b2 X2^i rho = <pi t^i> for i <= I-1+a, a <= p-n-1 = e+1, so i <= I+e. For i <= I this is (2) with the empty word. For i > I write X2^i = X2^(i-I) X2^I and use (2) with the word X2^(i-I) of length <= e.
(v) *Expansion of b2 P.* Insert w repeatedly in P = M(X2)w. b2 P is a sum of terms in which the factors h^(i_1)t^(l_1), ..., h^(i_k)t^(l_k) of M (k >= 1, l <= i-1) act on [h^j] of y(JF), -xi or eta. The scalar factor is b2 u (.) with u = X2^(l_1) A2 X2^(l_2) ... A2 X2^(l_k), and
 |u| = k-1 + sum l <= sum i - 1 <= p-j-1.
 - *y(JF):* j >= n+1, so |u| <= e, and by (1) the factor is <u(J,t) J F_j>. This is the corresponding term of <MZ>, where Z = J(F+MZ).
 - *xi:* j = n+1+a, |u| <= e-a, 0 <= a <= e. Needed: b2 u A2 X2^i rho = <u(J,t) J(pi t^i)> for i <= I-1+a. For i <= I-1 the word u A2 has length <= e+1; use (2). For i >= I (so a >= 1) the word u A2 X2^(i-I) has length <= (e-a)+1+(a-1) = e; use (2) with X2^I. With (1) for a = J(pi t^i), b2 u xi_j = 0.
 - *eta:* eta = sum_i eta_i eps^i, where eta_i is a vector-valued series that starts with h^v. So j >= v, |u| <= p-v-1, and the factor is 0 by (3).
So y1 = Y(1) + <F + MZ> = Y(1) + Z(1) = y(1) mod h^(p+1) for all f. This is classical order p, since the elementary differentials are independent. QED

**Corollary (how (H4) is obtained for m = 1, v = n) [P].** *Let the last I >= 1 stages of the linear system be a chain: stage i of the chain has the node X_i, the functional psi p_i, p_i = prod_{u>i}(s-X_u), order e+1, and a row r_i that has a nonzero entry at this stage and 0 at all later ones; rho = r_I. Let w = 1-X_I, and let the first stage have ct = 0, zt = 1. If there is r in P_{I-1} with*
 *<pi r f> = f(1) for all f in P_{e+1}, and r(w) != 0,*
*then (H4) holds.*
*Proof.* p_1, ..., p_I is a basis of P_{I-1}, so r(1-s) = sum a_i p_i(s). At s = X_I only p_I = 1 is nonzero, so a_I = r(w). On P_{e+1}, f(0) = sum a_i psi(p_i f). The unit row delta_1 has every order and the functional f(0). So eps = delta_1 - sum a_i r_i is a null row of order e+1. Its last entry is -a_I times the entry of r_I (if the system has more than one stage), which is not 0. QED

In EXPLICIT2 the common stage is counted in the first part. Its chain has I-1 stages, pi (t-w) takes the role of pi, and the condition is the same.

*Why the linear system of EXPLICIT2 is consistent:* Theorem F gives a solution. *Why O(h^(K+1)) is needed there:* eta has the size of the error of tau_1.
*Sharpness:* with a null row of order e only, the proof gives order at least p-1, and the order was exactly p-1 in all tests (Section 7 and `../../checks/cert15/`).

## 3. First part: dense order 8 with 18 stages, for arbitrary X1, X2, W

*Good rows* (nonlinear sense, BUILD Section 1) and Lemma A of BUILD: a stage with node x, order j and functional nu in P_j^* can be added if nu(J .) is a functional of a k-row of order j-1 and nu((t-x) .) of a good row of order j-1 whose support avoids the node x, 2v_s >= j+1 there, and z != 0. Then r = z delta_s - m is good of order j with functional nu.

E_x: evaluation at x. I_x: integral over [0,x]. mu = I_1.
**Seed.** Stages 1 to 11: Cooper and Verner's method over Q(sqrt 21). [X] (`cv_check.py`): order 8; weights 0 at the stages 2 to 7; errors O(h^5) at the stages 8 to 11; stage 1 is exact. Stage 12: the endpoint, error O(h^9), good of order 8 with functional E_1.
The rows b C^i are good of order j for i+j <= 7, with functional mu t^i: (R1) is clear; (R2): for l+i+k <= 7 the component h^k of b C^(l+i) U consists of order conditions of trees with at most 8 vertices; (R3): 2*5 >= j+1.
q = t(1-t)(2t-1)(7t^2-7t+1). It vanishes at 0 and 1 and is orthogonal to 1, t, t^2 [X, `selftest.py`].

| stage | node | order | functional | conditions on the functional |
|---|---|---|---|---|
| 13 = S | s1, free | 6 | nu | nu(q) = 1, nu(tq) = s1, nu(Jq) = 0, free on 1, t, t^2, t^3 |
| 14 = T | s2 = T(t(t-s1)q)/T((t-s1)q) | 7 | I_X2 - b1 E_X1 - b2 I_X1 - b3 E_W | b_i from T = 0 on Jq, JJq, J(tq) |
| 15 = H | s3 = H(tJq)/H(Jq) | 7 | I_X1 - c E_W | c from H(JJq) = 0 |
| 16 | W | 7 | E_W | |
| 17 | X1 | 8 | E_X1 | |
| 18 | X2 | 8 | E_X2 | |

*Why each stage is possible [P].* A functional on P_j is a combination of given independent functionals if and only if it vanishes on their common kernel. Independence is certified (nonzero pivots), so the dimension of each kernel is known.
- S: the functionals E_0, E_1, mu, mu t, mu t^2 on P_5 have the kernel <q>. nu(Jq) = 0 = nu((t-s1)q).
- T: E_0, E_1, mu, mu t, nu on P_6 have a kernel of dimension 2. It contains Jq (by parts) and (t-s1)q. These are independent: from Jq = c(t-s1)q follows q = cq + c(t-s1)q', so q' = 0 at a zero of q other than s1, but q has five simple zeros. Needed: T = 0 on J of them: yes, by the choice of b_i. T = 0 on (t-s2)(t-s1)q: choice of s2. T = 0 on (t-s2)Jq: yes, since tJq = J(tq) + JJq.
- H: also T((t-s1)q) != 0 (certified) and T(Jq) = 0, so with T the kernel on P_6 is <Jq>. H(JJq) = 0, and H((t-s3)Jq) = 0 by the choice of s3.
- W: H(Jq) != 0 (certified), so there are seven independent functionals on P_6, and I_W is a combination. For an evaluation stage m' = 0, z = 1, and by Lemma A the error is O(h^(j+1)), **here O(h^8)**.
- X1: I_X1 = H + cE_W is available at order 7. X2: I_X2 = T + b1 E_X1 + b2 I_X1 + b3 E_W too. Errors O(h^9).
- E_0, E_1, mu, T, H, E_W, E_X1, E_X2 are independent on P_7 (certified). So the front is 7, and the dense order is 8 (Lemma B of BUILD).
- All stages in the supports of the rows have errors O(h^5), and 2*5 >= j+1 for j <= 8.

Scaling: for a != 0 multiply A by a. The nodes are multiplied by a; the marks are 0, a, aX1, aX2 with errors O(h^9), and tau_1 = stage 16 has the node aW and the error O(h^8).

## 4. Second part: 13 stages, n = 8, e = 5, g = 4, I = 5

Variable s = 1-t. Marks 0, m1, m2, m3, pi(t) = t(t-m1)(t-m2)(t-m3); w is the node of tau_1. Chain nodes X_1 (free), X_2, X_3, X_4, X_5 = 1-w; p_i = prod_{u>i}(s-X_u), i = 0..5; psi as in Theorem F.
Lemma 1 of `../../quadratic/lower/NOTES.md` (linear version of Lemma A; the proof is the same): with rows g, m' of order j-1 for nu(J .), -nu((s-x) .), m = m'(Ct-x)^(-1), the new stage has the row g + mAt, node x, zeta = nu(1) + m zt, and r = delta - m has order j and functional nu. No condition on zeta.

**Seed**, stages 1 to 4: a rational 4-stage method of order 4 with nodes 0, u, v, 1, scaled to [0,d]. Stage 5: its endpoint. Functionals: E_0 (every order), E_d (order 4), I_d (order 3). q = s(s-d)(2s-d).

| stage | node | order | functional |
|---|---|---|---|
| 6 = S | sigma1, free | 4 | nu(q) = 1, nu(sq) = sigma1, nu(Jq) = 0, nu(1) = nu(s) = 0 |
| 7 = T | sigma2 = T(s(s-sigma1)q)/T((s-sigma1)q) | 5 | T = psi(p_1 J .) |
| 8 = H | sigma3 = H(sJq)/H(Jq) | 5 | H = psi p_0 |
| 8+i, i = 1..5 | X_i | 6 | psi p_i |

**Equations.** (A) T = 0 on Jq, JJq, J(sq). (B) psi(p_2 J .) is in the span of E_0, T, H, psi p_1 on P_5. (C) psi(p_3 J .) is in the span of E_0, T, H, psi p_1, psi p_2 on P_5. (D) <pi r f> = f(1) on P_6 for some r in P_4.

*Why each stage is possible, if (A), (B), (C) hold [P].*
- S: E_0, E_d, I_d on P_3 have the kernel <q>; as in Section 3.
- T: E_0, E_d, nu on P_4 have the kernel <Jq, (s-sigma1)q>; as in Section 3, with (A).
- H: with T the kernel on P_4 is <Jq>. H((s-sigma3)Jq) = 0 by the choice of sigma3. H(JJq) = 0: H(f) = psi p_1((s-X_1)f), psi p_1(JJq) = T(Jq) = 0, and sJJq = J(J(sq)) + 2 JJJq, so psi p_1(sJJq) = T(J(sq)) + 2T(JJq) = 0.
- Chain stage i: -nu((s-X_i) .) = -psi p_{i-1}, so m' is minus the row of the previous stage (for i = 1 the row of H, order 5). g: i = 1: the row of T. i = 2: (B). i = 3: (C). i = 4, 5: E_0, T, H, psi p_1, psi p_2, psi p_3 are independent on P_5 (certified), so they give all functionals. This also shows that the system is admissible at e = 5.
- (H1), (H2): rho = r_5 and r_i(Ct-X_i) = r_{i-1}, r_0 = row of H. So rho Ct^i is a combination of r_5, ..., r_1 for i <= 4 (order 6), and for i = 5 of these and r_0 (order 5); the functionals are psi(s^i .).
- (H3): all rho_s != 0 and all pi(1-ct_s) != 0 (certified).
- (H4): the corollary, with (D); the last entry of eps is certified to be nonzero. v = n = 8, p = 15, 2v = 16 >= 15.

Number of stages: s0 + g' + n2 - m = 18 + 0 + 13 - 1 = 30. p = 8+5+2 = 15.

## 5. The equations as a square system

Unknowns: d, w, m1, m2, m3, X2, X3, X4, and multipliers l1..l3 for (B), k1..k4 for (C), r0..r4 for (D): 20. H = psi p_1(s .) - X_1 psi p_1, so X_1 drops out of the spans. E_0 is removed by using only f = s, ..., s^5. Equations: 3 (A) + 5 (B) + 5 (C) + 7 (D) = 20, polynomials with rational coefficients (`equations.py`).
w and 1-X_4 enter only through a symmetric function, so they can be exchanged (two methods from each zero). [N] Three real zeros are known from `../explicit/candidates/red3b_br0_1.jsonl`, six with the exchange. All six gave methods in `scan.py` (in a first test run).

## 6. Certificate [I]

`certify.py` (Python integers only; intervals with end points in 2^-1000 Z, rounded outward):
1. *Krawczyk's test* for the 20 equations on a box of radius 2^-700 around the rational center in `param.json`. Passed: so there is exactly one zero in the box, the Jacobian matrix is nonsingular there, and the coordinates are algebraic numbers (isolated zero of polynomials over Q).
2. The construction of Sections 2 to 4 with intervals for the zero and for sqrt 21; the free parameters are rational. All certified inequalities are collected by `Rec.nonzero`: pivots (independence), differences of nodes, z, rho_s, pi(1-ct_s), the numbers named in Sections 3 and 4. A linear system is solved from a square part with certified pivots. The remaining equations hold by the proofs above; as a test, their intervals contain 0.
3. Output: enclosures of all coefficients (`enclosures.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md)).

| | `certify.log` |
|---|---|
| Krawczyk's test | norm of 1-YF' at most 1.3e-194 (Y: approximate inverse), radius of the enclosure at most 2.0e-285 |
| zero | d = 0.466238504357, w = 0.793610835686, marks 0.196347574937, 0.382917447051, 0.590895490752, X2 = 0.585928676044, X3 = -0.046551645197, X4 = 0.938886847591 |
| free parameters | a = m3, aX1 = m2, aX2 = m1, s1 = 57/100, nu_S = 1, 1/2, 1/3, 1/4 on 1, t, t^2, t^3; seed nodes 7/20, 89/100; X_1 = 9/100, sigma1 = 49/50 |
| certified inequalities | 341; the smallest number is H(Jq) = 3.4e-9 (second part) |
| equations that hold by the proofs | 126, all intervals contain 0 and lie in [-6.3e-267, 6.3e-267] |
| coefficients | radius at most 2.6e-267 (in the file: multiples of 2^-400) |

**Final test from the enclosures** (`check_trees.py`, own ball arithmetic, no code of the construction): all 141,083 conditions through order 15 have defects |gamma b.Phi - 1| <= 2^-343 (6e-104), and the intervals contain 0. All 235,381 conditions of order 16 are proved to fail [I]. So the order is exactly 15 (`trees.log`).
This is a test, not the proof: an interval that contains 0 does not prove equality. The proof is Theorem F with Sections 3 to 6.

## 7. Controls and exact tests

- [X] **Prime fields** (`modp.py`, `modp.log`). For primes p with 21 a square, all solutions of the equations over F_p with w, m_i, X_i in F_p were enumerated, with the exceptions named below (the equations are linear in the coefficients of (s-X2)(s-X3)(s-X4)), and the same `build.py` was run over F_p. For p = 131 this gives two methods (one zero and the exchange of w and 1-X_4): **0 of 141,083 conditions fail modulo 131**, and more than 233,000 of the 235,381 conditions of order 16 fail. After a change of one entry at least 190 of the 200 conditions through order 8 fail. The other primes between 100 and 180 gave no method (p = 109, 127, 151, 163, 167: no solution; p = 101, 173: only rejected ones). Not enumerated: solutions where the three linear equations are dependent or X2, X3, X4 are not distinct. Most solutions over F_p are degenerate (for example sigma2 = d) and are rejected by the recorded inequalities. So the inequalities are needed: the equations have degenerate solutions that are not methods.
- [I] *Null row of order 5 instead of 6* (`certify.py ... null5`): the method has order exactly 14. All conditions through order 14 pass, 30,130 of the 87,811 of order 15 are proved to fail. So the condition (D) is what gives order 15.
- [I] *X_2 changed by 1e-30* (`shift`): `certify.py` stops at stage T, "should be 0".
- [I] *One coefficient changed by 1e-30* with the row sum kept: conditions fail from order 3 on (87,810 of 87,811 at order 15).
- [N] `../explicit2/series_test.py` (three random systems) on the decimal file: relative defects at most 3e-95 through h^15, between 8e-9 and 2e-4 at h^16 (`series.log`).

## 8. Attempts and open points

- A solution in a small number field was not looked for systematically. The zeros are isolated in the variables of Section 5 (X_1 is free but does not enter). Already m1, m2, m3 are three of the zeros of a polynomial of degree 8 with one parameter, so the degree is probably large [C].
- [C] *More freedom:* T and H only have to span psi(p_1 J .), psi p_0 modulo E_0. T = psi(p_1 J .) + beta psi p_0 with beta != 0 gives one more equation, H(JJq) = 0, and one more unknown, and then X_1 enters. By counting one expects curves of further solutions. Not tried.
- Theorem F applies to order 20 with 49 stages in EXPLICIT2 (n = 10, e = 8, v = 10, 2v = p) if the hypotheses hold exactly; there they are known only numerically, and no certificate was made (more than 30 stages).
- Size of the coefficients: the largest entry, a_{20,17} = 1688, was the same in both good parameter sets found for this zero and these roles of the marks. `scan.py` was stopped after about 3 minutes on two cores, so the other five choices of the zero were hardly searched. No further optimization.

## 9. What a checker should look at

1. Theorem F: (H4) and step (v), the term eta; step (ii), 2v >= p.
2. Sections 3 and 4: the kernels, and that Lemma A of BUILD is applied with the right orders and valuations, mainly for the stages 16 to 18 of the first part.
3. That `equations.py` is (A) to (D), and that `build.py` records every inequality that the text uses.

## 10. Files and commands (this directory; one core, under 20 s each except the last; only Python where nothing else is said; output files must not exist)

    python3 -B selftest.py                                  # selftest.log: interval operations, derivatives, q
    python3 -B cv_check.py                                  # cv_check.log
    python3 -B certify.py param.json enclosures.txt (removed 2026-12-12; see realization/cleanup/METHODS.md)         # certify.log
    python3 -I check_trees.py enclosures.txt (removed 2026-12-12; see realization/cleanup/METHODS.md) 16             # trees.log
    python3 -B certify.py param.json tmp/n5.txt (removed 2026-12-12; see realization/cleanup/METHODS.md) null5 ; python3 -I check_trees.py tmp/n5.txt (removed 2026-12-12; see realization/cleanup/METHODS.md) 15      # controls.log
    python3 -B certify.py param.json tmp/sh.txt shift
    python3 -I check_trees.py enclosures.txt (removed 2026-12-12; see realization/cleanup/METHODS.md) 15 a 25 9
    python3 -B decimals.py enclosures.txt erk15_30_cert.txt (removed 2026-12-12; see realization/cleanup/METHODS.md)
    python3 -B modp.py 100 180                              # modp.log; needs numpy, numba; 50 s

`arith.py`: intervals, differentiation, prime fields. `build.py`: Sections 2 to 4 over any of these number types. `equations.py`: Section 5. `start.py`: Newton's method from the candidates (needs numpy; not part of the proof). `scan.py`: search for free parameters with small coefficients (not part of the proof). `tmp/` is scratch.
