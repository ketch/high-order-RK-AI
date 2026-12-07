# Check of `realization/dirk/upper/NOTES.md`

Date: 2026-12-08. Independent check: every step derived by hand, own programs for the construction and for the order tests. Not peer reviewed, not formalized.
Labels: [P] proved (by hand, checked or rederived here); [X] computed exactly (over Q, or modulo a prime if stated); [Q] quoted, not checked here. Nothing here is a floating-point result.
NOTES = the file checked; PROOF = `../../nonlinear/PROOF.md`; BUILD = `../../nonlinear/build/NOTES.md`; LOWER-D = `../../dirk/lower/NOTES.md`.
The linearization about a dense predictor and the adjoint endpoint correction are due to M. Moenius (doi:10.5281/zenodo.24887326). The comparison tables and the lower bound for an invertible diagonal are also in D. K. Zhang's repository `dzhang314/RKResearch` [Q].

## Verdict

1. **SDIRK, nonlinear problems, at most p^2/8 + 17p/8 stages for p >= 3: correct [P].** It holds for every rational gamma != 0, with rational coefficients, and all diagonal entries equal gamma. No gap was found in Lemmas 2', 4, 5 and Theorems 4 to 7. Lemma 4 is proved for all k, not only for the k <= 24 that were tested. The same construction gives the slightly better bound **p^2/8 + 15p/8** (Section 2). With the lower bound p(p+2)/8 the leading term p^2/8 is determined.
2. **Minimum q(q+1)/2 at order 2q for an invertible diagonal: correct [P]**, for linear and nonlinear problems. The lower bound and the remark that the midpoint rule attains it are already in Zhang's repository according to LOWER-D; NOTES should credit this in Theorem 2, not only in the comparison.
3. **Joining (Theorem 3), adding a stage (Lemma 2'), replacing implicit stages (Theorem 8): correct [P]**, with two small additions: Theorem 3 needs z1 != 0, and the "factor 2" in Section 1, item 5, is proved only for systems with distinct nodes and for explicit systems (A,C,z) in which some z_s may vanish.
4. **Tables: no wrong stage count found [X].** 104 entries were rebuilt with the author's programs and tested with ours. What the entries prove differs by row; see Section 5. Two entries of the quoted row "explicit lower bound" are inconsistent with each other (Section 6).

## 1. Step by step

| Step | Result | What was examined |
|---|---|---|
| Lemma 1 | correct | Both properties in the proof are monotone in j, so the useful orders form an interval. The argument applies to every useful H with H-2 useful, so "largest" is not needed (and need not exist). It does not use A1 = c, so it applies to the reversed method, where b(A-1+C) = 0 may fail. |
| Theorem 2 | correct | U_n(j) = 0 for 2j <= p-1 and dim U_n(q) <= 1 for p = 2q; the rows of length <= q-1 with polynomial 0 are orthogonal to E_q. The sums are right. The same bound as LOWER-D, Theorem 6 (there from the diagonal entries -a_ii^2 of CA-AC-A^2; I rederived this too: R = CA-AC-A^2 maps E_j into the columns with polynomial 0, and Rx has the same first nonzero position as x). |
| Midpoint chains | correct | A_h is even in h; weights 2i+d <= k; compression keeps the diagonal entries because row i of the compression uses only selected stages <= i. |
| Lemma 2', linear | correct | rA = kappa r + g, r(C-x) = -m', row sum xz. |
| Lemma 2', nonlinear | correct | Stages are the unique solutions in formal power series: U = y0 + (older) + kappa h f(U) is a contraction in powers of h. Then re = kappa(rk - nu(y')) mod h^{j+1}; re = O(h^i) gives rk - nu(y') = O(h^{min(i+1, j+2)}), also for the quadratic terms, since min over the support of r of 2v+1 is >= min(j+2, 2i+1). After j steps (R2) holds. g is used only through gk and g1, so it may be a k-row in the sense of BUILD; this is needed for the evaluations from Y. |
| Theorem 3 | correct if z1 != 0 | *Consistency of sigma:* words are free, so v0 + Av1 + Cv2 = 0 forces v0 = -Av1 - Cv2 with |v1|, |v2| <= j-1, and (i) was already used for them. K(0) = 0 needs z1 != 0; then K(0)+AK(0)+CK(0) = 0, and sigma(A-C) = 0 is a free choice, allowed by (ii) because (A-C)^ = 0. (If z1 = 0 the choice would contradict (i).) Solvability on a complement is exactly (O) with i = p-2-j and length j+1. |
| Lemma 4 | correct, all k | All formulas rederived, including d_i in full: the coefficient of t^{i-1} is gamma i^2((i+1)gamma - x), and the terms with c_{k,i} are c_{k,i}(it + x - (i+1)gamma). The condition on c_{k,j} involves only c_{k,i} with i < j, so the choice is possible one after the other. Exactly over Q, c_{k,j} = 0 works for gamma = 1, k <= 26 and gamma = -2/3, k <= 20 [X]; the proof does not need this. |
| Lemma 5, irreducibility | correct | Each step is an open subset of a vector bundle over an open subset of (previous set) x (line), so irreducible with dense K-points. The special point shows that it is not empty. The maps between the steps are open, so the sequences that can be continued form a nonempty open set at each step, and its fibers are open in irreducible fibers. The condition dim S_x(Y) = 2 dim Y (the largest possible value) is essential here, since otherwise the rank could jump near the special point. |
| Lemma 5, poles | correct | The known rows of order k have independent functionals, so m' is unique and polynomial in (x,nu). m'_v = -z_v nu((t-x)y)/nu_v(y). x = c_v lies in the open set where dim S_x(Y) = 2 dim Y (by the condition at v, or by (2)), and some nu there has m'_v != 0. All other c_i differ from c_v. So z has a pole along x = c_v and is not identically 0. Level 1: numerator -gamma^2, verified. |
| Theorem 4 | correct | Count verified. The last statement is needed in Theorem 6; the induction should be read as: the row of the first single stage of level k is nonzero at all older stages. |
| Theorem 5 | correct | n = 3, 4 (q = 1) are covered, since the level then starts at k = 2. The pool rows replace all earlier rows, so every stage used in m' has v >= q+1, and 2(q+1) >= K'+1. |
| Theorem 6 | correct | Derived independently. The term gamma z H_pi(X2) is exactly what turns M w into M(w - gamma z H), the discrete form of Z' - H = M(Z - gamma H). [h^m]H has degree <= m-1 because F = (1 - gamma M)H. The longest word is (p-m-1)+1+(m-n-2) = e. A2 need not be strictly triangular: w = O(h^{n+1}) follows because k_s depends on w_s with a factor h. |
| Diagonal entries | all equal gamma | First stage; stages of Lemma 2' (kappa = gamma); evaluations Y(x)+gamma(k-Y'(x)) in both places; second part: (A2)_ss z_s/z_s = (A2)_ss, unchanged by reversal. Asserted in every test. |
| Theorem 7 | correct | p = 3: 1+2+1 = 4. For p >= 4 the sum is at most p^2/8 + 17p/8 - 27/16. |
| Theorem 8 | correct | Uses that nu = value at s is defined on U(H), and vanishes on U(H-2). If H-1 is not useful, or H > k, one explicit stage is enough. Nodes: only those of the explicit stages are kept, so these must be distinct. |
| Section 6 (iii) | correct | The three relations were rederived; theta_3 = 0 is impossible for kappa != 0, so theta_4 != 0 and x_4 = x_3. |
| Theorem E, lower triangular A2 | correct | Strictness is used in BUILD only to say that the method is explicit and that w = O(h^{n+1}); the second follows as in Theorem 6. |
| Moves 'C', 'H', 'S' and the search | not proved | Checked only through the resulting methods. |

## 2. A short complete proof of claim (1), with a slightly better constant

**Theorem [P].** *For every rational gamma != 0 and every p >= 3 there is a rational Runge-Kutta method of classical order p with A lower triangular, all a_ii = gamma, and at most p^2/8 + 15p/8 stages.*

Used from PROOF: step 1 (rows of order j in the linear and the nonlinear sense, (R1)-(R3), and rk = nu(y') mod h^{j+2}), the definition of dense order in step 4, and (2) in step 5. Notation: P_j polynomials of degree <= j, J integral from 0, <f> integral over [0,1], K = Q. All functionals are on spaces P_j.

**1. Adding a stage.** Lemma 2' of NOTES: *for nu in P_j^*, j >= 1, a new node x, rows g and m' of order j-1 for nu((J-kappa)f) and -nu((t-x)f), m = m'(C-x)^{-1}, and z = nu(1)+m1 != 0, the stage with the row kappa delta_s + (g+m(A-kappa))/z has node x, and r = z delta_s - m has order j and functional nu. In the nonlinear sense let 2v_i >= j+1 on supp m'; then v_s >= min(j+1, v_i on supp m').*
Proof. rA = kappa r + g and r(C-x) = -m'. This gives the row sum, (R1) and the linear sense by induction. Next, rU = nu(1)y0 + kappa rk + gk gives re = kappa(rk - nu(y')) mod h^{j+1}. If re = O(h^i), 1 <= i <= j, then rC^l e = O(h^{min(i,j+1-l)}), v_s >= min(v_i on supp m', i), hence rk - nu(y') = O(h^{min(i+1,j+2)}) and re = O(h^{i+1}). So re = O(h^{j+1}), and (R2), (R3) follow. QED
For a list of known rows let U(j) be the common kernel in P_j of the functionals of the known rows of order >= j. A functional on P_j is available if and only if it vanishes on U(j). So a stage (j,x,nu) with diagonal kappa needs nu = 0 on (J-kappa)U(j-1) + (t-x)U(j-1), and then U(i) is replaced by its intersection with ker nu, i <= j.

**2. Normalization.** If (A,C) and Y(t) belong to the diagonal 1, then (gamma A, gamma C) and Y(t/gamma), with h replaced by gamma h, belong to the diagonal gamma. So let the diagonal be 1 in 3 to 6. S_x(Y) = (J-1)Y + (t-x)Y.

**3. Special spaces.** Let D_k = {1 <= j <= k, j = k mod 2}, a_k = |D_k| = ceil(k/2), u_{k,j} = t^j - j^2 t^{j-1} + c_{k,j}, c_{k,1} = 0, Y_k = span(u_{k,j}), W_k = K + Y_k. By degrees P_{k+1} = Y_k + W_{k+1} is a direct sum. Modulo W_{k+1} and the u_{k,i}, i < j, comparison with u_{k+1,j+1} gives t u_{k,j} = (2j+1)u_{k,j} and J u_{k,j} = u_{k,j}. So for Y = span(u_{k,i}, i <= j) and x = 2j+1 the coordinate nu of u_{k,j} vanishes on S_x(Y) and W_{k+1}, not on Y. Taking j in D_k in decreasing order, a_k stages of order k+1 lead from U(k) = Y_k, U(k+1) = P_{k+1} to U(k) = 0, U(k+1) = W_{k+1}.
*For suitable c_{k,j} always dim S_x(Y) = 2 dim Y.* Let d_i = (i+1)(J-1)u_{k,i} - (t-x)u_{k,i}. Its coefficient at t^i is x-(2i+1). For i < j, (J-1)u_{k,i} and d_i have the degrees i+1 and i, so they span a space Z in P_{j-1} with the degrees 1..j-1 (k odd) or 2..j-1 (k even). (J-1)u_{k,j} has degree j+1, and d_j = -j^3 t^{j-1} + j c_{k,j}(t+1) (j >= 2), d_1 = -1 (j = 1). We need d_j not in Z. For j = 1, Z = 0. For j >= 2 at most one c_{k,j} is bad if t+1 is not in Z. For k even this is clear. For k odd Z is the kernel of a functional zeta with zeta(1) = 1, and d_1 = (x-3)t-(x-2) in Z gives zeta(t) = (2j-1)/(2j-2) != -1. QED

**4. Levels.** Level k starts with U(k-1) = 0 and U(k+1) = P_{k+1}. *Single* stages of order k (any nu, any x) cut U(k) down to a space Y of dimension a_k; then a_k *double* stages of order k+1 reduce U(k) to 0 and U(k+1) to dimension k+2-a_k = 1+a_{k+1}. Consider
 (A) first stage (node 1, order 1, functional f(1), v = 2), level 1 without single stages, levels 2, 3, ... with one single stage each;
 (B) a start with U(k0) = P_{k0}, k0 >= 2, level k0 with k0+1-a_{k0} single stages, then levels with one single stage each.
**Claim.** *In (A) and (B) all stages can be chosen with rational parameters, distinct nodes and z != 0.*
Proof. Consider all choices with dim S_x(Y) = 2 dim Y and nu|Y != 0 at every double stage, and, for the last single stage v of each level, with y in the space U(k) before v but not in Y,
 (*) dim S_{x_v}(Y) = 2 dim Y and (t-x_v)y not in S_{x_v}(Y).
Over the earlier choices and the x with dim S_x(Y) = 2 dim Y, the functionals nu that vanish on S_x(Y) form a vector bundle, and nu|Y != 0 is an open condition. So the choices up to each step form an irreducible variety with dense rational points, *if it is not empty*. Step 3 gives a point: the last single stage has the coordinate of 1 in W_k as functional, y = 1, x_v generic. (*) holds there: for k even, S_{x}(Y_k) has the degrees 2..k+1 and t-x has degree 1; for k odd S_x(Y_k) = ker zeta, zeta(t) = (x-2)/(x-3) zeta(1), and zeta(t-x) is a nonzero multiple of x^2-4x+2. (The special nodes coincide, but nodes do not enter the spaces.) The projections to the earlier steps are open. So the choices can be made one after the other, each outside a proper closed subset of an irreducible fiber. It remains to see that z is not identically 0 on a fiber.
*Single stage:* z is linear in nu, and z = 1 for nu = f(x), where m' = 0. *Level 1 in (A):* z = -nu(1)/((x-3)(1-x)). *Double stage:* let v be the stage before it, in the same level, and y as in (*) (for a double stage v: y in the space before v, not after). The known rows of order k have independent functionals, so m' is a polynomial function of (x,nu). Only the row of v is nonzero at v, and all others vanish on y, so m'_v is a nonzero multiple of nu((t-x)y). At x = c_v, dim S_x(Y) = 2 dim Y and (t-c_v)y is not in S_{c_v}(Y), by (*) or because dim S_{c_v}(Y+Ky) = 2 dim Y + 2. So m'_v != 0 for some admissible nu, and z = nu(1) + sum m'_i/(c_i-x) has a pole along x = c_v. QED

**5. Linear systems.** *For k >= 1 there is a system admissible at k with N(k) = floor((k+1)^2/4) + k stages such that at every stage some row of order k is nonzero; N(0) = 1.* Use (A) up to level k-1 and then 1+a_k single stages of order k (one if k = 1). The count is 1 + sum_{i<=k} a_i + (k-1). For the first single stage of each level take m' generic among all rows of order k-1, then nu(1) generic. By induction some row of order >= k-1 is nonzero at every older stage, so the new row is nonzero at all of them; later stages have their own rows.

**6. Dense output.** *D(n) <= n^2/4 + 2n.* D(1) = 1 (Y = y0+tk), D(2) = 2 (one single stage of order 1 after the first stage). For n >= 3 let q = ceil(n/2)-1 and K' = n-1, so q+1 <= K' <= 2q+1. Take a method of dense order q with output Y and add q+1 stages U_i = Y(x_i) + (k_i - Y'(x_i)). This is step 1 with j = q, m' = 0, nu = f(x_i), so v_i >= q+1. From now on only their rows are known: U(q) = 0, U(q+1) = P_{q+1}. Use (B) with k0 = q+1 up to level K'-1 and only single stages at level K'. All orders are <= 2q+1, so 2v >= j+1 always holds. At the end U(K') = 0, and the rows B_d for the coefficients of t^d give Y = y0 + J sum t^d B_d k of dense order n.
Count: D(n) <= D(q) + n + q+1 + floor(n^2/4) - floor((q+2)^2/4) <= D(q) + (n^2-q^2)/4 + n + 1/4, and 2q <= n-1.

**7. Endpoint.** *0 <= e <= n: order p = n+e+2 with D(n) + (n+1) + N(e) stages.* Take Y from 6 and (At,Ct) from 5, both with diagonal gamma. Let x_1..x_{n+1} be distinct, pi = prod(t-x_i). Reverse: A2, X2 = 1-Ct, b2 = (1,..,1), columns y(a) and rho as in PROOF, step 5, so that b2 u y(a) = <u(J,t)a> and b2 u rho = <u(J,t)pi> for |u| <= e. For generic x_i all rho_s != 0: otherwise rho_s = <pi(t) g(1-t)> = 0 for a fixed g != 0 in P_e and all pi, but these pi span P_{n+1}. Also let x_i avoid the nodes X2. Let F = hf(Y)-Y', M = hf'(Y), H = (1-gamma M)^{-1}F. Stages:
 U_i = Y(x_i) + gamma G_i, G_i = k_i - Y'(x_i), i <= n+1; H_pi = interpolant of the G_i; z_s = rho_s/pi(X2_s);
 U_s = Y(X2_s) + w_s/z_s, G_s = z_s(k_s - Y'(X2_s) - H_pi(X2_s)), w = y((J-gamma)H_pi) + gamma z H_pi(X2) + A2 G; y1 = Y(1) + <H_pi> + b2 G.
All diagonal entries are gamma. Modulo h^{p+1}, p+1 <= 2n+3: squares of O(h^{n+1}) terms drop out, G_i = H(x_i), [h^m]F, [h^m]M, [h^m]H have degree <= m-1, and H - H_pi = pi Q with deg Q_m <= m-n-2. Put w' = w - gamma z H(X2), P = M(X2)w'. Then G = P + Q(X2)rho and
 w' = y((J-gamma)H) + A2 P - xi, xi = y((J-gamma)pi Q) - (A2-gamma)Q(X2)rho, y1 = Y(1) + <H> + b2 P - (<pi Q> - b2 Q(X2)rho).
The last bracket is 0, since deg Q_m <= e. The exact error Z = y-Y satisfies Z' = F+MZ, so P* = Z'-H = M(Z-gamma H) and Z-gamma H = (J-gamma)H + JP*, Z(1) = <H>+<P*>. Insert w' repeatedly in b2 P. The words before [h^m]y((J-gamma)H) or xi_m have length <= p-m-1 <= e. The first terms agree with those of <P*>. The second vanish, since the words u A2 X2^i, u X2^i, i <= m-n-2, have length <= e. So y1 = y(1) mod h^{p+1}. QED

**8. Count.** n = floor((p-1)/2), e = floor(p/2)-1. p = 3: 4 stages. For p >= 4: n^2/4 + 3n + 1 + (e+1)^2/4 + e <= p^2/8 + 15p/8 - 23/16. QED

## 3. Tests of claim (1) [X]

Own implementation (`fld.py`, `build.py`, `order.py`; no code of the author). Each run asserts that all diagonal entries equal gamma, that A is lower triangular, and the stage count of the proof.

| p | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 16 | 17 | 20 | 24 | 30 | 40 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| stages in the proof | 4 | 5 | 7 | 9 | 14 | 17 | 21 | 24 | 28 | 32 | 37 | 54 | 60 | 78 | 106 | 155 | 262 |

- *All rooted trees:* p = 3..11 modulo 2147483647 (gamma = 1/4; 3047 trees of order <= 11), p = 3..10 modulo 2147483629 (gamma = -7/3). **Over Q:** p = 3..10 (gamma = 1/4), p = 3..7 (gamma = -2). All conditions of order <= p hold; every condition of order p+1 fails.
- *Power series in h* for a nonlinear system in dimension 2 with cubic terms and a rational term, two random systems each: p = 12, 13, 16, 17, 20, 24, 30 (gamma = 1/4), 21 (gamma = -3/5), 40, 41 (gamma = 2/7), modulo a prime. The order is exactly p. This tests one combination of the conditions per order and system, not every tree.
- *Controls:* the classical method of order 4 gives 4 in all tests; changing two entries of one row with the row sum kept gives order 2; e = n+1 in Theorem 6 gives order 2n+2 instead of 2n+3 (n = 1, 2, 3), so e <= n is sharp for this construction.
- *Counts:* at most p^2/8 + 15p/8 for 3 <= p <= 4000.

## 4. Tests of claims (2) and (3) [X]

- Extrapolated midpoint rule with 1..q steps: q(q+1)/2 stages, no zero on the diagonal, all rooted trees of order <= 2q, failure at 2q+1; q <= 4 over Q, q = 5 modulo a prime.
- Theorem 3 by brute force: for given blocks the conditions are linear in (B, z2, b1). For 48 random pairs of blocks (explicit, implicit, mixed; 1 to 4 stages) and p = 1..5 the system is solvable exactly when (O), computed from all words, holds. SDIRK systems admissible at e, e' <= 2: solvable up to p = e+e'+2 and not at the next order. The midpoint method with 6 stages, cut at 4 places (a fifth cut has a common node): solvable for p <= 6, not for 7. There b2 is general.
- Lemma 1 and Theorem 8: useful orders computed from the definition for SDIRK systems, k <= 7, never more than two; the explicit systems were built (at most n_e + 2n_i stages) and are admissible at k.

## 5. Tables: what is tested and what is proved

104 entries were rebuilt with the author's programs, and (A,b) was tested with `order.py`: SDIRK linear and nonlinear (both rows each) and DIRK linear and nonlinear, for p = 5..20 and 30, SDIRK nonlinear also for p = 24. All agree with NOTES. Nonlinear methods: all trees of order <= p for p <= 11, of order <= 9 otherwise, and the series test. All counts are at least the lower bounds of LOWER-D (Theorems 6, 10, 11) and Zhang's. The stage numbers of the systems admissible at k (DIRK row, k <= 20; SDIRK floor((k+2)^2/4) for k <= 12, 16, 19) were confirmed with our own test. The author's scripts `tests.py`, `joining.py`, `families.py`, `bounds.py`, `table.py` reproduce their logs. The other entries (p = 24, 36, 40, except as stated) were not rebuilt.

| Row | Status |
|---|---|
| SDIRK, nonlinear, rational | **proved over Q, hence over the reals, for every rational gamma != 0**: Lemma 5 and Theorem 6 cover the sequences used. (Where a generation starts directly from the first stage with K <= 3, v = 2 is enough.) |
| SDIRK, linear, rational | **proved over Q, hence over the reals, for gamma = 1/7** (and so for all but finitely many gamma), by computation modulo a prime with the lifting argument below. NOTES says that the ranks are the largest possible, but `sdirk_matched.py` does not assert this. `certify.py` does, for all 20 orders in the NOTES table. |
| SDIRK, linear (algebraic nodes) | exists over a **number field**, gamma = 1/7; ranks and simple roots asserted in `certify_algebraic.py` for all 20 orders. **Real nodes: not proved.** |
| SDIRK, nonlinear (algebraic nodes) | exists over a number field, gamma = 1/5 (ranks and simple roots are asserted in the author's `level_paired`). Real nodes: not proved. |
| midpoint extrapolation | proved over Q |
| DIRK, linear and nonlinear; DIRK systems admissible at k | **only modulo a prime**. The author's logs for a second prime have the same counts for linear problems (plain joins p <= 30, matched joins p <= 20 and 22) and for nonlinear problems (p <= 24). The matched entries 65 (p = 24) and 99 (p = 30) are there for one prime only. Not proved in characteristic 0. |

*Lifting argument [P].* The nodes and the random coefficients are lifted to integers. Independence of functionals, nonvanishing and maximal rank carry over from F_P to Q, and solution spaces of systems with the same rank reduce onto each other. For the matched join one needs in addition that the rank of V(e'+1) on the present U(e+1) is the largest possible one (asserted), and that the equations for sigma have the same rank over both fields. The latter is automatic: for these systems dim E_i is the number of stages of the levels <= i over every field, because a stage of a higher level has a row of order > i and so takes the value 0 on every combination of length <= i that vanishes before it. For algebraic nodes use the P-adic integers and Hensel's lemma.

*Comparison with Zhang.* All statements in NOTES, Section 7, agree with the numbers in LEADS.md: SDIRK linear equals his nonlinear counts except at p = 9 (one more) and p = 19, 20 (one less); SDIRK nonlinear is higher by up to 11; DIRK is higher except at p = 7, linear; at p = 20 by 4 and 9. The comparison "one less" is between linear and nonlinear problems and is not an improvement of his result. *To be added:* explicit methods are DIRK methods, and Zhang's explicit counts (LEADS.md) are 17, 20, 23, 26, 31, 34, 38, 42, 46, 51 for p = 11..20. The nonlinear DIRK counts of NOTES (19, 21, 25, 28, 32, 35, 39, 43, 47, 51) are not below them at any of these orders.

## 6. Remarks for the author

1. Theorem 3: assume z1 != 0. K is used for the field and for the kernels K(j).
2. Section 1, item 5: add "with distinct nodes", and that the explicit system of Theorem 8 may have z_s = 0.
3. Theorem 2: credit Zhang for the bound as LOWER-D does.
4. Row "explicit lower bound": 94 at p = 40 is the improved bound of `../../superlinear/step_two/NOTES.md`, but 79 at p = 36 is the older one; the improved value there is 82. `table.log` has 89 at p = 40, not 94.
5. LOWER-D, Theorem 11, has larger lower bounds than Zhang's row for 14 <= p <= 20 (20, 23, 25, 28, 30, 33, 35). All counts are above them. `table.py` compares only with Zhang's.
6. The constant 17/8 can be replaced by 15/8 without any change of the construction.
7. The counts over the reals for algebraic nodes, and the size of the coefficients, remain open.

## 7. Files and commands

Run in this directory; one core, each command under one minute. `author_tables.py`, `certify.py` and `certify_algebraic.py` import the author's builders and write nothing there.

    python3 test_claim1.py trees 3 11 1/4; python3 test_claim1.py trees 3 10 -7/3 2147483629      # claim1_trees.log
    python3 test_claim1.py Q 3 10 1/4; python3 test_claim1.py Q 3 7 -2                            # claim1_Q.log
    python3 test_claim1.py series 30 30 1/4                                                       # claim1_series.log, other p as listed
    python3 controls.py                 # controls, counts, midpoint rule, Lemma 4, sharpness: controls.log
    python3 theorems_3_8.py             # Theorem 3 by brute force, Lemma 1, Theorem 8: theorems_3_8.log
    python3 author_tables.py sl 8 10 12 # sl, sn, dl, dn: author's builders, own tests: author_tables.log (in pieces: run_tables.sh)
    python3 certify.py                  # ranks for the rational linear entries, systems admissible at k, comparison with NOTES
    python3 certify_algebraic.py 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 24 30 36 40
