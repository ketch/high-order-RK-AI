# Check of `nonneg/structure/NOTES.md`

2026-12-08, independent checker. Labels: **[P]** proved (by hand, rederived here), **[X]** computed exactly, **[N]** numerical, **[Q]** quoted.
Notation as in the notes. The paper of Fekete, Ketcheson and Loczi (J. Sci. Comput. 74 (2018) 244-266), FKL below, was read in full.

## Verdicts

| Statement | Verdict |
|---|---|
| Theorem 1, Theorem 2, Lemmas A, B | correct [P]; tested on seven methods of orders 5 to 8 [N] |
| Lemmas C, D, Theorem 3 (criterion for gamma > 0) | correct [P]; agrees with every polynomial and every sign of gamma printed in FKL that was compared [X] |
| Corollary 4 (gamma > 0 implies p <= 5) | correct [P], also for confluent methods; the gap for actual problems is closed below |
| Proposition 5 (example, gamma > 0) | correct [P, X]. Better bound: **0.1602 <= gamma < 0.186** [X] |
| Theorem 6 (s_+(5) = 7) | correct. Every case rederived by hand [P]; the main case excluded a second time by real algebra [X, with the program z3] |
| Theorem 7 (8 at order 6, 2p-4 for p >= 7) | correct [P] |
| Conjecture after Theorem 7, part "abs(S1) >= 3" | **false** [X]. The other parts remain open |
| Lemma E, Theorem 8, lower bound | correct [P]; the quoted inequalities for Legendre zeros are proved below, so nothing is quoted any more |
| Theorem 8, upper bound | correct [P]; uses only Farkas' lemma and the L^1 Bernstein inequality [Q, standard, Zygmund] |
| Section 6 | correct as labeled; p^{3/2} for "only b >= 0" rests on `nonlinear/PROOF.md` [Q]; Kraaijevanger 1991 was not read |

No error was found that affects a theorem.

## Errors, gaps and outdated statements

1. **Section 3, "[C] |N2| >= 6, |S1| >= 3".** `nonneg/construct/methods/s22_p6_chain_rational.txt` has order 6 and S1 = {2} [X, `structure_test.py`]. With 10 stages, `s10_p6_certified.txt` has |S1| = 2, |N2| = 7 [N here, defects < 1e-25]. So the pattern with three stages of order 1 is not forced even at s = 10. The conjecture s_+(6) = 10 is not affected.
2. **Table in the summary.** The upper bounds are outdated: `nonneg/construct/` now has 14 stages at order 7 and 20 at order 8 (order conditions below 1e-25 here [N]; the certificates were not checked).
3. **Section 2, "Actual problems".** Confluent methods and solution-dependent q were left open. See "Sharpness" below: closed.
4. **Section 2, Proposition 5(b).** "Numerically between 0.15 and 0.2" can be replaced by the exact bounds above. "With 8 stages ... different nodes": the author's file `tmp/best57.npy` already has 7 stages, seven different nodes and all a_ij > 0 (smallest 2.2e-5, defects 3e-16) [N].
5. **LEADS.md and the task description** say that FKL "left open" whether gamma > 0 is possible at order 5. FKL do not pose this as a question. They write that they constructed ERK(5,7) methods with nonnegative tableau and that testing their polynomials is not manageable with their tools (Section 5). Cite it that way.
6. Section 4.4: (F) is stated for b_5 != 0 and x different from e and d. For x = g, or e = d, or b_f = 0 it holds as a polynomial identity, as the notes use it. Verified; only the wording is short.
7. Minor: `bound_large_p.py` prints "Theorem 5" for Theorem 8.

## 1. The positivity coefficient

**Definition.** FKL Definition 1: gamma = sup{delta >= 0 : P_i(xi) >= 0 for 0 <= i <= m, xi in [0,delta]^{m(m+1)/2}}. The variables are xi^j_{k-l}, l <= m-j. This is the definition in the notes (the additional variables there do not occur in the P_i). The hypotheses agree:
- Definition 1 and FKL Theorem 1 (gamma is sufficient) need no irreducibility and no nonconfluence. So the confluent 7-stage example does preserve positivity and the interval [u_min, u_max] for all problems (10) of FKL, for q depending on t and u.
- FKL Theorem 2 (gamma is sharp) and Theorem 3 (a negative coefficient gives gamma = 0) assume nonconfluent; Theorem 3 also DJ-irreducible. "All stages reached from the output" in the notes is DJ-irreducibility.
- Theorem 3 of the notes contains the conclusion gamma = 0 of FKL Theorem 3 without "nonconfluent", because gamma is defined by the polynomials.
- The definition uses the new solution only, not the stages. For the example the analogous polynomials of all stages are also nonnegative on [0, 0.1914] [X].

**Lemma C.** With Y_m the stages in cell k-m: Y_m = R_m(u_m 1 + A D_m Y_{m+1}), and u_new = u_0 + b D_0 (Y_1 - Y_0). Since I - R_0 A D_0 = R_0, the product formula follows. Correct.
**Lemma D, Theorem 3.** Correct. In "necessary" the only monomials inside the chosen one have the same number of nonempty cells, so i or j is omitted and nothing else. In "sufficient" each step lowers e by one and stays in the same P_n.
**Corollary 4.** No merging of stages is needed: the first stage with a nonzero row uses only stages with zero rows, so (Ac)_j = 0 != c_j^2/2 and its order is exactly 1; by Theorem 1 its distance is >= p-4.

**Sharpness for confluent methods and solution-dependent q [P, new].** *Let the rows of A be pairwise different. If P_n takes a negative value on [0,delta]^N, there are positive initial values and a smooth q = q(u), 0 <= q_k <= delta, for which one step (Delta t = Delta x = 1) gives a negative value.*
Proof. P_n < 0 holds on a nonempty open set of xi in (0,delta)^N, and the output stays negative for positive initial values near the unit vector. For stages i != j the difference y^i_k - y^j_k is a polynomial in xi and u whose part linear in xi is sum_l (a_il - a_jl) xi^l_k (u_{k-1}-u_k), not identically zero. So xi and u can be chosen in the open set with all stage vectors y^1,...,y^m different. The y^i are computed successively from the prescribed xi, and a smooth q with values in [0,delta] and q_k(y^i) = xi^i_k exists. QED
If two rows are equal, the two stages always coincide and can be merged; repeat this, and remove stages that are not reached. So FKL Theorem 2 and Corollary 1 hold for all methods without equal rows, RK4 included (FKL Proposition 8), and **no explicit method of order >= 6 preserves positivity for all problems (10) under a restriction Delta t max q/Delta x <= const, const > 0.**

**A detail in FKL.** The proof of Theorem 2 takes N = m cells with periodic boundary. Then u_{N-m} = u_N, so the coefficients P_0 and P_m belong to the same value, and P_0 < 0 alone need not give a negative result (forward Euler: m = 1, one cell, nothing changes). N = m+1 cells repair the proof; the theorem is right.

**The example** (`gamma_paper.py`, own code from recursion (12) of FKL) [X]: (20a), (22) and P_3 of RK4 are reproduced; (T) gives the right sign of gamma for ERK(2,2), Cases II and III, Remark 3, Proposition 3 and RK4. All 17 order conditions hold, order 6 fails, a_ij > 0. P_0,...,P_7 have 118, 425, 653, 553, 279, 84, 14, 1 terms in 28 variables. Each negative monomial contains a positive one of the same P_i. If each negative term is assigned to one such positive term, all P_i >= 0 follows for delta = 801/5000 = 0.1602. At delta = 0.186, P_2 < 0 at the vertex where only xi^4_k, xi^5_k, xi^2_{k-1} are nonzero (`gamma_upper.py`). Complete enumeration of the vertices in floating point (`gamma_vertices.c`; multilinear, so vertices suffice) gives 0.1855 < gamma < 0.186 [N]. Proposition 5(a) was rederived and is correct; its bound is 0.0044.

## 2. Six stages are not enough at order 5

Reduction: c_j = 0 or an unreached stage leads to at most 5 stages, excluded by Butcher's bound s >= 6 [Q, classical; valid for coefficients of any sign, so it applies]. Given b_j z_j = 0, the 17 conditions are equivalent to those listed under "Setting" (5+4 conditions from b c^k and b_j z_j = 0, then 8 others; counted).

*Cases.* 2 is in S1, 6 is not, and |N2| >= 2. This leaves S1 = {2}, {2,o} (o = 3,4,5), {2,3,4}, {2,3,5}, {2,4,5}. All are treated: {2} in 4.1; {2,4,5} in 4.2 (row 3 uses only stage 2, so y_3 != 0); the others in 4.2 to 4.6. I rederived 4.1 to 4.4 line by line, including all proportionality arguments [P].

*4.5 and 4.6, completeness.* For the nodes e, x, d of N2 and the weights b_f, b_5 >= 0, b_6 > 0, the possibilities are: all different and all weights positive (I); all different and b_f = 0 or b_5 = 0; e = x; e = d; x = d. Each one, with g = e, g = x, d = 1 as subcases, is covered by a bullet of the notes; zero entries of A are allowed throughout (a_5f, a_6f, a_65, beta_f, beta_5 enter with >= 0, and strict signs are used only where r_4 != 0 or G > 0 implies them). I checked each sign deduction by hand and found no error. Points that looked doubtful and are correct:
- 4.5 (II), b_4 = 0: e >= 3g/2 also allows g in [1/2, 0.563]; this is excluded by r_4 = beta_5 a_54 w_4 >= 0, as "as in (I)" implies.
- 4.5 (I), last case: the two checks on (rho_2, 101/100) and [101/100, infinity) overlap correctly at 101/100.
- Interlacing: b_i n_i q(n_i) is orthogonal to 1 and t, so q(n_i) alternates strictly.

*Second exclusion* (`six_stages.py`) [X]. The two main cases are written as equations and inequalities in g, e, x, d and the weights. After rational elimination the solver nlsat of z3 (complete for real polynomial systems) decides each case. For e, x, d different and b > 0, elimination gives G = H/(60g(e-g)(x-g)), H = 10ex-5e-5x+3, and the remaining equation H(2K(g)e-g) = 0 for o = 3, H(2K(e)g-e) = 0 for o = 4. So there are two families with two parameters, and z3 reports "unsat" in 47 and 26 boxes that cover the parameter planes. All special positions are "unsat" too. Controls: 24 random rational members, rebuilt as full tableaux, satisfy all 17 conditions, and removing single inequalities gives "sat" at points found independently. This replaces all sign discussions of 4.5 and 4.6; it trusts z3. An earlier draft of this script gave a wrong "unsat", because an equation 0 = 0 was encoded as -1 = 0. That was found and corrected, and the controls were added for this reason.

## 3. Structure and Theorem 7

All proofs were rederived. Count for p >= 7: U_0 and U_1 have p-1 different nodes; the minima of U_2,...,U_{p-6} are p-7 further, smaller nodes; stage 1, S1 and the first stage of N2 are not among them. This gives 2p-4, so 10 and 12 at orders 7 and 8. For S1 = {2} it gives 2p-3. At p = 6 both cases give 8. `structure_test.py` tests Theorem 1 for every path length, Theorem 2 for k = 2, the lemmas, and the node counts for p >= 7 on methods with 7 to 38 stages [N].

## 4. Growth p^3 log p

**Legendre zeros [P; replaces the quotation of Bruns' inequalities].** Let theta_1 < ... < theta_n be the zeros of P_n(cos theta) and N = n+1/2. *Then (k-1/2)pi/N < theta_k < k pi/N.*
Proof. u = sqrt(sin theta) P_n(cos theta) satisfies u'' + (N^2 + 1/(4 sin^2 theta))u = 0. By comparison with sin(N theta - const), each zero is followed by another one at a distance < pi/N. For the first zero take v = sin(N theta): (uv'-u'v)' = uv/(4 sin^2 theta), and uv'-u'v tends to 0 at theta = 0. If u > 0 on (0, pi/N), then uv'-u'v > 0 at pi/N, but it equals -N u(pi/N) <= 0 there. So theta_1 < pi/N and theta_k < k pi/N. By symmetry theta_k = pi - theta_{n+1-k} > (k-1/2)pi/N. QED
With t = sin^2(theta/2) and V = 2n+1 this is the form used. The bound eps <= sin^2(2 psi) is also correct: P_{n-1}-P_n is negative at the second largest zero of P_n and positive at the largest, by interlacing, so it has a zero between them.

**Lower bound.** Lemma E is correct, also if the row uses nodes larger than c_j. Checked in the proof of Theorem 8:
- *Distances.* x_r: <= r <= R-1; x_{r,i}: <= R; window stage: <= R+1; the last of T chain steps uses a row at distance <= R+T <= p+3-2V. Order >= 2n-1 = V-2 holds for distance <= p+3-2V.
- *Index ranges.* Every k used satisfies 1 <= k <= n-1.
- *Windows.* The gap is >= 1.299 psi X; a chain descends by at most (3 pi/8) psi X < 1.179 psi X. The lowest window starts 1.5 psi above the angle pi/6, so all chain nodes are in (X/4, 3X/4).
- *Scales.* For x_{r,i} the chain nodes are in (4^{-i-2}, (3/4)4^{-i})c(x_r): disjoint for different even i. For the smallest scale 4^{-i-2} >= (2 psi)^2 >= c(x_{r+1})/c(x_r). Disjoint for different r.
- *Counts.* At least (1/2)log2(V/(8 pi)) scales, V/18-2 windows, V/8 stages in each chain.

So the product formula holds, and the table is right. `large_p.py` verifies each inequality with the true zeros for 37 <= V < 400 and V = 801, 2001, and Lemma E by linear programming for n = 2..7 (the intervals are sharp) [N]. With integer counts the same proof gives 1968, 11424, 58064, 472311 at p = 200, 300, 500, 1000 (floating-point evaluation of the counts).

**Why this does not contradict p^{3/2}.** With signs, one set of stages serves many functionals. A positive row of order 2n-1 must have a node in each interval between Gauss nodes and within relative distance O(1/n^2) of its end. So each chain loses only O(1/p^2) of its node per step, and about p steps are forced at each of about p^2 log p separated places.

**Upper bound.** Correct. G is a sine polynomial of degree d+1; the sum over the cells uses left ends, where G >= 0; both errors are at most (1/2) int|G|. The angle between t and t(1+kappa) <= x increases with t, so its maximum is 2 arctan sqrt(kappa), at t(1+kappa) = x. The first gap is 2 arcsin(1/(8Q)) <= 1/(2Q). The order of the stages follows by induction. Leading term of the number of stages: (32/3)p^3 ln p. The grids and the existence of the formulas (at every 40th stage) were tested for p = 2..5 [N].

## Not checked

`nonlinear/PROOF.md`, Kraaijevanger 1991, the numerical searches of Section 3, the certificates in `nonneg/construct/`. For priority of "six stages are impossible" somebody should read S. J. Ruuth, R. J. Spiteri, Two barriers on strong-stability-preserving time discretization methods, J. Sci. Comput. 17 (2002) 211-220, which FKL cite for nonnegative 7-stage methods of order 5; I did not have it.

## Files

Run in this directory; each takes less than 30 s on one core.

| Command | Content |
|---|---|
| `python3 gamma_paper.py` | polynomials P_i from FKL (12), printed cases, the example |
| `python3 gamma_upper.py` | exact negative value of P_2 at 0.186 |
| `clang -O2 -o gamma_vertices gamma_vertices.c && ./gamma_vertices 0.1855 0.186` | all vertices, floating point |
| `python3 six_stages.py` | exclusion of six stages (needs z3) |
| `python3 structure_test.py` | structure statements on methods of `nonneg/construct/`; counterexample to "abs(S1) >= 3" |
| `python3 large_p.py` | Section 5 |
