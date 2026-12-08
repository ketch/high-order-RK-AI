# Check of `nonneg/order6/NOTES.md`

2026-12-08, independent checker. Labels: **[P]** proved by hand (rederived here), **[X]** computed exactly, **[I]** interval arithmetic with outward rounding, **[N]** numerical, **[Q]** quoted.
Notation as in the notes. Nothing is imported from `nonneg/order6`.

## Verdict

**s_+(6) >= 9 is correct** [P, X, and I in integer arithmetic for (B2)]. Proposition 11 is correct. **No error that affects a theorem was found.**
**Four of the six patterns can be excluded** (Section 5, new, not checked by anyone else): I [P, X], IIa, IIb, IIc [X, I]. Only IIIa and IIIb remain for nine stages. s_+(6) = 10 is still not proved.

| Statement | Verdict |
|---|---|
| Quotations from `../../nonneg/structure/NOTES.md` (Theorem 1, Lemmas A, B, Theorem 7) | quoted correctly, hypotheses hold [P] |
| Conditions of Section 1, properties of h | correct [P]; tested on nine stored methods [N] |
| Lemmas 1, 2, Theorem 3, Lemma 4, Corollary 5 | correct [P] |
| Lemma 6, case (A) | correct. All inequalities verified again with Sturm sequences, so [I] can become **[X]** |
| Case (B), equal nodes, split into (B1), (B2) | correct [P] |
| (B1) | correct [P, X] |
| (B2) | correct. 42 cases, complete; excluded again by two other programs [I] |
| Theorem 8, Corollary 9 | correct |
| Lemma 10, "f has node eps", Proposition 11 | correct [P]; enumeration of all 5040 orders [X]. The list is complete but not sharp |
| Search table of Section 5 | [N] as labeled; not rerun |

## Errors, gaps, remarks

1. **Pattern I does not occur.** Proposition 11 misses a direct consequence of its own inequalities (Section 5 below). No statement is false.
2. Section 5, "There the conditions on U_0 alone are contradictory ... Here they are not": with the bounds for mu and nu that follow from Lemma 10, the conditions on U_0 **are** contradictory in patterns II.
3. Short wording, no gap: Lemma 6 (i) holds also for x2 = m_3 (then Var_3 = 0 < K3). In (B) R may have several stages; they all come under the node e. Stages of R after l do not exist, because only stages of U_0 can give beta > 0; this is used for beta_l = 0.
4. `test_case_B2.py` tests only the cases e = c_l, and only the sum for K = 4. The controls here cover both types of cases.

## 1. Reduction

*Reducible methods.* c_j = 0 means a_j = 0 (A >= 0), so j can be merged with stage 1; unreached stages are removed. Order, signs and the bound are kept, and s does not increase. A method with nine stages that is reducible would give one with at most eight, which is excluded. Equal nodes and equal rows need no reduction.
*Quotations.* For p = 6 Theorem 1 gives order >= 2 on U_0 and U_1, so z = 0 on W and b = beta = 0 on S1. "Order 3" in Lemmas A, B means z = cz = y = u = 0 (these span F_3); on U_0 only u = 0 has to be added. Lemma B then gives five different positive nodes in W.
*Theorem 3.* S1 = {2}: b A^l z = 0 for l <= 3 (l+3 <= 6 vertices), so 2 is outside U_0..U_3, 3 outside U_0..U_2, 4 outside U_0, U_1; W is in {5,...,s}. |S1| = 2: gamma z = gamma Cz = 0 is a relation on {2,o} only. gamma is not zero there, z_2 < 0 and z_o != 0, so z_o > 0, both weights are positive and the nodes agree.
*Lemma 4.* N2 = W is needed and holds. f uses 2 and o if y_f = 0, so o = 3; gamma y reduces to gamma_3 a_32 z_2.
*Corollary 5.* Also |U_0| = 5, |R| = 1 is excluded (beta y = 0 gives y = 0 on W), and |U_0| = 6 by Lemma 1. For Theorem 8 the cases |U_0| >= 5 are trivial, since R is not empty; |U_0| = 3, |R| = 1 has only four nodes.

## 2. Case (A)

The V relation: b_i v_i = const/prod(x_i-x_k) and b_i x_i prod(x_i-x_k) = J_jk. The bounds (1) need only Var_1 >= 0. All positions of nu (<= x2, between x2 and x3, >= x3, equal to x2 or x3, or absent) are covered by (i)-(iii); a row uses its own node only through a stage of R, and this is included. 2 eps <= 4x1/3 < m_2.
`lemma6_sturm.py` [X]: on the curve x1+x2 = S(w), x1x2 = P(w), w = 1/x3, 0 < w <= 1.1271, each inequality is a polynomial F(x1,x2,x3) > 0. The product of F and its conjugate (x1, x2 exchanged) is a rational function of w without zeros there (Sturm), and one sample fixes the sign. For (iii) eps/x1 is split into [0,1/2], [1/2,7/12], [7/12,2/3]. x3 is unbounded, and w = 0 is included in the count.

## 3. Case (B)

*Equal nodes in U_0:* then three nodes, at most five atoms, h = 0, and e must be one of the nodes. At the smallest node every row has mean >= its node, so all u > 0 there, but their b-weighted sum is zero.
*Different nodes:* if e is not a node of U_0, beta(C-e)u has no contribution of R, and the value of h at x_i belongs to one stage. The sum over 1/(b_i x_i Pi_i^2) is positive. So lambda = 0. If e is a node of U_0 and lambda = 0, Lemma B needs five nodes.
*(B1):* rederived; `b1_exact.py` [X]. Variance on [p,1.7385p] at most 0.017184; variance of t(l-t)^2 at least 0.018587.

*(B2), domain.* h = 0 at each node gives (total beta) = b_i(1-x_i), so x_i <= 1. Nothing is unbounded, and all denominators vanish only on the boundary (equal nodes, x1 = 0, b_3 = 0). Either e = c_l (24 orders) or c_l = 1 = x4 and e in {p,q,r} (6 x 3). x1 <= (6-sqrt6)/10 and x4 >= (5+sqrt15)/10 hold for four nodes by the same test polynomials, so the box of `case_B2.py` is complete.

*Own programs* [I]. Both start from the whole cube 0 <= x1 <= x2 <= x3 <= x4 <= 1, without the two bounds above and without eliminating x3: each x_i is contracted with x_i = int t^2 prod/int t prod (extreme values at the corners), then the intervals of Lam, the means, the second moments, and the sums b v, b C v and sum b_i v_i(x_K-x_i), K = 1..4. Denominators that contain 0 give unbounded intervals.

| Program | Arithmetic | Cases | Boxes |
|---|---|---|---|
| `b2.cpp` | double, one unit outward | 42 of 42 excluded | 17514 |
| `b2_integer.py` | integers, units 2^-80, floor and ceiling | 42 of 42 excluded | 17768 |
| `case_B2.py` (the notes; rerun here) | double | 42 of 42 excluded | 817790 |

The last box count is the sum over the log. *Controls* (`b2_controls.py`): (1) without b v = b C v = 0, exactly ten cases are not excluded, and random sampling finds points in exactly the same ten; (2) 1010 planted solutions (right-hand sides of b v, b C v changed so that a chosen point is a solution), including the points of smallest margin, are all kept; (3) smallest relative violation of the two conditions: 0.0051, order x1,x4,x2,x3 with e = x3 [N]. So the exclusion is not marginal.

## 4. Proposition 11

Lemma 10 was rederived and tested on twelve methods of order 6 with nine stages and coefficients of both signs, two for each pattern (`lemma10_signed.py`, deviations < 1e-12) [N]. "f has node eps": correct in both cases.
*Enumeration* (`patterns.py`) [X]: all 7! orders of o, eps, mu, nu, x1, x2, x3, with these rules, each proved in the notes: the first stage of N2 is eps; mu uses o; every stage of R is used by a later stage of U_0; a stage of U_0 that has only eps before it is x1 = 3eps/2; a node is at most 3/2 times the largest effective node available; mu > 2eps, x1 >= 3eps/2, x2 > 9x1/4, mu < x2. From Lemma 6 (i): row x3 uses a node > x2, so **nu > x2, and nu is before x3**. What remains is II and III with the entries of the table in the notes, and not I.

*Methods with more stages* (`methods_controls.py`): the stored methods with 10, 14, 20, 22, 32, 38, 60, 91, 131 stages satisfy every statement that applies to them. The 10-stage method has |S1| = 2, W = N2, so Theorem 3 (second part) and Lemma 4 apply, and c_2 = c_o, z_o > 0, gamma > 0, y != 0 are confirmed. None has |U_0| = 3; for this case the control is that the conditions on U_0 have solutions in patterns III, and in II if mu/eps = 3.4 is allowed.

## 5. New: patterns I and II are impossible

**Pattern I [P, with x2 > 9x1/4 from X].** The stages of W before nu are eps, p = x1 = 3eps/2 and mu <= 9eps/4; the effective nodes of 2 and o are at most 4eps/3. Lemma 10 gives nu <= (3/2)(9/4)eps = 27eps/8 = 9x1/4 < x2. But nu > x2 by Lemma 6 (i). Contradiction.

**Pattern II.** mu <= 2.676 eps (bound of the notes, rederived), eps <= 2x1/3.
*nu before x2* (eight of the twelve orders with nodes assigned) [X]: the part of S1 in row nu has mean at most g <= 3eps/2, so nu <= (3/2)max(mu,x1). nu <= 3x1/2 is impossible since nu > x2. So nu <= 4.014 eps, and
 Var_3 <= (nu-m_3)(m_3-eps) <= (2.676x1-m_3)(m_3-2x1/3) < K3 (`lemma6_sturm.py`),
because the middle expression increases with eps for eps < 0.62 m_3. This contradicts (1).
*x2 before nu* (four orders) [I]: the means, variances and the V relation of the three rows of U_0, with mu <= 2.676 eps and nu <= (3/2)max(nodes of W before nu), have no solution. `pattern2.cpp`: branch and bound in 1/x3, eps/x1, mu/eps, nu/x2; all twelve orders, 8278 boxes. Controls: 1051 planted solutions kept; linear programs in the coefficients a_ik have smallest relative violation 0.0027 at random points [N]; still excluded with 2.8 in place of 2.676, not excluded with 3.4.

**Patterns III remain.** The conditions on U_0 alone have solutions. A linear program for the rows x2, x3, mu, nu, o with five parameters (1/x3, mu, nu, g, z_o), without gamma y = 0 and beta'y = 0, had smallest scaled violation 0.00065 (IIIa) and 0.0047 (IIIb) [N, `pattern3_lp.py`, local minimization]. This suggests a branch and bound in five parameters, in which infeasibility of each box is certified by a dual vector. In IIIa the row x2 uses only eps, x1, mu, so it is determined by x3 and mu; beta'y = 0 should be added there to enlarge the margin.

## 6. Failed attempts

z3 did not decide (i), (ii) and the last part of (iii) of Lemma 6 in 50 s each; Sturm sequences replaced it. The first version of `b2_controls.py` planted points with x1 > x2, which the program rightly rejected; corrected.

## 7. Files

Run in this directory. Programs in C++ first: `g++ -O2 -std=c++17 -ffp-contract=off -o tmp/b2 b2.cpp`, and the same for `tmp/p2` from `pattern2.cpp`. All runs take less than 30 s on one core; the workstation was not used for computations.

| Command | Content |
|---|---|
| `python3 lemma6_sturm.py` | Lemma 6, mu < x2, pattern II with nu before x2 |
| `python3 b1_exact.py` | (B1) |
| `tmp/b2 1e6`, `tmp/b2 1e6 noc`, `python3 b2_integer.py` | (B2); `noc` leaves out b v = b C v = 0 |
| `python3 b2_controls.py 150000 100` | controls for (B2) |
| `python3 patterns.py` | enumeration of the orders of stages |
| `tmp/p2 3e6`, `python3 pattern2_controls.py 400000` | patterns II and controls |
| `python3 methods_controls.py`, `python3 lemma10_signed.py` | tests on methods |
| `python3 pattern3_lp.py 2 4` | patterns III [N] |

Logs have the same names with `.log`.
