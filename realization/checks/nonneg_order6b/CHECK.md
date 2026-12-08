# Check of `nonneg/order6b/NOTES.md`

2026-12-08, independent checker. Labels: **[P]** proved by hand (rederived here), **[X]** computed exactly, **[I]** inequalities on boxes verified with rigorous enclosures (here: integer arithmetic), **[N]** numerical, **[Q]** quoted.
Notation as in the notes. Nothing is imported from `nonneg/order6b`; its files `cert_a.txt`, `cert_b2.txt`, `cert_b3.txt` are read as untrusted data.

## Verdict

**Correct. No explicit method of order 6 with A >= 0, b >= 0 has 9 stages, so s_+(6) = 10.** No error and no gap was found.
Patterns IIIa, IIIb are excluded here twice: with the author's dual vectors and with my own dual vectors for another form of the conditions, both verified by my own program in integer arithmetic.

| Claim | Verdict |
|---|---|
| Section 1, conditions (a)-(d) | correct [P] |
| Section 2, bounds for nu and w | correct [P, X] |
| Pattern I | correct [P, X] |
| Section 3, equations 1-6, table of cases, merging of 2 and o | correct [P]; tested on signed methods [N] |
| Section 3, ranges of the parameters | complete [P, X] |
| Certificates a, b2, b3 | cover the domain [X], valid on their whole boxes [I] |
| Section 4, patterns II | read: conditions, orders and bounds are correct [P]; `verify.cpp` rerun with the same counts. No third program was written |
| Section 5, controls | not rerun; own controls below agree |
| Theorem 1, Corollary 2 | correct |

## What is proved

1. [Q, checked in `../nonneg_order6`] s_+(6) >= 9, and a method with 9 stages has one of the six patterns of Proposition 11, with mu < x2 < nu, nu before x3, c_2 = c_o, z_o > 0.
2. Pattern I is impossible [P, with x2 > 9x1/4 from X].
3. Patterns IIa, IIb, IIc are impossible [I]: two programs by two authors (the earlier check, and order6b).
4. Patterns IIIa, IIIb are impossible [I]: `verify.cpp` of order6b, and `tmverify.cpp` + `cover.py` here.
5. A method with 10 stages exists [Q, `../../nonneg/construct/`, certified there; here only the residual 3e-16 in double precision]. So s_+(6) = 10.

The proof is computer-assisted; 3 and 4 have no proof by hand.

## Errors, gaps, remarks

1. No error that affects a statement.
2. Section 3, margin: "the smallest t found is 0.0019" for case a. I found 0.0018 at (w,m,n,t) = (0.974, 0.631, 0.205, 1), the same place [N]. For b2, b3 I found 0.0053, 0.0039, so the values of the notes (0.0051, 0.0034) are better there. These are local minimizations.
3. c_2 = c_o is needed and comes from the signs (Theorem 3 of the earlier notes), not from the order conditions: signed methods of order 6 in patterns III with c_2 != c_o exist, and most of those that I looked at violate the equations. The notes state c_2 = c_o = g without recalling the reason.
4. The many boxes of `verify.cpp` (1.3 million for case a) come from its enclosures, not from a small margin. With second-order Taylor models most leaves need no bisection.

## 1. Patterns III: the conditions

*U_0.* b C^j u = 0 (j <= 2) uses trees with at most 6 vertices, and the nodes are different, so u = 0. b = beta = 0 on {2,o}, so the rows of U_0 use W only. The row x1 uses only f: a_1f eps = x1^2/2, a_1f eps^2 = x1^3/3, so eps = 2x1/3 and v_1 = -x1^4/36. b v = b C v = 0 gives b_i v_i = r/Pi_i, with Pi_i = prod_{k != i}(x_i-x_k), b_i x_i Pi_i = J_jk, r = -J_23 x1^3/36. So v_i/x_i = r/J_jk.
*R.* f uses only stages 1 and 2: a_f2 = eps^2/(2g), y_f = -eps^2 g/4, u_f = eps^2 g/2 - eps^3/3, v_f = (eps^2/2)(g^2-eps^2/2). y = 0 on U_0 and u = 0 on U_0 as **stages**, so beta y = beta C y = 0 and beta u = beta C u = 0 are relations on the three stages f, mu, nu with different nodes. A node of R that coincides with a node of U_0 changes nothing: every variable belongs to a stage, and no equation divides by a difference of a node of R and a node of U_0.
*Merging 2 and o.* Both have the node g, and the moments of the rows mu, nu contain only a_2+a_o. The difference enters only in y. y_nu = -a_nu,2 g^2/2 + a_nu,o z_o >= -(a_nu,2+a_nu,o)g^2/2. So merging gives necessary conditions, and an infeasible merged problem is enough. The notes do not claim more.

*Own form* (13 conditions, no Y, no theta, polynomial in mu, nu, g). Unknowns X_ik = b_i a_ik c_k (i = x2, x3), Z_ik = beta_i a_ik c_k (i = mu, nu), B_k = beta_k c_k:
- rows x2, x3: moments 0, 1, 2 (six equations); sum B_k c_k^3 = 1/30; moment 0 of the rows mu, nu;
- beta u = 0 and beta(C-x2)u = 0, with beta_i u_i = sum_k Z_ik c_k - B_i c_i^2/3 and beta_f u_f = B_f(eps g/2 - eps^2/3); beta v = 0;
- (nu-mu) Z_nu,S/2 >= (mu-eps) eps B_f/4. This is condition 6 of the notes with Y eliminated by 4, multiplied by nu-mu > 0 and divided by g.

Equations 3 and 4 of the notes are equivalent to beta u = beta C u = 0 with y_f, u_f inserted, so for nu > mu the two systems are equivalent. The smallest violations agree at 180 random points (`compare.py`, (3)).

*Rows.* The sets of nodes in the table of cases follow from the orders 2,f,p,o,mu,q,nu,l and 2,f,p,o,mu,nu,q,l. In b3 the row x2 may use x3. Correct.

## 2. Patterns III: the domain

- theta = 4eps/(3g)-2 <= -2/3 and y_f < 0 < y_mu, y_nu < 0. g: the row o uses the effective nodes 2eps/3, eps, 3eps/2 with mean 2g/3, so eps <= g <= 9eps/4.
- theta y_nu > 0, so the row nu has sum a c^2 > nu^3/3, and one of its nodes is > 2nu/3 > 2x2/3. g <= 3x1/2 < 2x2/3 and x1 < 2x2/3 (from x2 > 9x1/4). So in IIIb this node is mu: nu < 3mu/2, mu > 2x2/3, that is n < m. In IIIa it is mu or x2: nu < 3x2/2. There the row x2 (mean 2x2/3, nodes eps, x1, mu) gives mu >= 2x2/3.
- The row x3 (mean 2x3/3) uses nodes <= 3x2/2: x3 <= 9x2/4. `facts.py` [X]: w x2 < 4/9 for 0 < w <= 0.5201. So w > 0.5201, and x3 is bounded.
- b_1 >= 0 gives int (x3-t)s(t)^2 dt >= 0 for all s of degree 2, so x3 is at least the largest Gauss node and w < 1.12703.

So w in [0.52,1.1271], m, n, t in [0,1] (n < m in IIIb) is complete. The box is closed, and the true parameters with nu = x2, mu = x2, n = m are not needed but are included.
*Limits.* On this compact box x1, x3-x2, x2-x1, D, J_12, -J_13 have positive lower bounds [X: no zeros, Sturm sequences]. No node tends to 0 and no two nodes of U_0 merge. nu = mu occurs only at m = 1, n = 0 and is not a pole in either form. nu = x3 is possible inside the box and harmless (see *R* above).

## 3. Patterns III: the computation

`tmverify.cpp` [I]: each form (multipliers times column, must be >= 0; minus multipliers times right-hand side, must be > 0) is enclosed by a polynomial of degree 2 in the four scaled parameters plus a remainder. All numbers are integers in units of 2^-50, with products in 128 bits, every rounding and truncation added to the remainder, and a test for overflow. Functions of w are computed with degree 12 and then truncated. Inverses and square roots are bounded a posteriori. A leaf is verified as a whole, with bisection if needed.
`cover.py` [X]: rational arithmetic; the domain is cut along faces of leaves until each piece lies in one leaf. In b2, b3 only pieces with n >= m may be missing.

| Case | Dual vectors | Leaves | Verified boxes | Covered | Smallest margin |
|---|---|---|---|---|---|
| a | author, 14 conditions | 2436 | 2720 | yes | 5.2e-6 |
| b2 | author | 2077 | 1841 | yes | 4.1e-6 |
| b3 | author | 2297 | 2040 | yes | 1.6e-6 |
| a | own, 13 conditions | 4679 | 17341 | yes | 3.5e-8 |
| b2 | own | 984 | 5674 | yes | 7.8e-7 |
| b3 | own | 1049 | 5804 | yes | 5.3e-7 |

Leaves with n >= m are skipped in b2, b3, so there can be fewer verified boxes than leaves. *Margin:* the verified lower bound of -L.rhs divided by the sum of abs(L_j). So no nonnegative solution exists even if each right-hand side is changed by less than this number. It is far above the arithmetic unit 1e-15. It depends on the choice of the vectors, which were not optimized for it. The distance from feasibility is measured better by t in remark 2, or by the smallest relative change of the right-hand side that creates a solution (0.0015 over 75 random points) [N].
Own vectors (`own_search.py`): one linear program per box, with the inequalities at the 16 corners of a box larger by 1.2 and at the center.

## 4. Controls

1. *Program* (`compare.py`): `tmverify.cpp` and the separately written `model.py` agree at 600 points (7e-13). 3 million sampled values of forms on boxes all lie in their enclosures.
2. *Signed methods* (`controls.py signed`): 12 methods of order 6 with nine stages, four for each case, found by least squares on the 37 order conditions and z = 0 on W. The 12 equations hold to 2e-15; some variables are negative in each.
3. *Planted solutions* (`planted`): 75 points; right-hand side changed as little as possible so that the point has a nonnegative solution. Without the change all 75 leaves are excluded; with it none is. A new search with the changed right-hand side ends at the point (51) or gives a vector that `tmverify` rejects (24; the search tests only 17 points of a box).
4. *Relaxed problems* (`relaxed`): without beta v = 0 or without b A c^4 = 1/30 (a), or without both (b2, b3), solutions exist and are kept. This confirms the notes.
5. *Method with 10 stages* (`ten`): `model.py` is written for any number of stages in U_0 (u, v on U_0 given). The method satisfies the equations to 1e-17 with all variables >= 1.5e-4 and the inequality. In a slice of four parameters, 74 of 300 points near it have solutions, and none of these is excluded; the other 226 are all excluded. Of 210 boxes that contain the method, 3 of the largest have a vector that is valid at the 17 test points, but it is violated at the method, as it must be.
6. *Cover*: after one leaf is removed, `cover.py` finds the hole in all trials.

## 5. Patterns I and II (read)

*I.* Rederived: n_2 = 2g/3, n_o <= 4g/3, g <= eps, mu <= 9eps/4, nu <= 27eps/8 = 9x1/4 < x2. Correct.
*II.* The row o has weight 2g/eps-2 on f, and (sum of the row) <= g gives n_o/eps <= h(g/eps) < 1.784 on [1,3/2] [X, `facts.py`], so mu/eps < 2.676. Nodes before nu are at most x2, so w > 0.52 as above. The nine equations, the 12 orders and the function `outside` of `verify.cpp` are correct. eps = 0 is included in the box and needs no separate argument. The rerun of `verify.cpp` (all 15 cases and `facts`) gives the numbers of `verify.log`.

## 6. Failed attempts

First version of `tmverify.cpp`: functions of w with degree 2 throughout; the remainders were large near w = 1.1, and the author's leaves needed thousands of boxes each. Degree 12 for these functions solved this. Own vectors without enlarging the box often failed inside the box. The first test of the enclosures reported violations that came from printing the radius with six digits.

## 7. Files

Run in this directory, after `mkdir -p tmp` and `g++ -O2 -std=c++17 -o tmp/tmv tmverify.cpp`. All runs take less than 1 minute, except `controls.py signed` (2 minutes).

| Command | Content, log |
|---|---|
| `python3 facts.py` | nodes as functions of w, bounds; `facts.log` |
| `tmp/tmv notes a ../../nonneg/order6b/cert_a.txt`, `python3 cover.py a ../../nonneg/order6b/cert_a.txt` | author's vectors (also b2, b3); `author_certificates.log` |
| `python3 own_search.py a tmp/own_a.txt 1e-4 1.2 4`, then `tmp/tmv own a tmp/own_a.txt`, `python3 cover.py a tmp/own_a.txt` | own vectors (also b2, b3); `own_certificates.log`. The number of leaves can depend on the version of the linear programming library |
| `python3 compare.py` | control 1; `compare.log` |
| `python3 controls.py signed`, `ten`, `planted`, `relaxed` | controls 2-5 (`planted` needs the files `tmp/own_*.txt`); `controls_*.log` |
| `model.py` | linear conditions in floating point |
