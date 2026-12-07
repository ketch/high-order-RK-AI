# Check of M. Moenius, "Explicit Runge-Kutta methods of order p need Theta(p^{3/2}) stages"

Date: 2026-12-07. Source: `literature/Moenius2026_theta_p32.tex` (doi:10.5281/zenodo.24887326, v1). Independent check by an AI agent; not a review by a human specialist.
Labels: [P] proved here by hand (each step rederived); [Q-exact] computed over the rationals; [mod P] computed exactly modulo the prime P = 2147483629; [Q] quoted, not checked.
A nonzero residue modulo P proves that a condition fails. A zero residue is strong evidence, not a proof, that it holds over the rationals.
Notation: a(p), least number of stages for classical order p; S(p), the same for the caterpillar conditions only (linear problems y' = M(t)y); J, integration from 0; D_j, the stage vectors of "profiles" of degree <= j with polynomial zero; g_j = dim D_{j+1} - dim D_j; u_j = dim(D_j + C D_j) - dim D_j.

## Verdict

| Statement in the preprint | Verdict |
|---|---|
| Finite lower bound (2/(3 sqrt8)) d^{3/2} - (5/4)d, d = floor((p-1)/2) | **Correct** [P] |
| Sharper lower bound (2/3) floor(p/2)^{3/2} - (3/2)p, constant sqrt2/6 | **Correct** [P]. Only the caterpillar conditions are needed, over any field of characteristic 0 (proof below), so it also bounds S(p) |
| Finite upper bound a(p) <= 201 p^{3/2} for all p >= 1, with dense output; limsup <= 53 | **Correct** [P]; implemented and tested |
| a(p) <= (4/3)p^{3/2} + O(p^{5/4}) | **Correct** [P]; implemented and tested |
| Distinct nodes (constant 1/3); continuous methods (1/3 and 4 sqrt2/3) | **Correct** [P] |

I found no error and no gap that needs repair. **So a(p) = Theta(p^{3/2}), and trees with branching do not force more than O(p^{3/2}) stages.** This rests on the written proofs. The Lean files are not public and I did not see them.

Why branching does no harm: nothing in the construction refers to trees. Around a dense approximation Y of order k the correction solves a linear equation up to O(h^{2k+3}), for every smooth f in every dimension. Differences of stages give the matrix-vector products to the same accuracy. All tree conditions then follow from y_1 - y(h) = O(h^{p+1}).

## 1. Finite upper bound, step by step [P]

| Step | Verdict | What was checked |
|---|---|---|
| Grading | correct | [h^m](Y-y_0) is a multiple of t^m for m <= k and has degree <= k < m otherwise. The factor h in h f(Y) gives degree <= m-1. |
| Degree budget (a) | correct | Order d+i of W: (j-1) + (D+1+i-j) + 1 = D+1+i. |
| Degree budget (b) | correct, loose by one | Only orders j <= r-1 of M enter, with degree <= r-2, so deg MV <= e+r-2 and e+r-1 sites suffice. The preprint uses e+r. |
| AnchorForcing | correct | 0 is an anchor, so the remainder H vanishes to order r at 0 and J^r G = H. J^s(F-G) is the (r-s)-th derivative of a multiple of L^r, so it vanishes at the anchors for 1 <= s <= r. The coefficient of h^m in the kernel has degree <= m in u, and only m < r matters. |
| DenseRecovery | correct | Residual = (W-Q_j)' - M(W-Q_j) = (j+1)L^j L' U_{j+1} mod L^{j+1}. Multiplication by M keeps divisibility by powers of L. One product of a digit (2r-1 sites) per step, floor((D+r)/r) steps. |
| RecursiveLinearSolve, correctness | correct | The error e = W_G - U satisfies e' = (G+MU-U') + Me exactly, so the residual has valuation d+b. It must be sampled at the parent width r, as stated. The second call has valuation d+b and width r-b. |
| Cost 2D + 24r^2 | correct | 2r^2 + 2r^2 + 4r^2 + r^2 = 9r^2 and 9 + 24(5/9) < 24. The bound is asserted in every solve in the code. |
| Lift: forcing | correct | n sites give h f(Y) modulo h^{n+1}. F has valuation k+1. |
| Lift: linearization and action | correct | Both remainders are O(h^{2k+3}). They are needed modulo h^{k+r+1}, so **r <= k+2 is enough**; the preprint assumes r <= k. All vectors passed to the action have valuation >= k+1. |
| Tableau | correct | Sites and operations do not depend on f or h, and each call uses only earlier stages. |
| Count | correct | q^2 <= 4p; q(q+1)/2 stages up to order q; at most p/q <= sqrt(p) lifts, each with at most 5p + 48q^2 <= 197p stages. |

## 2. Implementation of the finite construction

`finite.py`, written from the text. The stage counts after merging equal rows agree with **every entry** of the preprint's table (1, 2, 4, 14, 21, 52, 58, 76, 101, 113, 200, 323, 522, 792, 1058, 1475, 2441).

- [Q-exact] p = 1..10: all rooted-tree conditions through order p hold, at the endpoint and for dense output. Some fail at order p+1.
- [mod P] The same for p = 1..13 (12486 trees of order 13).
- [mod P] Nine other sequences of widths, up to order 11 and width 5, with uniform and with random sites: order exactly p.
- [mod P] Power series on a three-dimensional system with exponentials and a quotient: the first wrong power of h is p+1 at theta = 1, 2/7, 5/3 for p = 16, 20, 26, 30, 37, 50.
- Wrong variants are detected: L' omitted (order 4), product sampled at the child width (order 9), both halves rounded down (orders 7, 8, 9).
- Width condition: one lift from k = 1, 2, 3 is correct for all r <= k+2. It also works somewhat beyond that and first fails at r = 7, 9, 11. So some condition is necessary, but r <= k+2 is not sharp in these examples.

## 3. Sharper upper bound, step by step [P]

| Step | Verdict | What was checked |
|---|---|---|
| Word expansion | correct | A word with k-1 letters J and powers l_i has valuation >= its length + 1. The converse uses a nilpotent chain of matrices. |
| Join | correct | Terms with a right factor shorter than l_1 vanish, the others telescope. The conjugation gives K_ij = Delta_ij/(x_{2,i} - x_{1,j}) and the stated B, E, P. |
| Anchor values | correct | d^j H/ds^j = K^T G_j; c_n is the n-th t-derivative of H at t = s, so it is 0 modulo h^r for n >= r. deg G_j <= e-j and deg M^T G_j <= e-j-1 modulo h^r. Count b(r-1) + binom(r-1,2). The transposition identity holds because the probes are exactly linear here. |
| Paired digits | correct | The a probes at the anchors are reused because H = U_j there. The second digit of a pair costs nothing. |
| Local block | correct | With M = 0 the program returns f exactly, since its coefficients do not contain h; so the output has the form Pu. The bound N + w sqrt(2N) + w^2/2 + 3w was rederived. |
| Driven solver | correct | Word lengths add up to R-2, which gives h^{d+R}. deg MW <= N-2, so truncation at t^N loses nothing. |
| Dense lifts (a), (b) | correct | N = k+2R. One call per action suffices because the interpolant S replaces h f(Y(x)). The inexact action changes nothing below the cutoff. Sum of R sqrt(k) <= (2/3)n^{3/2}; O(n^{1/4}) lifts. |
| Endpoint correction | correct | V(s) = K(1,1-s)^T v solves V' = M(1-s)^T V. F has valuation n+1, so K is needed modulo h^{l+1}, l = p-n-1. The remainder is O(h^{2n+3}) and 2n+3 >= p+2. |
| Count | correct | 2 (4 sqrt2/3)(p/2)^{3/2} = (4/3)p^{3/2}. |

`sharp.py` implements all of these steps, including anchor values, paired digits and the driven solver.

- Blocks: 4 over Q and 77 modulo P have exactly c(N,w,a) probes and realize words through length w-1, and not w if N > w.
- Joins of 2 to 7 blocks (2 cases over Q, 7 modulo P) realize exactly the predicted length. Without the term K B_1 only the empty word remains.
- Endpoint methods with three schedules: all trees through order p hold for p = 2..8 [Q-exact] and p = 2..13 [mod P], and some fail at order p+1. Continuous methods of order up to 9 pass the dense conditions.
- Joins are used in these tableaux only with the two forced schedules. With R = floor(k^{3/4}) the first join occurs at k = 26.
- Power series [mod P]: first wrong power p+1 for p = 16, 20, 30, 40, 60, 80, with two schedules. The default schedule at p = 80 includes a join.
- Pairing V(s) with F(s) instead of F(1-s) fails, from p = 3 on.
- Counts from the formulas: 600, 948, 1783, 2758, 7922 at p = 48, 64, 96, 128, 256, as printed. Below ceil(p/2)^2+1 from p = 59 on and below both published bounds from p = 61 on (evaluated for p <= 3000 only).
- The constant 4/3 is approached slowly: the count divided by p^{3/2} is 1.78, 1.57, 1.47, 1.41 at p = 10^3, 10^4, 10^5, 10^6.

## 4. Lower bound [P]

| Step | Verdict | What was checked |
|---|---|---|
| N <= 4 rho q | correct | Tests after a block vanish; dimension count. |
| N <= (2q+1) rho | correct | Block sizes q+1, 2q+1, ..., and at least q+1; dim U_I + dim V_I > abs(I) in every block; (P_I Q_J) is triangular with nonzero double poles on the diagonal. Equal nodes are allowed. |
| Coordinates, ranks (i)-(v) | correct | Lambda is unit lower triangular; the kept rows make B strictly lower triangular. q <= g+1 and rho <= 1 + 2(u+1). |
| Reflected separation | correct | (f(c)^2,0) and (f(c)^2,f^2) both lie in Prof_{j+m}. |
| Sum | correct | m_j+1 <= (2g_j+3)^2. The levels k-1 and p-k both have m_j+1 = k. |
| Distinct nodes, (a) and (b) | correct | Rows of I-BT at bad indices are independent; (g+1)(2g+4) <= 2(g+3/2)^2. |
| Continuous methods, (c) | correct | Uniform order gives separation with m = j at every level j <= p-1. |

**Only the caterpillar conditions are needed [P].** Let Prof_j be spanned only by the pairs (w(A,C)1, w(J,t)1) with words of length <= j. The relations used are A D_j and C D_j in D_{j+1}, and (Jf)(c) - Af(c) in D_{j+1}. They hold for this smaller space. In the separation lemma the only products are with f(c), that is, applications of the polynomial f(C), which are sums of words. The order is used only as b.v = integral of f on Prof_{p-1}. Nothing else changes.
The preprint makes this remark but does not claim it. The proposition on distinct nodes and that on continuous methods carry over in the same way.

**Every field of characteristic 0 [P].** If deg f <= m and f(c) is in D_j, then (0,f) is in Prof_j. Multiplying by polynomials g of degree <= m <= p-1-j gives that the integral of fg over [0,1] is 0 for all these g. The Hilbert matrix is invertible over Q, so f = 0. No positivity is needed. The matrix lemma holds over any field.

**Diagonally implicit methods [P].** If A is lower triangular with any diagonal, B is lower triangular. In (ii), e_i is then a combination of row i of I-BT and T_1,...,T_i, which is enough. So both general lower bounds hold. Part (a) of the proposition, and so (b), uses strict triangularity.

Tests (`test_lower.py`, [mod P]): the whole chain (separation, q <= g+1, rho <= 2u+3, the jump inequality) at all levels j = 0..p-1, on six methods of the two constructions, with all trees and with caterpillars only, and on three methods (orders 6, 9, 12) that satisfy only the caterpillar conditions. For the one of order 6 (current script) and all three (first run) I confirmed that they do not have classical order p.
The matrix lemma is attained for q <= 3, rho <= 4. For the remark that distinct nodes cannot be dropped I constructed examples with q = 1: N = 2 rho, eta = 1, rho = 2..5 (`repeated_nodes.py`, over Q).

**Comparison with ours.** The proofs differ. Moenius: g_j >= (sqrt(m_j+1)-3)/2 per degree, over all degrees 0..p-1. Ours: delta >= (sqrt(4j+9)-3)/2 per two degrees, for columns and for rows up to about p/2. Both give sqrt(m)/2 per degree, hence the same constant. Our lower-order terms are better (table below).

## 5. `realization/nonlinear/COMPARISON.md`

Confirmed: publication date and version (Zenodo page); status of the Lean files as stated by the author; leading constants; both explicit forms; both inequalities; distinct nodes; the outline of both arguments; our row of the table; the linearization idea with O(h^{2k+3}); S(p) <= (2/3)p^{3/2} + O(p) (as checked in `../quadratic_construct/`).

Corrections and additions:

1. *Conditions used, fields.* The table is right about what the preprint claims, but these are not differences between the results: the preprint's proof gives the bound for S(p) and over every field of characteristic 0 (Section 4).
2. *Join lemma.* "The same construction" is right; the statements are not the same. See below.
3. *"Failure of tJ - Jt = J^2"* describes only our proof, and the relation does hold for the exact operators; what fails is a representation with diagonal C and nilpotent A with A^2 != 0. Moenius uses (d/dt)t - t(d/dt) = 1.
4. *"Separation in the middle range."* Moenius uses it at all levels j <= p-1, for polynomials of degree <= min(j, p-1-j).
5. *"One more evaluation."* This holds in the sharper construction, where h f(Y(x)) comes from the interpolant. The finite bound 201 p^{3/2} charges two calls per product.
6. *Table, p = 10000:* the preprint's bound is 220702.26, so 220703 stages; the other entries are rounded up.
7. *Lower-order terms.* Part of the difference comes from the closed form. Summing the preprint's inequality with integers gives 134 instead of 86 at p = 100, and 6460 instead of 5954 at p = 1000. Ours (267, 7487) remains better at all orders in the table.
8. *"Improves p+3 from p = 118 on"* is right for all p >= 118 (also at 116). Butcher's 1975 bound is exceeded from p = 122 on.
9. *Missing:* the results for continuous methods (between 1/3 and 4 sqrt2/3), and that the Lean claim covers the lower constant 1/12, not sqrt2/6, and not 4/3.
10. *Not checkable here:* that our proofs were found independently.
11. *Other files now out of date:* `superlinear/PROOF.md` ("the minimum lies between orders of growth p^{3/2} and p^2", and the remark on a quadratic lower bound from branching trees) and `writeup/proof/short_proofs.tex`, after the corollary in Section "Faster than linear growth" ("We do not know the true rate").

| p | 20 | 40 | 100 | 200 | 400 | 1000 | 10000 |
|---|---|---|---|---|---|---|---|
| preprint, closed form | - | 0 | 86 | 367 | 1286 | 5954 | 220703 |
| preprint, integer sum | 2 | 22 | 134 | 472 | 1492 | 6460 | 225692 |
| ours, closed form | 8 | 37 | 190 | 587 | 1744 | 7137 | 232991 |
| ours, with the growth lemma (starting values quoted from `short_proofs.tex`) | 39 | 89 | 267 | 699 | 1919 | 7487 | 235749 |

**Join lemma and our Theorem 2 [P].** Both are special cases of one statement with the same proof. Let P_1 w(X_1,B_1) E_1 = w i for words up to length l_1, and P_2 w(X_2,B_2) E_2 = r w up to length l_2, where i is a linear map into the polynomials and r a linear map out of them. Then the formulas of the join lemma give r w i up to length l_1+l_2+1.
- Preprint: i and r are the identity on polynomials of degree < N. The result is again a circuit, so joins can be repeated.
- Our Theorem 2: i picks the polynomial 1 and r is the integral over [0,1]; E_2 is our y, P_1 our phi, K our W. This needs fewer stages, but the result is a method and is not joined again.

Neither statement contains the other literally. In `test_join.py` the preprint's formulas, applied to the same data, give the A and b of our `tools.join` entry by entry in four examples [exact modulo the prime of `tools.py`].

## 6. Commands

    sh run_all.sh 1 > results_1.log      # finite construction; 21 s, 0.4 GB
    sh run_all.sh 2 > results_2.log      # sharper construction, lower bound, join, numbers; 18 s, 0.3 GB

`results_first_run.log` has the larger cases: `test_finite_q.py 10`, `test_finite.py 13`, `test_sharp.py tableaux Q 8`, `test_sharp.py tableaux P 13`, `test_sharp.py series 60 80`. That run took 175 s and 1.1 GB, more than the laptop limit, so run these on the workstation.
Each order test enumerates all rooted trees itself (numbers compared with 1, 1, 2, 4, 9, 20, 48, ...). `test_join.py` imports `../../quadratic/construct/tools.py`; `test_lower.py`, the two constructions and the tree test use only files in this directory.

## 7. Remarks

- *Not checked:* the Lean files; the quotations from the literature; the call-count model for the finite family (crossovers 877 and 4113) and its measured counts above p = 50; the cheaper variant that the preprint does not prove (501 and 798 stages); the least block charge for N = 10^6 and 10^7 (confirmed for 10^3 to 10^5); tree conditions above order 13; the count of the sharper construction for 3000 < p <= 10^5 at every order.
- The tests cannot establish the asymptotic statements. Those rest on the proofs in Sections 1 and 3.
- The remainder O(p^{5/4}) is not quantified in the preprint, as it says. Its proof does give an explicit constant.
- The coefficients are very large: max |a_ij| = 3.8e9 at p = 10 for the finite family.
