# The number of stages grows faster than linearly in the order

Date: 2026-12-07. Proof by hand. Not peer reviewed. Formalized in Lean 4 on 2026-12-18 (`lean/RKShort/Superlinear/`, FINDINGS 278). Only the caterpillar conditions (the order conditions for y' = M(t)y) are used, over any field K of characteristic 0.

**Current status (2026-12-12):** the table below compares with 5q-11; the current lower bounds are larger (`../../figures/lower_bounds.txt`; FINDINGS 153, 160, 161, 163, 173, 205). The constant 1.886 of the construction mentioned in the remarks was lowered to 2/3 (FINDINGS 53, 55).

| Part | Found by | Checked by |
|---|---|---|
| Theorem 1 with delta^2 + 5 delta + 3 | agent, `general/NOTES.md` | supervisor; independent checker, `../checks/superlinear/CHECK.md` |
| Step 4, which improves this to delta^2 + 3 delta + 1 | the independent checker | supervisor |

**Theorem 1.** *Let d_k = dim F_k, where F_k is the space of columns with polynomial zero from words of length <= k. If 2(j+2) <= p and delta = d_{j+2} - d_j, then*
 **j+1 <= delta^2 + 3 delta + 1**, that is, delta >= (sqrt(4j+9) - 3)/2.
*The same holds for the rows with weight zero if 2(j+2) <= p-1.*

**Corollary 2.** *d_k >= (k-2)^{3/2}/3 - 3k/4 for k >= 2 and 2k <= p. Order p needs at least (2/3)(q-3)^{3/2} - q/2 stages, q = floor(p/2) >= 3. This is p^{3/2}/(3 sqrt 2), about 0.236 p^{3/2}, to leading order.*

With d_5 >= 5 and growth by at least two per degree (`../growth/PROOF.md`), the recursions give, for even p (computed exactly, `../checks/superlinear/table.py` and `../checks/short_proofs_growth/check_superlinear.py`):

| p | 60 | 80 | 100 | 200 | 500 | 1000 |
|---|---|---|---|---|---|---|
| 5q-11 | 139 | 189 | 239 | 489 | 1239 | 2489 |
| with Theorem 1 | 139 | 199 | 267 | 699 | 2669 | 7487 |
| with Theorem 1 and the single-step Theorem 2 of `general/NOTES.md` | 139 | 199 | 267 | 701 | 2673 | 7494 |

The first improvements are at p = 62 and 63. Nothing changes at lower orders. Extrapolation of Euler's method gives order p with p(p-1)/2+1 stages, so the minimum lies between orders of growth p^{3/2} and p^2. (The rate is p^{3/2}, see the remarks.)

## Setting

(A, C, eta, b) is a generalized tableau of order p with the fewest stages n (`writeup/proof/short_proofs.tex`). E_k is the span of the columns w eta, |w| <= k. For 2k <= p each column in E_k has a unique polynomial (lem:sep), so there is a linear map phi: E_k -> P_k, onto the polynomials of degree <= k, with kernel F_k, and for x in E_{k-1}
 phi(Ax) = J phi(x), phi(Cx) = t phi(x), J = integration from 0.
For the rows, transpose, reverse the stages and replace C by I-C and t by 1-t. This needs 2k <= p-1, and it does not need h = 0.

*Pivots.* piv(U) is the set of the first nonzero positions of the nonzero columns in a space U. |piv(U)| = dim U. Let M_s be the space of columns that vanish at the stages 1..s. Then dim(U cap M_s) is the number of pivots of U after s, and for s < s' the restriction of U cap M_s to the stages s+1..s' has dimension |piv(U) cap (s,s']|.

Let D_i = piv(E_i) \ piv(F_i). Since F_i is in E_i, **|D_i| = dim E_i - dim F_i = i+1**. Let A_s(i) = phi(E_i cap M_s), the polynomials of degree <= i that occur after stage s. Then
 dim A_s(i) = |D_i cap (s,n]|.   (1)

**Lemma.** *Let C be diagonalizable and A nilpotent on a finite-dimensional space, with CA - AC = A^2. Then A^2 = 0.*
*Proof.* By induction CA^m - A^mC = m A^{m+1}. If A^2 != 0, let N >= 2 be largest with A^N != 0. Let ad be the map X -> CX - XC. Then ad(A^{N-1}) = (N-1)A^N != 0 and ad(ad(A^{N-1})) = (N-1)N A^{N+1} = 0. But ad is diagonalizable because C is, so ad and its square have the same kernel. Contradiction. QED

## Proof of Theorem 1

**Step 1: blocks.** Let N_E = piv(E_{j+2}) \ piv(E_j) and N_F = piv(F_{j+2}) \ piv(F_j) be the new pivots; |N_F| = delta and |N_E| = delta + 2. They cut the stages into blocks: maximal, possibly empty, intervals I = (s,s'] without new pivots. Let
 f(s) = dim A_s(j+2) - dim A_s(j) = |N_E cap (s,n]| - |N_F cap (s,n]|.

**Step 2: on a block, A^2 = 0.** For i = j, j+1, j+2 let R_i and G_i be the restrictions of E_i cap M_s and F_i cap M_s to I. They increase with i, and their dimensions are the numbers of pivots in I, which are the same for i = j and j+2. So R_i = R and G_i = G do not depend on i.
If x is in E_j cap M_s, then Ax and Cx are in E_{j+1} cap M_s, and their restrictions are A_I x_I and C_I x_I, with the diagonal blocks A_I, C_I, because x vanishes before I. So R is invariant under A_I and C_I, and so is G. On T = R/G, C_I is diagonalizable and A_I is nilpotent.
The column (CA-AC-A^2)x is in E_{j+2} cap M_s and has polynomial zero, since tJ - Jt = J^2. So its restriction is in G. Hence CA - AC = A^2 on T, and A^2 = 0 on T by the Lemma.

**Step 3: polynomials that pass the block.** Let x be in E_j cap M_s. By Step 2 there is y in F_{j+2} cap M_s that agrees with A^2x on I. Then A^2x - y is in E_{j+2}, vanishes up to s' and has polynomial J^2 phi(x). So
 J^2 A_s(j) is contained in A_s'(j+2).   (2)
J is injective, so dim A_s'(j+2) >= dim A_s(j).

**Step 4: the inclusion (2) is strict if A_s(j) != 0.** Suppose equality. Write U_i = A_s(i), V_i = A_s'(i). The map phi identifies T with U_i/V_i for i = j, j+1, j+2. Let m be the smallest order of vanishing at t = 0 of the nonzero elements of U_j, and let u in U_j have order m. All elements of V_{j+2} = J^2 U_j have order >= m+2.
Since C is diagonalizable on T, u = v + (sum of u_la), with v in V_j, u_la in U_j and (t-la)u_la in V_{j+1}. V_j and V_{j+1} are contained in V_{j+2}. So v has order >= m+2, and u_la has order >= m+2 if la != 0 and >= m+1 if la = 0. Then u has order >= m+1, a contradiction.

**Step 5: the elements of D_j in a block.** If A_s(j) = 0, then D_j has no element after s, by (1). Otherwise, by Step 4,
 |D_j cap I| = dim A_s(j+2) - dim A_s'(j+2) <= dim A_s(j+2) - dim A_s(j) - 1 = f(s) - 1.
(The first equality is (1) for i = j+2, because the pivots in I are the same for i = j and j+2.)

**Step 6: the sum.** D_j contains no stage of N_E. Let a = |N_F \ N_E| and c = |N_F cap N_E|, so a + c = delta and |N_E \ N_F| = a+2. At most a elements of D_j are new pivots of F, and the others lie in blocks. From left to right f starts at 2, increases by 1 at a stage in N_F only, decreases by 1 at a stage in N_E only, and does not change at a stage in both.
The sum of max(f-1,0) over the blocks is largest if f first increases to a+2, stays there, and then decreases to 0. It is then
 (1+...+(a+1)) + c(a+1) + (a+...+1) = (a+1)^2 + c(a+1) = (a+1)(delta+1).
So j+1 = |D_j| <= a + (a+1)(delta+1) <= delta + (delta+1)^2 = delta^2 + 3 delta + 1. QED

## Proof of Corollary 2

By Theorem 1, d_{j+2} - d_j >= sqrt(j) - 3/2. Sum over j = k-2, k-4, ... >= 0: at most k/2 terms, and sqrt(j) is at least half the integral of sqrt(x) from max(j-2,0) to j. This gives the bound for d_k, and the same bound for the rows.
For p = 2q the rows Fh_{q-1} are orthogonal to E_q, so n >= q+1 + d_q + dim Fh_{q-1}. For p = 2q+1, n >= q+1 + d_q + dim Fh_q. Insert the bounds. A method of order p has at least n stages. QED

## Remarks

- **Where the hypotheses enter.** Diagonal C: only through the Lemma and Step 4. Without it the theorem is false: K[t]/t^p with A = J and C = t has order p in dimension p and F = 0. Unique polynomials: |D_j| = j+1 and the relation on T. Euler's method with constant step has dim E_k = k+1 for any number of stages, but its polynomials are unique only up to degree 1.
- **Single steps.** `general/NOTES.md`, Theorem 2 (checked): d_{k+1} >= d_k + g for k >= 6g^2 + g - 1 and 2(k+1) <= p.
- **A scheme with O(p log p) products** (`../connections/CONNECTIONS.md`), where a stage may use M at several times, is not covered: there multiplication by t^k is represented by a diagonal matrix C_k with C_2 != C_1^2.
- **The exponent 3/2 is optimal for the caterpillar conditions** (found later, `../quadratic/lower/NOTES.md`): there are methods with about 1.886 p^{3/2} stages that satisfy them. The same exponent holds for nonlinear problems: M. Moenius (doi:10.5281/zenodo.24887326, published 2026-12-06, one day before this proof) proves the lower bound with the same leading constant, by a different argument, and constructs methods of classical order p with O(p^{3/2}) stages. Comparison: `../nonlinear/COMPARISON.md`; check of that preprint: `../checks/moenius/`. So the route described next cannot work. If the sum of |D_j cap I| over the blocks were at most a constant times delta, dim F_k and the number of stages would grow like p^2. The number of elements in one block is not bounded by 2 (an example with 3 is in `../checks/superlinear/test_big_block.py`).
