# p^{3/2} or p^2? Leads (supervisor, 2026-12-07)

**Answered (2026-12-07): p^{3/2}, for the caterpillar conditions.** `lower/NOTES.md`, checked in `../checks/quadratic/CHECK.md`. The constant is open, and so is the rate for nonlinear problems.

**Update 2026-12-11:** the rate for nonlinear problems is also p^{3/2} (FINDINGS 54, 55). The upper bounds are now (2/3) p^{3/2} + O(p) for linear problems (FINDINGS 53) and (2/3) p^{3/2} + 4p for nonlinear problems (FINDINGS 55). The constant is still open: 0.236 against 0.667 (`../../FUTURE_TASKS.md`, High).

Notation: `realization/superlinear/PROOF.md`. S(p): least number of stages for the caterpillar conditions of order p. e_k = dim E_k = k+1+d_k, where polynomials are unique.

## Known

1. S(p) >= 0.236 p^{3/2} for large p (`superlinear/PROOF.md`), and d_{k+2} - d_k = delta implies k+1 <= delta^2 + 3 delta + 1.
2. Upper bounds: Euler extrapolation, p(p-1)/2+1. He and Huang state (p^2-2p+8)/4 for even p (arXiv:2605.16995v2, not in v3; not checked here).
3. **Reduction to columns** (`cgpt/asymptotic-stage-growth.md`; checked by the supervisor by hand, and on examples). For a strictly lower triangular A of any size, c = A1, C = diag(c), let X_k be the matrix with columns w(A,C)1, |w| <= k. Call A *admissible at k* if sum a_w w(A,C)1 = 0 implies sum a_w w(J,t)1 = 0, |w| <= k. Let m(k) be the least rank of X_k = dim E_k over all A admissible at k. Then
   **S(k+1) <= m(k) <= S(2k).**
   (Right: uniqueness of polynomials at order 2k. Left: keep the earliest independent rows of X_k; this gives a smaller strictly lower triangular matrix with the same relations, and the functional "integral over [0,1]" is then given by weights.) So S and m have the same exponent, and output weights and rows can be ignored.
4. **Euler chains** (same note; checked). If A is a collection of forward Euler chains, each with its own constant step, order p needs at least 1 + p(p-1)/2 stages. Tool: K_0 = A, K_{r+1} = CK_r - K_rC - AK_r. K_r = 0 for the exact operators if r >= 1, and K_r = h^r A on a chain with step h. On a chain with variable steps K_r = A diag(h_j)^r, and the argument only gives many different steps, not many stages.
5. **Transport** (same note; checked). Let U = U_s(j) be the polynomials of the columns in E_j that vanish up to stage s, and (s,s'] a block without new pivots from degree j to j+2. Then U_s'(j+h) contains t^h Q_h(N)^{-1}(U + NU + ... + N^{h-2}U), N = t d/dt, Q_h(x) = (x+1)...(x+h), h >= 2. The dimension is at least min(number of degrees that occur in U, dim U + h-2).
6. One block can contain three elements of D_j (`checks/superlinear/test_big_block.py`), so a bound by two per block is false. A bound of the sum over all blocks by const*delta would give exponent 2.

## Leads for a lower bound (unchecked)

7. On an exact block T = U/V, with t diagonalizable and J^2 = 0. A functional on U that vanishes on V and is an eigenvector of t with eigenvalue la is typically the value at la, or a modification of it. J^2 U in V then says that the double integral up to la already vanishes on U. So an element of D_j in a block seems to need other functionals with the same node (double integral, and then its successors under t) that were imposed at earlier stages. Count functionals per node, and charge the elements of D_j to new pivots at this or other degrees. The bound delta^2 comes from summing f(s) as if the blocks with large f could all be full. Is that possible? What does a system close to equality look like?
8. Use many degrees at once. Theorem 1 uses j, j+1, j+2 only. A sum over j, or a potential function of the family U_s(j) over all s and j, may give more than the sum of the single inequalities.
9. The difficult case of item 5 is U spanned by monomials of consecutive degrees. But then t acts on U almost as on an ideal, and U/V with t diagonalizable is small at the node 0 (compare Lemma 2 in `superlinear/step_two/NOTES.md`). Can the two facts be combined?

## Leads for a construction with fewer than const*p^2 (unchecked)

10. **Families with a small parameter.** Suppose M_h is a family of admissible-looking systems with bounded growth B per degree, homogeneous in h, with the exact operators at h = 0 and deviations of weight r, 2r, ... only. To remove them up to degree k one needs about k/r values of h (extrapolation), so e_k is about (k/r)*B*k = (B/r) k^2. Euler: B = 1, r = 1. Gragg's method with expansions in h^2 does better. **Are there families with B/r arbitrarily small?** With B of order sqrt(r) this would reach k^{3/2}.
11. **Long chains with multistep weights.** On a uniform grid let (Ax)_i = h * sum_{j<i} weights * x_j with explicit Adams weights of order r. Away from the beginning A acts on polynomials exactly as J up to degree r, plus a constant that depends on the first few entries only. So E_k consists of polynomials in t (dimension k+1) and columns supported near the beginning. The relation CA-AC = A^2 then fails by columns of small rank instead of full rank. The whole difficulty is moved to the starting procedure. Does this help in combination with item 10, or by using one starting procedure for several purposes?
12. **Optimal systems for small k.** Known minimal dimensions are d_k = 0,0,1,2,3,5,7,9,... for k = 0,1,2,... (the last ones are attained by the 14-stage tableaux over finite fields, outside the range of uniqueness). What is the least e_k for systems that are admissible at k, k = 4,...,8, and what do minimizers look like? Structure first; no blind searches.
