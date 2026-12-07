# Check of `quadratic/construct/ORDINARY.md`

Date: 2026-12-07. [P]: checked by hand; [X]: computed exactly modulo the prime in `core.py`.

## Verdict

**The proof is correct. I found no gap that needs a new idea.** It is shorter than the proof in `CHECK.md` and replaces it in a paper if k extra stages are acceptable; the leading term (2/3)p^{3/2} is the same. The remarks below are clarifications.

| Step | Verdict | What was checked [P] |
|---|---|---|
| Free stage | correct | The functional of a row is unique, because the w^ with abs(w) <= j-1 span P_{j-1}. P_j = (t-x)P_{j-1} + K is a direct sum, so nu exists for any m' and beta. g exists because the front is at j-1 or later. Sign and z_s agree with Lemma 1: z_s = beta + m'(C-x)^{-1}z, one bad beta. |
| Extra stages and Theorem 1 | correct | The proof uses only that certain rows exist. A row keeps its order and functional when stages are added. New nodes must avoid those of the free stages. Lemma 3 concerns nu only. |
| (N) | correct | r and the older row have the same functional on P_f; the entry of the difference at the free stage is 1. eps stays a null row of order f for all later layers with front f. |
| (U) | correct | Between the free stages for f-1 and f lie exactly the layers n' with f_{n'-1} = f-1, at least one. Their last rows have order n' >= f_{n'-1}+1 = f and lie in Lam_{f-1}. Entry of r_{n',n'} at stage u of its layer: product over v > u of 1/(x_u-x_v). Over an infinite field a generic m' avoids the finitely many proper subspaces {m'_v = 0}. |
| Formula (2) with rho + theta*eps | correct | Order of choice: eps and x -> eps(C-x)^{-1}z depend only on the older stages. So first the nodes are chosen outside a finite set, then rho is determined by them, then theta. The right side of (2) is affine in theta with slope -eps(C-x_u)^{-1}z != 0. theta changes rows, not functionals. |
| No unit column in F_k | correct | If e_v = sum a_w w(A,C)z with sum a_w w^ = 0, then r e_v = 0 for every row r of order k. Rescaling to z = 1 multiplies unit columns by nonzero numbers, so the statement is unchanged. |
| Joining, count | correct | Some row of order e' is nonzero at s; it is a combination of the B_d and a null row, so generic B_d work for all s at once. Choose h2 first (X != 0, y_s != 0), then h1. N1(e)+e+N1(e')+e' = (2/3)p^{3/2} + O(p), since N1(k) = 0.943 k^{3/2} + O(k) for all k. |

## Proposed clarifications

1. "Front" should mean the number f_n of Theorem 1, not the true front, which could be larger. Since f_n <= f_{n-1}+1, the values 1,...,k are reached one at a time, the last one after layer h.
2. Inside a layer, m' at the second and later stages must be exactly -r_{i-1}. Both (U) and formula (2) use this.
3. State the order of choices: nu, then for each layer nodes, rho, theta; for each free stage x, m', beta.
4. For f = 0 add: psi_1(t) is a nonzero multiple of nu(t^h), which is nonzero for generic nu.
5. "If the row can be taken with the right meaning" should be deleted; the argument in the table is complete.
6. Only the second system needs (U). The first needs only z_s != 0.

## Test [X]

`python3 ordinary.py 1 2 3 4 5 6 10` (under 10 s). The system is built as in the text; the only null row used is eps from (N). Asserted at every front: order and functional of r_{n',n'}, of the free row and of eps; r nonzero at all stages; all z_s != 0.
For each k: N1(k)+k stages (10 for k = 3, 24 for k = 6, 47 for k = 10), distinct nodes, admissible at k and not at k+1, no unit column in F_k. Joined with itself, without repair: an ordinary tableau of order exactly 2k+2 (20 stages, order 8; 48 stages, order 14; 94 stages, order 22).
