# One stage beyond nonexistence

Supervisor, 2026-12-08. User's request: "Have one or more agents continue the approach of constructing ERKs by adding one stage beyond the non-existence result and investigating why the non-existence proof fails." The approach started in `cgpt/lower-bound-slack-constructions.md`: keep the structure that the nonexistence proof forces, and find out which equation the extra stage makes solvable.
Notation: `writeup/proof/short_proofs.tex` (n stages, E_k, F_k, hat spaces, h = bA - b(I-C), end column e, reflection). d_k = dim F_k, dh_k = dim hat-F_k. **The table and the leads are unchecked arithmetic from proved bounds.**

**Current status (2026-12-12):** the smallest known methods are now 19, 22 and 25 stages at orders 12, 13 and 14 (FINDINGS 67, 71, 74; `../../README.md`), and 19 and 22 are the minimum; the column "smallest known" of the table below is the state of 2026-12-08. Order 14 with 24 stages ("Work in `order14/`" below) is still open; later work: `order14_proof/` to `order14_proof12/` (not continued), ChatGPT's case split `../../cgpt/order14-24/` (parts excluded: FINDINGS 208, 213, 215), `order14_24_branches/` and `order14_24_finish/` (`../../FUTURE_TASKS.md`, High).

Proved lower bounds on dimensions: d_k >= 0,0,1,2,3,5,7,9,11 for k = 0..8 (two per degree from 5 on), the same for dh_k if h = 0. If h != 0: dh_k >= k for k <= 5, dh_5 >= 6 (lem:hsix in the notes, `../order12/NOTES.md`), then two per degree; without an end column dh_4 >= 5, dh_5 >= 6.

| order p | nonexistence | next n | smallest known | the count at this n |
|---|---|---|---|---|
| 8 | 10 | 11 | 11 | (5+3)+2 = 10, one spare dimension |
| 9 | 12 | 13 | 13 | (5+3)+1+3 = 12, one spare |
| 10 | 14 | 15 | 15 (Stepanov) | (6+5)+3 = 14, one spare |
| 11 | 16 | 17 | 17 (Zhang) | (6+5)+1+5 = 17, **no spare** |
| 12 | 18 | 19 | 20 (Zhang, stated) | h = 0: (7+7)+5 = 19, **no spare**; h != 0: at least 20 |
| 13 | 21 | 22 | 23 (Zhang, stated) | h = 0: (7+7)+1+7 = 22, **no spare**; h != 0 with an end column: 14+1+8 = 23; without: 14+8 = 22, no spare |
| 14 | 23 | 24 | 26 (Zhang, stated) | h = 0: (8+9)+7 = 24, **no spare**; h != 0: 17+8 = 25 |

So at orders 12 and 14 one more stage means: h = 0, the method can be reflected, and all dimensions are determined at both ends: order 12 with 19 stages: d_6 = dh_6 = 7, d_5 = dh_5 = 5, E_6 = Ann(hat-F_5) and hat-E_6 = Ann(F_5); order 14 with 24 stages: d_7 = dh_7 = 9, d_6 = dh_6 = 7, E_7 = Ann(hat-F_6).
Either these structures can be completed to a method (a new record), or they lead to a contradiction (a better lower bound). Both outcomes are valuable. Two versions: caterpillar conditions only (linear problems) and all rooted trees.

Leads.
1. Classify the openings: first stages with d_4 in {3,4}, d_5 = 5, d_6 = 7 (and d_7 = 9): rows on the first stages orthogonal to F_5, F_6, their functionals on polynomials, equal nodes. Growth by two has fewer consequences than growth by one (`../superlinear/step_two/NOTES.md`), but both ends are constrained.
2. The last unit column e is in E_6 for (12,19), with the polynomial t L_6' (Legendre; as in the proof for 18 stages, `../order12/PROOF_H0.md`). Rows on the first stages that are orthogonal to F_6 annihilate e: which equations for nodes and functionals follow?
3. Known minimal methods as models: compute all dimensions, rows and supports for Curtis or Cooper-Verner (8,11), Khashin/Moenius (9,13), Stepanov (10,15), Zhang (11,17), and say in each case which step of the nonexistence proof for one stage fewer fails and how the extra stage is used. Order 11 is the model for "no spare".
4. Zhang's methods with 20, 23, 26 stages at orders 12, 13, 14 have one or two spare dimensions: where?

## Added 2026-12-08 (from `cgpt/new-results-dec08.md`; arguments read by the supervisor)

- **Order 14 with 24 stages, linear problems.** One-sided conditions for each half (U_7 must contain an explicit polynomial K); then 6 equations in 6 unknowns remain. Work in `order14/`.
- **A sign condition for nonlinear order near the minimum.** Let 2k+1 <= p, and let r be the rank of F_k restricted to the stages with b_i != 0. The form sum b_i x_i y_i equals int fg on columns with polynomials f, g of degree <= k, so it is positive definite on P_k, and F_k is isotropic and orthogonal to it. Hence *at least k+1+r weights are positive and at least r are negative.*
  With the weights b_i(c_i - a) and 2k+2 <= p the same holds with the numbers of Gauss nodes g_1..g_{k+1} above and below a in place of k+1 and 0. For b >= 0 this gives r = 0, which is the case l = 0 of the distance theorem for nonnegative methods.
  Use for order 12 with 19 stages: it excludes whole regions of the 9-parameter family of linear methods by signs, before any branching equation is solved. The stored linear tableau violates it (nine positive weights, ten are needed; numerical, stated in the note). It is not a proof that no nonlinear method exists.

## Added 2026-12-08, 04:20 (from `cgpt/all-cuts-and-lobatto.md`; proof read by the supervisor)

- **Equality at every cut.** Let p = 2q, and let an explicit method have n = dim E_q + dim hat-F_{q-1} stages and n - 1 = dim F_q + dim hat-E_{q-1}, with h = 0 (the case of 19 stages at order 12 and 24 at order 14). For a cut after stage s, 1 <= s <= n-1, let U_q(s) be the polynomials of the columns of E_q that vanish up to s, and W_{q-1}(s) the reflected weights of the rows of hat-E_{q-1} that vanish after s.
  Then dim U_q(s) + dim W_{q-1}(s) = q, and each space is determined by the other: U_q(s) is the annihilator of W_{q-1}(s) for int v(1-t)u(t) dt. No assumption on pivots is needed.
  Reason: the first nonzero positions of a space and the last nonzero positions of its annihilator are complementary.
  Test: the 19-stage method of order 12 has dimensions 6+0 for s <= 8, then 5+1, 4+2, 3+3, 2+4, and 1+5 for s >= 13 (70 digits).
  This replaces the unproved assumption on the 12+12 cut in `order14/NOTES.md` as far as degree 7 is concerned; the possible jumps of the spaces of degree 6 still have to be classified.

## Added 2026-12-08, 08:40 (from `cgpt/equality-cuts-and-nonlinear-support.md`; proof read by the supervisor)

- **Strict dimension bound at a cut.** For order at least 2k+2 (linear problems, A lower triangular, origins at both ends) and any interior cut s: if U_k(s) and W_k(s) are both nonzero, then dim U_k(s) + dim W_k(s) <= k-1. Reason: with equality k, U_k would be invariant under the compressions of multiplication by t and of J to tP_{k-1}; the first is diagonal with simple eigenvalues, and J does not preserve the polynomials that vanish at a given nonempty proper set of these nodes.
  Use: order 14 with 24 stages (k = 6); DIRK order 16 (k = 7).
