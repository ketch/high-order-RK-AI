# Necessary conditions for a point of Cat(10,14) (for the numerical searcher)

2026-12-07. Proofs: `NOTES.md`, Sections 2-5. All conditions below are proved for every field of characteristic 0 (checked independently: `realization/checks/cat10/CHECK_CAT10.md`).
**Together they are contradictory (NOTES.md, Theorem 1), so a converged solution would refute the proof; please report it at once.**
Conditions 1-4 are the ones to impose in a search meant as an independent test. Notation as in `realization/PLAN.md`; J = integration from 0.

**Current status (2026-12-12):** the numerical search for which this list was written was stopped at the user's request and is not used (`../PLAN.md`, Phase 2); this list is kept as a record. Theorem 1 of `NOTES.md` was checked independently, and order 10 needs 15 stages (FINDINGS 41).

1. **Lead (a), confirmed.** b_14 != 0, c_14 = 1, bA = b(I-C) (D(1)) at all stages; dim F_5 = 5, dim V_3 = 3, E_5 = annihilator of V_3.
2. **Sharper than the leads.** dim F_1..F_5 = 0,1,2,3,5 exactly (dim F_4 = 4 is impossible), and the same for the reflected tableau
   (A^T, I-C, b^T, stages reversed): the zero-weight combinations of the rows b w, |w| <= k, have dimensions 0,1,2,3,5 for k = 1..5.
3. **Lead (b), confirmed.** (e_14, P) is in S_5 with P = 30 b_14 t Q(t), Q = 42t^4 - 84t^3 + 56t^2 - 14t + 1. (Q(1) = 1, so P(1) = 30 b_14.)
   **Lead (c), confirmed.** R = JP - (t-1)P/6 = (b_14/2)(L_4+L_5) (Legendre on [0,1]); (0,R) and (0,(t-1)P) are in S_6, so R(c) is in F_6. No contradiction follows from (c) alone.
4. **Opening.** A row u on stages 2..5, u_5 != 0, kills F_4. With m_k = sum u_i c_i^k, either
   - (G) c_4 = c_5 = c != 0 and m_k proportional to c^k, k <= 4 (stages 1-4 are a classical order-4 method on [0,c]), or
   - m_3 = m_4 = 0, or m_2 = m_3 = 0.
   **Ending:** the reflected statement. In the case (G): c_10 = c_11 != 1.
5. **Near-solutions to expect.** If C may have Jordan blocks, solutions of all 512 conditions exist (`relaxed_module.py`), e.g. nodes
   c_4 = c_5 = 0.868610764154697, c_6 = c_7 = 0.525299819984192, c_8 = c_9 = 1-c_6, c_10 = c_11 = 1-c_4, c_14 = 1, c_2, c_3, c_12, c_13 free.
   A search can drift toward them: c_6 - c_7 -> 0 and c_8 - c_9 -> 0, coefficients growing without bound, residual decreasing to 0. That is not a solution.
