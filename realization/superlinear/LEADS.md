# Is the growth of dim F_k faster than linear? Leads (supervisor, 2026-12-07)

**Answered (2026-12-07):** Q1 and Q3 yes, Q4 no; see `PROOF.md`. The leads below are commented in `general/NOTES.md`, Section 6 (the last one in item 5 is wrong as stated).

**Everything here is unchecked unless it is quoted.** Notation: `realization/growth/PROOF.md` and `writeup/proof/short_proofs.tex`. d_k = dim F_k, e_k = dim E_k = k+1+d_k (2k <= p).

**Known** (`realization/growth/PROOF.md`): d_{k+1} >= d_k + 2 for 5 <= k <= p-5; d_5 >= 5.

**Questions.**
- (Q1) For each g, is there K(g) such that d_{k+1} >= d_k + g for K(g) <= k <= p/2 (or k <= p - const)? Then stages/p is unbounded.
- (Q2) The first case: is d_{k+1} = d_k + 2 impossible for all large k?
- (Q3) Weaker, and enough: d_k/k is unbounded, uniformly in p with k <= p/2.
- (Q4) Or is there a family of systems with d_k <= const*k for all k <= p/2 and p unbounded? That would show that this method of proof stops at a linear bound.

## Leads

1. **Pivots.** If y in F_k has the largest pivot tau, then Ay and (C-c_tau)y are in F_{k+1}, not both zero, with later pivots. So the largest pivot always increases. For d_{k+1} = d_k + 1 this gave Lemma 1. For g new pivots one knows that at least one is new at the top, but the others may be anywhere.
2. **Rows.** Let V_k be the rows (stages >= 2) orthogonal to F_k. V_{k+1} has codimension g in V_k, and V_{k+1}A, V_{k+1}C lie in V_k. Restrict to rows ending at or before a stage m: V_k(m). A row in V_k(m) is determined by its entries at the stages that are not pivots of F_k, and on these coordinates C acts as a diagonal matrix. So one has W in U of codimension <= g, a diagonal operator C on U, a strictly lowering map A: W -> U, and functionals nu_j on U (nu_j(r) = r C^j eta/j!) with
   nu_j(wA) = nu_{j+1}(w), nu_j(wC) = (j+1) nu_{j+1}(w) for w in W, 1 <= j <= k.
   Is dim W bounded in terms of g when k is large? Some nonvanishing of the nu_j must be used (Step 1 in PROOF.md).
3. **The exact functionals.** Value, integral, double integral at a node, and derivatives; derivatives need Jordan blocks. With growth g several nodes can occur at once. Each new node adds its own integrals.
4. **Uniqueness of polynomials cannot be dropped.** For Euler's method with constant step, c_i = ih, (Ax)_i = h * sum_{j<i} x_j, E_k consists of polynomials in i of degree <= k, so it grows by one dimension per degree for ever, for any number of stages. It has no well-defined polynomials from k = 2 on. The direct sum of m such sequences (extrapolation) has e_k <= m(k+1), and it has order m only. Grids c_i = q^i behave in the same way, with Jackson's integral, t^j -> t^{j+1}/[j+1]_q.
5. **A limit object.** Suppose d_k <= Bk for k <= p/2 and p arbitrarily large. An ultraproduct gives a cyclic module M over the free algebra K<A,C> (words of finite length applied to eta) with dim E_k <= (B+1)k+1, an equivariant surjection phi: M -> K[t] (A -> J, C -> t), kernel F, and submodules M_m = {columns vanishing on stages 1..m} of finite codimension, such that on M/M_m C is diagonal and A strictly lower triangular. The pivots of M form a countable ordered set of possibly nonstandard stages whose order type need not be that of the natural numbers.
   - M/(intersection of the M_m) is infinite-dimensional (lem:prefix), so it uses up growth at least one. One may hope for an induction on the growth rate B by cutting M at gaps in the order of the pivots.
   - The submodules of K[t] under J and t are 0 and t^j K[t]. If Q is a submodule with phi(Q) = t^j K[t] and Q' in Q is a submodule with C diagonalizable on Q/Q' of finite dimension, then phi(Q') contains t^{j+1}K[t], because t acts on t^jK[t]/phi(Q') both as a nilpotent and as a diagonalizable map.
   - Linear growth gives, for every x in M, a relation sum_{i<=r} q_i(C) A^i x = 0 with polynomials q_i, not all zero. Since A is strictly lower triangular, x is determined by its entries at the stages whose node is a zero of q_0 (if q_0 != 0).
   - Linear growth should also bound the number of stages with the same node among the pivots, through dim E_{k+1}/(C-la)E_k.
6. **Graded pieces.** E_k/E_{k-1} has bounded dimension along a subsequence. K[t] is a quotient of the associated graded module, with A, C acting on t^{k} as 1/(k+1), 1. In the examples of item 4 the other composition factors have A/C-ratios h-independent or q-dependent, different from or equal to 1/(k+1). Is there an obstruction to having the factor 1/(k+1) together with diagonal C in bounded dimension?
