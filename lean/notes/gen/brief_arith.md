# Brief: part arith (RKGen round 1, milestone M0): statements, `Ngen`, and `Ngen_le`

Rules: `lean/notes/gen/COMMON.md`. Helper prefix `ga_`. Files you own: `lean/RKGen/Spec.lean` (statements),
`lean/RKGen/Count.lean` (arithmetic; split if large), `lean/RKGen/NgenTable.lean` (generated values),
`lean/notes/gen/gen_ngen_table.py`, blueprint `lean/notes/gen/arith_blueprint.md`.

## Targets

1. `Spec.lean`: exactly the statements of `GENERAL_PLAN.md` Section 1 — `RatStages`, `Ngen` (computable, step 7 of
   PROOF.md: n = (p−1)/2, e = p−n−2, n_j = (n+1)/2^j − 1, J, F, U, τ; for p = 3 drop F(e) + U(e) + e), and the statements
   `general_exact`, `Ngen_le`, `general_bound` as `def …Statement : Prop` — plus a `Nat.floor` form of the bound and, if it
   costs nothing extra, versions over every infinite field of characteristic 0 (state them; the supervisor decides).
   Define the helpers T, r_i (least m with T(m) ≥ i), F, U, τ, Δ with docstrings citing PROOF.md lines.
2. `NgenTable.lean`, written by `gen_ngen_table.py`, which **imports** `figures/stage_bounds.py` and calls its
   `construction(p)` (no copy of that code): the list of `construction(p)` for p = 3..200, and a theorem, proved by
   `decide` (or `decide +kernel`), that `Ngen p` equals the list entry for every p = 3..200.
3. `Count.lean`: `Ngen_le` (steps 4 and 6): F(m) = m r_m − (r_m³ − r_m)/6 = max_j (jm − (j³ − j)/6), F(m) ≤ (2√2/3)(m + 1/6)^{3/2},
   U(m) ≤ m − 1, τ(q, n−1) ≤ r_n − 1, E(n) ≤ 3n − 3 by strong induction (note: Ngen is the step-7 closed form; relate it to the
   recursion D(n) of step 4 with the dense counts, as `construction(p)` does with `dense(n)`), and the final real
   inequality F(n) + F(e) ≤ (2/3)p^{3/2}. Then `general_bound` follows from `general_exact` and `Ngen_le` (that implication
   is yours; `general_exact` itself is the later milestones).

## Phases

1. `Spec.lean` and `NgenTable.lean` complete and compiled, `Count.lean` skeleton (`sorry` in proofs only), blueprint. Then
   **stop and report** (under 250 words) and wait for the supervisor to freeze `Spec.lean`.
2. After the go-ahead: the proofs; `#print axioms`; final report.

Workstation copy `~/rk_gen_arith`, cores in your prompt.
