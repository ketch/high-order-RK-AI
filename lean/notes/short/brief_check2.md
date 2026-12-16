# Brief: independent check of round 2 (statement fidelity and non-vacuity)

You did not write any of this code. The compiler checks the proofs; your job is what it cannot
check: whether each Lean statement says what the TeX says.

Files to check: `lean/RKShort/{Pair,Sep,Delete,Minimal,Growth,End,Count}.lean`. They build on the
round-1 files `lean/RKShort/{Poly,Defs,Normalize,Residual,Cut,Bridge}.lean`, which were checked in
round 1 (`lean/notes/short/CHECK-round1.md`); read their definitions, but do not re-check them.
TeX: `writeup/proof/short_proofs.tex`, lines 154–578 (definitions 154–346, minimal tableaux
335–414, eq:pair and lem:sep 415–473, lem:growth, lem:end, the order-5 bound and thm:count
475–578). Plan: `lean/notes/short/PLAN.md`; blueprints `lean/notes/short/{pair,min,cnt}_blueprint.md`
(read the code before the blueprints, so the blueprints do not anchor you).

The proofs of Pair, Sep, Delete and Minimal are finished. Growth, End and Count have frozen
statements; their proofs are being written while you check (the bodies may still be `sorry`).

Check, in this order, and write `lean/notes/short/CHECK-round2.md`:

1. **New definitions** (`Pair.lean`: `exprLE`, `colPoly`, `rowPoly`, `letterStar`, `rpolyAux`,
   `rpoly`, `muExpr`, `muHatExpr`, `GTab.col`, `GTab.row`; `Delete.lean`: `GTab.delete`,
   `GTab.conj`; `Minimal.lean`: anything it defines) against the TeX: the polynomial attached to a
   column or row expression (TeX eq:pair and the text before it), the orientation of words and of
   `J^*`, index ranges and off-by-ones. Is any definition accidentally degenerate (e.g. a map that is
   identically zero, a space that is too small) so that a later theorem becomes easier?
2. **Each public theorem**: the TeX statement or display it formalizes (line numbers), and whether
   the Lean statement is equivalent, stronger or weaker; every hypothesis not in the TeX (e.g.
   `η 0 ≠ 0`, `2ℓ ≤ p`, `0 < n`, `CharZero`) and whether the TeX uses it implicitly; quantifier order;
   natural-number subtraction and the encodings `j ≤ dim F_j + 1`, `3p ≤ 2n + 4`, `3(p-1) ≤ 2n`.
   For `IsMinimal`: does the Lean notion match the TeX's minimal tableau, and do the corollaries
   `HasOrder.count_*`, `HasOrder.stages_567`, `classical_*` follow the TeX's route via
   `exists_isMinimal` and `hasOrder_classicalTab_iff`? Is every TeX target of 415–578 covered
   (list any that are missing)?
3. **Non-vacuity**: in a scratch file in your copy, instantiate a concrete example and apply some of
   the theorems: e.g. a classical explicit method of order 5 with 6 stages over `ℚ` (Butcher's or any
   with rational coefficients you can verify), via `classicalTab` and `hasOrder_classicalTab_iff`;
   apply `HasOrder.eq_pair`, `finrank_E` or `finrank_Ehat`, and, if their proofs are finished,
   the `classical_*` bounds (the bound `6 ≤ 6` should be attained). Check that the hypotheses of
   `IsMinimal.end_a`/`end_b` can hold together. You may extend or copy
   `lean/RKShort_Examples/Round1.lean`; save a new example as `lean/RKShort_Examples/Round2.lean`
   (not imported by the library root) if it compiles.
4. Notes only (do not fix): unused hypotheses, misleading docstrings, dead code.

Verdict per file: OK / OK with remarks / statement problem (with the fix you propose). Workstation
copy `~/rk_short_chk2`, on the cores the supervisor assigns; sync the current local `lean/` files of
the round to it first. Do not edit any file outside `lean/notes/short/CHECK-round2.md` and
`lean/RKShort_Examples/`. Final message under 250 words.
