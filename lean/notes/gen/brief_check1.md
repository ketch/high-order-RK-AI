# Brief: independent check, RKGen round 1 (statements, blueprints, interfaces)

Rules: `lean/notes/gen/COMMON.md` (you check, you do not prove). You write `lean/notes/gen/CHECK-round1.md` and scripts
under `lean/notes/gen/check1/`; nothing else. Read `GENERAL_PLAN.md`, `STATE.md`, the four blueprints in this folder
(`arith_blueprint.md`, `cert_blueprint.md`, `linear_blueprint.md`, `nonlinear_blueprint.md`) and the sources (PROOF.md,
LOWER, CONSTRUCT, ORDINARY).

## Items, in priority order

1. **Frozen statements** (`RKGen/Spec.lean`): `Stages`, `RatStages`, the counting functions and `Ngen` against PROOF.md
   steps 3', 4, 6, 7 (definitions of T, r_i, F, U, τ, Δ, n_j, J; truncated subtraction; the case p = 3); the six
   `…Statement`s against the theorem of PROOF.md. `NgenTable.lean`: does `gen_ngen_table.py` really import
   `figures/stage_bounds.py` and use its `construction(p)` (no copy)? Rerun it to a scratch path and compare.
2. **Finished parts** (`Count.lean`, `Field.lean`, `NgenTable.lean`, `Small/*.lean`): the public theorems are typed by
   the frozen statements; the small certificates read exactly the stored files they name (compare entries with your own
   parser against `realization/checks/cgpt_count_bound_{a,b}/methods/`), and their stage counts are `Ngen p`.
3. **Skeleton statements of the open parts** (to be frozen next): `Rows.lean` (`RowNotion`: is it satisfiable in both
   senses, and does `add_stage` say PROOF step 2 / LOWER Lemma 1, with the right hypotheses?), `Lemma3.lean` (bpL proves
   Lemma 3 for one fixed functional ν(t^x) = x!·2^{x²} instead of a generic one: is the statement still what the pipeline
   needs, given that the pipeline's z ≠ 0 arguments may need freedom in ν?), `PipeIndex/Layer/Pipeline.lean` (step 3/3'
   statement, its count Δ + τ, `FrontA/B/C` = (a)(b)(c)), `Join.lean` (proposed M1 statements `gL_linear_single`,
   `gL_linear_joined`), `Series.lean` (`hasOrder_iff_yone` and the series definitions: is this the B-series model of
   y' = h f(y)?), `NonlinRows.lean` ((R1)–(R3), statement (1), step 2), `Dense.lean`, `Endpoint.lean` (the method of
   step 5 written out; `general_exact`). Look for statements that are false, vacuous, stronger or weaker than the
   source, and for hypotheses that cannot be met together.
4. **Interfaces**: bpN instantiates bpL's `RowNotion` and uses `gL_pipeline_tri` and `gL_linear_system`; check that the
   instance's hypotheses match what step 4 and 5 provide (valuations, `Fits j L := j ≤ 2L+1`), and list mismatches.
5. **Blueprint soundness**: the extra arguments E1–E8 of `nonlinear_blueprint.md` and the clarifications of
   `linear_blueprint.md` §6: are they right, and is anything a gap of PROOF.md that the blueprints treat as routine?

Workstation (scratch compiles only): copy `~/rk_gen_chk` (built; `RKGen` with all skeletons builds there); cores in
your prompt. Laptop Python only for quick checks.

Write `CHECK-round1.md`: verdict per item, required changes numbered (R1, R2, …), and remarks. Final message under 250
words.
