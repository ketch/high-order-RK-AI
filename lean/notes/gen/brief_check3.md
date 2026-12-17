# Brief: independent check, RKGen round 3 (the joined linear theorem)

Rules: `lean/notes/gen/COMMON.md` (you check, you do not prove). You write `lean/notes/gen/CHECK-round3.md` and scripts
under `lean/notes/gen/check3/`; nothing else. Read `GENERAL_PLAN.md` §7–8, `STATE.md` (round 3), `join_blueprint.md`,
`CHECK-join-ordinary.md`, `join_core_signatures.md`.

State: all of `lean/RKGen/` is proved (no `sorry`); new files `RKGen/JoinCore.lean` (part joinA), `RKGen/JoinOrdinary.lean`
(part joinB); `RKGen/Join.lean` proofs of `gL_rescale`, `gL_join`, `gL_join_ordinary`, `gL_linear_joined` filled;
module docstring of `Join.lean` and root `RKGen.lean` updated by the supervisor. Last commit: 2317ef43.

## Items

1. **Frozen statements unchanged**: compare every non-private declaration of `lean/RKGen/*.lean` with commit 2317ef43
   by script (as check 2 did); the only allowed differences are new declarations and docstrings. List the rest.
2. **Faithfulness of the joining construction**: `gJ_core` (the joined `GTab`, the change of coordinates, η in closed form)
   against CONSTRUCT Theorem 2 and the closed form (CF) of `CHECK-join-ordinary.md`; `gK_join_ordinary` against the
   algebraic ORDINARY argument (μ-weighted null rows, generic μ then h); `gL_rescale` (D A D⁻¹); `gL_linear_joined`: which
   systems are joined, and do the stage counts `1 + Δ(0,e) + τ(0,e)` and `1 + Δ(0,e') + e'` come from the constructions
   used? Any hypothesis that makes a statement easier than intended, or a definition that makes it trivial?
3. **Axioms**: `#print axioms` of the four lemmas, `gJ_core`, `gK_join_ordinary`, `gK_beta_ne_zero`, and of
   `general_bound_floor` (unchanged); `collectAxioms` over all `RKGen` theorems (expect none nonstandard).
4. **Non-vacuity**: for one or two small (e, e'), build the joined method the Lean way (from the definitions, as far as
   they are computable, or a faithful Python transcription of `gJ_core`'s construction) and check with
   `realization/checks/tools/spancheck/spancheck.py` (exact; note it checks all rooted trees, so expect the caterpillar
   order e+e'+2 only: use the caterpillar conditions, e.g. your own word-condition check, or report the tree result as
   information) and that all η_s ≠ 0 after the generic choice.
5. **Hygiene**: unused hypotheses (known: `hN1`, `hN2` in `gL_join`, `gL_join_ordinary`), docstrings that say
   "Not proved" or are stale, forbidden constructs.

Workstation (scratch compiles and heavier Python): copy `~/rk_gen_chk4`, cores in your prompt (this team: CPUs 0–15 only).
Laptop Python only for quick checks. Final message under 250 words.
