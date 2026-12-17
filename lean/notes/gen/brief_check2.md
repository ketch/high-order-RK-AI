# Brief: independent check, RKGen round 2 (the proofs)

Rules: `lean/notes/gen/COMMON.md` (you check, you do not prove). You write `lean/notes/gen/CHECK-round2.md` and scripts
under `lean/notes/gen/check2/`; nothing else. Read `GENERAL_PLAN.md` (§7), `STATE.md`, `CHECK-round1.md`,
`brief_round2.md`.

State: all of `lean/RKGen/` is proved except the four deferred joining lemmas of `Join.lean` (`gL_rescale`, `gL_join`,
`gL_join_ordinary`, `gL_linear_joined`; deferred by decision). New: `RKGen/EndpointAux.lean` (helpers of part endpt),
`RKGen/Main.lean` (supervisor: `general_bound`, `general_bound_floor`, `general_bound_field` assembled from
`general_exact`, `Ngen_le` and the transfers). The skeletons as frozen are in git commit 4def3f93.

## Items

1. **Frozen statements unchanged.** Compare every non-private declaration (statement lines, definitions) of each
   `lean/RKGen/*.lean` with commit 4def3f93 (`git show 4def3f93:lean/RKGen/<file>`), by script. The only allowed changes:
   (a) R3: `gL_front_first` lost the unused `K'`, `hfK`; (b) approved: `(hD : D.Valid)` added as the first explicit
   hypothesis of `EndData.secRow_supp` and `EndData.weights_supp`; (c) new public lemmas and helpers; (d) R1's two new
   lemmas in `Rows.lean`; (e) docstring R2. List every other difference.
2. **The approved change (b)** — the realization supervisor asks for three confirmations: the counterexamples for n = 0
   (s0 = 0, n = 0, σ = j = 0 for `secRow_supp`; s0 = n = n2 = 0, j = 0 for `weights_supp`) are real (evaluate the
   definitions, e.g. in Python or a scratch Lean `#eval`/`decide` where computable); `D.Valid` holds at every use of the
   two lemmas; nothing outside `Endpoint*.lean` uses them.
3. **The top statements.** `general_exact : GeneralExactStatement`, `general_bound`, `general_bound_floor`,
   `general_bound_field`, `Ngen_le`, `gL_linear_single`: each is typed by its frozen statement (by `rfl` checks of the
   statement definitions in a scratch file) and depends only on propext, Classical.choice, Quot.sound; no use of the four
   deferred lemmas (list the dependency of each top theorem on `Join.lean`).
4. **Proof routes against PROOF.md.** Skim the proofs of the step-5 assembly (`EndData.hasOrder`, `key`,
   `gN_endpoint`, `general_exact_field`), the pipeline (`gL_pipeline`), dense order (`gN_hasDense_Dcount`) and
   Lemma 3: do they prove what the statements say for the reason PROOF.md gives (no vacuous hypothesis, no definition
   that makes the claim trivial)? In particular: does `general_exact_field` build a method with exactly `Ngen p` stages
   (not at most), and is the method the one of steps 3', 4, 5?
5. **Non-vacuity / consistency.** For a few small p (e.g. 3..6), compare the stage count of the formal construction
   with `Ngen p` and with the stored methods' counts; if any definition in `Endpoint.lean` is computable over ℚ, evaluate
   it for one small case and check the order conditions with `realization/checks/tools/spancheck/spancheck.py` (exact).
6. **Hygiene.** Unused hypotheses in frozen statements (known: `hj` in `gL_nodes_stepTab`, `hh` in `gL_psi_one_X`,
   `hn` in `gL_front_move`, `hε` in `gL_layer_slope`, `hinj` in `gL_free_stage`, `hD` in `user_pred`): list all, note
   only. `set_option` uses. Forbidden constructs.

Workstation (scratch compiles only): copy `~/rk_gen_chk2` (built; everything builds there); cores in your prompt. Laptop
Python only for quick checks.

Write `CHECK-round2.md`: verdict per item, numbered required changes (if any), remarks. Final message under 250 words.
