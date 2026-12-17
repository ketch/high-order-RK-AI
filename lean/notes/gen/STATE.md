# Supervisor state: formalization of realization/nonlinear/PROOF.md (RKGen)

Read this first after a context reset, then `GENERAL_PLAN.md` and `COMMON.md` in this folder.

* 2026-12-17: plan `GENERAL_PLAN.md` approved by the realization supervisor (user's task). Statements of its Section 1
  to be frozen as written, plus a `Nat.floor` form and, if free, the version over every infinite field of characteristic
  0. `Ngen` checked against `construction(p)` of `figures/stage_bounds.py` by `decide` for p <= 200 against values written
  by a script that imports the figure code (no copy). Order: M0 and M1, then M2, in rounds; the blueprint round for the
  pipeline and step 5 before any M2 proof; Lemma 3 by a shorter route if one exists. Report after each round (file list),
  and at once if a line of PROOF.md does not translate to the tree calculus (gaps G1, G2, ...; the user decides).
* Setup: library `RKGen` added to `lean/lakefile.toml`, root `lean/RKGen.lean`, folder `lean/RKGen/`, notes here.
* Round 1 running (2026-12-17), four agents, briefs in this folder: arith (`brief_arith.md`: `Spec.lean` statements,
  `Ngen`, table check against `construction(p)`, `Ngen_le`; copy `~/rk_gen_arith`), cert (`brief_cert.md`: Lean
  certificates for the stored methods p = 3..12; holds the one 96 GB slot; copy `~/rk_gen_cert`), bpL
  (`brief_bpL.md`: blueprint + skeleton of rows, Lemma 3, pipeline, joining; copy `~/rk_gen_L`), bpN (`brief_bpN.md`:
  blueprint of the tree calculus and steps 1, 2, 4, 5; reports untranslatable lines at once; copy `~/rk_gen_N`).
* 2026-12-17: cert phase 1: p = 3..8 proved (∃ form over every char-0 field, s = 3, 5, 7, 11, 16, 19; 6.7–14 s, ≤ 8.4 GB each; standard axioms); spancheck exact on all 31 stored files (hold at p, fail at p+1; counts = construction(p)); estimates for p = 9..12: 19k–88k rational operations, 25–75 s, 10–19 GB (the plan's 3 M was far too high). Go-ahead for p = 9..12.
* 2026-12-17: arith phase 1: `Spec.lean` (Stages K p, RatStages, counting functions tri, rnum, Fsum, Ucnt, tauCnt, Delta, nj, Jidx, Ngen; statements GeneralExact, NgenLe, GeneralBound, GeneralBoundFloor, and field versions), `NgenTable.lean` (Ngen = construction(p) for p = 3..200 by decide +kernel, ~20 s; table written by `gen_ngen_table.py`, which imports figures/stage_bounds.py with savefig made a no-op so the import does not rewrite the SVG), `Count.lean` skeleton. Python copy agrees with construction(p) for p = 3..1499 [X]. Supervisor froze `Spec.lean` (field versions kept, by transfer ℚ → K); go-ahead for proofs.
* 2026-12-17: arith phase 2 done: `Count.lean` (409 lines) proves `Ngen_le`; `Field.lean` (54 lines) proves the ℚ → K transfers `generalExactField_of_exact`, `generalBoundField_of_exact`; standard axioms (agent's report; supervisor's own audit at the end of the round). No gaps in steps 4, 6, 7.
* 2026-12-17: cert phase 2 done: `small_p` (∃ form over every char-0 field) and `small_p_ratStages : Ngen p ∈ RatStages p` for p = 3..12 (s = 3, 5, 7, 11, 16, 19, 22, 28, 35, 39); peak memory 6.9–22.5 GB, 7–86 s per p; `maxRecDepth 100000` in the p = 11, 12 certificate files (elaboration depth). Standard axioms (agent's report).
* 2026-12-17: bpN phase 1 done: blueprint `nonlinear_blueprint.md`, skeletons `Series.lean` (proved: `hasOrder_iff_yone`: RK.HasOrder ⇔ y1 = y(1) mod h^{p+1} in the tree calculus), `NonlinRows.lean` (instance of bpL's interface), `Dense.lean`, `Endpoint.lean` (method written out; `general_exact`); test `bpN_test_endpoint.py` [X, p = 3..6]. **Every line of steps 1, 2, 4, 5 translates; no candidate gap.** Eight terse places need extra arguments (E1–E8 in the blueprint; none changes a statement). Estimate ~4,000 lines (3,500–5,500). Requests two lemmas on `gL_LinRow` from bpL.
* 2026-12-17: bpL phase 1 done: `linear_blueprint.md`; skeletons `Rows.lean` (`RowNotion` for both senses; systems as
  normalized `RK.Tab`, rows `ℕ →₀ K`, functionals `K[X] →ₗ K`), `Lemma3.lean` (shorter route: one fixed functional
  ν(t^x) = x!·2^{x²}, root count instead of the determinant [P, X up to H, m ≤ 4]), `PipeIndex`, `Layer`, `Pipeline`
  (steps 3 and 3' as one theorem `gL_pipeline` with a predicate `free`; `gL_pipeline_tri`, `gL_pipeline_all`,
  `gL_linear_system`), `Join.lean` (proposed M1 statements `gL_linear_single`, `gL_linear_joined`). No gaps. Estimate
  6,000–7,500 lines (4,500–5,500 without joining). Joining (CONSTRUCT Thm 2 + ORDINARY) is not needed by the main
  theorem: proposed to do last or drop (supervisor/user decision).
* Supervisor: root `RKGen.lean` imports all 15 modules; `lake build RKGen` in `~/rk_short_main` EXIT=0 (skeleton `sorry`
  warnings only in the open parts); `#print axioms` standard for `Ngen_le`, `general_bound_of_exact`,
  `generalBoundFloor_of_bound`, `generalExactField_of_exact`, `generalBoundField_of_exact`, `ngen_table`,
  `Ngen_eq_table`, `small_3`, `small_12`, `small_p_ratStages` (p = 3..12); no forbidden constructs in the finished files.
  Copies `~/rk_gen_arith`, `~/rk_gen_cert` deleted; `~/rk_gen_L`, `~/rk_gen_N` kept for the proofs. Independent check
  of round 1 (`brief_check1.md`, copy `~/rk_gen_chk`) running.
* 2026-12-17 (realization supervisor): M1 = option (a) `gL_linear_single` now; option (b) `gL_linear_joined` deferred as optional after M2 (GENERAL_PLAN.md §7; 1,200–1,800 lines; not started). Lemma 3's shorter route must be confirmed by the independent checker to prove what PROOF.md uses LOWER Lemma 3 for.
* 2026-12-17: **round 1 complete.** Independent check `CHECK-round1.md`: nothing blocks freezing; fixed-ν Lemma 3 route
  confirmed to give what PROOF.md uses Lemma 3 for (ν used nowhere else; LOWER Lemma 2a not used); E1–E8 are details,
  not gaps; required changes R1 (two `gL_LinRow` lemmas), R2 (docstring), R3 (unused hypotheses). Round 1 reported to
  the realization supervisor with the file list.
* Round 2 (proofs) running, brief `brief_round2.md`: all skeleton statements frozen; parts rows (`Rows`, `Lemma3`, R1),
  pipe1 (`PipeIndex`, `Layer`, R3), pipe2 (`Pipeline`, `Join` for `gL_linear_single` only), nl (`Series`,
  `NonlinRows`, `Dense`, R2), endpt (`Endpoint`); copies `~/rk_gen_<part>`.
* Round 1 (with skeletons) committed and pushed by the realization supervisor as 4def3f93 (FINDINGS 272: `GeneralExactStatement` not yet proved; skeletons have `sorry` in proof bodies). Proof round continues; any statement change goes to the realization supervisor before it is made.
* 2026-12-17: rows: R1 done (`gL_LinRow_mulA`, `gL_LinRow_mulIC`, order j+1 → j); `Rows.lean` fully proved (agent's report); public pairing API `gR_pair_*`. Signatures forwarded to endpt.
* 2026-12-17: rows done: `Rows.lean`, `Lemma3.lean` without `sorry`; 60 theorems, standard axioms (agent's report); Lemma 3 by the fixed-ν route (divisibility root count, `mem_span_of_iInf_ker_le_ker`). Unused `hj` in the frozen `gL_nodes_stepTab` (kept).
* 2026-12-17: nl done: `Series.lean` (340), `NonlinRows.lean` (550), `Dense.lean` (406 lines) without `sorry`; R2 done; standard axioms except `gN_dense_step`, `gN_hasDense_Dcount`, which use `gL_pipeline_tri` (pipe2, still open) (agent's report). No gaps.
* 2026-12-17: pipe2 done: `Pipeline.lean` (795 lines) no `sorry`; `Join.lean` proved through `gL_linear_single`; the joining lemmas `gL_rescale`, `gL_join`, `gL_join_ordinary`, `gL_linear_joined` stay `sorry` (deferred, GENERAL_PLAN §7; supervisor confirms). `sorryAx` in `gL_pipeline*`, `gL_linear_*` only from the three open `sorry`s of pipe1's `Layer.lean` (agent's report). No gaps.
* 2026-12-17: pipe1 done: `PipeIndex.lean` (285), `Layer.lean` (1112 lines) without `sorry`; R3 applied (`gL_front_first` without `K'`, `hfK`); standard axioms (agent's report). Unused hypotheses in frozen statements: `hn` (`gL_front_move`), `hε` (`gL_layer_slope`), `hinj` (`gL_free_stage`). No gaps.
* 2026-12-17: supervisor integration in `~/rk_short_main` (all files except the endpoint in progress): `lake build RKGen` EXIT=0; `sorry` only in `Endpoint.lean` (in progress) and the four deferred joining lemmas of `Join.lean`. **M1 proved:** `gL_linear_single` (∀ k, caterpillar order k+1 with 1 + Δ(0,k) + τ(0,k) stages, any char-0 field) with standard axioms; also standard: `gL_pipeline`, `gL_pipeline_tri`, `gL_pipeline_all`, `gL_linear_system`, `gN_hasDense_Dcount`, `gN_dense_step`, `gN_nlNotion`, `gN_kdot`, `gL_lemma3`, `hasOrder_iff_yone`. Copies of rows, pipe1, pipe2, nl deleted; only `~/rk_gen_endpt` remains.
* 2026-12-17: endpt reports two frozen internal lemmas of `Endpoint.lean` false in the degenerate case n = 0: `EndData.secRow_supp`, `EndData.weights_supp` (counterexamples s0 = n = 0); true under `D.Valid` (n ≥ 1, as in PROOF step 5). Not a gap of PROOF. Proposed: add `(hD : D.Valid)`; asked the realization supervisor; meanwhile endpt proves `gE_` versions with `hD`.
* 2026-12-17 (realization supervisor approved): `(hD : D.Valid)` added as the first explicit hypothesis of `EndData.secRow_supp` and `EndData.weights_supp` (they replace the frozen versions; no separate copies); R3 (`gL_front_first` without `K'`, `hfK`) also approved. The round-2 checker must confirm: the n = 0 counterexamples; that `D.Valid` holds at every use; that nothing outside `Endpoint*.lean` is affected.
* 2026-12-17: endpt done: `Endpoint.lean` (1,218 lines), `EndpointAux.lean` (210, new) without `sorry`; the two approved
  statements carry `(hD : D.Valid)`; no other frozen declaration changed (agent's script). **`general_exact` proved.**
* Supervisor: `RKGen/Main.lean` (new): `general_bound`, `general_bound_floor`, `general_bound_field`; root imports
  `EndpointAux`, `Main`. In `~/rk_short_main`: `lake build RKGen` EXIT=0; `sorry` only in the four deferred joining
  lemmas of `Join.lean`; no forbidden constructs; `set_option` only `maxRecDepth` in `Small/CertP11`, `CertP12`;
  `collectAxioms` over all 1156 theorems of `RKGen`: nonstandard only `sorryAx` in `gL_join`, `gL_join_ordinary`,
  `gL_rescale`, `gL_linear_joined`; `#print axioms` of `general_exact`, `general_bound`, `general_bound_floor`,
  `general_bound_field`, `Ngen_le`, `gL_linear_single`: standard. **The theorem of PROOF.md is proved in Lean.**
  Independent check of round 2 (`brief_check2.md`, copy `~/rk_gen_chk2`) running.
* 2026-12-17: **round 2 complete.** Independent check `CHECK-round2.md` (scripts `check2/`): all six items pass —
  frozen statements unchanged except the approved ones (script with a negative control); the n = 0 counterexamples
  confirmed in Lean; `D.Valid` holds at the one use; nothing outside `Endpoint.lean` uses the two lemmas; top theorems
  typed by their statements, standard axioms, independent of the deferred `Join` lemmas; proof routes follow steps 3',
  4, 5 with exactly `Ngen p` stages; stage count of the Lean route = `construction(p)` for p = 3..400; the endpoint
  method built from the Lean definitions over ℚ has order p and not p+1 (spancheck, p = 3..6). Optional fix O1 (a
  docstring of `Series.lean` had moved to a helper) done by the supervisor; rebuilt, EXIT=0; md5 of all 29 files equal.
  All agent copies deleted; `~/rk_short_base`, `~/rk_short_main` kept.
* 2026-12-17 (realization supervisor's request): `Join.lean` docstrings of `gL_rescale`, `gL_join`, `gL_join_ordinary`, `gL_linear_joined` and the module docstring now say these are not proved (deferred, §7; proofs `sorry`; unused by `Main.lean`). Docstrings only (diff checked); `lake build RKGen` EXIT=0; md5 of `Join.lean` 232576b256dce58ec6005b8c869a5685 (laptop = workstation).
* Round 2 committed and pushed by the realization supervisor as 2317ef43 (FINDINGS 273; README, lean/README.md, stage_bounds.md, PROOF.md updated). On hold: start nothing new until the user's decision on the joined linear theorem is passed on. Keep `~/rk_short_base`, `~/rk_short_main`.

## Round 3: the joined linear theorem (started 2026-12-17)

* User approved (relayed): prove `gL_rescale`, `gL_join`, `gL_join_ordinary`, `gL_linear_joined` (statements frozen as
  written; changes reported first). Blueprint first, with an algebraic version of ORDINARY's limit argument (CHECK.md
  56–58), checked independently before the proofs; gaps G1, … if ORDINARY does not hold as stated. Workstation CPUs
  0–15 only (another agent uses 32–47). Remove the "Not proved" docstring lines when proved; update GENERAL_PLAN §7.
* 2026-12-17: joinbp phase 1 done: `join_blueprint.md`, tests `join/` [X: joins of pipelines (e,e') up to (4,2) and Euler extrapolation have order exactly e+e'+2; closed form for η_s and the polynomial P_s(h) = X^(e+1) ∏(X − h c_v) η_s with P_s(0) = X^N1 y_s(t^(e+1)) hold symbolically; negative controls vanish where expected]. No gap; `gL_join_ordinary` holds as frozen; one unstated lemma needed: ⟨t^m(1−t)^d⟩ ≠ 0 (char 0). Estimate 1,350–1,950 lines. Independent check of the algebraic ORDINARY argument (`brief_check3a.md`) running before any proof.
* 2026-12-17: phase 2 started (`brief_join_proof.md`): joinA proves `gL_rescale`, `gL_join` (+ `gJ_core`, file `JoinCore.lean`; copy `~/rk_gen_joinA`); joinB (`gL_join_ordinary`, `gL_linear_joined`; copy `~/rk_gen_joinB`) starts only after the ORDINARY check (`CHECK-join-ordinary.md`, running, copy `~/rk_gen_chk3`).
* 2026-12-17: joinA announced the statements of `gJ_core` (η of the joined GTab in closed form) and the scaling lemmas: `join_core_signatures.md`.
* 2026-12-17: ORDINARY check done (`CHECK-join-ordinary.md`, `check3a/`): the algebraic version holds exactly as `gL_join_ordinary` states, using only its hypotheses; closed form rederived independently; own exact test (11 positive cases, controls) passes. No gap. joinB started.
* 2026-12-17: joinA done: `JoinCore.lean` (610 lines, new) with `gJ_core`; `gL_rescale`, `gL_join` proved in `Join.lean` (one scale h for both parts in `gL_join`); standard axioms (agent's report); unused `hN1`, `hN2` in the frozen `gL_join`. joinB told to rebase on the current `Join.lean`.
* 2026-12-17: joinB done: `JoinOrdinary.lean` (457 lines, new: ⟨t^m(1−t)^d⟩ = m!d!/(m+d+1)! ≠ 0, closed form, P_σ, generic μ then h, `gK_join_ordinary`); `gL_join_ordinary`, `gL_linear_joined` proved. Supervisor: module docstring of `Join.lean` updated (no "not proved"), root imports `JoinCore`, `JoinOrdinary`; `lake build RKGen` EXIT=0 with **no `sorry` anywhere in RKGen**; `collectAxioms` over all 1348 RKGen theorems: none nonstandard; `#print axioms` of the four joining lemmas and `general_bound_floor`: standard. Independent check of round 3 (`brief_check3.md`, copy `~/rk_gen_chk4`) running.
* 2026-12-17: **round 3 complete.** Independent check `CHECK-round3.md` (`check3/`): all five items pass — no frozen
  declaration changed since 2317ef43 (script with five injected controls); `gJ_core` follows CONSTRUCT Thm 2 and
  `gK_join_ordinary` the checked ORDINARY argument; stage counts from `gL_pipeline_tri` and `gL_linear_system`; axioms
  standard over all 1348 RKGen theorems; joined methods built over ℚ from the Lean definitions for 8 cases have all
  η_s ≠ 0 and caterpillar order exactly e+e'+2 [X]. Remark: the Lean lemmas assume both parts are normalized tableaux
  (CONSTRUCT does not need this). GENERAL_PLAN §7–9 updated. Prose outside `notes/gen` that still calls the joining
  lemmas unproved: `lean/README.md` (lines 11, 16), FINDINGS 273 — reported to the realization supervisor.
* Round 3 committed and pushed by the realization supervisor as 3e1d0950 (FINDINGS 274, pointer in 273, lean/README.md and stage_bounds.md updated). RKGen work finished. On hold: start nothing new until a new user decision is passed on. Keep `~/rk_short_base`, `~/rk_short_main`.
