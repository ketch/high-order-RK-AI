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
