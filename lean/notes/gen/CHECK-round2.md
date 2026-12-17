# Independent check, RKGen round 2: the proofs

Date: 2026-12-17. Checker for `brief_check2.md`. Read: `COMMON.md`, `GENERAL_PLAN.md` (§7), `STATE.md`, `CHECK-round1.md`,
`brief_round2.md`, PROOF = `realization/nonlinear/PROOF.md`, and the proofs named below. Scripts and outputs of this
check: `lean/notes/gen/check2/`. Lean checks were compiled in a separate built copy of the working tree. Its `RKGen`
sources and `lakefile.toml` had the same md5 sums as the local files, and `lake build RKGen` there gave EXIT=0. The two
scratch Lean files are kept in `check2/` and were deleted from the copy. Labels: [P] checked by hand here; [L] checked by
Lean (scratch file compiled, standard axioms); [X] exact computation; [H] judgment.

**Summary.** All six items pass. Nothing is required before commit. One optional docstring fix (O1). The theorem of
PROOF (`general_bound`, `general_bound_floor`, `general_bound_field`) and `general_exact` depend only on `propext`,
`Classical.choice` and `Quot.sound`. They use nothing from `Join.lean` [L].

## 1. Frozen statements unchanged: **pass**

`check2/compare_frozen.py` (output `compare_frozen.out`) splits each file of `lean/RKGen` at commit 4def3f93 and in the
working tree into top-level commands and compares two things:

- every non-private declaration, keyed by its full name: the statement for theorems, the whole text for definitions and
  structures, with whitespace normalized;
- the sequence of context commands (`variable`, `open`, `namespace`, `section`, `set_option`, ...).

Checks on the script itself:

- In the 14 old files other than `Small/*` it finds every declaration that grep finds: 289 declarations, none of them
  private.
- Positive controls: an injected change to the statement of `gL_pipeline` is reported, and so is an injected change to
  a `variable` line [X].

Result [X]:

- Unchanged files: `Spec`, `Count`, `Field`, `NgenTable`, `Small/*`.
- Changed frozen statements: exactly three, all allowed.
  - `gL_front_first`: `K'` and `hfK` removed (R3).
  - `EndData.secRow_supp` and `EndData.weights_supp`: `(hD : D.Valid)` added as the first explicit hypothesis (the
    approved change b).
- No frozen declaration was removed or made private.
- Changed context commands: only the new `section St` (Pipeline) and `section PairAPI` (Rows). They contain only new
  declarations.
- New files: `EndpointAux.lean` (17 public declarations), `Main.lean` (3).
- New public declarations in all: 192, with no new `instance`. The only new names without a part prefix are R1's
  `gL_LinRow_mulA` and `gL_LinRow_mulIC` (Rows) and the three theorems of `Main`.
- Root `RKGen.lean`: two imports added (`EndpointAux`, `Main`).
- Docstrings:
  - `gN_predictor_frontC` was changed (R2).
  - `hf_add_eq` lost its docstring: helpers were inserted between the docstring and the theorem, so the text now sits on
    `gS_linL_vanish` (Series.lean line 219). See O1.

## 2. The approved change (b): **all three confirmations given**

- **The counterexamples are real** [L, `check2/Chk2CE.lean`]. Lean proves that both frozen statements, without
  `D.Valid`, are false over ℚ.
  - `secRow_supp`: take `s0 = n = e = 0`, `n2 = 1`, `aT = 0`, `Bt d = ρ = single 0 1`, `xs = 0`, and `σ = j = 0`.
    Then `sStage 0 = 0 ≤ 0`, but `secRow 0 0 = 1/2`.
  - `weights_supp`: take `s0 = n = n2 = 0` and `j = 0`. Then `stages = 0`, but `weights 0 = 1`.
  - The cause in both cases: with `n = 0`, `F_π` at column 0 is the constant 1. Stage 0 evaluates `f` at `x_1`, and the
    interpolation has `x_1` as its only node.
  - The library's versions with `hD` apply as stated (a positive control in the same file).
- **`D.Valid` holds at every use** [P, grep].
  - `secRow_supp` has exactly one use, in `EndData.user_sec` (Endpoint.lean line 810), and `user_sec` has
    `(hD : D.Valid)` in scope.
  - `weights_supp` is used nowhere. It is not needed: `RK.ofVec` reads only `j < stages`.
  - `D.Valid` itself is established in `gN_endpoint` from the second system and from `gN_exists_xs_rho`, so it is not
    vacuous.
- **Nothing outside `Endpoint*.lean` uses them** [P]. A grep of all `.lean` files under `lean/` (excluding `.lake`)
  finds the two names only in `Endpoint.lean`.

## 3. The top statements: **pass**

The following was checked in `check2/Chk2Top.lean` (output `chk2top.out`) [L].

- **Typing.** The types of `general_exact`, `Ngen_le`, `general_bound`, `general_bound_floor` and
  `general_bound_field` are syntactically the constants `GeneralExactStatement`, `NgenLeStatement`, and so on.
  - Each statement definition, and `RatStages`, unfolds by `rfl` to the text of GENERAL_PLAN §1.
  - `gL_linear_single k` elaborates against its frozen statement, copied verbatim.
- **Axioms.** `#print axioms` gives `[propext, Classical.choice, Quot.sound]` for all six theorems.
- **`collectAxioms` over all 1403 constants of the `RKGen.*` modules.** The only nonstandard axiom is `sorryAx`, and
  only in `gL_join`, `gL_join_ordinary`, `gL_rescale` and `gL_linear_joined`. This agrees with the supervisor's audit.
  The four `sorry`s are at Join.lean lines 154, 165, 173 and 182.
- **Dependence on `Join.lean`.** I computed the transitive dependency closure through the project modules.
  - `general_exact`, `general_bound`, `general_bound_floor` and `general_bound_field` use no constant of `RKGen.Join`.
  - `Ngen_le` uses only `Spec` and `Count`.
  - `gL_linear_single` lives in `Join.lean`. It uses only `gQ_wpoly_one`, `gQ_polyJ_C_mul_X_pow`,
    `gQ_ang_C_mul_X_pow`, `gQ_mEw_tau`, `gL_ang_wpoly`, `gL_mEw_ofTab` and its own auxiliary lemmas.
  - None of the six uses a deferred lemma.
  - Positive control: the traversal does find `gL_linear_single`'s Join dependencies.
  - `general_exact` does not use the certificates `Small/*`.

## 4. Proof routes against PROOF: **pass** [P, H]

The top type is literally the frozen statement, whose definitions round 1 checked. So the claim cannot be made trivial
by a definition. The route is as follows.

- **`general_exact_field`.** It rewrites `Ngen p` as `Dcount n + n + (1 + Δ(0, e) + e)` (`ga_Ngen_eq_Dcount`; for
  `e = 0`, `Δ(0, 0) = 0`), with `n = ⌊(p-1)/2⌋` and `e = p - n - 2`. It then applies `gN_endpoint` to the dense method
  of `gN_hasDense_Dcount n`.
  - `Stages K p` consists of `s × s` matrices, and `gN_endpoint` produces `RK.ofTab D.stages D.tab` with
    `D.stages = s0 + n + n2`. So the method has **exactly** `Ngen p` stages.
- **Step 4** (`gN_hasDense_Dcount`, `gN_dense_step`). Strong induction with `K' = n - 1` and `q = ⌊(n+1)/2⌋ - 1`, as in
  PROOF line 67.
  - Each step adds `q + 1` predictor stages `U = Y(x_i)` at the nodes `x_i = 1, …, q+1`. These are distinct and
    nonzero, as PROOF requires.
  - `S = {stage 0} ∪ predictors`, with (a) and (c) from `gN_predictor_frontA` and `gN_predictor_frontC`.
  - Step 3' in the nonlinear sense (`gL_pipeline_tri`) adds `Δ(q, K') + τ(q, K')` stages.
  - The dense output is built from the rows `B_d` (`gN_dense_of_rows`).
  - The base cases are `HasDense K 1 1` and `HasDense K 2 2`.
- **Pipeline** (`gL_pipeline`). An induction over the layers `n = q+1, …, top`, with an invariant `gL_Inv` (PROOF's
  claim "after layer n") built by `gL_inv_base` and `gL_inv_step`. Lemma 3 enters through `gL_lemma3`: the fixed ν with
  ν(t^x) = x!·2^{x²}, the route that round 1 confirmed.
- **Step 5.** The pieces match PROOF one to one.
  - `gN_second_system` is PROOF line 70. For `e ≥ 1` it is step 3 in the linear sense, with a free stage at every front
    (`gL_linear_system`) and `1 + Δ(0, e) + e` stages, and (b) holds. For `e = 0` it is one stage.
  - `gN_exists_xs_rho` is PROOF line 71.
    - Its rows are combinations of the rows `R_d` for the coefficients, and `g_s` is built from them.
    - It uses (b) to get `g_s ≠ 0` where every null row vanishes.
    - The nodes are chosen one at a time (`gE_nodes`) so that `ψ(g_s) ≠ 0`. This uses nondegeneracy of the pairing,
      proved directly over any field of characteristic 0 (`gN_pairing_nondeg` via `gE_orth_zero`), not through ℚ.
    - `ρ` is then adjusted by null rows.
  - `EndData.tab` and `EndData.weights` are lines 72–76.
  - `hasOrder` is lines 77–81:
    - `vanBelow_FwZ` gives `F, w, Z = O(h^{n+1})`;
    - `Z_ode` gives `Z' = F + MZ`;
    - `Q_spec` gives `F - F_π = πQ` with the stated degree bound;
    - `gE_2a` and `gE_2b` are (2);
    - `gE_Qsum` handles the ξ and ⟨πQ⟩ terms;
    - `key` ("insert w repeatedly") is a strong induction on trees, using `gE_Plist`.
- I found no vacuous hypothesis.
  - `IsDense` requires `Y = y` on trees with at most `n` vertices, and `vanBelow_FwZ` uses this.
  - `EndData.Valid` is constructed in `gN_endpoint`, not assumed.

## 5. Non-vacuity and consistency: **pass**

- **Stage counts** [X, `check2/count_route.py`]. I evaluated the count of the Lean route,
  `Dcount n + n + 1 + Δ(0, e) + e`, with `Dcount` following the recursion of `gN_hasDense_Dcount`.
  - It agrees with `construction(p)` of `figures/stage_bounds.py` (imported, not copied) for p = 3..400.
  - At p = 3..12 it gives 3, 5, 7, 11, 16, 19, 22, 28, 35, 39. These are the stage counts of the stored methods and of
    the certificates `small_p_ratStages` (round 1).
- **The endpoint method itself** [X, `check2/endpoint_spancheck.py`, output `endpoint_spancheck.out`]. `Endpoint.lean`
  is a `noncomputable section` (Lagrange interpolation, polynomials, and choices from existence proofs), so it cannot
  be evaluated in Lean. Instead I wrote my own exact implementation over ℚ of each definition of `EndData`, from
  `X2` to `weights`, independent of `bpN_test_endpoint.py`.
  - Data: for p = 3, 4, 5 and 6, i.e. (n, e) = (1, 0), (1, 1), (2, 1), (2, 2), I used Lean's dense methods for n = 1
    and n = 2 and a random second system with `n2 = 1 + Δ(0, e) + e` stages. The rows `Bt_d` and `ρ` were found by
    exact linear algebra, and the nodes were random. The script asserts every field of `EndData.Valid` except
    `IsDense`, which is the Lean lemmas `gN_hasDense_one` and `gN_hasDense_two`.
  - The script also confirms `secRow_supp` and `weights_supp` on these data.
  - With seeds 1, 2 and 3, spancheck reports "all rooted-tree conditions through order p hold over Q" for every p.
    Every method has exactly 3, 5, 7 and 11 stages (= `Ngen p`). It fails at order p + 1.
  - Positive control: with `a_{s,1}` perturbed by 1/7, spancheck reports a failure at order 2 every time.

## 6. Hygiene: **pass (notes only)**

- **Forbidden constructs.** In `RKGen/` and `RKGen.lean`, grep finds no `axiom`, `native_decide`, `implemented_by`,
  `unsafe`, `ofReduceBool`, `skipKernelTC` or `admit`. `sorry` appears only in the four deferred lemmas.
- **`set_option`.** Only `maxRecDepth 100000`, in `Small/CertP11` and `Small/CertP12` (unchanged since round 1).
- **Unused hypotheses in frozen statements.** These come from the `unusedVariables` linter and from a Lean scan of
  proof terms for binders that do not occur in them (`Chk2Top.lean` §5).
  - All six known ones are confirmed: `hj` (`gL_nodes_stepTab`), `hh` (`gL_psi_one_X`), `hn` (`gL_front_move`), `hε`
    (`gL_layer_slope`), `hinj` (`gL_free_stage`) and `hD` (`EndData.user_pred`).
  - Further unused hypotheses:
    - the unnamed `k < i` of `gL_stepTab_agree` (Rows.lean line 348);
    - unused `[CharZero K]` in `gL_iterDeriv_roots` (Lemma3), `gL_psi_X_pow` (Pipeline), `gN_hasDense_two` (Dense)
      and `EndData.Q_spec` (Endpoint).
  - In the deferred Join lemmas every hypothesis is unused, since their bodies are `sorry`.
  - The scan sees only direct occurrence. It does not catch a hypothesis that is passed on to a lemma where it is
    unused.
- **Unused simp arguments.** The linter flags them at Layer.lean lines 60, 64, 68, 241, 409 and NonlinRows.lean line 92.
  Cosmetic.

## Required changes

None.

## Optional

- **O1.** Move the docstring "One-error expansion …" (Series.lean lines 219–221) back from `gS_linL_vanish` to
  `hf_add_eq` (Series.lean line 244), and give `gS_linL_vanish` its own docstring. This changes docs only.

## Remarks

- `EndData.weights_supp` is now unused. It can stay as a documented fact.
- The predictor nodes of step 4 in Lean are the integers 1, …, q+1. PROOF allows any distinct nonzero nodes, so this is
  a valid instance.
