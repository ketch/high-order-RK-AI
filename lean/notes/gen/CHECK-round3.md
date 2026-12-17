# Independent check, RKGen round 3: the joined linear theorem

Date: 2026-12-17. Checker for `brief_check3.md`. Read: `COMMON.md`, `GENERAL_PLAN.md` §7–8, `STATE.md` (round 3),
`join_blueprint.md`, `CHECK-join-ordinary.md`, `join_core_signatures.md`, CONSTRUCT Theorem 2
(`realization/quadratic/construct/NOTES.md` lines 71–87), ORDINARY (`realization/quadratic/construct/ORDINARY.md`, "Joining"),
and all of `lean/RKGen/Join.lean`, `JoinCore.lean`, `JoinOrdinary.lean`. Scripts and outputs: `lean/notes/gen/check3/`.
Lean checks were compiled in a separate built copy of the working tree whose `RKGen`, `RKShort` and `RKBound` sources
have the same md5 sums as the local files (the copy has one extra file, `RKBound/Basic.lean`, imported by nothing);
`lake build RKGen` there: EXIT=0. The scratch Lean file is kept as `check3/Chk3.lean` and was deleted from the copy.

Labels: [P] checked by hand here; [L] checked by Lean (scratch file compiled); [X] exact computation; [H] judgment.

**Summary.** All five items pass. Nothing is required before commit. Stale prose outside Lean (not docstrings) is listed
under item 5 for the supervisor.

## 1. Frozen statements unchanged: **pass** [X]

`check3/compare_frozen.py` is round 2's script (`check2/compare_frozen.py`) with the default commit changed to 2317ef43
(output `compare_frozen.out`). It compares the statement of every non-private theorem and the full text of every
definition, keyed by full name, plus the sequence of context commands per file.

- Changed or removed frozen declarations: **0**. Context commands unchanged.
- Files other than `Join.lean` and the root are byte-identical to 2317ef43; `RKShort`, `RKBound`, `lakefile.toml`,
  manifest and toolchain are unchanged (`git diff 2317ef43 --stat`: empty).
- `Join.lean`: two imports added (`RKGen.JoinCore`, `RKGen.JoinOrdinary`); the four `sorry` bodies replaced by proofs;
  docstrings of `gL_rescale`, `gL_join`, `gL_join_ordinary`, `gL_linear_joined` lost only their first line "**Not
  proved** (deferred ...)", and the module docstring now describes the proofs (checked with `git diff`; the script's
  docstring field is unreliable here because it strips `--` from `/--`).
- New files: `JoinCore.lean` (74 public declarations, prefix `gJ_`), `JoinOrdinary.lean` (18, prefix `gK_`); no
  private declarations, no `instance`. Root `RKGen.lean`: two imports added.
- Positive controls (`check3/control_frozen.py`, output `control_frozen.out`): five changes injected in memory into the
  current `Join.lean` (a hypothesis of `gL_join`, the order in `gL_linear_joined`, the hypothesis of `gL_rescale`, the
  conclusion of `gL_join_ordinary`, a `variable` line) are all reported.

## 2. Faithfulness of the construction: **pass** [P, L]

The statements of `gL_rescale`, `gL_join`, `gL_join_ordinary`, `gL_linear_joined`, `gJ_core` elaborate against the
text copied verbatim from the frozen file and `join_core_signatures.md`; `gJ_phi`, `gJ_y` unfold by `rfl` to the
announced formulas [L, `Chk3.lean` §1]. Hand comparison with CONSTRUCT Theorem 2:

- **`gJ_core`** (`gJ_Data`): first block `L1 A = ofTab N1 b1`, `L1 C = diag(nodes b1)`; second block the reflection
  `reflTab σ σ' = b2 (N2-1-σ') (N2-1-σ)` (transpose, reversed stages) with nodes `X2 σ = 1 - nodes b2 (N2-1-σ)`;
  `φ(x) = Σ_{d≤e} (B_d·x) t^d`, `y(q)_σ = Σ_{d≤e'} ⟨(1-t)^d q⟩ (Bt_d)_{N2-1-σ}`; coupling `R_L` = matrix of
  `x ↦ y(L^ φ(x) - φ(L1 x))` with `L^ = J, t`; `z' = (𝟙, 0)`, `b' = (⟨φ(e_v)⟩, 𝟙)`; Sylvester `W = R_C/(X_σ - c_v)`,
  `T = [[1,0],[W,1]]`, `A = T A' T⁻¹`, `C = T C' T⁻¹ = diag(c, X)` (proved, `conj_C`), `η = T z'`, `b = b' T⁻¹`. Steps
  (a), (b), (1) and the total of CONSTRUCT lines 76–81 are `wdp_zp`, `bp_wdp`, `sum_wd2_y`, `order_p`; `A'z' = C'z'` is
  `Lp_zp`. This is CONSTRUCT's construction with the scales put into the tableaux (`gJ_smulTab`). The second-block η is
  formula (E) = the closed form (CF) setup of `CHECK-join-ordinary.md`. The only extra hypothesis, `hnode`, is "no common
  node" (it contains `X_σ ≠ 0` through `c_0 = 0`), as in CONSTRUCT.
- **`gL_join`**: one scale `h` for both parts (CONSTRUCT allows any h1, h2 without a common node; the statement is
  existential, so this is a choice, not a restriction). Coefficient rows `h^-d B_d` (`gJ_coeffRow_smulTab`).
- **`gK_join_ordinary`** follows `join_blueprint.md` §2.4–2.6 and the algebraic ORDINARY argument checked in
  `CHECK-join-ordinary.md`: FrontB rows `R_s`, null rows `ε_s = R_s - Σ_d ν_s(t^d) B2_d` (proved null), `G_s(μ)` with
  the null rows weighted by `μ^(e'+1+s')` and `κ_d = ⟨(1-t)^d t^(e+1)⟩ ≠ 0` (`gK_beta`: `m! d!/(m+d+1)!`); `G_s ≠ 0`
  from distinct exponents; μ outside {0} ∪ nodes(a2) ∪ roots(G_s) first, `h2 = μ⁻¹`, `Bt_d = μ^d B2_d + [d=0] E`;
  then h outside {0} ∪ roots(P_σ) ∪ {X_σ/c_v}; `P_σ(0) = Y_σ(t^(e+1)) X_σ^N1 ≠ 0` (`gK_P_eval_zero`); (CF) is `gK_cf`.
  The order of choices is the one required (μ before h, since P_σ depends on μ).
- **`gL_rescale`**: `M = D A D⁻¹` with `D = diag(1/η)`, `b'_i = b_i η_i`; `M𝟙 = c` from `Aη = Cη`; conclusion through
  `hasOrder_classicalTab_iff` (checked in earlier rounds). Matches LOWER line 32.
- **`gL_linear_joined`**: first system from `gL_pipeline_tri` (N = 1, q = 0, K' = e, S = {0}), FrontA at e on
  `{0} ∪ Ico 1 (1 + Δ(0,e) + τ(0,e))` enlarged to `range (1 + Δ(0,e) + τ(0,e))`; second system `gL_linear_system e' ∅`
  (FrontA and FrontB at e' on `range (1 + Δ(0,e') + e')`); then `gL_join_ordinary` and `gL_rescale`. The matrix size of
  the statement is literally the sum of the two `range` sizes, so the counts come from the constructions used. Lean
  `#eval` [L]: `1 + Δ(0,k) + τ(0,k)` = 2, 6, 8, 14, 17, 20, 28 and `1 + Δ(0,k) + k` = 3, 7, 10, 16, 20, 24, 32 for
  k = 1..7. Since `1 + Δ(0,k)` is CONSTRUCT's N1(k) (2, 5, 7, 12 at k = 1..4), the Lean count is
  `N1(e) + τ(0,e) + N1(e') + e'`, at most ORDINARY's `N1(e) + e + N1(e') + e'` (the first system needs only (a): its
  start column is 𝟙 in Lean's normalized pipeline, round 2). Leading term (2/3)p^{3/2} for e ≈ e' ≈ p/2 [P, from
  Δ(0,k) ≈ Σ_{i≤k} √(2i)].
- Dependencies [L, `Chk3.lean` §4]: `gL_linear_joined` uses `gL_rescale`, `gL_join_ordinary`, `gK_join_ordinary`,
  `gJ_core`, `gL_pipeline_tri`, `gL_linear_system`, `gK_cf`, `gK_eta_generic`, `gK_beta_ne_zero`; `general_exact` and
  `general_bound_floor` use no constant of `Join`, `JoinCore`, `JoinOrdinary`.
- Nothing makes a statement trivial [P]: `GTab.HasOrder` and `MCaterpillarOrder` are the definitions checked in rounds
  1–2 (e.g. `b·η = 1` for the empty word), and the hypotheses of `gL_join_ordinary` are realized in `gL_linear_joined`.
  Information, not a defect: CONSTRUCT allows systems (A, C, 𝟙) and a second system without At𝟙 = Ct𝟙; the Lean lemmas
  take normalized tableaux (`RK.Tab`, c = A𝟙) for both parts, which is what the pipeline produces.

## 3. Axioms: **pass** [L]

`#print axioms` of `gL_rescale`, `gL_join`, `gL_join_ordinary`, `gL_linear_joined`, `gJ_core`, `gK_join_ordinary`,
`gK_beta_ne_zero`, `general_bound_floor`: `[propext, Classical.choice, Quot.sound]`. `collectAxioms` over all 1651
constants of the `RKGen.*` modules (1348 theorems): none with another axiom. Positive control: a local theorem proved
by `sorry` is reported with `sorryAx`. Output `check3/chk3.out`.

## 4. Non-vacuity: **pass** [X]

`check3/join_lean_way.py` (own exact implementation over ℚ; outputs `join_lean_way_seed{1,2}.out`, methods in
`check3/methods/`) builds the joined method following the Lean definitions one by one: the choices of
`gK_join_ordinary` (rows B_d, B2_d, R_s, ν_s, ε_s, G_s, μ, E, Bt_d, h), `gJ_Data` (φ, y, X2, reflTab, R_L, Lp, W, T, T⁻¹,
z', b', gtab in the block order of `finSumFinEquiv`) and `gL_rescale`. Inputs: random rational tableaux with the Lean
counts for (e, e') = (1,1), (1,2), (2,1), (2,2), (2,3); for (3,1), (3,3), (4,2) the pipeline tableaux of the blueprint's
`join/jlib.py` (used only as input generator). FrontA of both inputs and FrontB of the second are checked by own rank
computations; stage counts equal the Lean `#eval` values. Asserted for both seeds, all 8 cases:

- `T C' T⁻¹ = diag(c)`, A strictly lower, `Aη = Cη`, η = 1 on the first block and = formula (E) of `gJ_core` on the
  second; all `G_s(μ) ≠ 0` and **all η_s ≠ 0** after the generic choices;
- `GTab.HasOrder (e+e'+2)`; the rescaled classical method (5 to 21 stages) satisfies every caterpillar condition with
  |w| ≤ e+e'+1, and all 2^(e+e'+2) words of length e+e'+2 fail (order exactly e+e'+2);
- control: one perturbed entry of M breaks a caterpillar condition.

spancheck (all rooted trees, information): for (1,1) all conditions through order 4 hold (every tree of order ≤ 4 is a
caterpillar), so it is a 5-stage classical method of order 4; in all other cases the first failure is at order 5, tree
[[τ],[τ]], the first non-caterpillar tree, as expected.

## 5. Hygiene: **pass**, with notes

- Unused hypotheses [L, scan of the 106 public theorems of the three modules; also the Lean linter]: only `hN1`, `hN2`
  in `gL_join` and `gL_join_ordinary` (known; FrontA on `range N` already forces N ≥ 1). No linter warning in
  `JoinCore.lean` or `JoinOrdinary.lean`.
- No `sorry`, `axiom`, `native_decide`, `implemented_by`, `unsafe`, `ofReduceBool`, `skipKernelTC`, `set_option` in
  the three files [grep]. No "Not proved" or "deferred" left in any `RKGen` docstring.
- Docstrings are accurate. Optional: the header of `Join.lean` still says "(part bpL)" and cites only
  `linear_blueprint.md`; it could also cite `join_blueprint.md`.
- **Stale prose outside Lean** (for the supervisor): `lean/README.md` lines 11 and 16 (joining lemmas "not proved",
  "the only `sorry`s"); `GENERAL_PLAN.md` §7 ("Optional, deferred ... not started") and §8 ("Open by decision (§7): the
  joining lemmas"); FINDINGS.md item 273 (line 1199, a record: needs a top pointer).

## Files

`check3/compare_frozen.py`, `compare_frozen.out`, `control_frozen.py`, `control_frozen.out`, `Chk3.lean`, `chk3.out`,
`join_lean_way.py`, `join_lean_way_seed1.out`, `join_lean_way_seed2.out`, `methods/join_*.txt` (16 exact tableaux,
caterpillar order e+e'+2; not record methods). Reproduce: `python3 check3/compare_frozen.py`, `python3
check3/control_frozen.py`, `python3 check3/join_lean_way.py OUTDIR SEED` (laptop, about 12 s), `lake env lean
Chk3.lean` in a built copy.
