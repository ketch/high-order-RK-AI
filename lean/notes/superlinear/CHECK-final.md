# Integrated final check of the superlinear lower bound in Lean (FINDINGS 50)

Date: 2026-12-18. Checked: `lean/RKShort/Superlinear/{Combin,Pivot,Nilp,Data,Block,Thm1,Instances,Cor}.lean` (1829
lines) with `import RKShort.Superlinear.Cor` in `lean/RKShort.lean`, as in the working tree at the time of the check.
Against: `lean/notes/superlinear/CHECK-blueprint.md` (statements reviewed before freezing),
`realization/superlinear/PROOF.md` (Theorem 1, Corollary 2), RKBound/RKShort definitions (`RK.StrictLower`,
`RK.MHasOrder`, `RK.RTree.order`, `RK.RTree.gamma`, `RK.mEw`).

Labels: [P] checked by hand here; [X] checked by the Lean kernel here.

## Verdict

**No problem found.** The whole library builds with the new root import, every public theorem depends only on
`[propext, Classical.choice, Quot.sound]`, the files contain no forbidden constructs, no file outside
`lean/RKShort/Superlinear/` and the one line in `lean/RKShort.lean` was changed, and the public statements are, after
normalizing whitespace, character for character the ones of the reviewed skeleton. They mean what FINDINGS 50 claims,
and their hypotheses are satisfied by methods already proved in Lean. Recommend committing the eight Lean files, the
root import, `blueprint.md`, `CHECK-blueprint.md` and this file.

## 1. Build [X]

Fresh workstation copy made with `mk_lean_copy.sh` from the main copy; the repository's `lean/` tree rsynced into it
except `lakefile.toml` and `lake-manifest.json`. These two differ from the copy's versions only by the
`erk11_certificate` require (D. K. Zhang's RKResearch, used only by `RKZhang11`), the `RKZhang11` `lean_lib` entry and
the corresponding manifest package entry; nothing else differs.

`lake build RKShort` (whole library, through `check.sh`, 4 cores, resident-memory cap 32 GB): **EXIT=0**, "Build
completed successfully (18416 jobs)", **42 s wall time**. The eight Superlinear modules and the root `RKShort` were
compiled (3.5 to 11 s each); the other modules were replayed from the build cache of the main copy (unchanged sources,
lake trace hashes match). Peak memory was not measured. The log has no errors and no `sorry`; the warnings are linter
warnings (unused simp arguments, an unused variable name) and deprecation warnings (`ite_true`, `mul_apply_eq_comp`, ...)
only.

## 2. Axioms [X]

`#print axioms` (in a scratch file importing `RKShort`) for `RKShort.GTab.HasOrder.sl_thm1_cols`,
`RKShort.GTab.HasOrder.sl_thm1_rows`, `RKShort.sl_cor_real`, `RKShort.GTab.HasOrder.sl_stages`,
`RKShort.sl_classical_stages_cat`, `RKShort.sl_classical_stages`, `RKShort.sl_classical_superlinear`,
`RKShort.GTab.HasOrder.sl_dF_bound`, `RKShort.GTab.HasOrder.sl_dFhat_bound`: each **[propext, Classical.choice,
Quot.sound]**.

## 3. Scan [P]

`grep` of the eight files for `sorry`, `axiom`, `native_decide`, `implemented_by`, `ofReduceBool`, `unsafe`, `extern`,
`skipKernelTC`, `set_option`, `opaque`, `macro`, `elab`, `run_cmd`, `#eval`, `csimp`: no match (the files contain no
`set_option` at all). Imports: Mathlib, `RKBound.Matrix`, `RKBound.P2.CalcJ`, `RKShort.Cut`, `RKShort.Bridge`,
`RKShort.Minimal`, `RKShort.Sep`, `RKShort.Reflect`, and each other.

Repository: `git diff HEAD` under `lean/` shows only the added line `import RKShort.Superlinear.Cor` in
`lean/RKShort.lean`. Untracked files under `lean/` other than `RKShort/Superlinear/` and `notes/superlinear/` belong to
other sessions (`RKShort/Growth/{Defs,Count,Thm}.lean`, `RKBound/B85/Proto.lean`, `notes/growth/`,
`notes/caterpillar_three_halves_plan.md`); none of them is imported by the library root or by the Superlinear files (the
root imports the committed module `RKShort.Growth`, the file `RKShort/Growth.lean`, not the untracked folder).
Modified files outside `lean/` (`realization/SUPERVISOR_STATE.md`, `search/hi/run_o17_screen.sh`,
`writeup/proof/short_proofs.bib`) are unrelated to this work.

## 4. Public statements

**Comparison with the reviewed versions [P].** The skeleton files were not kept in the repository, so I compared the
current statements (from `theorem NAME` to `:=`, whitespace normalized) with every full copy of them in the builder's
session record: the skeleton as first written (00:48 +03) and as compiled before the blueprint check (00:50 +03). All
seven statements that the blueprint check reviewed (`sl_thm1_cols`, `sl_thm1_rows`, `sl_cor_real`, `sl_stages`,
`sl_classical_stages_cat`, `sl_classical_stages`, `sl_classical_superlinear`) are identical to those versions. In
particular `sl_cor_real` had its monotonicity hypothesis `hmono : ∀ k, k + 2 ≤ K0 → d k ≤ d (k + 2)` from the start
(it is needed: without it a sequence that drops at the last step would violate the conclusion), although the blueprint
text of Section 5 does not mention it; CHECK-blueprint's exact test used nondecreasing sequences. The two theorems added
after the check, `sl_dF_bound` and `sl_dFhat_bound`, are the optional ones CHECK-blueprint suggested (its Remark 1);
they are corollaries of `sl_cor_real` and Theorem 1 and state Corollary 2, first part, of PROOF.md for `dim F_k`
(`2 ≤ k`, `2k ≤ p`, `0 < n`, `η₁ ≠ 0`) and for `dim F̂_k` (`2 ≤ k`, `2k + 1 ≤ p`). The public statements use only
RKBound/RKShort definitions that are not changed by this work (no new `sl`/`SL` definition occurs in them).

**Meaning [P].** As elaborated (`#check`):

- `sl_classical_stages : ∀ {K} [Field K] [CharZero K] {s p q : ℕ} {M : Matrix (Fin s) (Fin s) K}, RK.StrictLower M →
  ∀ {b : Fin s → K}, RK.MHasOrder M b p → q = p / 2 → 3 ≤ q → 2/3 * ((↑q - 3) * √(↑q - 3)) - ↑q/2 ≤ ↑s`.
  `RK.StrictLower M` is `∀ i j, i ≤ j → M i j = 0` (explicit). `RK.MHasOrder M b p` is
  `∀ t : RTree, t.order ≤ p → b ⬝ᵥ mEw M t = 1 / t.gamma`, where `mEw M (node ts) = ∏_{t' ∈ ts} M (mEw M t')`
  (componentwise; 1 for the one-vertex tree), `order` counts vertices and `gamma (node ts) = order (node ts) · ∏ gamma`
  of the children: the standard order conditions for all rooted trees through order `p` (with `c = M 1` built in).
  `q = p / 2` is the floor in ℕ, and `(q-3)√(q-3) = (q-3)^{3/2}` since `q ≥ 3`. So: every explicit method with `s`
  stages over a field of characteristic 0 satisfying all rooted-tree conditions through order `p` has
  `s ≥ (2/3)(q-3)^{3/2} - q/2`, `q = ⌊p/2⌋ ≥ 3`. This is Corollary 2 of PROOF.md.
- `sl_classical_superlinear (K) [Field K] [CharZero K] : ∀ C : ℝ, ∃ p0 : ℕ, ∀ p, p0 ≤ p → ∀ s M b,
  RK.StrictLower M → RK.MHasOrder M b p → C * ↑p < ↑s`: for every real `C`, all explicit methods of order `p ≥ p0`
  have more than `C p` stages, i.e. the minimal stage count grows faster than any linear function of `p`. Since a
  linear function `C₁ p + C₀` is below `(C₁ + 1) p` for `p > |C₀|`, the "for every `C`" form covers affine functions too.
- `sl_stages` is the same bound for every generalized tableau of order `p` (no minimality hypothesis), and
  `sl_classical_stages_cat` for methods satisfying only the caterpillar conditions; both are as described in
  CHECK-blueprint, Section 1.

**Non-vacuity [X].** In a scratch file importing `RKShort` and `RKGen.Main` (compiled, EXIT=0, then deleted):

- `sl_classical_stages` applied to `RKShort.Attain.butcher6_order` (7 stages, order 6, real; `q = 3`) and to
  `stepanov10_order` (15 stages, order 10, real; `q = 5`): both type-check, so the hypotheses are met by concrete
  methods proved in RKShort.
- For every `p ≥ 6`, `RKGen.general_bound` (rational methods of every order `≥ 3`) gives `s`, `M`, `b` over ℚ with
  `RK.StrictLower M ∧ RK.MHasOrder M b p`, to which `sl_classical_stages` applies; `RKGen.general_bound_field` gives
  the same over ℝ. Combined: for every `p ≥ 6` there is an `s` with
  `(2/3)(q-3)^{3/2} - q/2 ≤ s ≤ (2/3)p^{3/2} + 3p`. So the class quantified over in `sl_classical_superlinear` is
  nonempty for every `p`, and the statement is not vacuous. `#print axioms` for `RKGen.general_bound` and
  `general_bound_field`: `[propext, Classical.choice, Quot.sound]`.
- `sl_classical_superlinear ℝ 1` type-checks as the expected instance.

## 5. Cleanup

The workstation copy and the scratch files in it (`SLAx.lean`, `SLNonvac.lean`) were deleted.

## Remarks (not problems)

1. Blueprint, Status: the last sentence says `RKShort.lean` does not import `RKShort.Superlinear.*`; the supervisor has
   since added the import, so the sentence is out of date.
2. Blueprint, Section 5 describes `sl_cor_real` without its hypothesis `hmono`; the Lean statement has it (see above).
3. Notation: CHECK-blueprint writes `η₀`, the blueprint Status table `η₁`, for the same entry `T.η ⟨0, hn⟩` (first
   stage, 0-based in Lean).
4. The bound of `sl_classical_stages` is negative for small `q` (e.g. `q ≤ 5`); it is informative only at high order,
   as in PROOF.md.
