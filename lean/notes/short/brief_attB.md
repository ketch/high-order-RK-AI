# Brief: part attB (attainment, round 1): closure argument of the checker's soundness

First read `lean/notes/short/ATTAIN_PLAN.md`, `lean/notes/short/COMMON.md` (build and naming rules; the TeX rules do not
apply), `lean/notes/short/att_blueprint.md` (design; your part is steps 4–6 of "Proof plan for `check_sound`"), and
Section 1 of `realization/checks/tools/spancheck/NOTES.md` (the span-closure lemma, informal proof).

File you own (create): `lean/RKShort/Attain/Sound.lean`. Helper prefix `attB_`. Do not edit any other file.

## Target

Move the theorem `check_sound` from `RKShort/Attain/Cert.lean` into `Sound.lean` **with exactly the same statement**
(the supervisor deletes it from `Cert.lean` when you are done; in your copy, delete it there so the name is free) and
prove it:

```lean
theorem check_sound [CharZero K] (ev : ar.Eval K) (c : Cert R) (h : check ar c = true) :
    RK.MHasOrder (c.mat ev) (c.wts ev) c.p
```

Use only the statements of `lean/RKShort/Attain/Model.lean` (owned by agent att, who is proving its `sorry`s now; treat
them as given): `MSpace`, `EK`, `MK`, `lK`, `leafK`, `evJ`, `evMat`, `evVec`, `MK_comm`, `MK_leafK`, `evJ_leafB`,
`extJ_len`, `mulJ_len`, `evJ_extJ`, `evJ_mulJ`, `psi_lval`, `evJ_mem_span_of_inSpan`, `CheckFacts`, `checkFacts`, and
the proved `EK_apply`, `MK_apply`, `lK_apply`, `Cert.mat_eq`, `Cert.wts_eq`, `evJ_trunc`, `mem_basis`. If you need a
further bridge fact or a statement there is inconvenient, ask the supervisor; do not edit `Model.lean`.

Steps (blueprint): (4) tree vectors `Jt t = (RK.mEw M t, k ↦ if k = t.order - 1 then t.order / t.gamma else 0)` with
(J1) extension, (J2) `node (t :: ts)` as `MK` of `Jt (node [t])` and `Jt (node ts)`, (J3) the functional; RTree is a
nested inductive (`node : List RTree → RTree`), so use strong induction on `t.order` or the mutual structure of
`RK.RTree.order`/`gamma`/`RK.mEw`/`RK.mEwL` (`RKBound/Order.lean`, `RKBound/Matrix.lean`); (5) closure: by strong
induction on the grade, `Jt t ∈ span (evJ '' {e ∈ basis | e.grade ≤ t.order - 1})`, using linearity of `EK`, bilinearity
of `MK` (`Submodule.span_induction`, `LinearMap.map_span` or explicit `Finsupp`/`Finset` combinations, whichever is
cleaner), the leaf as identity, and `mul_ok` with `MK_comm`; (6) `lK` vanishes on the span (`lval_zero` and
`ar.Eval.map_isZero`), and (J3) gives `b ⬝ᵥ mEw M t = 1 / t.gamma`.

## Process

Your workstation copy `~/rk_short_attB` (has the current `Attain` files). Build `Model.lean` first
(`check.sh ~/rk_short_attB RKShort.Attain.Model <cores>`), then compile `Sound.lean` against it. When done:
`#print axioms check_sound` (expect `sorryAx` only from `Model.lean` lemmas while att is still working; say which).
Final message under 250 words.

Rules: `COMMON.md`. After about 6 failed compile cycles on one goal, split the lemma; if still stuck, report where.
