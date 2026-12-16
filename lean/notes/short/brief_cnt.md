# Brief: part cnt (round 2; items 10–11 of PLAN.md): lem:growth, lem:end, order 5, thm:count

Files you own: `lean/RKShort/Growth.lean`, `lean/RKShort/End.lean`, `lean/RKShort/Count.lean`,
blueprint `lean/notes/short/cnt_blueprint.md`. Helper prefix `cnt_`. You import round 1 (frozen) and
the round-2 modules `RKShort.Pair`, `RKShort.Sep` (part pair) and `RKShort.Minimal` (part min). Their
public statements are frozen, but their proofs may still be `sorry` while you work: build against them
as they are, and expect `sorryAx` from them in your `#print axioms` until they finish. Never edit their
files; if you need a statement they do not provide, write a `sorry`'d stand-in in your own file with
prefix `cnt_stand_` and report it.

TeX: `writeup/proof/short_proofs.tex` 475–578 (read 154–578 for context).

## Targets (for `T : GTab K n`, `[CharZero K]`, `T.IsMinimal p`)

1. **`lem:growth`** (475–498): `T.F 1 = ⊥`; `T.Fhat 1 = span {b μ̂₁}`; for `1 ≤ j ≤ p-2`,
   `T.F j ≠ T.F (j+1)` and `T.Fhat j ≠ T.Fhat (j+1)`; hence for `1 ≤ j ≤ p-1`,
   `j - 1 ≤ finrank (T.F j)` and `j - 1 + (if T.b ᵥ* T.muHat 1 ≠ 0 then 1 else 0) ≤ finrank (T.Fhat j)`.
   (Watch the natural-number subtraction; state the bounds as `j ≤ finrank … + 1` etc. if cleaner,
   and say so.) Check which lower bound on p the TeX tacitly needs (e.g. n ≥ 2, b C η = 1/2).
2. **`lem:end`** (502–519): (a) `T.b ᵥ* T.muHat 1 = 0` ⟹ `c (last) = 1`, `A e_last = 0`,
   `C e_last = e_last`; (b) `x ≠ 0`, `A x = 0`, `C x = x`, `2q + 1 ≤ p` ⟹ `x ∉ T.E q` and every row of
   `T.Fhat q` annihilates `T.E q ⊔ span {x}`.
3. **Order-5 bound** (521–540): `T.IsMinimal 5 → 6 ≤ n`.
4. **`thm:count`** (544–560), for `p ≥ 4`: if `p = 2q`:
   `p - 1 + finrank (T.F q) + [b μ̂₁ ≠ 0] ≤ n` and `3p ≤ 2n + 4`; if `p = 2q+1`:
   `p + finrank (T.F q) ≤ n` and `3(p-1) ≤ 2n`; in particular orders 5, 6, 7 need 6, 7, 9 stages.
5. **Classical corollaries** in `Count.lean`: for `M` strictly lower triangular and
   `RK.MCaterpillarOrder M b p` with `s` stages: the same bounds with `s` in place of `n` (via
   `hasOrder_classicalTab_iff`, the existence of a minimal tableau, and the theorems above); and for
   orders 5, 6, 7: `6 ≤ s`, `7 ≤ s`, `9 ≤ s`. Also the generalized form: any `GTab K s` with
   `HasOrder p`.

Phases as before: blueprint + compiling skeleton (sorry only in proof bodies) → stop and report →
after the go-ahead, proofs, build, `#print axioms`, final report under 250 words.
