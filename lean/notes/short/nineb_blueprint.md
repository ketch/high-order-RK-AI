# Blueprint, part nineb: `thm:nine`, the two cases and the theorem (item 18 of PLAN.md, second half)

TeX: `writeup/proof/short_proofs.tex` (working-tree version of 2026-12-16), lines 845–925
(`thm:nine`), mainly 882–925 (Step 3) and 889–890 (reflection of the cases).
Files: `lean/RKShort/NineCases.lean`, `lean/RKShort/Nine.lean`. Helper prefix `nineb_`.
Imports: `RKShort.OpeningCor` (`five_stage_orth`), `RKShort.Reflect` (`GTab.refl`,
`refl_isMinimal`, `refl_D1`), `RKShort.Algebra.Order9` (`order9_case_a76`, `order9_case_c67`),
`RKShort.Count` (`count_odd`), `RKShort.Bridge`, `RKShort.Minimal` (`exists_isMinimal`); later
`RKShort.NineSetup` (part ninea) and `RKShort.EndOpening` (part eight).

Status (2026-12-16): phase 2 done. Statements accepted by the supervisor and unchanged since the
skeleton (only proof bodies and the imports `RKShort.EndOpening`, `RKShort.NineSetup` changed). The
stand-ins are deleted; the proofs use part eight's `orthTo_wt01_comp`, `refl_c_apply`, `refl_A_apply`
and part ninea's `IsMinimal.nine_D1`, `nine_dims`, `nine_setup` (structure `NineSetup`). `lake build
RKShort.Nine` EXIT=0, no warnings in `NineCases.lean` or `Nine.lean`, no `sorry`, `axiom`,
`native_decide`, `implemented_by`, `unsafe` or `set_option`. `#print axioms`: `nine_half_a76`,
`nine_half_c67` and the four helpers use `[propext, Classical.choice, Quot.sound]`; `nine_orth_a76`,
`nine_orth_c67`, `IsMinimal.nine`, `HasOrder.nine`, `classical_nine` also show `sorryAx`, which comes only
from the still unproved `NineSetup.lean` (part eight's `EndOpening.lean` was fully proved when this
was checked).

Helpers (prefix `nineb_`): `nineb_Jstar_derivative` (`J^* f' = f(1) - f`), `nineb_orthTo_transfer`
(orthogonality along `w f = C κ · w' f'`, `κ ≠ 0`), `nineb_natDegree_omega` (`deg (σ²)' ≤ 3`),
`nineb_omega_eq` (`(σ²)' = 2σ(1 + a - 2t)`).

Conventions as in `Defs.lean`: stages `Fin n`, 0-based (TeX stage `i` is index `i - 1`). For
`n = 12`: `ξ = c₄ = c₅` is `T.c 3 = T.c 4`, `ξ' = c₈ = c₉` is `T.c 7 = T.c 8`, `a₇₆` is `T.A 6 5`,
`c₆, c₇` are `T.c 5, T.c 6`, `v₇` is `v 6`. The reflection maps index `i` to `Fin.rev i = 11 - i`:
`(T.refl hD).c i = 1 - T.c (Fin.rev i)` and `(T.refl hD).A i j = T.A (Fin.rev j) (Fin.rev i)`
(both by definition).

## 1. Stand-ins (phase 1 only; deleted)

During phase 1, `NineCases.lean` used sorry'd stand-ins `nineb_stand_*` for ninea's `nine_D1`,
`nine_dims`, `nine_setup` and eight's `orthTo_wt01_comp`. No public statement mentioned them, so
the switch to the accepted declarations changed proofs only. `nine_setup` gives the facts used here
as fields of `NineSetup`: `c45`, `c89` (in the form `∀ i, (i : ℕ) = k ∨ … → T.c i = …`), `v_supp`,
`v_poly`, `split`.

## 2. Public statements

All over `[Field K] [CharZero K]`, in namespace `RKShort.GTab` (except `classical_nine`).

### `NineCases.lean`

1. `IsMinimal.nine_half_a76` (TeX 898–901, one half). `T : GTab K 12`, `hT : T.IsMinimal 9`,
   `hdim : ∀ j, 1 ≤ j → j ≤ 4 → finrank K (T.F j) + 1 = j`, `hξ : T.c 3 = ξ`,
   `hv : SupportedOn v 1 7`,
   `hvω : v - T.b ᵥ* aeval T.C (derivative (((1 - X) * (X - C ξ')) ^ 2)) ∈ T.Fhat 3`,
   `ha : T.A 6 5 = 0` ⊢ `OrthTo wt01 2 ((X - 1) * (X - C ξ') ^ 2 * (X - C ξ))`.
2. `IsMinimal.nine_half_c67` (TeX 906–910, one half). Same hypotheses with `hz6 : T.c 5 = z`,
   `hz7 : T.c 6 = z` instead of `ha` ⊢
   `OrthTo wt01 2 ((X - C ξ) * (X - C ξ') * (X - C z) * (X - C ((1 + ξ') / 2)))`.
3. `IsMinimal.nine_orth_a76` (TeX 898–901 with 889–890). `T : GTab K 12`, `hT : T.IsMinimal 9`,
   `hξ : T.c 3 = ξ`, `hξ' : T.c 7 = ξ'`, `ha : T.A 6 5 = 0` ⊢ the first quartic of 1 **and**
   `OrthTo wt01 2 (X * (X - C ξ) ^ 2 * (X - C ξ'))`.
4. `IsMinimal.nine_orth_c67` (TeX 906–910 with 889–890). `hξ`, `hξ'`, `hz6`, `hz7` ⊢ the quartic of
   2 **and** `OrthTo wt01 2 ((X - C ξ) * (X - C ξ') * (X - C z) * (X - C (ξ / 2)))`.

The conclusions of 3 and 4 are exactly the hypotheses of `Order9CaseA76Statement` and
`Order9CaseC67Statement` (round 1), in the same form.

Choices. (a) The half lemmas take the row `v` and `dim F_j` as hypotheses (the brief: "for any `T`
with the conclusions of `nine_setup`") rather than calling `nine_setup`, so they do not depend on
ninea's packaging, and `v ∈ Ê₃` is omitted (implied by `hvω`; not used). (b) The case hypotheses
are hypotheses of 3 and 4, not taken from the disjunction of `nine_setup`, because the reflected
tableau must be in the *same* case: `nine_setup` applied to `T.refl hD` gives its own disjunction,
which could be the other case. 3 and 4 transfer the case hypothesis by `ã₇₆ = a₇₆`,
`c̃₆ = 1 - c₇`, `c̃₇ = 1 - c₆` (TeX 889). (c) `ξ`, `ξ'` appear as variables fixed by `T.c 3`,
`T.c 7`, matching the TeX and the `Order9` statements.

### `Nine.lean`

5. `IsMinimal.nine` (`thm:nine`, TeX 845–925): `{T : GTab K n} (hT : T.IsMinimal 9) : 13 ≤ n`.
6. `HasOrder.nine`: `{T : GTab K s} (hT : T.HasOrder 9) : 13 ≤ s`.
7. `classical_nine`: `(hM : RK.StrictLower M) (h : RK.MCaterpillarOrder M b 9) : 13 ≤ s`
   (`M : Matrix (Fin s) (Fin s) K`, `b : Fin s → K`).

## 3. Proof plans

### 1 (`nine_half_a76`)

* Support: `(v ᵥ* T.A) j = ∑ i, v i * T.A i j`. For `j ≥ 6`: `T.A i j ≠ 0` needs `i > j ≥ 6`, so
  `i ≥ 7` and `v i = 0`. For `j = 5`: only `i = 6` survives, and `T.A 6 5 = 0`. So
  `SupportedOn (v ᵥ* T.A) 1 5` (strict lower triangularity, `T.strictLower`).
* Row polynomial: with `ω = (σ²)'`, `σ = (1 - X)(X - C ξ')`:
  `v A - b (J^*ω)(C) = (v - b ω(C)) A + (b ω(C) A - b (J^*ω)(C)) ∈ F̂₄` by `vecMul_A_mem_Fhat` and
  `pair_aeval_A_sub_mem_Fhat` (`m = 3`, `deg ω ≤ 3`).
* `J^*ω = ⟨ω⟩ - Jω = (σ²(1) - σ²(0)) - (σ² - σ²(0)) = -σ²` since `σ(1) = 0`. Lean: `Jstar`,
  `open_polyJ_derivative` (`J f' = f - f(0)`), `refl_eval_one_polyJ` (`(J P)(1) = ⟨P⟩`). Helper
  `nineb_Jstar_derivative : Jstar (derivative f) = C (f.eval 1) - f` (char 0).
* `five_stage_orth` (`p = 9`, `k = 4`, `hξ` in its `∀ i, (i : ℕ) = 3 → T.c i = ξ` form, `hdim`)
  gives `OrthTo (X * (X - C ξ)) 2 (-σ²)`.
* Weights: `X (X - ξ) · (-σ²) = wt01 · ((X - 1)(X - ξ')²(X - ξ))` (checked by `ring`; factor 1).
  Helper `nineb_orthTo_of_mul_eq : w * f = κ • (w' * f') → κ ≠ 0 → OrthTo w k f → OrthTo w' k f'`.

### 2 (`nine_half_c67`)

* Support: `(v ᵥ* (T.C - z • 1)) i = v i * (T.c i - z)`, zero for `i = 5, 6` (`c = z`) and `i ≥ 7`.
* Row polynomial `(X - C z) ω`: `v (C - z) - b ((X - z) ω)(C) = (v - b ω(C)) C - z (v - b ω(C))`,
  in `F̂₄` by `vecMul_C_mem_Fhat` and `pair_Fhat_mono`. Degree `≤ 4`.
* `five_stage_orth` gives `OrthTo (X (X - ξ)) 2 ((X - z) ω)`, and
  `X (X - ξ)(X - z)(σ²)' = -4 · wt01 · (X - ξ)(X - ξ')(X - z)(X - (1 + ξ')/2)`
  since `(σ²)' = 2σσ' = 2 (1 - X)(X - ξ')(1 + ξ' - 2X)` (factor `-4 ≠ 0` in char 0).

### 3, 4 (reflection)

* `hD := nine_D1 hT`; `T' := T.refl hD`, `hT' := refl_isMinimal hD hT`.
* `nine_setup hT` gives `T.c 4 = ξ`, `T.c 8 = ξ'` (identify its `ξ₀ = ξ` by `T.c 3`, `ξ₀' = ξ'` by
  `T.c 7`) and the row `v`; half lemma on `T` with `nine_dims hT`.
* `nine_setup hT'` gives `ξ̃ = T'.c 3 = 1 - T.c 8 = 1 - ξ'`, `ξ̃' = T'.c 7 = 1 - T.c 4 = 1 - ξ`, and a
  row `ṽ`; case data `T'.A 6 5 = T.A 6 5` (`Fin.rev 6 = 5`), `T'.c 5 = 1 - T.c 6`,
  `T'.c 6 = 1 - T.c 5`. Half lemma on `T'` with `nine_dims hT'`:
  `OrthTo wt01 2 ((X - 1)(X - (1 - ξ))²(X - (1 - ξ')))`, resp.
  `OrthTo wt01 2 ((X - (1 - ξ'))(X - (1 - ξ))(X - (1 - z))(X - (2 - ξ)/2))`.
* `orthTo_wt01_comp` and `comp (1 - X)`: `(-X)(ξ - X)²(ξ' - X) = X (X - ξ)²(X - ξ')`, resp.
  `(ξ' - X)(ξ - X)(z - X)(ξ/2 - X) = (X - ξ)(X - ξ')(X - z)(X - ξ/2)` (`simp [sub_comp]`, `ring`).

### 5–7

* `count_odd (q := 4)`: `9 + dim F₄ ≤ n` and `24 ≤ 2n`, so `n ≥ 12`. If `n = 12`: `subst`,
  `nine_setup` gives `ξ, ξ'` and `T.A 6 5 = 0 ∨ T.c 5 = T.c 6`; close with `order9_case_a76 K ξ ξ'`
  on `nine_orth_a76`, resp. `order9_case_c67 K ξ ξ' (T.c 5)` on `nine_orth_c67` (`z = T.c 5`).
* 6: `exists_isMinimal` as in `HasOrder.count_odd`. 7: `hasOrder_classicalTab_iff`.

## 4. Gaps in the TeX

None found so far. Remarks (no error): TeX 900–901 and 908–909 pass from
`cor:five-stage-orthogonality` (weight `t (t - ξ)`) to the weight `t (1 - t)` without comment; this
moves the factor `1 - t` of `-σ²` (factor 1) resp. `-4 (1 - t)` of `(t - z)(σ²)'` into the weight,
and the order-9 count `k + 4 ≤ p - 1` holds with `k = 4`. The constant factors check out (Section 3).
"By reflection" (TeX 901, 909) needs the reflected tableau to be in the same case, which TeX 889
states; the Lean statements carry the case hypothesis for this reason.
