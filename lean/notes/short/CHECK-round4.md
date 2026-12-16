# Independent check, round 4: statement fidelity and non-vacuity

> Supervisor, 2026-12-16 (correction): the statement in section 3 that the repository has no exact
> 11-stage order-8 or 13-stage order-9 method is wrong. It has the Cooper–Verner 11-stage order-8
> method with entries in Q(√21) (`figures/structure/rkstruct.py`, near lines 121–125) and Moenius's
> exact 13-stage order-9 method (`data/moenius13_order9_tower.json`, a tower of algebraic numbers).
> Attainment of the bounds is still not shown in Lean.

Date 2026-12-16. Checker: a fresh agent that wrote none of the code. TeX: working-tree
`writeup/proof/short_proofs.tex`, lines 756–946 (thm:eight, lem:six, thm:nine with its Steps and
cases, cor:surplus, eq:fourteen), with 580–754 (reflection, opening) and 318–345, 475–552
(definitions, lem:growth, thm:count). The Lean code was read before the blueprints. Labels: [P]
checked by the Lean compiler; [X] exact computation (Python, arithmetic in `F_{139²}`); [N] numerical
(mpmath, 150 digits); [J] judgment by reading.

Files checked: `lean/RKShort/{Six,EndOpening,Eight,NineSetup,NineCases,Nine}.lean`. EndOpening,
Eight, NineSetup, NineCases and Nine were first read with `sorry` bodies (and, in NineCases, with
stand-ins for the ninea lemmas); their public statements were compared again in the final version,
in which all bodies are filled in and the stand-ins are gone. The public statements did not change
between the two readings.

## Verdicts

| file | verdict |
|---|---|
| `Six.lean` | OK |
| `EndOpening.lean` | OK with remark (R1) |
| `Eight.lean` | OK |
| `NineSetup.lean` | OK with remarks (R2, R3) |
| `NineCases.lean` | OK |
| `Nine.lean` | OK |

No statement problem found. No gap or error found in the TeX proofs of 756–946 [J].

Build: with the local files of 22:54 (2026-12-16) synced to a clean copy, `lake build RKShort`
completes (EXIT=0), with no `sorry` warning [P]. `RKShort_Examples/Round4.lean` compiles (EXIT=0) [P].
`#print axioms` for every public theorem of the six files and for every example in Round4.lean:
`[propext, Classical.choice, Quot.sound]` [P]. No `axiom`, `native_decide`, `implemented_by`,
`unsafe` or `skipKernelTC` in the six files.

## 1. Stage numbering (0-based Lean indices against the TeX's 1-based stages)

TeX stage `i` is index `i - 1` throughout (`Defs.lean`, `Support.lean`: `SupportedOn v a b` means
`v i = 0` unless `a ≤ i + 1 ≤ b`). Checked [J], and on a concrete tableau in Section 3 [X]:

* `end_opening`: the reflection sends index `i` to `i.rev = n - 1 - i`; the reflected stages 4, 5
  (indices 3, 4) are original indices `n - 4`, `n - 5`, i.e. TeX stages `n - 3`, `n - 4`. The
  statement's `(i : ℕ) + 4 = n ∨ (i : ℕ) + 5 = n` is exactly this. Reflected `ξ ≠ 0` with
  `c̃ = 1 - c ∘ rev` gives `ξ' ≠ 1`. Correct.
* `end_exists_row`: `SupportedOn v 1 (n - 5)` = vanishes on the last five stages. Correct.
* `end_row_poly`: `hξ'` at index `n - 4` (TeX stage `n - 3`, the reflected `c₄`), which is the `ξ̃`
  of the reflected `cor:g`. Correct.
* `eight_half` (`n = 10`): `S.c 3` = `c₄ = ξ`; `S.c 6` = `c₇ = ξ'` (TeX 768: "stages 4 and 5 [of
  the reflection] are stages 7 and 6"). Correct.
* `NineSetup` (`n = 12`): `c45` indices 3, 4 = `c₄, c₅`; `c89` indices 7, 8 = `c₈, c₉` (= stages
  `n - 4`, `n - 3`); `x_supp : SupportedOn x 6 12` = vanishes on stages 1–5; `x6` index 5 = `x₆`;
  `v_supp : SupportedOn v 1 7` = vanishes on stages 8–12; `v7` index 6 = `v₇`; `split`:
  `A 6 5 = a₇₆`, `c 5, c 6 = c₆, c₇`. Correct.
* `nine_half_*`, `nine_orth_*` (`Fin 12` numerals): `T.c 3 = c₄`, `T.c 7 = c₈`, `T.A 6 5 = a₇₆`,
  `T.c 5, T.c 6 = c₆, c₇`, `SupportedOn v 1 7`. Correct. Under the reflection (`n = 12`),
  `Ã 6 5 = A (rev 5) (rev 6) = A 6 5`, `c̃ 5 = 1 - c 6`, `c̃ 6 = 1 - c 5`, `c̃ 3 = 1 - c 8`,
  `c̃ 7 = 1 - c 4`, as TeX 889–890 states.

## 2. Public theorems against the TeX

**Six.lean** (all [J]):

* `IsMinimal.six_eq_zero` = lem:six, first sentence (TeX 822–825): "situation of lem:opening" is
  `IsMinimal p`, `8 ≤ p`, `dim F_j = j - 1` (`1 ≤ j ≤ 4`); a row on stages 2–6 (on `H`, first entry
  zero, as TeX 630–632) annihilating `F₅` is zero. Equivalent.
* `IsMinimal.six_finrank` = lem:six, second sentence. Equivalent (the `n ≥ 6` needed by "so" holds
  by thm:count; noted in the docstring).
* `IsMinimal.surplus` = cor:surplus (TeX 936–941): `dim F₅ ≥ 5` and `dim F_k ≥ k` for
  `5 ≤ k ≤ p - 1`. The `IsMinimal` hypothesis is the TeX's standing assumption (TeX 335–337).
  Equivalent.
* `IsMinimal.fourteen_count`, `IsMinimal.fourteen` = eq:fourteen (TeX 942–946):
  `n ≥ 6 + dim F₅ + dim F̂₄`, `dim F₅ ≥ 5`, `dim F̂₄ ≥ 3 + [b μ̂₁ ≠ 0]`, which together are
  `n ≥ (6 + 5) + 3 + [b μ̂₁ ≠ 0] ≥ 14` (thm:count with `p = 10`, `dim E₅ = 6 + dim F₅`). The
  three-part form is slightly stronger than the displayed inequality (it keeps the terms). OK.

**EndOpening.lean** (all [J]):

* `orthTo_smul_iff`, `orthTo_wt01_comp`, `refl_*_apply`, `finrank_refl_F`, `finrank_refl_E`,
  `reflVec_vecMul_aeval`: correct readings of eq:reflection and lem:reflection
  (`Π (b ω(C))ᵀ = ω(1 - C̃) η̃` since `C = Π (I - C̃) Π`).
* `IsMinimal.end_opening`, `end_exists_row`, `end_row_poly`: lem:opening and cor:g applied to the
  reflection, read on the original stages (used at TeX 765–774 and 859–866). Hypotheses: `D(1)`
  (needed for the reflection; TeX gets it from the count) and `dim F̂_j = j - 1` (= `dim F̃_j`).
  The TeX's hypothesis `v ∈ Ê₃` is replaced by "`v` has row polynomial `ω`" (`deg ω ≤ 3`,
  `v - b ω(C) ∈ F̂₃`); this implies `v ∈ Ê₃` (`b ω(C) ∈ Ê₃` and `F̂₃ ⊆ Ê₃`) and is what "row
  polynomial `ω`" means, so the statement is equivalent to the TeX's, not weaker. Conclusion
  `ω = a (σ²)'`, `a ≠ 0`: the TeX's "up to a factor". I checked by hand that the reflected `g̃` with
  `ξ̃ = 1 - ξ'`, substituted `t ↦ 1 - t`, is `-(σ²)'` (the code's `eight_g_comp` says the same).

**Eight.lean** (all [J]):

* `eight_dims` (TeX 768–770) and `eight_half` (TeX 770–781): `eight_half`'s conclusion is exactly
  the first hypothesis of `Order8ClosingStatement` with `ξ = S.c 3`, `ξ' = S.c 6`. Applied to the
  reflection (`c̃ 3 = 1 - ξ'`, `c̃ 6 = 1 - ξ`) and substituted `t ↦ 1 - t`, it gives `-1` times the
  second hypothesis (TeX 786–790); `Round4.lean` derives this independently [P].
* `IsMinimal.eight`, `HasOrder.eight`, `classical_eight` = thm:eight over any field of
  characteristic 0; `classical_eight` uses only the caterpillar conditions through order 8
  (`RK.MCaterpillarOrder M b 8`, with `c = M 𝟙` built into `RK.mEw`) for a strictly lower
  triangular `M`. This is the TeX's theorem (TeX 756–762: Butcher's word conditions, "over any field
  of characteristic zero").

**NineSetup.lean** (all [J]):

* `nine_D1` = Step 1 (TeX 851–857); `nine_dims` = TeX 847–849 and 859–860.
* `NineSetup` / `nine_setup` = Steps 2–3 up to the case split (TeX 859–889): every field matches a
  TeX claim (`x ≠ 0`, `v ≠ 0` are implied by `x₆ ≠ 0`, `v₇ ≠ 0`). The supports are hard-coded for
  `n = 12`, and `nine_setup` assumes `n = 12`. OK.
* `HasOrder.nine_square` = eq:square (TeX 877–881): `v A² x = -⟨σ² ϑ²⟩`, valid under `HasOrder 9`
  since `3 + 5 ≤ 8`. Equivalent (the support fact `v A² x = 0`, TeX 874–876, is mentioned in the
  docstring but not stated; see R3).

**NineCases.lean** (all [J]):

* `nine_half_a76` (TeX 898–901): from `vA ∈ Ê₄` on stages 1–5 with row polynomial `J^*(σ²)' = -σ²`
  and `five_stage_orth` with `k = 4` (`4 + 5 ≤ 9`): `⟨t (t - ξ)(-σ²) r⟩ = 0` is
  `⟨t (1 - t) · (t - 1)(t - ξ')²(t - ξ) · r⟩ = 0`. The conclusion is exactly the first hypothesis of
  `Order9CaseA76Statement`. The TeX's `v ∈ Ê₃` is implied by `hvω` (as for `end_row_poly`).
* `nine_half_c67` (TeX 906–910): `(σ²)' = -4 (1 - t)(t - ξ')(t - (1 + ξ')/2)`, so the conclusion is
  the first hypothesis of `Order9CaseC67Statement`.
* `nine_orth_a76`, `nine_orth_c67`: the reflected halves, substituted `t ↦ 1 - t`, are
  `t (t - ξ)²(t - ξ')` and `(t - ξ)(t - ξ')(t - z)(t - ξ/2)` (computed by hand), i.e. exactly the
  second hypotheses of `Order9CaseA76Statement` and `Order9CaseC67Statement`. Their hypotheses
  (`ξ = c₄`, `ξ' = c₈`, the case) are those of TeX 889–910; `c₉ = ξ'` (needed for the reflected
  `ξ̃ = c̃₄ = 1 - c₉`) is derived inside the proof. `Round4.lean` closes the case split of
  `nine_setup` with these lemmas and `order9_case_*` independently [P].

**Nine.lean**: `IsMinimal.nine`, `HasOrder.nine`, `classical_nine` = thm:nine (TeX 845–925) over any
field of characteristic 0, with the caterpillar conditions only [J].

**Coverage of TeX 756–946** [J]: thm:eight; lem:six (both sentences); thm:nine with Step 1,
the reflected count, Step 2, eq:square, Step 3 (`v₇ ≠ 0`, `x₆ ≠ 0`, the identity
`v (CA - AC) x = (c₇ - c₆) v₇ a₇₆ x₆`, the case split, the invariance under reflection) and both
cases (the "fact" and the closing algebra are in `Algebra/Order9`, round 1); cor:surplus;
eq:fourteen. Not formalized, as intended: lem:differentiation (round 1), the remark on `F_{139²}`,
and the real-field shortcut of TeX 882 ("If `K = ℝ`, this is negative"), which the general
Step 3 makes unnecessary.

## 3. Non-vacuity

The theorems of this round are lower bounds, and the intermediate lemmas are about a hypothetical
tableau (a minimal 10-stage tableau of order 8, a minimal 12-stage tableau of order 9 over a field
of characteristic 0) that the theorems show does not exist. So their hypotheses cannot be
instantiated in characteristic 0; what can be checked is that the indices and conclusions are right
on the nearest available objects.

* **The 12-stage order-9 tableau over `F_{139²}`** (`realization/checks/order9/tableau_F139sq.txt`,
  `F_139[r]/(r² + 5)`, the counterexample of the remark after thm:nine). Exact arithmetic in a
  throwaway Python script [X]. Positive control: all 511 word conditions `b w 𝟙 = ⟨w(J, t) 1⟩`,
  `|w| ≤ 8` (the caterpillar conditions through order 9) hold; all order-10 word conditions fail.
  Then, at the indices of the Lean statements: `b μ̂₁ = 0` (`nine_D1`); `dim F_1..5 = 0, 1, 2, 3, 5`
  and `dim F̂_1..4 = 0, 1, 2, 3` (`nine_dims`, `six_finrank`); `c₄ = c₅ = ξ = 1 + r ≠ 0` (indices
  3, 4); `c₈ = c₉ = ξ' = r ≠ 1` (indices 7, 8 = `n - 5`, `n - 4`); `dim E₃ = 6`; the columns of `E₃`
  vanishing on stages 1–5 form a line, with polynomial proportional to `(ϑ²)'` and `x₆ ≠ 0`
  (index 5); the rows of `Ê₃` vanishing on stages 8–12 form a line, with row polynomial
  proportional to `(σ²)'` and `v₇ ≠ 0` (index 6); `a₇₆ ≠ 0` and `c₆ = c₇` (indices 5, 6), so the
  case `c₆ = c₇` holds; with `x`, `v` scaled to the polynomials `g`, `ω`,
  `v A² x = 0 = -⟨σ² ϑ²⟩` (eq:square, `nine_square`); `v (C - z I)` is supported on stages 1–5;
  both quartics of `nine_orth_c67` are orthogonal to `ℙ₂` for `t (1 - t)`; `ξ = 1 + ξ'`; and
  `X = ξ'² = -5` satisfies both quadratics `168X² - 49X + 3 = 0`, `231X² - 68X + 1 = 0` modulo 139
  (`4448 = 2⁵ · 139`). So every conclusion of `NineSetup`, `nine_square`, `end_*` and
  `nine_orth_c67` holds at the stated indices in this tableau, and the argument fails only at the
  last step, as the TeX says. (The Lean statements assume `CharZero`, so this is a check of the
  indices and formulas, not an instance of the theorems.) The case `a₇₆ = 0` does not occur here.
* **Khashin's (9, 13) method** (`data/khashin13_order9_refined_S1.txt`, 150-digit mpmath) for
  `end_opening`, `end_exists_row`, `end_row_poly` at `n = 13` [N]. Order-9 caterpillar residuals
  `≤ 1.1e-151`; `|b μ̂₁| = 2.8e-152` (`D(1)`); `dim F̂_1..4 = 0, 1, 2, 3` (kept singular values
  `≥ 3.7e-3`, dropped `≤ 9.2e-152`), so the hypotheses of the `end_*` lemmas hold (given that 13
  stages are minimal for order 9 [Q: thm:nine and Zhang]). Then `c` at indices 8, 9 (TeX stages 9,
  10 = `n - 4`, `n - 3`) agree to `1.9e-152`; the rows of `Ê₃` vanishing on the last five stages
  form a line; its row polynomial is `λ (σ²)'` with `ξ' = c₁₀` up to `3.1e-151`, `λ ≈ -0.166`.
* **No exact methods.** The repository has 11-stage order-8 and 13-stage order-9 methods only in
  floating point (`search/solutions/s13_p9_*`; the 11-stage order-8 Cooper–Verner method has entries
  in `Q(√21)`, checked exactly in round 3). So the bounds of `classical_eight` / `classical_nine` are
  not shown to be attained in Lean.
* **`lean/RKShort_Examples/Round4.lean`** (not imported by the library root) compiles [P]:
  `eight_from_halves` (a minimal 10-stage tableau of order 8 gives `False` from `eight_dims`,
  `eight_half` for it and its reflection, `orthTo_wt01_comp`, `orthTo_smul_iff`, `order8_closing`),
  `nine_from_cases` (a minimal 12-stage tableau of order 9 gives `False` from `nine_setup`,
  `nine_orth_*`, `order9_case_*`), and applications of `classical_eight` over `ℚ`,
  `classical_nine` over `ℂ`, `HasOrder.eight/nine` over `ℂ` and `IsMinimal.fourteen` over `ℂ`.
  Axioms: `[propext, Classical.choice, Quot.sound]` for each.

## 4. Remarks (notes only; nothing to fix for correctness)

* **R1** (`EndOpening.lean`): `finrank_refl_F` assumes `CharZero`, `finrank_refl_E` does not; this
  follows the hypotheses of `map_Fhat_refl` / `map_Ehat_refl` and is harmless.
* **R2** (`NineSetup.lean`): `NineSetup` is stated for any `n` but its supports are hard-coded for
  `n = 12` (`SupportedOn x 6 12`); for `n > 12` it would also force `x` to vanish beyond stage 12.
  Only used with `n = 12` (`nine_setup` assumes `hn : n = 12`). The docstring says so.
* **R3** (`NineSetup.lean`): `HasOrder.nine_square` (eq:square) is not used by the proof of
  `thm:nine` (`Nine.lean` goes through Step 3 for every field), so it is a formalized TeX display
  rather than a step of the Lean proof. Its docstring mentions `v A² x = 0` (TeX 874–876), which is
  proved inside `nine_setup`'s proof (the local `hAA`, before `ninea_comm_entry` gives the case
  split) but not stated publicly. Fine as is.
* The lemma `nine_half_*` take `hdim` and `hT` separately although `nine_dims` derives `hdim` from
  `hT` at `n = 12`; this only makes the half lemmas reusable. No unused hypotheses were flagged by
  the linter in the six files.
