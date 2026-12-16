# Independent check, round 5: statement fidelity and non-vacuity

Date 2026-12-16. Checker: a fresh agent that wrote none of the code. TeX: working-tree
`writeup/proof/short_proofs.tex`, lines 950–1066 (thm:ten, Section 7 below) and 1076–1325 (thm:general, lem:typezero, thm:higher, the three
situations and facts (a)–(d), lem:onestep, lem:two, the count), with 300–545 (generalized tableaux,
lem:min, cor:common-eigenvectors, eq:pair, lem:sep, lem:growth, lem:end), 582–626 (reflection),
627–946 (prefix, opening, differentiation, six, surplus). The Lean code was read before the
blueprints. Labels: [P] checked by the Lean compiler; [X] exact computation (Python `fractions`);
[N] numerical (double precision); [J] judgment by reading.

Files checked: `lean/RKShort/{Situation,SitTr,SitMin,SitNoEig,SitEig,OneStep,Two,TwoAlg,TypeZero,
General,Higher}.lean`, and (added at the supervisor's request) `lean/RKShort/{TenDefs,TenSetup,Ten}.lean`,
`lean/RKShort/Algebra/{TenExceptional,TenGeneric}.lean`. SitEig, OneStep, Two, TypeZero, General and Higher were first read with `sorry` bodies
(General, Higher and TypeZero also with stand-ins for the other parts' statements); their public
statements were compared again in the final versions, in which the bodies are filled in and the
stand-ins are gone. No public statement changed between the readings.

## Verdicts

| file | verdict |
|---|---|
| `Situation.lean` | OK with remark (R1) |
| `SitTr.lean` | OK |
| `SitMin.lean` | OK |
| `SitNoEig.lean` | OK with remark (R2) |
| `SitEig.lean` | OK with remarks (R2, R3) |
| `OneStep.lean` | OK (stronger than the TeX, see 3.1) |
| `Two.lean` | OK |
| `TypeZero.lean` | OK with remark (R2) |
| `General.lean` | OK |
| `Higher.lean` | OK (count ranges wider than the TeX's, see 3.5) |
| `TwoAlg.lean` | OK (scalar helpers of lem:two, split off `Two.lean`) |
| `TenDefs.lean` | OK |
| `Algebra/TenExceptional.lean` | OK |
| `Algebra/TenGeneric.lean` | OK (stronger than the TeX: any field of characteristic 0) |
| `TenSetup.lean` | OK |
| `Ten.lean` | OK |

No statement problem found. No gap or error found in the TeX proofs of 950–1066 and 1076–1325 [J];
the arguments were followed line by line, including all index ranges (Sections 4 and 7). One
wording remark on TeX 1036 (Section 7.4).

Build: see Section 8.

## 1. `Situation.lean`: `structure Sit` against TeX 1151–1179

Conventions: indices are 0-based; the relevant stages are the indices `i ≥ s0`; a row on the
relevant stages is a row vanishing before `s0`; a product `uA` on the relevant stages is
`restrFrom s0 (u ᵥ* A)`. For `s0 = 1` this is the TeX's "functionals on `H`, represented with first
entry zero" (TeX 1166–1167, 630–633); for `s0 = 0` (situation (iii)) all stages are relevant. [J]

Field by field [J]:

* `strictLower`, `F_mono`, `A_mem`, `D_mem`: TeX 1160 (`A F_k + D F_k ⊆ F_{k+1}`). True for every
  `k` in all three situations (in (i) from the definition of `F_ℓ`; in (ii), (iii) by transposing
  `F̂_k A, F̂_k C ⊆ F̂_{k+1}`).
* `resid` (`j ≥ 1`) and `delta`: eq:resid exactly, with `(j+1)` as a field element.
* `F_irrel`: "the columns in `F_k` vanish at stage 1" (TeX 1166) in (i), (ii); vacuous for
  `s0 = 0`. In (ii) this is true because the rows of `F̂_k` have last entry zero when `c_n = 1`
  (the last column of `A` is zero, `C` keeps the last entry, and `(b μ̂_j)_n = -b_n (1 - c_n^j)/j = 0`).
* `col_eig` = fact (a), with `k + 1 ≤ p` for `k ≤ p - 1`. Same hypotheses as the TeX.
* `row_eig` = fact (b). "`u` orthogonal to `F_2`, `uA = 0`, `uD = λu`" with the products taken on
  the relevant stages; the TeX's (b) has no bound on `p` and none is in the field. (R1: the
  `restrFrom` on `u ᵥ* diagonal d` is redundant, since `u` vanishes before `s0` and `D` is
  diagonal; harmless.)
* `pow_notMem` = fact (c). The TeX's "the zero column does not have the polynomial `t^l` in `E_k`"
  is equivalent to `D^l z ∉ F_k`: `D^l z` is the image of the word `C^l` (in (ii), (iii): of the
  row `b(I - C)^l`, polynomial `(1-t)^l ↦ t^l`), and two expressions for the same column differ by
  an element of `F_k`. Range `l ≤ k ≤ p - 1` as in the TeX.
* `annih` = fact (d): `3 ≤ dim relAnn s0 F_{k+1}` for `5 ≤ k ≤ p - 5`; the TeX's "rows orthogonal to
  `F_{k+1}`" are the rows on the relevant stages. Same range.
* `growth` = `lem:growth` in the situation, `F_k ≠ F_{k+1}` for `1 ≤ k ≤ p - 2` (TeX 476, 1203).

No field is stronger than what the TeX proves in its situation: the three constructors prove every
field (Section 2), with no extra hypothesis beyond the TeX's. No field is too weak: `lem:two` and the
in-coordinates `lem:typezero` are proved from the fields alone (`Sit.two`, `Sit.typezero`, plus
`δ₁ ≠ 0` for the latter). The TeX facts that are not fields (the columns `w(A,D)z` span `K^n`; `δ`
spans `F_1` in (ii), (iii); `d_1 = 0`, `z_1 ≠ 0` in (i), (ii)) are used only inside the proofs of
(b) or are derived (`two_z_irrel` derives `d_1 z_1 = 0` from `δ ∈ F_1` and `F_irrel`). Every field
is used by at least one of OneStep, Two, TypeZero (grep). [J]

## 2. Constructors

* `IsMinimal.exists_sit` (SitMin): `A = T.A`, `d = T.c` (`D = C`), `z = η`, `F_k = T.F k`,
  `s0 = 1`, `p` the order. This is situation (i) (TeX 1153–1154). [J]
* `trA = Aᵀ.submatrix rev rev`, entry `(i, j)` = `A (rev j) (rev i)` = `(Π Aᵀ Π)_{ij}`;
  `trD = 1 - c ∘ rev` = diagonal of `Π (I - C) Π`; `trZ = b ∘ rev` = `Π bᵀ`;
  `trF k = (F̂_k).map reflVec` with `reflVec v = v ∘ rev` = `Π vᵀ` (`refl_vec_apply`);
  `trRow a = reflVec (C^a η)` = the rows of fact (d) in (ii), (iii). All as in TeX 1098–1100. [J]
* `IsMinimal.exists_sit_noEig` (SitNoEig): the data above with `s0 = 0`, plus
  `dim F_k = dim F̂_k`. Situation (iii) (TeX 1158). [J]
* `IsMinimal.exists_moved` (SitEig): a minimal `T'` with the same `n`, `p`, `dim F̂_k`, the same
  truth value of `b μ̂₁ = 0`, `A' e_n = 0`, `c'_n = 1`. This is the first half of TeX 1156–1157
  ("a generalized tableau with the same `n` and the same dimensions, and still `b μ̂₁ ≠ 0`"). [J]
* `IsMinimal.exists_sit_last` (SitEig): for a minimal tableau with `c_n = 1`, the transposed and
  reversed data with `s0 = 1`. Second half of TeX 1157. [J]
* `IsMinimal.exists_sit_eig`: the composition; it exposes only `p`, `s0 = 1` and
  `dim F_k = dim F̂_k`, which is all `higher_Fhat` uses. [J]

Remarks:

* (R2) `hb : b μ̂₁ ≠ 0` is unused in `exists_sit_noEig` and `exists_sit_eig` (documented, kept as a
  transcription of the TeX's situations). In `IsMinimal.typezero` it is passed only to
  `exists_sit_noEig`, so it is unused there too; for a minimal tableau it follows from `hker` by
  `lem:end`(a) (if `b μ̂₁ = 0`, then `e_n ∈ ker A ∩ ker(I - C)`). Not a problem: the statement is the
  TeX's.
* (R3) In `exists_moved` the conclusion `A' e_n = 0`, and in `exists_sit_last` the hypothesis
  `hA : A e_n = 0`, hold for every strictly lower triangular `A` (its last column is zero; TeX 516
  says the same). Harmless.

## 3. Public theorems

### 3.1 `Sit.onestep` (TeX 1183–1197)

`∀ k, 2 ≤ k → k + 1 ≤ p → dim F_{k+1} = dim F_k + 1 →` `RestrictsIso s0 (dim F_k) F_k ∧`
`RestrictsIso s0 (dim F_k + 1) F_{k+1} ∧ s0 + dim F_k + 1 ≤ n`. `RestrictsIso s0 m V` (every
assignment at the indices `s0 ≤ i < s0 + m` is attained by exactly one column of `V`) together with
the index bound is "restricts isomorphically to the first `m` relevant stages". **Stronger than the
TeX**: the TeX's `F_k ≠ 0` is dropped and `k ≤ p - 2` is widened to `k ≤ p - 1`. Both changes are
correct [J]: the TeX proof uses fact (a) only for `y ∈ F_k` (needs `k ≤ p - 1`), and fact (b) through
`F_2 ⊆ F_k`; for `F_k = 0` the TeX's `W` argument still shows that no relevant stage precedes the
pivot of `F_{k+1}`. The compiled proof confirms it [P].

### 3.2 `Sit.two` (TeX 1199–1316)

`∀ k, 5 ≤ k → k + 5 ≤ p → dim F_k + 2 ≤ dim F_{k+1}`, `[CharZero K]`, for any `Sit`. Exactly
lem:two, in each situation. Step 5 uses the two test polynomials `t²(t-ξ)²` and `t³(t-ξ)²` instead of
the weighted-pairing argument; the TeX's `Q ∈ ℙ₁` is the same pair of conditions. [J]

### 3.3 `Sit.typezero`, `IsMinimal.typezero` (TeX 1094–1126)

`IsMinimal.typezero`: minimal, `p ≥ 9`, `b μ̂₁ ≠ 0`, `hker` (no `x ≠ 0` with `Ax = 0`, `Cx = x`),
conclusion `5 ≤ dim F̂_4`. Exactly lem:typezero (the TeX works with a minimal generalized tableau
throughout, TeX 335). `Sit.typezero` is the proof in the coordinates of the TeX proof, for any `Sit`
with `s0 = 0`, `p ≥ 9` and `δ₁ ≠ 0` (index 0). `δ₁ ≠ 0` replaces part (a) for `r = 1`; for the
`Sit` of situation (iii) it holds, since `δ₁ = -(1 - c_n) b_n`, `b_n ≠ 0` and `c_n ≠ 1` by `hker`.
Indices: TeX stage `i` = index `i - 1`. [J]

### 3.4 `thm:general` (TeX 1080–1092)

`IsMinimal.general`: minimal, `p ≥ 11` → `(3p+1)/2 ≤ n`; `(3p+1)/2` (natural division) is
`⌈3p/2⌉` for every `p` [J]. `HasOrder.general` (any generalized tableau of order `p`, through
`exists_isMinimal`) and `classical_general` (strictly lower triangular `M`, weights `b`,
`RK.MCaterpillarOrder M b p`, any field of characteristic 0) state the theorem for methods; the TeX
says it derives the bound from the caterpillar conditions, which is what `MCaterpillarOrder` is.
Equivalent. [J]

### 3.5 `thm:higher` and the count (TeX 1132–1134, 1307–1321)

* `higher_even`: `p = 2q ≥ 12 → 5q ≤ n + 11`; `higher_odd`: `p = 2q + 1 ≥ 11 → 5q ≤ n + 8`. These
  are `n ≥ 5q - 11` and `n ≥ 5q - 8` (the left sides are positive, so no truncation issue). The
  `HasOrder` and `classical_*` versions are as for thm:general. Equivalent. [J]
* `higher_F`, `higher_Fhat` (`dim ≥ 2k - 5`) and `higher_Fhat_noEig` (`dim F̂_k ≥ 2k - 4` under
  `b μ̂₁ ≠ 0` and `hker`), written `2k ≤ dim + 5` resp. `+ 4`, for `5 ≤ k ≤ p - 4`. The TeX states
  them for `5 ≤ k ≤ q`; `q ≤ p - 4` for `p ≥ 11`, so the Lean range contains the TeX's. The wider
  range is true: `lem:two` is needed up to `k - 1 ≤ p - 5`, and the base case `k = 5` needs `p ≥ 9`.
  Stronger, correct. [J]
* The case split of `higher_Fhat` (reflection if `b μ̂₁ = 0`; situation (ii) if an eigenvector
  exists; (iii) otherwise) and of `higher_odd` (eigenvector or not, with `lem:end`) is the TeX's.

### 3.6 Coverage of TeX 1076–1325

thm:general ✓ (`general` ×3); lem:typezero ✓; thm:higher ✓ (`higher_even/odd` ×3); the three
situations and facts (a)–(d) ✓ (`Sit` + `exists_sit`, `exists_sit_eig`, `exists_sit_noEig`);
lem:onestep ✓; lem:two ✓; the count ✓ (`higher_F`, `higher_Fhat`, `higher_Fhat_noEig`). Not
formalized, none of them targets: tab:higher (values; I checked all 20 entries against
`⌈3p/2⌉`, `5q - 11`, `5q - 8` [X, by hand]); the example after lem:onestep (TeX 1198, which is
`lem:prefix`); the final remark (TeX 1323–1325: `dim F_6 ≥ 7` at order 10 follows from `Sit.two` with
`k = 5` and `cor:surplus`; the finite-field tableaux it mentions are outside characteristic 0); the
claim that `δ` spans `F_1` in (ii), (iii) (not used).

## 4. The TeX proofs (no gaps found)

Read in full [J]: situation (ii)'s change of coordinates (`T` lower triangular with `T e_j = x`,
commutes with `C` because `x` is supported on stages with node 1; `b μ̂₁ T` is the new `b μ̂₁`;
moving stage `j` to the end keeps `A` strictly lower triangular because its column `j` is zero and
its row `j` lives on earlier columns); facts (a)–(d) in each situation; lem:onestep; lem:two
Steps 1–5 (index ranges: Step 1 needs `l + 1 ≤ k`; eq:quad at `j = 3, 4, 5` needs `k ≥ 5`;
`r_4 P(D)z = λ P'(ξ)` needs `P ∈ t²ℙ_{k-1}`; the test polynomials `t²(t - ξ)² Q`, `Q ∈ ℙ₁`, need
`deg ≤ k`, i.e. `k ≥ 5`; lem:differentiation needs `t²ℙ₂`); lem:typezero (a)–(f) (in (e), `a₀ ≠ 0`
follows from (c) and eq:two with `θ = 0`, `d ≠ 0`, as in Step 4 of lem:opening); the count and both
parities of thm:general and thm:higher. The blueprints' remarks (`F_k ≠ 0` not needed in
lem:onestep; fact (b) in (iii) needs only `F_1`; `b μ̂₁ ≠ 0` implied in lem:typezero) agree with mine.

Observation [N], not a gap: situation (ii) (a minimal tableau with `b μ̂₁ ≠ 0` and an `x ≠ 0` with
`Ax = 0`, `Cx = x`) may be rare or empty at low order. Least-squares solutions of the caterpillar
conditions for classical 6-stage order-5 tableaux with `c_6 = 1` (5 of 5 converged starts) and for
7-stage order-6 tableaux with `c_7 = 1` (1 converged start) all satisfied `D(1)` to rounding. This
says nothing about the orders where thm:higher is used, and the TeX treats the case correctly
whether or not it occurs.

## 5. Non-vacuity: `lean/RKShort_Examples/Round5.lean`

Not imported by the library root. Over ℚ [P]:

* `eul` (explicit Euler): minimal of order 1, `b μ̂₁ ≠ 0`, `hker`; `exists_sit` and
  `exists_sit_noEig` give `Sit`s (`eul_sit_i`, `eul_sit_iii`).
* `rkf` (Fehlberg's 6-stage fifth-order formula, RKF45; `c = (0, 1/4, 3/8, 12/13, 1, 1/2)`):
  `HasOrder 5` by direct computation of the 31 word columns; minimal by the order-5 bound
  (`stages_567`); `b μ̂₁ ≠ 0` (last entry `-1/55`); `hker` (only stage 5 has node 1, and
  `a₆₅ = -11/40 ≠ 0`). So the hypotheses of lem:typezero other than `p ≥ 9` hold for a genuinely
  minimal tableau. `rkf_sit_i`: a `Sit` with `p = 5`, `s0 = 1`, and `F_2 ≠ F_3` from its `growth`.
  `rkf_sit_iii`: a `Sit` with `p = 5`, `s0 = 0`, `δ₁ ≠ 0` (`rkf_delta`, `δ₁ = -1/55`) and
  `dim F_k = dim F̂_k`: every hypothesis of `Sit.typezero` except `p ≥ 9`.
* `heun` (Heun's method): minimal of order 2 (`n = 1` is excluded directly: `c₁ η₁ = 0` contradicts
  `b C η = 1/2`), `c₂ = 1`; `exists_sit_last` and `exists_moved` (with `x = e₂`) apply
  (`heun_sit_last`, `heun_moved`). Heun satisfies `D(1)`.
* `ex3` (a non-minimal 3-stage method of order 2, `c = (0, 1/2, 1)`, `b = (1/6, 2/3, 1/6)`):
  `b μ̂₁ ≠ 0` and `x = e₃` with `Ax = 0`, `Cx = x`: the hypotheses of `exists_sit_eig` other than
  minimality hold together. I found no minimal example (see the observation in Section 4).

The theorems with `p ≥ 9` or `p ≥ 11` cannot be instantiated cheaply (no minimal tableau of such an
order is available exactly in Lean); their hypotheses other than the order were shown satisfiable
above.

## 6. Notes (no action needed)

* (R1) `row_eig`: `restrFrom s0` on `u ᵥ* diagonal d` is redundant.
* (R2) `hb` unused in `exists_sit_noEig`, `exists_sit_eig`, and effectively in `IsMinimal.typezero`.
* (R3) `A e_n = 0` automatic in `exists_moved` / `exists_sit_last`.
* `resid_mem_trF` has an unused `_hj` (documented).
* `Two.lean` replaces the weighted-pairing step by two explicit test polynomials (documented in its
  module docstring); `OneStep.lean` replaces pivots by a maximal-index argument (documented).

## 7. thm:ten (TeX 950–1066)

### 7.1 Definitions (`TenDefs.lean`)

`tenSigma ξ' = (1 - t)(t - ξ')` = σ (TeX 962); `tenTheta ξ = t(t - ξ)` = ϑ (TeX 961);
`tenN = ⟨σ² ϑ²⟩`, `tenE = ⟨σ² J(ϑ²)⟩` (TeX 966); `tenM = (t - α)(t - β)(t - ξ)(t - ξ')` (TeX 1012).
All literal [J]. Independent sympy check [X]: the closed forms `tenN_eq`, `tenE_eq` agree with the
integrals, and for `ξ = 1 + ξ'`, `N = (21q² - 6q + 1)/630`, `E = (10q² - 5q + 1)/1800`, `q = ξ'²`
(TeX 1059).

### 7.2 Closing statements

* `TenGenericStatement` (over ℝ): `OrthTo wt01 2 (M (t - (1+ξ')/2))`, `OrthTo wt01 2 (M (t - ξ/2))`,
  `(β - α) N = 2E`, `ξ ≠ 1 + ξ'` ⊢ False. This is eq:quintics (TeX 1023–1025: "orthogonal to `ℙ₂` for
  the weight `t(1-t)`", which is `OrthTo wt01 2`), eq:ba (TeX 1032) and the case hypothesis of Step 5.
  I rederived eq:quintics from Step 3: `(σ²)' = 2σσ'`, `σ' = 1 + ξ' - 2t`, `σϑ = t(1-t)(t-ξ)(t-ξ')`,
  so `(t-α)(t-β)(σ²)'ϑ = -4 t(1-t) M (t - (1+ξ')/2)`; the reflected relation gives `(t - ξ/2)` the
  same way. Faithful [J].
* `TenExceptionalStatement`: the first quintic with `ξ = 1 + ξ'` and eq:ba ⊢ False. When
  `ξ = 1 + ξ'` the two quintics coincide, so one hypothesis is the TeX's. Faithful [J].
* Both are proved; `ten_generic` goes through `tenG_generic_charZero`, the same statement over any
  field of characteristic 0 (a Nullstellensatz certificate replaces the Galois argument; the order
  of ℝ and the positivity of `N`, `E` are not used). Stronger than the TeX, and consistent with it:
  numerically, `(β - α)N - 2E` is nonzero (smallest absolute value `1.6·10⁻⁵`, against `E ≈ 10⁻⁴`)
  for all 24 assignments of the four interior six-point Lobatto nodes to `α, β, ξ, ξ'` [N].
* Non-vacuity of the closing statements [N]: without eq:ba the hypotheses can hold. In the generic
  case the Lobatto nodes satisfy both quintic conditions (`M = π₄`). In the exceptional case, with
  `q₀ ≈ 0.15166` the real root of `126q³ - 138q² + 51q - 5`, `m = √q₀`, the first and third of the
  TeX's equations give `r ≈ -0.6433`, `s ≈ 0.1224`, the second holds to `10⁻¹⁷`, `s² - 4r > 0`, and the
  resulting real `α, β` make the quintic orthogonal to `ℙ₂` to `10⁻¹⁹`. So in both cases eq:ba is
  what gives the contradiction. The numbers in TeX 1063–1066 (`9q - 1 ≥ 0.35`, `-0.57 ≤ D < 0`,
  `r < -0.61`, `0 < R < 0.83`, `-0.34` bound, `D(1/9) = -10/27 ≠ 0`, `m = 0` case `4/3 ≠ 49/25`)
  agree with my computation at the root [N]/[X].

### 7.3 Steps 1–4 (`TenSetup.lean`), over any field of characteristic 0

Indices: TeX stage `i` = index `i - 1`: `ξ = c₄ = T.c 3`, `c₅ = T.c 4`, `ξ' = c₁₀ = T.c 9`,
`c₁₁ = T.c 10`, `c₆..c₉ = T.c 5..8`, `a₇₆ = T.A 6 5`, `x₆ = x 5`; `SupportedOn x 6 14` (stages
6–14), `SupportedOn v 1 9`, `V` on 1–7, `X` on 8–14. All as in TeX 960–1016 and fig:ten [J].

* `ten_D1`, `ten_dims`: the equality case of eq:fourteen (TeX 956–958): `D(1)`,
  `dim F_j = dim F̂_j = j - 1` for `1 ≤ j ≤ 4`. Faithful.
* `TenSetup` / `ten_setup` (Step 1): `c₄ = c₅ = ξ ≠ 0`, `c₁₀ = c₁₁ = ξ' ≠ 1`, `x ∈ E₃` nonzero on
  stages 6–14 with polynomial `(ϑ²)'`, `v ∈ Ê₃` nonzero on stages 1–9 with row polynomial `(σ²)'`.
  Faithful. `ten_vA2x` (`vA²x = -N`), `ten_vA3x` (`vA³x = -E`): TeX 1010, 1030.
* `ten_noshort`, `ten_noshort_col` (eq:noshort and its reflection), `ten_path` (the single path),
  `ten_c67`, `ten_c89` (Step 2, under `E ≠ 0`), `ten_V_supp`, `ten_X_supp`: faithful. The `E ≠ 0`
  hypothesis is the TeX's (over ℝ it is `E > 0`, TeX 964–967); `ten_c89` needs
  `E(1 - ξ', 1 - ξ) = E(ξ, ξ')` (`tenA_tenE_refl`), which the TeX leaves implicit ("by reflection").
* `ten_quintic_half`, `ten_quintics` (Step 3), `ten_ba` (Step 4): eq:quintics and eq:ba exactly.
* `ten_steps`: Steps 1–4 combined, with `E ≠ 0` as hypothesis of the conclusion part.

### 7.4 The TeX proof (no gaps)

Checked [J]: equality in eq:fourteen forces `D(1)`, `dim F̂_4 = 3` and (through the reflection)
`dim F_4 = 3`; Step 1 (`3 + 3 + 3 = 9`); Step 2 (`vA`, `v(C - c₉)` have independent row polynomials
`-σ²`, `(t - c₉)(σ²)'` because `ξ' ≠ 1`; `V₀(CA - AC - A²)x = 0` needs `4 + 5 ≤ 9`; the only path
`9 → 8 → 7 → 6`; `vA³x = ⟨(σ²)' J²ϑ²⟩ = -E` by parts, since `σ(1) = 0` and `J²ϑ²(0) = 0`); Step 3
(`V(C - α)` on stages 1–5, cor:five-stage-orthogonality with `5 + 4 = 9`); Step 4 (`[t, J²] = 2J³`,
disjoint supports, `(β - α)(-N) = -2E`); Step 5 (Galois argument: transitivity suffices, `α ≠ β`
since `π₄` has distinct roots); Step 6. Remark on TeX 1036 (wording; also in `tenG_blueprint.md`):
"`M` is orthogonal to `ℙ₂`, hence `tM` is too" needs the second quintic as well,
`tM = M(t - ξ/2) + (ξ/2)M`; both are at hand, so this is not a gap. The blueprints' other remarks
(`E` of the reflection; `m ≠ 0` used in `Dr = 9q - 1`) agree with mine.

### 7.5 Public theorems and coverage

* `IsMinimal.ten` (minimal, order 10, over ℝ ⊢ `15 ≤ n`), `HasOrder.ten`, `classical_ten`
  (`MCaterpillarOrder M b 10` over ℝ ⊢ `15 ≤ s`): thm:ten exactly, "for `K = ℝ`" (TeX 954).
* Covered: thm:ten, the equality case, Steps 1–6, eq:noshort, eq:quintics, eq:ba, eq:disc (inside
  `tenX_core`), `N, E > 0` (`tenN_pos`, `tenE_pos`, by sums of squares instead of the integrand
  argument). Not formalized, not targets: the two remarks (TeX 1068–1074: tableaux over finite fields;
  `n ≥ p + 4` for `p ≥ 9`, which follows from `classical_nine`, eq:fourteen and `classical_general`
  but is not stated as one Lean theorem), and fig:ten.
* Non-vacuity in Lean: none cheap (no minimal order-10 tableau is available exactly in Lean; the
  statements' hypotheses are those of thm:ten). See 7.2 for the closing statements [N].

## 8. Build and axioms

Final sync (local files of 23:41, 2026-12-16; md5 of every `RKShort` file and `RKShort.lean` equal in
the checker copy): `lake build RKShort` EXIT=0 [P]. No `sorry`, `axiom`, `native_decide`,
`implemented_by`, `unsafe`, `skipKernelTC` in the files checked (grep). `#print axioms` for 49
public theorems (all those named in Sections 2, 3 and 7, including `ten_generic`,
`tenG_generic_charZero`, `ten_exceptional`, `tenN_pos`, `tenE_pos`, the `ten_*` steps): each
`[propext, Classical.choice, Quot.sound]` [P]. `RKShort_Examples/Round5.lean` compiles (EXIT=0); all
16 `#print axioms` in it give `[propext, Classical.choice, Quot.sound]` [P].
