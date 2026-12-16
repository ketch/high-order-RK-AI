# Blueprint, part tenG: `thm:ten` Step 5, the generic case (TeX 1034–1050)

File: `lean/RKShort/Algebra/TenGeneric.lean` (imports `RKShort.Algebra.TenExceptional` for `tenN_eq`,
`tenE_eq`; nothing from Galois theory). Helper prefix `tenG_`. Target: `ten_generic : TenGenericStatement`.

## Chosen route

The TeX route through Lobatto nodes is kept up to `M = pi4`. The Galois argument of TeX 1040–1050 is
replaced by a polynomial identity (a Nullstellensatz certificate) checked by `linear_combination`.

1. `tenG_orth_of_two` (TeX 1034–1036): `f (t - a) - f (t - b) = (b - a) f`, so two of them `⟂ ℙ_k` and
   `a ≠ b` give `f ⟂ ℙ_k`. Applied with `a = (1 + ξ')/2`, `b = ξ/2` (`a ≠ b` ⇔ `ξ ≠ 1 + ξ'`): `M ⟂ ℙ₂`.
2. `tenG_orth_succ` (TeX 1036–1037): `t f = f (t - c) + c f`, so `f, f (t - c) ⟂ ℙ_k` give `f ⟂ ℙ_{k+1}`:
   `M ⟂ ℙ₃`.
3. `tenG_M_eq_pi4` (TeX 1037–1039): `tenM` is a monic quartic (`alg_quartic_roots_q`); the four equations
   `⟨t(1-t) M tʲ⟩ = 0`, `j = 0..3` (`alg_ang_q`) fix its coefficients, which are those of `pi4`
   (`alg_pi4_q`). Proof: linear combinations as in `pi3_unique`.
4. `tenG_vieta`: compare coefficients of `alg_q` in `M = pi4`:
   `e₁ = 2, e₂ = 4/3, e₃ = 1/3, e₄ = 1/42` (eᵢ elementary symmetric in `α, β, ξ, ξ'`).
5. `tenG_cert`: Vieta + eq:ba with `N = (…)/1260`, `E = (…)/12600` (`tenN_eq`, `tenE_eq`) give `1 = 0`:
   * `G₁ = e₁ - 2`, `G₂ = h₂(β,ξ,ξ') - 2h₁ + 4/3`, `G₃ = h₃(ξ,ξ') - 2h₂ + (4/3)h₁ - 1/3`,
     `G₄ = pi4(ξ') = ξ'⁴ - 2ξ'³ + (4/3)ξ'² - (1/3)ξ' + 1/42` (the lex Gröbner basis, `α > β > ξ > ξ'`, of the Vieta ideal; `hₖ` = complete
     homogeneous symmetric polynomial; these are the divided differences of `pi4`). Each is
     `linear_combination` of the Vieta relations with cofactors (`G₁ = v₁`, `G₂ = h₁v₁ - v₂`, `G₃ = h₂v₁ - h₁v₂ + v₃`, `G₄ = ξ'³v₁ - ξ'²v₂ + ξ'v₃ - v₄`, with `vᵢ` = `eᵢ - cᵢ`).
   * `f = (β - α) N - 2E`; `g` = inverse of `f` in `ℚ[α,β,ξ,ξ']/(G)` (24 terms, monomials
     `β^{≤1} ξ^{≤2} ξ'^{≤3}`, denominators dividing `79062824394313511 = 37·43·251·563·4793·73369`);
     `q₁…q₄` = quotients of `f g - 1` by `G` (30–60 terms, degree ≤ 10).
   * `linear_combination g * hba - q₁ * G₁ - … - q₄ * G₄` proves `(1 : K) = 0`.
6. `tenG_generic_charZero`: steps 1–5 over any field of characteristic 0; `ten_generic` is its case `K = ℝ`.

### Why this route

* [X] (sympy, exact): `f g - 1 = ∑ qᵢ Gᵢ` with remainder 0; the Gᵢ are the Vieta relations combined as
  stated. The determinant of multiplication by `f` on the 24-dimensional algebra (= product of `f` over
  the 24 orderings of the roots of `pi4`) is
  `-4089987030255748696200839 / (≈ 2.6·10¹²²)`, nonzero, consistent with the TeX.
* [N] the smallest `|f|` over the 24 orderings is `1.575·10⁻⁵` (ordering `α, β, ξ, ξ' = r₁, r₄, r₃, r₂`,
  `r₁ < … < r₄`), consistent with the supervisor's `1.6·10⁻⁵`.
* Cost: the whole file `TenGeneric.lean` (including `tenG_cert`) compiles in about 10 s wall time on the
  workstation with the default `maxHeartbeats`.
* The Galois route would need: the splitting field as a subfield of `ℝ` (or an embedding), transitivity
  of the Galois group on roots of an irreducible polynomial, Eisenstein for the reciprocal, and
  `τ` commuting with the closed forms of `N`, `E`. Each piece is available in Mathlib in some form, but
  the assembly is long. The interval route needs root boxes of width ≈ 10⁻⁸ and 12–24 box estimates of
  a degree-5 polynomial in 4 variables. The certificate is one `ring` check.
* Side result [P]: Step 5 holds over every field of characteristic 0 (no positivity of `N`,
  `E` and no order are used), so `tenN_pos`, `tenE_pos` are not needed by this part.

### Generator

`lean/notes/short/tenG_certificate.py` (standard library + sympy, exact rationals) recomputes `G`, `g`,
`q₁…q₄`, checks that `G` is the lex Gröbner basis of the Vieta ideal, that each `Gᵢ` is the stated
combination of `v₁…v₄`, and that `1 = g f - ∑ qᵢ Gᵢ` holds exactly; it prints the norm of `f`.
With `--lean` it prints the final `linear_combination` of `tenG_cert` as it appears in the Lean file.

## Status (phase 2, 2026-12-16)

All statements proved, no `sorry`. `#print axioms` for `ten_generic`, `tenG_generic_charZero`,
`tenG_cert`: `[propext, Classical.choice, Quot.sound]` (built against tenX's `TenExceptional.lean` with
`tenN_eq`, `tenE_eq` proved).

## Public statements

* `ten_generic : TenGenericStatement` (frozen, `TenDefs.lean`).
* Helpers (all `tenG_`): `tenG_orth_of_two`, `tenG_orth_succ`, `tenG_M_eq_pi4`, `tenG_vieta`,
  `tenG_cert`, `tenG_generic_charZero`.

## Gaps in the TeX

* TeX 1036 (wording, not a gap in the mathematics): "So `M` is orthogonal to `ℙ₂`, hence `tM` is too".
  `tM ⟂ ℙ₂` does not follow from `M ⟂ ℙ₂` alone; it follows from `M ⟂ ℙ₂` together with
  `M(t - ξ/2) ⟂ ℙ₂` (eq:quintics), since `tM = M(t - ξ/2) + (ξ/2) M`. Repair used: `tenG_orth_succ`.
* No other gap found. The Galois argument (TeX 1040–1050) was checked for correctness but is not
  formalized; it is replaced by the certificate (which gives the stronger statement over any field of
  characteristic 0).
