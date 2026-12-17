> **Attribution (2026-12-17):** the order-5 tableau (`erk5`, `rk5`) is the member gamma = 1/4, sigma = 1/32 of the 6-stage order-5 family of J. D. Lawson (SIAM J. Numer. Anal. 3 (1966) 593–597), as given by Ruuth and Spiteri (SIAM J. Numer. Anal. 42 (2004), eq. (2.4)); `erk5` in `figures/structure/rkstruct.py`. Found and checked entry by entry in exact arithmetic by the realization supervisor; relabeling approved by the user. Lawson's paper itself is not in `literature/`.

> **Correction (2026-12-17):** the attribution of `rk5` to Butcher (1964) below was not checked against a primary source; it is the tableau `erk5` of `figures/structure/rkstruct.py`, labeled 'Butcher' there. Its order is proved, so the results stand.

# Independent check, round 2: statement fidelity and non-vacuity

Date 2026-12-16. Checker: a fresh agent that wrote none of the code. TeX: working-tree
`writeup/proof/short_proofs.tex`, lines 1–578 read (targets 415–578). The Lean code was read before the
blueprints. Labels: [P] checked by the Lean compiler; [X] exact computation (Python `fractions`);
[J] judgment by reading.

Files checked: `lean/RKShort/{Pair,Sep,Delete,Minimal,Growth,End,Count}.lean`. Growth, End and Count
were read with `sorry` bodies and re-read in their final form; their public statements did not
change between the two readings.

## Build and axioms

In the workstation copy, after syncing the final local tree (md5 of `RKShort.lean` and every
`RKShort/*.lean` equal to the local files): `lake build RKShort` EXIT=0 (the root imports all seven
round-2 modules) [P]. No `sorry`, `axiom`, `native_decide`, `implemented_by`, `unsafe` or
`skipKernelTC` in `RKShort/*.lean`. `#print axioms` of the 38 public round-2 theorems (`eq_pair`,
`mem_F_iff`, `mem_Fhat_iff`, `col_apply_zero`, `orthTo_eq_zero`, `colPoly_unique`, `finrank_E`,
`exists_polyE`, `rowPoly_unique`, `finrank_Ehat`, `delete_dot_of_row/col`, `conj_dot_word`,
`exists_isMinimal`, `span_cols/rows`, `col/row_eigen_eq_zero`, `second_stage`, `mu_two_second`,
`F_ne_F_succ`, `Fhat_ne_Fhat_succ`, `finrank_F_ge`, `finrank_Fhat_ge`, `end_a`, `end_b`,
`order5_dims`, `order5`, `count_even/odd` (minimal and `HasOrder`), `order6`, `order7`,
`stages_567`, `classical_count_even/odd`, `classical_stages_567`): each gives
[propext, Classical.choice, Quot.sound] [P].

`lean/RKShort_Examples/Round2.lean` (new, not imported by the root) compiles, EXIT=0; all its
`#print axioms` give the same three standard axioms [P].

## Verdicts

| file | verdict |
|---|---|
| `Pair.lean` | OK |
| `Sep.lean` | OK |
| `Delete.lean` | OK |
| `Minimal.lean` | OK |
| `Growth.lean` | OK with remark (R4) |
| `End.lean` | OK |
| `Count.lean` | OK with remarks (R2, R3) |

No statement problem found. Every public statement is equivalent to its TeX source, or more general
(it assumes only the part of minimality it uses, e.g. `η₁ ≠ 0`) [J].

## 1. Definitions

* `exprLE K ℓ` = finitely supported combinations of words of length ≤ ℓ (`Finsupp.supported`): the
  TeX's "expressions of lengths at most ℓ" (450–451). Not degenerate.
* `colPoly y = Σ y_w · RK.wpoly w 1`, with `RK.wpoly (A :: w) f = J (wpoly w f)` and
  `wpoly (C :: w) f = X · wpoly w f`: the first letter is applied last, so `Q_{Aw} = J Q_w`,
  `Q_{Cw} = t Q_w` (TeX 427–429). `wpoly_one_eq` confirms `Q_w = (r/γ) t^(r-1)` [P], so the map is not
  degenerate.
* `rpoly u = rpolyAux u 1`, `rpolyAux (Z :: u) P = rpolyAux u (Z^* P)`: the leftmost letter's adjoint
  is applied first, which is right for `⟨1 · Z₁ Z₂ ⋯ Q⟩ = ⟨(Z₁^* 1) Z₂ ⋯ Q⟩` (TeX 436–439);
  `letterStar A = Jstar` (∫ₜ¹), `letterStar C = X ·`. `ang_rpolyAux_mul` proves the adjoint identity
  [P]. Example: `rpoly [A] = 1 - t` (TeX 483).
* `muExpr w j = w A C^(j-1) - (1/j) w C^j` and `muHatExpr j w = C^(j-1) A w - (1/j)(w - C^j w)`:
  exactly the expressions of `w μ_j η` and `b μ̂_j w` (`col_muExpr`, `row_muHatExpr` [P]).
* `GTab.col`, `GTab.row`: `Σ y_w (w η)` and `Σ x_u (b u)`; linear by construction.
* `GTab.delete T j h`: submatrices at `j.succAbove`; `h` (the lost terms `A_{ij} η_j` vanish) is what
  keeps `A η = C η`. The two preservation theorems ask for exactly the TeX's situations: row `j` of `A`
  zero and `η_j = 0` (TeX 348–351, 382–384), or column `j` of `A` zero and `b_j = 0` (351–352, 386–389).
* `GTab.conj T S`: `(S A S⁻¹, C, S η, b S⁻¹)` for `S` invertible, lower triangular, `S C = C S`
  (TeX 373–380; the column case is `S = T⁻¹`).
* `IsMinimal p` (round 1, `Defs.lean`): `HasOrder p` and `n ≤ m` for every `GTab K m` of order `p`, the
  TeX's "fewest possible stages among all generalized tableaux of order p over K" (335–337).
* Index conventions: stage 1 is `⟨0,_⟩`, stage 2 `⟨1,_⟩`, stage n `⟨n-1,_⟩`, `e_n = Pi.single ⟨n-1,_⟩ 1`.
  Checked in `eta_first_ne`, `b_last_ne`, `second_stage`, `mu_two_second`, `end_a`. No off-by-one found.

## 2. Public theorems against the TeX

| Lean | TeX | relation |
|---|---|---|
| `HasOrder.eq_pair` | eq:pair, 442–449 | equivalent; `k + ℓ ≤ p - 1` written `k + ℓ + 1 ≤ p` (same for p ≥ 1; for p = 0 the TeX's condition is empty, Lean's too) |
| `colPoly_muExpr`, `rowPoly_muHatExpr` | 452–453 | equal |
| `col_sub_aeval_mem_F`, `row_sub_aeval_mem_Fhat`, `mem_F_iff`, `mem_Fhat_iff` | 454–456 | equal; hold with no order conditions, any field |
| `col_apply_zero`, `F_apply_zero` | 458–459 | equal (hypothesis `c₁ = 0`, as in the TeX) |
| `orthTo_eq_zero` | 459–460 (Gram fact) | equal, any `CharZero` field |
| `colPoly_unique`, `exists_polyE`, `finrank_E` | lem:sep, columns | more general: assumes `η₁ ≠ 0` (and `0 < n`) instead of minimality; `2ℓ ≤ p` as in the TeX |
| `rowPoly_unique`, `exists_polyEhat`, `finrank_Ehat` | lem:sep, rows | more general (any tableau of order p); `2k ≤ p - 1` written `2k + 1 ≤ p` |
| `exists_isMinimal` | 335–337 | equal (`∃ m ≤ n` minimal) |
| `IsMinimal.pos`, `eta_first_ne`, `b_last_ne`, `c_first` | 348–354 | equal; `0 < n` is a hypothesis (it follows from p ≥ 1, `IsMinimal.pos`) |
| `span_cols`, `span_rows` (+ orthogonality forms) | lem:min | equal |
| `col_eigen_eq_zero`, `row_eigen_eq_zero` | cor:common-eigenvectors | equal |
| `second_stage`, `mu_two_second`, `two_le` | eq:second-stage, 407–414 | equal; `n ≥ 2` a hypothesis (from `two_le` for p ≥ 2) |
| `F_one`, `Fhat_one` | lem:growth, first sentence | equal (any tableau) |
| `F_ne_F_succ`, `Fhat_ne_Fhat_succ` | lem:growth, `1 ≤ j ≤ p - 2` | equal (`j + 2 ≤ p`) |
| `finrank_F_ge`, `finrank_Fhat_ge` | lem:growth display, `1 ≤ j ≤ p - 1` | equal: `dim F_j ≥ j - 1` ⇔ `j ≤ dim F_j + 1` for `j ≥ 1`; `dim F̂_j ≥ j - 1 + [bμ̂₁≠0]` ⇔ `j + [·] ≤ dim F̂_j + 1` |
| `IsMinimal.end_a` | lem:end (a) | equal (hyp. `0 < n`) |
| `IsMinimal.end_b` | lem:end (b) | equal; `2q ≤ p - 1` written `2q + 1 ≤ p`; "annihilates `E_q ⊕ span{x}`" stated for `E_q ⊔ span{x}` (direct since `x ∉ E_q`, also stated) |
| `IsMinimal.order5_dims`, `IsMinimal.order5` | 521–540 | equal |
| `IsMinimal.count_even` | thm:count, even | equal; `p - 1` with `p ≥ 4` (no truncation); `n ≥ 3p/2 - 2` ⇔ `3p ≤ 2n + 4` |
| `IsMinimal.count_odd` | thm:count, odd | equal; `n ≥ 3(p-1)/2` ⇔ `3(p-1) ≤ 2n`, `p ≥ 5` so no truncation |
| `order6`, `order7` | 553 | equal |
| `HasOrder.count_even/odd`, `stages_567` | "s ≥ n", 337 + thm:count | via `exists_isMinimal` (checked in the proof bodies) |
| `classical_*` | Overview / table rows 5–7 and `3p/2` bounds | via `hasOrder_classicalTab_iff` (checked) for `RK.MCaterpillarOrder M b p` |

Hypotheses not in the TeX: `CharZero K` (the TeX works over a field of characteristic 0 throughout),
`η₁ ≠ 0`, `0 < n`, `2 ≤ n` (all from minimality in the TeX), and the redundant `q` with `p = 2q` or
`p = 2q + 1` (R2). None is stronger than what the TeX uses [J]. Quantifier order: no issue.

TeX targets of 415–578 covered: eq:pair and the statements around it (452–460), lem:sep (both
halves, including "onto ℙ_ℓ with kernel F_ℓ"), lem:growth (all parts), lem:end (a), (b), the
order-5 bound (including `dim F_2 = 1`, `dim E_2 = 4`), thm:count (both parities, both inequalities,
orders 5, 6, 7). Not formalized: Tables `tab:columns`, `tab:rows`, `tab:count` (illustrations; the
Lean order-5 proof does not need `tab:rows`, see the cnt blueprint). Nothing missing [J].

## 3. Non-vacuity (`lean/RKShort_Examples/Round2.lean`)

* `rk5`: Butcher's 6-stage method of order 5 (c = 0, 1/4, 1/4, 1/2, 3/4, 1; b = 7/90, 0, 16/45,
  2/15, 16/45, 7/90) as `classicalTab`. `rk5_hasOrder : rk5.HasOrder 5` by direct computation of the 31
  word columns of length ≤ 4 (library definitions only) [P]; also checked independently in Python [X].
  `rk5_not_hasOrder6` (the tall tree: b A⁵𝟙 = 1/640 ≠ 1/720) [P].
* `eq:pair` applied to the row `b A` and the column `C η` gives `⟨(1-t)t⟩ = 1/6`; the direct product
  `(b A)(C η)` is also computed to be 1/6 [P].
* `finrank_E` (ℓ = 2) and `finrank_Ehat` (k = 2) apply to `rk5` [P].
* `classical_stages_567` gives `6 ≤ 6` and `classical_count_odd` gives `3·(5-1) ≤ 2·6`: both bounds are
  attained [P].
* `rk5_isMinimal : rk5.IsMinimal 5` (from `HasOrder.stages_567`), so `IsMinimal` is satisfiable at
  p = 5; `order5_dims` gives `dim F_2 = 1`, `dim E_2 = 4` for `rk5`; `finrank_F_ge` applies [P].
* `rk5` satisfies `D(1)` (`b μ̂₁ = 0`, computed [P]), so the hypotheses of `end_a` hold; its conclusion
  (`c₆ = 1`, `A e₆ = 0`, `C e₆ = e₆`) and `e₆ ≠ 0` feed `end_b` with q = 2, p = 5, giving `e₆ ∉ E_2`
  [P]. So the hypotheses of `end_a` and `end_b` can hold together.

## 4. TeX gaps

None that affects a statement [J]. I checked each step of the proofs of lem:sep, lem:growth,
lem:end, the order-5 count and thm:count against the index ranges (each pairing stays within
`k + ℓ ≤ p - 1`). Minor points, all already noted in the blueprints:

* TeX 497: `z_i(1 - c_i) ≠ 0` needs `z_i = b_i(1 - c_i)`, which is not stated.
* TeX 483 derives `F̂_1 = span{b μ̂₁}` through row polynomials, but it follows directly from the
  definition of `F̂_1`.
* TeX 470 ("pairing with `bC^a`, `a ≤ ℓ - 1`") is empty for ℓ = 0; that case is immediate.

## 5. Notes (no action required)

* (R2) `Count.lean`: in `count_even/odd` (all three versions) `q` is determined by `p`; the
  hypothesis `p = 2q` only names `p/2`. Harmless.
* (R3) `Count.lean`: `IsMinimal.order5` is proved through `count_odd`, not through the TeX's separate
  order-5 argument; `order5_dims` formalizes the dimension facts of that argument separately. The
  docstring for `order5` cites TeX 521–540, which is accurate for the result but not for the proof
  route.
* (R4) `Growth.lean`: `cnt_F_mono`/`cnt_Fhat_mono` duplicate `pair_F_mono`/`pair_Fhat_mono` in
  `Pair.lean` (dead duplication, harmless).
* `classical_*` use `RK.MCaterpillarOrder`, which includes the order-one condition `b𝟙 = 1`; the
  TeX's normalization (177–182) is in round 1 (`classicalTab_normB_hasOrder`), so this costs nothing.
