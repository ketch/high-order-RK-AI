# Blueprint, part tz: `lem:typezero`, `thm:general`, `thm:higher` (items 19–20 of PLAN.md, part)

TeX: `writeup/proof/short_proofs.tex` (working-tree version of 2026-12-16), lines 1076–1126
(`thm:general`, `lem:typezero`), 1128–1149 and 1307–1325 (`thm:higher` and its count); background
580–946 and 1151–1179. Files: `lean/RKShort/TypeZero.lean`, `lean/RKShort/General.lean`,
`lean/RKShort/Higher.lean`. Helper prefix `tz_`.

Status (2026-12-16): phase 2. Statements accepted by the supervisor and unchanged. No stand-ins
are left: the files use `exists_sit` (`SitMin.lean`), `exists_sit_eig` (`SitEig.lean`),
`exists_sit_noEig` (`SitNoEig.lean`, extended by part sit with the explicit data `trA`, `trD`, `trZ`,
`trF` of `SitTr.lean`) and `Sit.two` (`Two.lean`, part two). `lake build RKShort.Higher` succeeds;
no `sorry` in the three files. `#print axioms`: `Sit.typezero`, `IsMinimal.typezero`,
`IsMinimal.general`, `HasOrder.general`, `classical_general` (and helpers `tz_surplus_hat`,
`tz_Fhat_chain`) give `[propext, Classical.choice, Quot.sound]`; the `thm:higher` theorems
(`higher_F`, `higher_Fhat`, `higher_Fhat_noEig`, `higher_even/odd` and their corollaries,
`Sit.tz_iter`) also show `sorryAx`, coming only from `Sit.two` (part two, proofs in progress).
The proofs follow §3; `IsMinimal.typezero` uses only `S.s0`, `S.d`, `S.z`, `S.strictLower` and
the finrank equality of `exists_sit_noEig`.

Conventions: as in `Situation.lean` and `Support.lean`. Indices are 0-based (TeX stage `i` is index
`i - 1`). `⌈3p/2⌉` is `(3 * p + 1) / 2`; `n ≥ 5q - 11` is `5 * q ≤ n + 11`; `dim F_k ≥ 2k - 5` is
`2 * k ≤ finrank K (F k) + 5`.

## 1. Public statements (`T : GTab K n`, `[CharZero K]`)

| Lean | file | TeX | statement |
|---|---|---|---|
| `Sit.typezero` | TypeZero | 1100–1126 | `S : Sit K n`, `S.s0 = 0`, `9 ≤ S.p`, `δ = S.A z - D z` nonzero at index 0 ⟹ `5 ≤ finrank (S.F 4)` |
| `IsMinimal.typezero` | TypeZero | 1094–1126 | `IsMinimal p`, `9 ≤ p`, `b μ̂₁ ≠ 0`, `hker` ⟹ `5 ≤ finrank (F̂ 4)` |
| `IsMinimal.general` | General | 1080–1092 | `IsMinimal p`, `11 ≤ p` ⟹ `(3p+1)/2 ≤ n` |
| `HasOrder.general`, `classical_general` | General | 1080–1092 | same for any `GTab` with `HasOrder p` (`s` stages), and for `RK.MCaterpillarOrder M b p` |
| `IsMinimal.higher_F` | Higher | 1309–1314 | `5 ≤ k`, `k + 4 ≤ p` ⟹ `2k ≤ dim F_k + 5` |
| `IsMinimal.higher_Fhat` | Higher | 1309–1314 | same for `F̂_k` |
| `IsMinimal.higher_Fhat_noEig` | Higher | 1311–1314 | plus `b μ̂₁ ≠ 0`, `hker` ⟹ `2k ≤ dim F̂_k + 4` |
| `IsMinimal.higher_even` | Higher | 1132–1134, 1318 | `p = 2q`, `12 ≤ p` ⟹ `5q ≤ n + 11` |
| `IsMinimal.higher_odd` | Higher | 1132–1134, 1320–1321 | `p = 2q + 1`, `11 ≤ p` ⟹ `5q ≤ n + 8` |
| `HasOrder.higher_even/odd`, `classical_higher_even/odd` | Higher | 1132–1134 | same for any `GTab` / classical method |

`hker` is `∀ x, T.A *ᵥ x = 0 → T.C *ᵥ x = x → x = 0` (`ker A ∩ ker (I - C) = 0`).

Changes from the brief's shape: none for the targets. Added `Sit.typezero` (the proof in the
coordinates of situation (iii), public because it is the TeX's argument) and the three count lemmas
`higher_F`, `higher_Fhat`, `higher_Fhat_noEig` (the displayed inequalities of TeX 1309–1311, with
`5 ≤ k ≤ q` replaced by `5 ≤ k`, `k + 4 ≤ p`, which is what the proof uses).

**Request (granted).** `IsMinimal.typezero` needs, besides `finrank (S.F k) =
finrank (F̂ k)`, that `δ = A' z - D z` is nonzero at the first stage (part (a) of the proof for
`r = 1`; it does not follow from the fields of `Sit`, whose fact (b) assumes `u ⊥ F_2`). I ask that
`IsMinimal.exists_sit_noEig` (part sit) also expose its explicit data:
`S.A = T.Aᵀ.submatrix Fin.rev Fin.rev ∧ S.d = (fun i => 1 - T.c i.rev) ∧ S.z = (fun i => T.b i.rev)`
(its construction already uses exactly these, so each is `rfl`). Part sit
extended the conclusion accordingly (with the names `T.trA`, `T.trD`, `T.trZ`, `T.trF`). Then `δ₀ = -(1 - c_n) b_n`, which is nonzero by
`b_last_ne` and `hker` applied to `e_n`.

Remarks on hypotheses: `hb` in `IsMinimal.typezero` and `higher_Fhat_noEig` follows from `hker`
(`lem:end`(a)); kept to match the TeX. `Sit.typezero` uses `p ≥ 5` only (fields `growth` for
`k ≤ 3`, `pow_notMem` for `k ≤ 4`); `9 ≤ S.p` kept to match the TeX.

## 2. Choice of coordinates for `lem:typezero`

We work in the transposed and reversed coordinates (situation (iii)) on an abstract `S : Sit K n`
with `s0 = 0`, as the TeX does ("to keep the notation of the earlier proofs"). Reasons: (1) every
fact the proof needs (`A_mem`, `D_mem`, `resid` with `j ≥ 1`, `delta`, fact (b), fact (c),
`growth`) is already a field of `Sit`, proved by part sit for situation (iii); working with the rows
of `T` would repeat that work (in particular the row identity
`(j+1) b (I-C)^j A - b (I-C)^(j+1) ∈ F̂_{j+1}`); (2) with `s0 = 0` there is no `restrH` and no
irrelevant first stage, so the proof is simpler than `Opening.lean`/`Six.lean`; (3) `GTab.refl`
cannot be used (it needs `b μ̂₁ = 0`). The only extra input is `δ₀ ≠ 0` (see the request above).

## 3. Proof plans

### `Sit.typezero` (TeX 1100–1126)

Notation: `D = diagonal S.d`, `z = S.z`, `δ = A z - D z`, moments `m_k(u) = u ⬝ᵥ (D^k z)` (no
factorials; `m_k = k! ν_k`). "On stages `1..r`" = entries at indices `≥ r` vanish.
`restrFrom 0 v = v` (helper).

0. By contradiction, `finrank (F 4) ≤ 4`. `δ ∈ F₁`, `δ ≠ 0` (from `hδ`), `growth` for `k = 1, 2, 3`
   and `F_mono` give `finrank (F j) = j` for `1 ≤ j ≤ 4`. `pow_notMem 0 4` gives `z ∉ F₄`, so
   `F₄ ≠ ⊤` and `n ≥ 5`.
1. `tz_rows_zero` (part (a), any `r`, no dimension hypothesis): a row on stages `1..r` annihilating
   `F_r` is zero. Induction on `r`. `r = 0`: trivial. `r = 1`: `u ⬝ δ = u₀ δ₀ = 0`, `δ₀ ≠ 0`.
   `r ≥ 2`: `u A` and `u (D - d_{r-1})` are on stages `1..r-1` (strict lower triangularity,
   diagonality) and annihilate `F_{r-1}` (`A_mem`, `D_mem`), hence are zero; `u ⊥ F_2`; `row_eig`
   with `λ = d_{r-1}`.
2. Duality helper `tz_surj_of_rows` (as `six_surj_of_rows`, for stages `1..r`): if every row on
   stages `1..r` annihilating `W` is zero, the restriction `W → K^r` is onto, so `r ≤ dim W` when
   `r ≤ n`. Consequences: `tz_exists_row` (if `dim F_j ≤ j < n`, a nonzero row on stages `1..j+1`
   annihilates `F_j`); its entry at index `j` is nonzero (else step 1); uniqueness up to a factor
   (`u'_j u - u_j u'` is on stages `1..j`); `tz_col_det` (for `dim F_j = j`, a column of `F_j`
   vanishing on stages `1..j` is zero: the onto restriction `F_j → K^j` between spaces of equal
   dimension is injective).
3. Rows `u_1, u_2, u_3` (`u_j` on stages `1..j+1`, `⊥ F_j`, nonzero). Relations (part (b), eq:ab):
   `u_j A = α_j u_{j-1}`, `u_j (D - d_j') = β_j u_{j-1}` for `j = 2, 3` (`d_j'` = entry of `d` at
   index `j`, the TeX's `d_{j+1}`), by uniqueness. eq:diag: `d_{j-1}' = d_j' → β_j = 0` (entry at
   index `j - 1`). eq:nu in moments, `0 ≤ k ≤ j - 1`: `m_{k+1}(u_j) = (k+1) α_j m_k(u_{j-1})`
   (`resid` for `k ≥ 1`, `delta` for `k = 0`, `F_{k+1} ⊆ F_j`), and
   `m_{k+1}(u_j) - d_j' m_k(u_j) = β_j m_k(u_{j-1})`.
4. Part (c), `s_k = m_k(u_2)`: not `s_0 = s_1 = 0`, not `s_1 = s_2 = 0`. For `i = 0, 1` let
   `y_i = D^i z - f_i`, `f_i ∈ F_2` agreeing with `D^i z` on stages 1, 2 (step 2). If
   `s_i = s_{i+1} = 0`, then `y_i, y_{i+1}` vanish on stages `1..3` (entry of `u_2` at index 2 is
   nonzero); `D y_i - y_{i+1}` and `D y_{i+1} - (i+2) A y_{i+1}` lie in `F_3` (`D_mem`, `A_mem`,
   `resid` with `j = i+1`) and vanish on stages `1..3`, so are zero (`tz_col_det`, `j = 3`). First
   nonzero entry argument (as Step 1 of `lem:opening`): `y_{i+1} = 0`, so `D^{i+1} z ∈ F_2`,
   contradicting `pow_notMem (i+1) 2`.
5. Part (d): `α_2 ≠ 0` (else `s_1 = s_2 = 0`); `α_3 ≠ 0` (else `β_3 s_1 = β_3 s_2 = 0`, so
   `β_3 = 0`, `u_3 A = 0`, `u_3 D = d_3' u_3`, and `row_eig` kills `u_3`).
6. Part (e): with `θ = β_3/α_3`, `θ' = β_2/α_2`: `(2-θ) s_1 = d_3' s_0`, `(3-θ) s_2 = 2 d_3' s_1`,
   `(1-θ') s_1 = d_2' s_0`, `(2-θ') s_2 = 2 d_2' s_1`. Algebra helper `tz_step3_alg` (the shifted
   `open_step3_alg`) gives `d_2' = d_3' =: d`; then `β_3 = 0` (eq:diag), `u_3 D = d u_3`,
   `2 s_1 = d s_0`, `3 s_2 = 2 d s_1`, hence `d ≠ 0`, `s_0 ≠ 0`; `m_1(u_3) = α_3 s_0 ≠ 0`, so
   `u_3 z ≠ 0`; rescale `u_3` to `u_3 z = 1`; then `u_3 P(D) z = P(d)` for every `P`
   (`u_3 D^k = d^k u_3`).
7. Part (f): `v` on stages `1..5` with `v ⊥ F_4`: `v A = κ u_3`, `v (D - d_4') = ρ u_3`
   (uniqueness at `j = 3`, on stages `1..4`, `⊥ F_3`). For `X² ∣ P`, `deg P ≤ 4`:
   `P(D) z - A P'(D) z ∈ F_4` (`resid`, monomials `t^m`, `2 ≤ m ≤ 4`), so
   `v P(D) z = κ u_3 P'(D) z = κ P'(d)`. `differentiation` gives `κ = ρ = 0`; `row_eig` gives
   `v = 0`. By step 2 (`r = 5 ≤ n`), `dim F_4 ≥ 5`, a contradiction.

### `IsMinimal.typezero`

`exists_sit_noEig` (with the explicit data). `δ₀ = (A' z)₀ - d₀ z₀ = -(1 - c_{n-1}) b_{n-1}`:
`(A' z)₀ = 0` by `S.strictLower`; `b_{n-1} ≠ 0` (`b_last_ne`); `c_{n-1} ≠ 1`, else `e_{n-1}`
(`A e_{n-1} = 0` by strict lower triangularity, `C e_{n-1} = e_{n-1}`) contradicts `hker`. Then
`Sit.typezero` and `finrank (S.F 4) = finrank (F̂ 4)`.

### `IsMinimal.general` (TeX 1080–1092)

Helpers: `tz_surplus_hat` (`b μ̂₁ = 0`, `p ≥ 8`, `5 ≤ k ≤ p - 1` ⟹ `k ≤ dim F̂_k`: `surplus` for
`T.refl hD` (`refl_isMinimal`) and `finrank_refl_F`); `tz_Fhat_chain` (`Fhat_ne_Fhat_succ`,
`pair_Fhat_mono`, `Submodule.finrank_lt_finrank_of_lt`). `p = 2q` (`q ≥ 6`): `finrank_E` (`ℓ = q`)
and `surplus` give `dim E_q ≥ 2q + 1`; `dim F̂_{q-1} ≥ q - 1` (`finrank_Fhat_ge` if `b μ̂₁ ≠ 0`,
`tz_surplus_hat` otherwise); `cut_E (k := q-1) (ℓ := q)`. `p = 2q + 1` (`q ≥ 5`): if `b μ̂₁ = 0`,
`end_a` gives `e_n`, `end_b` gives `e_n ∉ E_q` and `F̂_q ⊥ E_q ⊔ span {e_n}`, and
`finrank_add_finrank_le_of_orth` with `cnt_finrank_sup_span` and `tz_surplus_hat` give
`n ≥ 2q + 1 + 1 + q`; if `b μ̂₁ ≠ 0` and `x ≠ 0` with `A x = 0`, `C x = x`: the same with
`finrank_Fhat_ge`; otherwise `typezero`, `tz_Fhat_chain` from `4` to `q`, `cut_E (k := q) (ℓ := q)`.

### `thm:higher` (TeX 1307–1321)

`Sit.tz_iter`: from `a ≤ dim S.F_5`, `a + 2(k-5) ≤ dim S.F_k` for `5 ≤ k`, `k + 4 ≤ S.p` (induction,
`Sit.two` at `k' ≤ k - 1`, `k' + 5 ≤ S.p`).
`higher_F`: `exists_sit` (`S.F = T.F`, `S.p = p`), base `surplus`.
`higher_Fhat`: if `b μ̂₁ = 0`, `higher_F` for `T.refl hD` and `finrank_refl_F`; otherwise base
`finrank_Fhat_ge` (`dim F̂_5 ≥ 5`) and either `exists_sit_eig` (an eigenvector exists) or
`exists_sit_noEig` (`hker`), with `tz_iter`.
`higher_Fhat_noEig`: base `typezero` + `Fhat_ne_Fhat_succ` (`dim F̂_5 ≥ 6`), `exists_sit_noEig`,
`tz_iter`.
`higher_even` (`q ≥ 6`): `finrank_E` + `higher_F` (`dim E_q ≥ 3q - 4`), `higher_Fhat` at `q - 1`,
`cut_E (k := q-1) (ℓ := q)`.
`higher_odd` (`q ≥ 5`): if an eigenvector `x` exists, `end_b` + `cnt_finrank_sup_span` +
`higher_Fhat` at `q`; otherwise `b μ̂₁ ≠ 0` (`end_a` gives `e_n` when `b μ̂₁ = 0`),
`higher_Fhat_noEig` at `q`, `cut_E (k := q) (ℓ := q)`.

## 4. Gaps in the TeX

None found so far. All index ranges checked: in (b)–(f) of `lem:typezero` eq:nu holds for
`0 ≤ k ≤ j - 1` (the case `k = 0` uses `δ ∈ F_1 ⊆ F_j`); Steps 3–4 of `lem:opening` transfer with
`(c_4, c_5) ↦ (d_3, d_4)` and moments shifted by one; `lem:two` is applied for `5 ≤ k ≤ q - 1`,
`k + 5 ≤ p`. Remarks (not gaps): in `lem:typezero` the hypothesis `b μ̂₁ ≠ 0` follows from
`ker A ∩ ker (I-C) = 0` (`lem:end`(a)); the heading of (e) says `deg P ≤ 3`, while (f) uses (and (e)
proves) `u_3 P(D) z = P(d)` for every `P`; part (c) compresses the first-nonzero-entry argument of
Step 1 of `lem:opening` into "so they are zero, and `y_{i+1} = 0`".
