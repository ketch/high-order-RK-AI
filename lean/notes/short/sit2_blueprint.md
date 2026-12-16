# Blueprint, part sit2: situation (ii) (item 20 of PLAN.md, part)

TeX: `writeup/proof/short_proofs.tex` (working tree of 2026-12-16), lines 1151–1179 (situations,
`eq:resid`, the first stage, facts (a)–(d)), especially 1156–1157 (situation (ii)) and 1166; the
change of coordinates of `lem:min` (371–389) and `lem:typezero` (1098–1100) for the transpose and
reverse.
File: `lean/RKShort/SitEig.lean`. Helper prefix `sit2_`. Imports `RKShort.Situation` (frozen),
`RKShort.End`, `RKShort.Reflect`, `RKShort.Sep`, `RKShort.Delete`.

Status (2026-12-16): phase 2 done. `SitTr.lean` (Section 5) and `SitEig.lean` are fully proved;
`lake build RKShort.SitTr` and `lake build RKShort.SitEig` succeed with no warnings; no `sorry`,
`axiom`, `native_decide`, `implemented_by`, `unsafe`, `set_option`. `#print axioms` of all 15 public
theorems (12 in `SitTr`, 3 in `SitEig`): `[propext, Classical.choice, Quot.sound]`. Statements as
accepted; binder names `_hb` (`exists_sit_eig`) and `_hj` (`resid_mem_trF`) mark the unused
hypotheses, as the supervisor asked.

Notation: indices are 0-based (`Fin n`); TeX stage `i` is index `i - 1`; `e_last` =
`Pi.single ⟨n - 1, _⟩ 1` (the TeX's `e_n`); `rev i = n - 1 - i`; `Π` is `revMat`, `v ↦ Π vᵀ` is
`reflVec n` (`v ↦ v ∘ rev`); `refl_tr M = Π Mᵀ Π`.

## 1. Public statements (namespace `RKShort.GTab`)

1. `IsMinimal.exists_moved` (TeX 1156–1157, change of coordinates and moving stage `j`):
   `hT : T.IsMinimal p`, `x ≠ 0`, `T.A *ᵥ x = 0`, `T.C *ᵥ x = x` ⊢
   `∃ (T' : GTab K n) (hn : 0 < n), T'.IsMinimal p ∧ T'.A *ᵥ e_last = 0 ∧ T'.c ⟨n-1,_⟩ = 1 ∧
   (T'.b ᵥ* T'.muHat 1 = 0 ↔ T.b ᵥ* T.muHat 1 = 0) ∧ ∀ k, finrank (T'.Fhat k) = finrank (T.Fhat k)`.
   No `[CharZero K]`.
2. `IsMinimal.exists_sit_last` (TeX 1157 second sentence, 1158–1179 for (ii)): `[CharZero K]`,
   `hT : T.IsMinimal p`, `hn : 0 < n`, `T.A *ᵥ e_last = 0`, `T.c ⟨n-1,_⟩ = 1` ⊢
   `∃ S : Sit K n, S.p = p ∧ S.s0 = 1 ∧ S.A = refl_tr T.A ∧ S.d = (fun i => 1 - T.c i.rev) ∧
   S.z = (fun i => T.b i.rev) ∧ ∀ k, S.F k = (T.Fhat k).map (reflVec n).toLinearMap`.
3. `IsMinimal.exists_sit_eig` (target of the brief, unchanged): `[CharZero K]`, `hT`,
   `hb : T.b ᵥ* T.muHat 1 ≠ 0`, `x ≠ 0`, `A x = 0`, `C x = x` ⊢
   `∃ S : Sit K n, S.p = p ∧ S.s0 = 1 ∧ ∀ k, finrank K (S.F k) = finrank K (T.Fhat k)`.
   Proof: 1, then 2 for `T'`, and `finrank (map of a linear equivalence) = finrank`
   (`LinearEquiv.finrank_map_eq`).
   **`hb` is not used** (see Section 4); kept because the brief fixes the shape.

## 2. Proof of `exists_moved` (TeX 1156–1157)

`hn : 0 < n` from `x ≠ 0`. Write `n = m + 1`.

* `j` = first index with `x j ≠ 0` (`Nat.find` on `∃ i, x i ≠ 0`, or `Finset.min'` of the support).
* `sit2_cx`: `x i ≠ 0 → T.c i = 1` (entry `i` of `C x = x`).
* `M := of fun i k => if k = j then x i else (1 : Matrix) i k`. Lower triangular (`x i = 0` for
  `i < j`); `M.det = x j` (`det_of_lowerTriangular`, diagonal entries `1` and `x j`), a unit;
  `M * C = C * M` (column `j`: `x i * c j = c i * x i` by `sit2_cx` and `c j = 1`).
* As implemented, the two steps below are done at once: `T' = sit2_sim T Q Qi (c ∘ σ)` with
  `Q = M P`, `Qi = P' M⁻¹`, `P = 1.submatrix id σ`, `P' = 1.submatrix σ id`, so that
  `Qi X Q = (M⁻¹ X M).submatrix σ σ` (`sit2_perm_conj`). `sit2_sim_word`, `sit2_sim_dot`,
  `sit2_sim_row`, `sit2_sim_finrank` give the products and `dim F̂'_k = dim F̂_k`; the iff for
  `b μ̂₁ = 0` follows from `dim F̂_1` (`Fhat_one`). (Original plan, kept for reference:)
* `T₁ := T.conj M⁻¹ …` (`GTab.conj` with `S = M⁻¹`: lower triangular by `min_inv_lower`, `det` a
  unit, commutes with `C` since `M` does). Then `T₁.A = M⁻¹ A M` (`inv_inv`), and column `j` of
  `T₁.A` is `M⁻¹ A (M e_j) = M⁻¹ A x = 0` (`sit2_col_zero`). Products: `conj_dot_word`.
* Moving stage `j` to the end: `σ := finSuccEquivLast.trans (finSuccEquiv' j).symm : Fin (m+1) ≃
  Fin (m+1)` (new index `i < m` ↦ old `j.succAbove i`, new `last` ↦ old `j`). `sit2_perm`: the
  tableau `(A.submatrix σ σ, c ∘ σ, η ∘ σ, b ∘ σ)`; `eta` by `submatrix_mulVec_equiv` and
  `submatrix_diagonal_equiv`; strictly lower: for new `i ≤ k`, if `k = last` the entry is
  `T₁.A (σ i) j = 0`; otherwise both are `castSucc` and `succAbove` is monotone. Words are
  `submatrix σ σ` of the words (`submatrix_mul_equiv`), so all products `b w η` are unchanged
  (`sit2_perm_dot`), hence `HasOrder p`, hence `IsMinimal p` (same `n`).
* `T'.A *ᵥ e_last = 0`: column `last` of `T'.A` is column `j` of `T₁.A`. `T'.c last = c j = 1`.
* `b' μ̂'₁`: `muHat 1` conjugates (`C` commutes with `M`) and permutes, so
  `T'.b ᵥ* T'.muHat 1 = ((T.b ᵥ* T.muHat 1) ᵥ* M) ∘ σ`; `M` invertible and `σ` bijective give the iff.
* `F̂'_k = (F̂_k).map L` with `L v = (v ᵥ* M) ∘ σ`, a linear equivalence (generators
  `b μ̂_j w ↦ (b μ̂_j w M) ∘ σ`), so the finranks agree. Two steps: `sit2_Fhat_conj`
  (`(T.conj S …).Fhat k = (T.Fhat k).map (· ᵥ* S⁻¹)`), `sit2_Fhat_perm`.

## 3. Proof of `exists_sit_last` (TeX 1157–1179 for (ii))

Fields of `Sit` with `A'' = refl_tr T.A`, `d = 1 - c ∘ rev`, `z = b ∘ rev`,
`F k = (T.Fhat k).map reflVec`, `s0 = 1`. Key translation (`refl_tr_mulVec`, `refl_vecMul_tr`):
`A'' (Π vᵀ) = Π (v A)ᵀ`, `diagonal d (Π vᵀ) = Π (v (I - C))ᵀ`, `z = Π bᵀ`; so
`w(A'', D) z = Π (b w̃(A, I - C))ᵀ` with `w̃` the reversed word.

* `s0_le`, `strictLower` (`refl_tr` of strictly lower is strictly lower), `F_mono`
  (`pair_Fhat_mono`).
* `A_mem`, `D_mem`: `F̂_k A ⊆ F̂_{k+1}` and `F̂_k C ⊆ F̂_{k+1}` (generators `b μ̂_j w ↦ b μ̂_j (w ++
  [Z])`; `I - C` by linearity and `F_mono`).
* `delta` (eq:resid): `A'' z - D z = Π (b A - b (I - C))ᵀ = Π (b μ̂₁)ᵀ`, and `b μ̂₁ ∈ F̂_1`.
* `resid` (eq:resid, `j ≥ 1`): `Π((j+1) b (I-C)^j A - b (I-C)^(j+1))ᵀ`; the row expression has length
  `≤ j + 1` and row polynomial `(j+1) J*((1-t)^j) - (1-t)^(j+1) = 0` (`refl_Jstar_comp` or a direct
  computation), so it lies in `F̂_{j+1}` by `mem_Fhat_iff`.
* `F_irrel` (TeX 1166): `y = Π vᵀ`, `v ∈ F̂_k`; `y 0 = v (n-1) = v ⬝ e_last = 0` by
  `cnt_Fhat_orth_eigen` (`A e_last = 0`, `C e_last = e_last` from `c_last = 1`).
* `col_eig` (fact (a), TeX 1171–1174): `y = Π vᵀ ∈ F_k`, `A'' y = 0`, `D y = λ y` give `v A = 0`,
  `v C = (1 - λ) v`; `v ⬝ η = 0` by `Fhat_orth_E` (`k + 0 + 1 ≤ p`); `row_eigen_eq_zero`.
* `pow_notMem` (fact (c), TeX 1177): `D^l z = Π (b (I-C)^l)ᵀ ∈ F_k` would give
  `b (I-C)^l η = 0` (`Fhat_orth_E`, `k + 1 ≤ p`), but `b (I-C)^l η = ⟨(1-t)^l⟩ = 1/(l+1) ≠ 0`
  (`eq_pair` with the row expression `(I-C)^l` of length `l ≤ p - 1`, or binomial expansion and
  the bushy conditions).
* `growth` (TeX 1203): `Fhat_ne_Fhat_succ` and injectivity of `Submodule.map` of an equivalence.
* `row_eig` (fact (b), TeX 1176, for (ii)): `u 0 = 0`, `u ⊥ F_2`, `(u A'')_i = 0` and
  `(u D)_i = λ u_i` for `i ≥ 1`. Facts used: `d 0 = 1 - c_last = 0`; `z 0 = b_last ≠ 0`
  (`b_last_ne`); `(A'' y) 0 = 0` and `(D y) 0 = 0` for every `y`, so every `w(A'',D) z`, `|w| ≥ 1`,
  vanishes at index 0. Then: `u (2 A'' D z - D² z) = 0` (resid `j = 1`) gives `λ u D z = 0`
  (`u A'' D z = 0` as `(D z) 0 = 0`); if `λ = 0` then `u D = 0` entirely (`u 0 = 0`); so `u D z = 0`;
  `u δ = 0` (`δ ∈ F_1 ≤ F_2`) gives `u A'' z = 0`. Induction: `u (w z) = 0` for all `|w| ≥ 1`
  (for `y` with `y 0 = 0`: `u A'' y = 0`, `u D y = λ u y`). Span (`sit2_span_H`): the columns
  `w(A'',D) z`, `|w| ≥ 1`, span `{y : y 0 = 0}`: all `w(A'',D) z` span `K^n` (from `span_rows`
  of `T` via `reflVec`; words in `(A'', I - D)` and in `(A'', D)` span the same space: the smallest
  subspace containing `z` stable under `A''` and `D`), and `z 0 ≠ 0`. So `u ⊥ {y : y 0 = 0}` and
  `u 0 = 0` give `u = 0`.
* `annih` (fact (d), TeX 1178): rows `r_a = Π (C^a η)ᵀ = reflVec (C^a η)`, `a ≤ 3`. They annihilate
  `F_{k+1}` (`Fhat_orth_E` with `(k+1) + a + 1 ≤ p`, i.e. `k + 5 ≤ p`). Independent: a relation
  `Σ α_a C^a η = 0` is an expression of length `≤ 3` with column `0`, so by `lem:sep`
  (`colPoly_unique`, `2·3 ≤ p`, `η₀ ≠ 0` from `eta_first_ne`) `Σ α_a t^a = 0`. Their span `R`
  has dimension 4; `R ∩ {u : u 0 = 0}` has dimension `≥ 3` and lies in `relAnn 1 (F (k+1))`.

## 4. Remarks and gaps in the TeX

* `hb` (`b μ̂₁ ≠ 0`) is not needed for situation (ii): no field of `Sit` uses it (`delta` only needs
  `b μ̂₁ ∈ F̂_1`; `z 0 ≠ 0` comes from `b_last_ne` of the moved tableau). It matters only for the
  TeX's remark that `δ ≠ 0` spans `F_1`, which is not a field of `Sit`. Suggest dropping `hb` from
  `exists_sit_eig` (supervisor's decision; the statement is kept as briefed for now).
* TeX 1166 says `b_n ≠ 0` at the old stage `n`; for the moved tableau this is minimality (the moved
  tableau has the same `n` and order), which the TeX leaves implicit. Not a gap.
* Fact (b) in (ii) (TeX 1176): "`uAz = uDz = 0` because `uδ = 0`" uses `uAz` including the entry at
  stage 1, which the hypothesis `uA = 0` (on the relevant stages) does not cover; `uδ = 0` gives it.
  The induction then only needs the identities on the relevant stages because every `w z`, `|w| ≥ 1`,
  vanishes at stage 1. Consistent with the TeX; recorded only because the Lean statement of `row_eig`
  uses `restrFrom`.
* Shared work with part sit (resolved: the common facts are in `SitTr.lean`, Section 5): the fields `strictLower`, `F_mono`, `A_mem`, `D_mem`, `delta`, `resid`,
  `col_eig`, `pow_notMem`, `growth` and the independence of the rows `Π (C^a η)ᵀ` are the same for the
  transposed and reversed data in situations (ii) and (iii) (part sit proves them for (iii) in
  `SitNoEig.lean`). They are proved once in `SitTr.lean`.

## 5. Shared file `SitTr.lean` (supervisor's request, 2026-12-16)

The facts common to situations (ii) and (iii) for the transposed and reversed data of any `T`
(minimal where needed), used by `SitEig.lean` and by part sit for situation (iii). Definitions
`trA = Aᵀ.submatrix rev rev`, `trD = 1 - c ∘ rev`, `trZ = b ∘ rev`, `trF k = (Fhat k).map reflVec`,
`trRow a = reflVec (C^a η)`. Public lemmas: `strictLower_trA`, `trF_mono`, `trA_mem_trF`,
`trD_mem_trF`, `resid_mem_trF`, `delta_mem_trF`, `IsMinimal.col_eig_trF`,
`HasOrder.pow_notMem_trF`, `IsMinimal.growth_trF`, `finrank_trF`,
`IsMinimal.linearIndependent_trRow` (`6 ≤ p`), `HasOrder.trRow_annihilates` (`a ≤ 3`,
`k + 5 ≤ p`). Proofs as in Section 3. Helper prefix `tr_`.
