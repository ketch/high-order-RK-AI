# Blueprint: part sit (round 5): situations (i) and (iii)

Files: `lean/RKShort/SitMin.lean` (situation (i)), `lean/RKShort/SitNoEig.lean` (situation (iii)).
Helper prefix `sit_`. TeX: `writeup/proof/short_proofs.tex` 1151–1179 (situations, facts (a)–(d)),
1100–1104 (coordinates and part (a) of the proof of `lem:typezero`).

Status (2026-12-16): `SitMin.lean` fully proved (no `sorry`; axioms propext, Classical.choice,
Quot.sound). `SitNoEig.lean` proved except for the facts it takes from `SitTr.lean` (part sit2:
`trA`, `trD`, `trZ`, `trF`, `trRow` and the common facts of situations (ii), (iii)), whose proofs
were still `sorry` when this was written. The plan below for those common fields of situation (iii)
is superseded by `SitTr.lean`; this part proves only `F_irrel`, `row_eig` (`sit_row_eig_noEig`) and
`annih` (`sit_annih_noEig`) there.

Statement change (requested by part tz, approved by the supervisor): the conclusion of
`exists_sit_noEig` also gives `S.A = T.trA ∧ S.d = T.trD ∧ S.z = T.trZ ∧ (∀ k, S.F k = T.trF k)`.

## Public statements

```lean
theorem GTab.IsMinimal.exists_sit [CharZero K] {T : GTab K n} (hT : T.IsMinimal p) :
    ∃ S : Sit K n, S.p = p ∧ S.s0 = 1 ∧ S.A = T.A ∧ S.d = T.c ∧ S.z = T.η ∧
      ∀ k, S.F k = T.F k

theorem GTab.IsMinimal.exists_sit_noEig [CharZero K] {T : GTab K n} (hT : T.IsMinimal p)
    (hb : T.b ᵥ* T.muHat 1 ≠ 0) (hker : ∀ x, T.A *ᵥ x = 0 → T.C *ᵥ x = x → x = 0) :
    ∃ S : Sit K n, S.p = p ∧ S.s0 = 0 ∧ ∀ k, finrank K (S.F k) = finrank K (T.Fhat k)
```

Both exactly as in the brief. No `2 ≤ p` or similar is needed: every fact carries its own range
of `k` (fact (d) needs `p ≥ 10`, which `5 ≤ k`, `k + 5 ≤ p` give). `hb` is not used by any fact of
situation (iii) (kept because the TeX's situation (iii) assumes it; it can be dropped if the
supervisor prefers).

The constructions are given inline in the `refine` (`Sit` has proof fields, so no `def`).
Situation (iii): `A := T.Aᵀ.submatrix Fin.rev Fin.rev` (= `refl_tr T.A`), `d i := 1 - T.c i.rev`,
`z i := T.b i.rev` (= `reflVec n T.b`), `F k := (T.Fhat k).map (reflVec n).toLinearMap`, `s0 := 0`.

## Proof plan, situation (i) (`A = T.A`, `d = T.c` so `diagonal d = T.C` by `rfl`, `z = η`)

* `F_mono`: `pair_F_mono`. `A_mem`, `D_mem`: `A_mulVec_mem_F`, `C_mulVec_mem_F` (Cut).
* `resid` (`j ≥ 1`): `mu (j+1) = A C^j - (1/(j+1)) C^(j+1)`; the target is `(j+1) • (mu (j+1) *ᵥ η)`
  (char 0: `(j+1) (1/(j+1)) = 1`); `mu (j+1) η ∈ F_{j+1}` is a generator (`w = []`).
* `delta`: `A η - C η = 0` (`T.eta`).
* `F_irrel`: `i < 1` means `i = 0`; `F_apply_zero` with `c_first` (n > 0 since `i : Fin n`).
* (a) `col_eig`: `b ∈ Ê_0`, so `b y = 0` (`Ehat_orth_F`, `0 + k + 1 ≤ p`); `col_eigen_eq_zero`.
* (b) `row_eig`: `restrFrom 1 = restrH` (pointwise, `i < 1 ↔ i = 0`), `u₀ = 0` gives
  `SupportedOn u 2 n`; `prefix_eigen`.
* (c) `pow_notMem`: if `C^l η ∈ F_k`, then `b C^l η = 0` (as in (a)); but `open_pair_poly` with
  `ω = 1`, `Q = X^l` gives `ang (X^l) = 1/(l+1)` (`alg_ang_X_pow`) `≠ 0`.
* (d) `annih` (`5 ≤ k`, `k + 5 ≤ p`): `V = {b ω(C) : deg ω ≤ 3}`.
  1. `ω ↦ b ω(C)` is injective on `ℙ₃`: if `b ω(C) = 0`, then `⟨ω Q⟩ = 0` for `deg Q ≤ 3`
     (`open_pair_poly`, `3 + 3 + 1 ≤ p`), so `ω = 0` (`orthTo_eq_zero 0 0 3`). Hence `dim V = 4`.
  2. Every `v ∈ V` annihilates `F_{k+1}` (`Ehat_orth_F` with `open_vecMul_aeval_mem_Ehat`,
     `3 + (k+1) + 1 ≤ p`).
  3. The kernel of `v ↦ v₀` on `V` has dimension `≥ 3` (rank–nullity, range in `K`); its elements
     have first entry zero and annihilate `F_{k+1}`, so they lie in `relAnn 1 (F (k+1))`.
* `growth`: `F_ne_F_succ`.

## Proof plan, situation (iii)

Transport: `refl_tr_mulVec : refl_tr M *ᵥ reflVec v = reflVec (v ᵥ* M)`,
`refl_vecMul_tr : reflVec v ᵥ* refl_tr M = reflVec (M *ᵥ v)`, `refl_dot_reflVec`. Helper:
`diagonal d = refl_tr (1 - T.C)` (`sit_diag_eq`), and `S.A = refl_tr T.A` (`rfl`).

* `strictLower`: as in `GTab.refl`. `F_mono`: `Submodule.map_mono` of `pair_Fhat_mono`.
* `A_mem`, `D_mem`: `y = reflVec v`, `v ∈ F̂_k`; `A' y = reflVec (v A)`, `D y = reflVec (v - v C)`;
  `vecMul_A_mem_Fhat`, `vecMul_C_mem_Fhat`, monotonicity.
* `resid`: `D^j z = reflVec (b (1-C)^j)`, `A' D^j z = reflVec (b (1-C)^j A)`. Polynomial identity
  `J^*((1-t)^j) = (1-t)^(j+1)/(j+1)` (from `refl_Jstar_comp` and `pair_polyJ_C_mul_X_pow`);
  `pair_aeval_A_sub_mem_Fhat` with `P = (1-X)^j`, `m = j`; scale by `j + 1`.
* `delta`: `A' z - D z = reflVec (b A - b (1 - C)) = reflVec (b μ̂₁)`; `b μ̂₁ ∈ F̂_1` (generator).
* `F_irrel`: vacuous (`i < 0`).
* (a) `col_eig`: `y = reflVec v`; `v A = 0`, `v C = (1 - λ) v` (injectivity of `reflVec`);
  `v η = 0` (`Fhat_orth_E`, `η ∈ E_0`, `k + 0 + 1 ≤ p`); `row_eigen_eq_zero`.
* (b) `row_eig` (`s0 = 0`, `restrFrom 0 = id`): `x := reflVec u` (so `u = reflVec x`);
  `u A' = reflVec (A x) = 0`, `u D = reflVec ((1 - C) x) = λ u` give `A x = 0`, `C x = (1 - λ) x`.
  `δ ∈ F_1 ≤ F_2` so `0 = u δ = (b μ̂₁) ⬝ x = b A x - b (1-C) x = -λ (b x)`.
  `λ = 0`: `C x = x`, `hker`. `b x = 0`: `col_eigen_eq_zero` with eigenvalue `1 - λ`.
* (c) `pow_notMem`: `D^l z = reflVec (b (1-C)^l)`; membership in `F_k` gives `b (1-C)^l ∈ F̂_k`
  (`reflVec` injective), so `b (1-C)^l η = 0` (`Fhat_orth_E`); but `open_pair_poly` with
  `ω = (1-X)^l`, `Q = 1` gives `ang ((1-X)^l) = ang (X^l) = 1/(l+1)` (`refl_ang_comp`).
* (d) `annih`: `relAnn 0 S` contains every row annihilating `S`. The rows `reflVec (Q(C) η)`,
  `deg Q ≤ 3`, annihilate `F_{k+1}` (`Fhat_orth_E`, `(k+1) + 3 + 1 ≤ p`); `Q ↦ Q(C) η` is injective
  on `ℙ₃` (pair with `b ω(C)`, `deg ω ≤ 3`, `orthTo_eq_zero`), so their span has dimension 4 ≥ 3.
* `growth`: `Fhat_ne_Fhat_succ` and injectivity of `Submodule.map` under an equivalence.
* `finrank`: `LinearEquiv.finrank_map_eq`.

## Gaps in the TeX

None found so far. Remarks:

* Fact (b) in situation (iii) uses only `u δ = 0`, i.e. orthogonality to `F_1` (TeX 1176 says
  `F_2`, which is more than needed; no error).
* In situation (iii) fact (d) gives four dimensions, not three, because all stages are relevant.
* `hb` (`b μ̂₁ ≠ 0`) is not needed for any of the facts in situation (iii) (it is needed in the TeX
  only to separate situation (iii) from situation (i) with the reflection).
