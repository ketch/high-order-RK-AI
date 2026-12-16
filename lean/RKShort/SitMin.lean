import RKShort.Situation
import RKShort.Prefix
import RKShort.Growth
import RKShort.OpeningCor

/-!
# Situation (i): the method itself (TeX 1151–1179)

`IsMinimal.exists_sit`: for a minimal generalized tableau `T` of order `p` (TeX 335–337), the data
`A = T.A`, `D = C` (`d = T.c`), `z = η`, `F_k = T.F k`, with relevant stages `2, …, n`
(index `s0 = 1`), satisfy the facts of TeX 1159–1179 collected in `Sit` (`RKShort/Situation.lean`).

Where each field comes from:

* `A_mem`, `D_mem`: `A F_k + C F_k ⊆ F_{k+1}` (`A_mulVec_mem_F`, `C_mulVec_mem_F`, TeX 258).
* `resid`: `(j+1) A C^j η - C^(j+1) η = (j+1) μ_{j+1} η ∈ F_{j+1}` (TeX 1161–1164);
  `delta`: `A η - C η = 0` (TeX 1165).
* `F_irrel`: the columns of `F_k` vanish at stage 1 (`F_apply_zero`, `c₁ = 0`, TeX 729, 1166).
* (a) `col_eig`: `b y = 0` for `y ∈ F_k`, `k ≤ p - 1` (`Ehat_orth_F`, eq:pair), then the column
  assertion of `cor:common-eigenvectors` (`col_eigen_eq_zero`) (TeX 1171–1173).
* (b) `row_eig`: the first paragraph of the proof of `lem:prefix` (`prefix_eigen`; for `s0 = 1`,
  `restrFrom 1 = restrH`) (TeX 1174–1176).
* (c) `pow_notMem`: `b C^l η = ⟨t^l⟩ = 1/(l+1) ≠ 0` (`open_pair_poly`), while `b` annihilates `F_k`
  (TeX 1177).
* (d) `annih`: the rows `b C^a`, `a ≤ 3`, annihilate `F_{k+1}` (`3 + (k+1) ≤ p - 1`), are linearly
  independent (eq:pair with the columns `C^m η`, `m ≤ 3`, and `orthTo_eq_zero`: `lem:sep` for rows),
  and the combinations with first entry zero form a space of dimension at least three (TeX 1178).
* `growth`: `lem:growth` (`F_ne_F_succ`, TeX 1203).
-/

open Matrix Module Polynomial

noncomputable section

namespace RKShort

open RK (Word Letter)

variable {K : Type*} [Field K]

namespace GTab

variable {n p : ℕ}

/-! ## Helpers -/

/-- `b` annihilates `F_k` for `k ≤ p - 1` (`b ∈ Ê_0`, eq:pair). -/
theorem sit_b_orth_F [CharZero K] {T : GTab K n} (hT : T.HasOrder p) {k : ℕ} (hk : k + 1 ≤ p)
    {y : Fin n → K} (hy : y ∈ T.F k) : T.b ⬝ᵥ y = 0 :=
  hT.Ehat_orth_F (k := 0) (by omega) _ (Submodule.subset_span ⟨[], by simp, by simp⟩) y hy

/-- `restrFrom 1 = restrH`. -/
theorem sit_restrFrom_one (v : Fin n → K) : restrFrom 1 v = restrH v := by
  funext i
  simp only [restrFrom, restrH, Nat.lt_one_iff]

/-- `lem:sep` for the rows `b ω(C)`: if `deg ω ≤ 3`, `p ≥ 7` and `b ω(C) = 0`, then `ω = 0`. -/
theorem sit_vecMul_aeval_eq_zero [CharZero K] {T : GTab K n} (hT : T.HasOrder p) (hp : 7 ≤ p)
    {ω : K[X]} (hω : ω.natDegree ≤ 3) (h : T.b ᵥ* aeval T.C ω = 0) : ω = 0 := by
  refine orthTo_eq_zero 0 0 3 hω fun r hr => ?_
  have e := hT.open_pair_poly (k := 3) (ℓ := 3) (by omega) hω hr
  rw [h, zero_dotProduct] at e
  rw [pow_zero, pow_zero, one_mul, one_mul, ← e]

/-- Fact (d) in situation (i) (TeX 1178): for `5 ≤ k ≤ p - 5`, the rows with first entry zero
that annihilate `F_{k+1}` form a space of dimension at least three. They are the combinations of
`b, bC, bC², bC³` with first entry zero. -/
theorem sit_annih_min [CharZero K] {T : GTab K n} (hT : T.IsMinimal p) {k : ℕ} (hk : 5 ≤ k)
    (hkp : k + 5 ≤ p) : 3 ≤ finrank K (relAnn 1 (T.F (k + 1))) := by
  have hn : 0 < n := hT.pos (by omega)
  let V : Submodule K K[X] := degreeLE K ((3 : ℕ) : WithBot ℕ)
  have hV : finrank K V = 4 := by
    show finrank K (degreeLE K ((3 : ℕ) : WithBot ℕ)) = 4
    rw [← degreeLT_succ_eq_degreeLE, (degreeLTEquiv K (3 + 1)).finrank_eq,
      Module.finrank_fin_fun]
  have : FiniteDimensional K V := Module.finite_of_finrank_pos (by rw [hV]; norm_num)
  have hdeg : ∀ ω ∈ V, ω.natDegree ≤ 3 := fun ω hω =>
    natDegree_le_of_degree_le (mem_degreeLE.mp hω)
  let f : K[X] →ₗ[K] (Fin n → K) :=
    { toFun := fun ω => T.b ᵥ* aeval T.C ω
      map_add' := fun x y => by simp only [map_add, vecMul_add]
      map_smul' := fun a x => by simp only [map_smul, vecMul_smul, RingHom.id_apply] }
  let h : V →ₗ[K] (Fin n → K) := f ∘ₗ V.subtype
  have hinj : Function.Injective h := by
    rw [← LinearMap.ker_eq_bot, LinearMap.ker_eq_bot']
    intro ω hω
    exact Subtype.ext (sit_vecMul_aeval_eq_zero hT.1 (by omega) (hdeg ω ω.2) hω)
  let g : V →ₗ[K] K := LinearMap.proj (R := K) (φ := fun _ : Fin n => K) ⟨0, hn⟩ ∘ₗ h
  have hker : 3 ≤ finrank K (LinearMap.ker g) := by
    have e := LinearMap.finrank_range_add_finrank_ker g
    have : finrank K (LinearMap.range g) ≤ 1 :=
      (Submodule.finrank_le _).trans (Module.finrank_self K).le
    omega
  have hmap : (LinearMap.ker g).map h ≤ relAnn 1 (T.F (k + 1)) := by
    rintro _ ⟨ω, hω, rfl⟩
    refine Submodule.subset_span ⟨fun i hi => ?_, fun x hx => ?_⟩
    · have : i = ⟨0, hn⟩ := Fin.ext (by simp only; omega)
      subst this
      exact LinearMap.mem_ker.mp hω
    · exact hT.1.Ehat_orth_F (k := 3) (by omega) _
        (T.open_vecMul_aeval_mem_Ehat (hdeg ω ω.2)) x hx
  calc 3 ≤ finrank K (LinearMap.ker g) := hker
    _ = finrank K ((LinearMap.ker g).map h) :=
        (Submodule.equivMapOfInjective h hinj _).finrank_eq
    _ ≤ _ := Submodule.finrank_mono hmap

/-! ## Situation (i) -/

/-- **Situation (i)** (TeX 1153–1154 and the facts of TeX 1159–1179 for it): a minimal generalized
tableau of order `p` gives a `Sit` with `A = T.A`, `D = C`, `z = η`, `F_k = T.F k` and relevant
stages `2, …, n` (`s0 = 1`). -/
theorem IsMinimal.exists_sit [CharZero K] {T : GTab K n} (hT : T.IsMinimal p) :
    ∃ S : Sit K n, S.p = p ∧ S.s0 = 1 ∧ S.A = T.A ∧ S.d = T.c ∧ S.z = T.η ∧
      ∀ k, S.F k = T.F k := by
  refine ⟨
    { A := T.A, d := T.c, z := T.η, F := T.F, p := p, s0 := 1, s0_le := le_rfl,
      strictLower := T.strictLower,
      F_mono := ?_, A_mem := ?_, D_mem := ?_, resid := ?_, delta := ?_, F_irrel := ?_,
      col_eig := ?_, row_eig := ?_, pow_notMem := ?_, annih := ?_, growth := ?_ },
    rfl, rfl, rfl, rfl, rfl, fun _ => rfl⟩
  · -- F_mono
    intro k
    exact T.pair_F_mono (Nat.le_succ k)
  · -- A_mem
    intro k y hy
    exact T.A_mulVec_mem_F hy
  · -- D_mem
    intro k y hy
    exact T.C_mulVec_mem_F hy
  · -- resid: `(j+1) μ_{j+1} η`
    intro j hj
    have hmem : T.mu (j + 1) *ᵥ T.η ∈ T.F (j + 1) :=
      Submodule.subset_span ⟨[], j + 1, by omega, by simp, by rw [word_nil, Matrix.one_mul]⟩
    have hj1 : ((j : K) + 1) ≠ 0 := Nat.cast_add_one_ne_zero j
    have e : ((j : K) + 1) • ((T.A * diagonal T.c ^ j) *ᵥ T.η) - diagonal T.c ^ (j + 1) *ᵥ T.η =
        ((j : K) + 1) • (T.mu (j + 1) *ᵥ T.η) := by
      simp only [GTab.mu, GTab.C, Nat.add_sub_cancel, sub_mulVec, smul_mulVec, smul_sub,
        smul_smul, Nat.cast_add, Nat.cast_one]
      rw [mul_one_div_cancel hj1, one_smul]
    rw [e]
    exact Submodule.smul_mem _ _ hmem
  · -- delta
    show T.A *ᵥ T.η - diagonal T.c *ᵥ T.η ∈ T.F 1
    rw [T.eta, sub_self]
    exact zero_mem _
  · -- F_irrel
    intro k y hy i hi
    have hn : 0 < n := i.pos
    have : i = ⟨0, hn⟩ := Fin.ext (by simp only; omega)
    subst this
    exact T.F_apply_zero hn (hT.c_first hn) hy
  · -- (a) col_eig
    intro k hk y hy lam hA hD
    exact hT.col_eigen_eq_zero hA hD (sit_b_orth_F hT.1 hk hy)
  · -- (b) row_eig
    intro u lam hu hF hA hD
    rw [sit_restrFrom_one] at hA hD
    exact hT.prefix_eigen (fun i hi => hu i (by have := i.isLt; omega)) hF hA hD
  · -- (c) pow_notMem
    intro l k hlk hk hmem
    have h0 : T.b ⬝ᵥ (T.C ^ l *ᵥ T.η) = 0 := sit_b_orth_F hT.1 hk hmem
    have h1 := hT.1.open_pair_poly (k := 0) (ℓ := l) (by omega) (ω := 1) (Q := X ^ l)
      natDegree_one.le (natDegree_X_pow l).le
    rw [map_one, vecMul_one, aeval_X_pow, one_mul, alg_ang_X_pow, h0] at h1
    exact inv_ne_zero (Nat.cast_add_one_ne_zero l) h1.symm
  · -- (d) annih
    intro k hk hkp
    exact sit_annih_min hT hk hkp
  · -- growth
    intro k hk1 hk2
    exact hT.F_ne_F_succ hk1 hk2

end GTab

end RKShort

end
