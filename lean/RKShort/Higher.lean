import RKShort.General
import RKShort.SitMin
import RKShort.SitEig
import RKShort.SitNoEig
import RKShort.Two

/-!
# `thm:higher`: `5q - 11` stages at `p = 2q ≥ 12`, `5q - 8` at `p = 2q + 1 ≥ 11` (TeX 1128–1149, 1307–1325)

`writeup/proof/short_proofs.tex`, Section "A stronger bound from order 12 on", subsection
"The count". The bounds are written `5 * q ≤ n + 11` and `5 * q ≤ n + 8`.

* The count (TeX 1309–1314): for `5 ≤ k` with `k + 4 ≤ p` (so `5 ≤ k ≤ q` in the TeX),
  `dim F_k ≥ 2k - 5` (`IsMinimal.higher_F`), `dim F̂_k ≥ 2k - 5` (`IsMinimal.higher_Fhat`), and
  `dim F̂_k ≥ 2k - 4` if `b μ̂₁ ≠ 0` and `ker A ∩ ker (I - C) = 0` (`IsMinimal.higher_Fhat_noEig`).
  The case `k = 5` is `cor:surplus` (for the reflection when `b μ̂₁ = 0`), `lem:growth`, or
  `lem:typezero` with `lem:growth`; each step `k → k + 1` is `lem:two` (`Sit.two`) in the situation
  that fits: (i) for `T` (`exists_sit`), (i) for the reflection, (ii) (`exists_sit_eig`) or (iii)
  (`exists_sit_noEig`).
* `IsMinimal.higher_even`, `IsMinimal.higher_odd` (TeX 1316–1321): `eq:cut-E`, `lem:sep`,
  `lem:end`.
* `HasOrder.higher_even`, `HasOrder.higher_odd`, `classical_higher_even`, `classical_higher_odd`:
  the same bounds for every generalized tableau, and for classical explicit methods satisfying the
  caterpillar conditions.

Blueprint: `lean/notes/short/tz_blueprint.md`. Helper prefix `tz_`.
-/

open Matrix Module

noncomputable section

namespace RKShort

variable {K : Type*} [Field K]

/-! ## The count (TeX 1309–1314) -/

/-- `lem:two` iterated in one situation: from `dim F₅ ≥ a`, `dim F_k ≥ a + 2(k - 5)` for
`5 ≤ k ≤ p - 4`. -/
theorem Sit.tz_iter [CharZero K] {n : ℕ} (S : Sit K n) {a k : ℕ} (h5 : a ≤ finrank K (S.F 5))
    (hk : 5 ≤ k) (hkp : k + 4 ≤ S.p) : a + 2 * (k - 5) ≤ finrank K (S.F k) := by
  induction k, hk using Nat.le_induction with
  | base => simpa using h5
  | succ k hk ih =>
    have h1 := S.two k hk (by omega)
    have h2 := ih (by omega)
    omega

namespace GTab

variable {n p : ℕ}

/-- **The count for the columns** (TeX 1309–1314): `dim F_k ≥ 2k - 5` for `5 ≤ k ≤ p - 4`. -/
theorem IsMinimal.higher_F [CharZero K] {T : GTab K n} (hT : T.IsMinimal p) {k : ℕ}
    (hk : 5 ≤ k) (hkp : k + 4 ≤ p) : 2 * k ≤ finrank K (T.F k) + 5 := by
  obtain ⟨S, hSp, -, -, -, -, hSF⟩ := hT.exists_sit
  have h5 := (hT.surplus (by omega)).1
  have := S.tz_iter (a := 5) (k := k) (by rw [hSF]; exact h5) hk (by omega)
  rw [hSF] at this
  omega

/-- **The count for the rows in situation (iii)** (TeX 1311–1314): if `b μ̂₁ ≠ 0` and
`ker A ∩ ker (I - C) = 0`, then `dim F̂_k ≥ 2k - 4` for `5 ≤ k ≤ p - 4`. -/
theorem IsMinimal.higher_Fhat_noEig [CharZero K] {T : GTab K n} (hT : T.IsMinimal p)
    (hb : T.b ᵥ* T.muHat 1 ≠ 0) (hker : ∀ x, T.A *ᵥ x = 0 → T.C *ᵥ x = x → x = 0) {k : ℕ}
    (hk : 5 ≤ k) (hkp : k + 4 ≤ p) : 2 * k ≤ finrank K (T.Fhat k) + 4 := by
  have h4 := hT.typezero (by omega) hb hker
  have h5 : 6 ≤ finrank K (T.Fhat 5) := by
    have := hT.tz_Fhat_chain (j := 4) (k := 5) (by norm_num) (by norm_num) (by omega) h4
    omega
  obtain ⟨S, hSp, -, -, -, -, -, hfin⟩ := hT.exists_sit_noEig hb hker
  have := S.tz_iter (a := 6) (k := k) (by rw [hfin]; exact h5) hk (by omega)
  rw [hfin] at this
  omega

/-- **The count for the rows** (TeX 1309–1314): `dim F̂_k ≥ 2k - 5` for `5 ≤ k ≤ p - 4`. -/
theorem IsMinimal.higher_Fhat [CharZero K] {T : GTab K n} (hT : T.IsMinimal p) {k : ℕ}
    (hk : 5 ≤ k) (hkp : k + 4 ≤ p) : 2 * k ≤ finrank K (T.Fhat k) + 5 := by
  by_cases hb : T.b ᵥ* T.muHat 1 = 0
  · have := (T.refl_isMinimal hb hT).higher_F hk hkp
    rwa [T.finrank_refl_F hb] at this
  · have h5 : 5 ≤ finrank K (T.Fhat 5) := by
      have := hT.finrank_Fhat_ge (j := 5) (by norm_num) (by omega)
      simp only [hb, ne_eq, not_false_eq_true, ite_true] at this
      omega
    by_cases hx : ∃ x : Fin n → K, x ≠ 0 ∧ T.A *ᵥ x = 0 ∧ T.C *ᵥ x = x
    · obtain ⟨x, hx0, hA, hC⟩ := hx
      obtain ⟨S, hSp, -, hSF⟩ := hT.exists_sit_eig hb hx0 hA hC
      have := S.tz_iter (a := 5) (k := k) (by rw [hSF]; exact h5) hk (by omega)
      rw [hSF] at this
      omega
    · have hker : ∀ x, T.A *ᵥ x = 0 → T.C *ᵥ x = x → x = 0 := fun x hA hC => by
        by_contra h
        exact hx ⟨x, h, hA, hC⟩
      have := hT.higher_Fhat_noEig hb hker hk hkp
      omega

/-! ## `thm:higher` (TeX 1132–1134, 1316–1321) -/

/-- **`thm:higher`, even order** (TeX 1132–1134, 1318): a minimal generalized tableau of order
`p = 2q ≥ 12` has at least `5q - 11` stages. -/
theorem IsMinimal.higher_even [CharZero K] {T : GTab K n} (hT : T.IsMinimal p) {q : ℕ}
    (hpq : p = 2 * q) (hp : 12 ≤ p) : 5 * q ≤ n + 11 := by
  subst hpq
  have hn := hT.pos (by omega)
  have hη := hT.eta_first_ne hn
  have hE := hT.1.finrank_E hn hη (ℓ := q) (by omega)
  have hF := hT.higher_F (k := q) (by omega) (by omega)
  have hFh := hT.higher_Fhat (k := q - 1) (by omega) (by omega)
  have hcut := hT.1.cut_E (k := q - 1) (ℓ := q) (by omega)
  omega

/-- **`thm:higher`, odd order** (TeX 1132–1134, 1320–1321): a minimal generalized tableau of order
`p = 2q + 1 ≥ 11` has at least `5q - 8` stages. -/
theorem IsMinimal.higher_odd [CharZero K] {T : GTab K n} (hT : T.IsMinimal p) {q : ℕ}
    (hpq : p = 2 * q + 1) (hp : 11 ≤ p) : 5 * q ≤ n + 8 := by
  subst hpq
  have hn := hT.pos (by omega)
  have hη := hT.eta_first_ne hn
  have hE := hT.1.finrank_E hn hη (ℓ := q) (by omega)
  have hF := hT.higher_F (k := q) (by omega) (by omega)
  by_cases hx : ∃ x : Fin n → K, x ≠ 0 ∧ T.A *ᵥ x = 0 ∧ T.C *ᵥ x = x
  · obtain ⟨x, hx0, hA, hC⟩ := hx
    obtain ⟨hnot, horth⟩ := hT.end_b (q := q) (by omega) hx0 hA hC
    have h1 := finrank_add_finrank_le_of_orth _ _ horth
    rw [cnt_finrank_sup_span hnot] at h1
    have hFh := hT.higher_Fhat (k := q) (by omega) (by omega)
    omega
  · have hker : ∀ x, T.A *ᵥ x = 0 → T.C *ᵥ x = x → x = 0 := fun x hA hC => by
      by_contra h
      exact hx ⟨x, h, hA, hC⟩
    have hb : T.b ᵥ* T.muHat 1 ≠ 0 := by
      intro hb
      obtain ⟨-, hA, hC⟩ := hT.end_a hn hb
      have := congrFun (hker _ hA hC) ⟨n - 1, by omega⟩
      simp at this
    have hFh := hT.higher_Fhat_noEig hb hker (k := q) (by omega) (by omega)
    have hcut := hT.1.cut_E (k := q) (ℓ := q) (by omega)
    omega

/-- **`thm:higher`, even order** (TeX 1132–1134): every generalized tableau of order
`p = 2q ≥ 12` over a field of characteristic 0 has at least `5q - 11` stages. -/
theorem HasOrder.higher_even [CharZero K] {s : ℕ} {T : GTab K s} (hT : T.HasOrder p) {q : ℕ}
    (hpq : p = 2 * q) (hp : 12 ≤ p) : 5 * q ≤ s + 11 := by
  obtain ⟨m, hm, T', hT'⟩ := exists_isMinimal T hT
  have := hT'.higher_even hpq hp
  omega

/-- **`thm:higher`, odd order** (TeX 1132–1134): every generalized tableau of order
`p = 2q + 1 ≥ 11` over a field of characteristic 0 has at least `5q - 8` stages. -/
theorem HasOrder.higher_odd [CharZero K] {s : ℕ} {T : GTab K s} (hT : T.HasOrder p) {q : ℕ}
    (hpq : p = 2 * q + 1) (hp : 11 ≤ p) : 5 * q ≤ s + 8 := by
  obtain ⟨m, hm, T', hT'⟩ := exists_isMinimal T hT
  have := hT'.higher_odd hpq hp
  omega

end GTab

/-- **`thm:higher`, even order** (TeX 1132–1134) for classical explicit methods: a strictly lower
triangular `M` with `s` stages satisfying the caterpillar conditions through order `p = 2q ≥ 12`,
over a field of characteristic 0, has at least `5q - 11` stages. -/
theorem classical_higher_even [CharZero K] {s p : ℕ} {M : Matrix (Fin s) (Fin s) K}
    (hM : RK.StrictLower M) {b : Fin s → K} (h : RK.MCaterpillarOrder M b p) {q : ℕ}
    (hpq : p = 2 * q) (hp : 12 ≤ p) : 5 * q ≤ s + 11 :=
  ((hasOrder_classicalTab_iff M hM b p).2 h).higher_even hpq hp

/-- **`thm:higher`, odd order** (TeX 1132–1134) for classical explicit methods: a strictly lower
triangular `M` with `s` stages satisfying the caterpillar conditions through order
`p = 2q + 1 ≥ 11`, over a field of characteristic 0, has at least `5q - 8` stages. -/
theorem classical_higher_odd [CharZero K] {s p : ℕ} {M : Matrix (Fin s) (Fin s) K}
    (hM : RK.StrictLower M) {b : Fin s → K} (h : RK.MCaterpillarOrder M b p) {q : ℕ}
    (hpq : p = 2 * q + 1) (hp : 11 ≤ p) : 5 * q ≤ s + 8 :=
  ((hasOrder_classicalTab_iff M hM b p).2 h).higher_odd hpq hp

end RKShort

end
