import RKShort.TypeZero
import RKShort.Six
import RKShort.EndOpening
import RKShort.Count

/-!
# `thm:general`: order `p ≥ 11` needs at least `⌈3p/2⌉` stages (TeX 1076–1092)

`writeup/proof/short_proofs.tex`, Section "Order 11 and higher". `⌈3p/2⌉` is written
`(3 * p + 1) / 2` (natural division).

* `IsMinimal.general`: a minimal generalized tableau of order `p ≥ 11` has `n ≥ ⌈3p/2⌉`.
  For `p = 2q`: `eq:cut-E` with `k = q - 1`, `ℓ = q`, `dim E_q ≥ 2q + 1` (`lem:sep`,
  `cor:surplus`) and `dim F̂_{q-1} ≥ q - 1` (`lem:growth`, or `cor:surplus` for the reflection
  when `b μ̂₁ = 0`). For `p = 2q + 1`, three cases (TeX 1086–1091): `b μ̂₁ = 0` (reflection and
  `lem:end`), an eigenvector `x` (`lem:growth`, `lem:end`), or neither (`lem:typezero`).
* `HasOrder.general`, `classical_general`: the same bound for every generalized tableau of order
  `p`, and for classical explicit methods satisfying the caterpillar conditions through order `p`.

Blueprint: `lean/notes/short/tz_blueprint.md`. Helper prefix `tz_`.
-/

open Matrix Module

noncomputable section

namespace RKShort

variable {K : Type*} [Field K]

namespace GTab

variable {n p : ℕ}

/-- `cor:surplus` for the rows, through the reflection (`lem:reflection`): if `b μ̂₁ = 0` and
`p ≥ 8`, then `dim F̂_k ≥ k` for `5 ≤ k ≤ p - 1` (TeX 1084, 1088). -/
theorem IsMinimal.tz_surplus_hat [CharZero K] {T : GTab K n} (hT : T.IsMinimal p) (hp : 8 ≤ p)
    (hD : T.b ᵥ* T.muHat 1 = 0) {k : ℕ} (hk : 5 ≤ k) (hkp : k + 1 ≤ p) :
    k ≤ finrank K (T.Fhat k) := by
  rw [← T.finrank_refl_F hD]
  exact ((T.refl_isMinimal hD hT).surplus hp).2 k hk hkp

/-- `lem:growth` for the rows, iterated: `dim F̂` grows by at least one per step up to `p - 1`. -/
theorem IsMinimal.tz_Fhat_chain [CharZero K] {T : GTab K n} (hT : T.IsMinimal p) {a j k : ℕ}
    (hj : 1 ≤ j) (hjk : j ≤ k) (hkp : k + 1 ≤ p) (ha : a ≤ finrank K (T.Fhat j)) :
    a + (k - j) ≤ finrank K (T.Fhat k) := by
  induction k, hjk using Nat.le_induction with
  | base => simpa using ha
  | succ k hk ih =>
    have hlt : T.Fhat k < T.Fhat (k + 1) :=
      lt_of_le_of_ne (T.pair_Fhat_mono (by omega)) (hT.Fhat_ne_Fhat_succ (by omega) (by omega))
    have h1 := Submodule.finrank_lt_finrank_of_lt hlt
    have h2 := ih (by omega)
    omega

/-- **`thm:general`** (TeX 1080–1092), for minimal generalized tableaux: a minimal generalized
tableau of order `p ≥ 11` over a field of characteristic 0 has at least `⌈3p/2⌉` stages. -/
theorem IsMinimal.general [CharZero K] {T : GTab K n} (hT : T.IsMinimal p) (hp : 11 ≤ p) :
    (3 * p + 1) / 2 ≤ n := by
  have hn := hT.pos (by omega)
  have hη := hT.eta_first_ne hn
  obtain ⟨q, rfl | rfl⟩ := Nat.even_or_odd' p
  · -- `p = 2q`, `q ≥ 6` (TeX 1084)
    have hE := hT.1.finrank_E hn hη (ℓ := q) (by omega)
    have hF := (hT.surplus (by omega)).2 q (by omega) (by omega)
    have hcut := hT.1.cut_E (k := q - 1) (ℓ := q) (by omega)
    have hFh : q - 1 ≤ finrank K (T.Fhat (q - 1)) := by
      by_cases hb : T.b ᵥ* T.muHat 1 = 0
      · exact hT.tz_surplus_hat (by omega) hb (by omega) (by omega)
      · have := hT.finrank_Fhat_ge (j := q - 1) (by omega) (by omega)
        simp only [hb, ne_eq, not_false_eq_true, ite_true] at this
        omega
    omega
  · -- `p = 2q + 1`, `q ≥ 5` (TeX 1086–1092)
    have hE := hT.1.finrank_E hn hη (ℓ := q) (by omega)
    have hF := (hT.surplus (by omega)).2 q (by omega) (by omega)
    have key : ∀ x : Fin n → K, x ≠ 0 → T.A *ᵥ x = 0 → T.C *ᵥ x = x →
        q ≤ finrank K (T.Fhat q) → 2 * q + 1 + 1 + q ≤ n := by
      intro x hx hA hC hq
      obtain ⟨hnot, horth⟩ := hT.end_b (q := q) (by omega) hx hA hC
      have h1 := finrank_add_finrank_le_of_orth _ _ horth
      rw [cnt_finrank_sup_span hnot] at h1
      omega
    by_cases hb : T.b ᵥ* T.muHat 1 = 0
    · obtain ⟨-, hA, hC⟩ := hT.end_a hn hb
      have he0 : (Pi.single (⟨n - 1, by omega⟩ : Fin n) (1 : K) : Fin n → K) ≠ 0 := by
        intro h
        have := congrFun h ⟨n - 1, by omega⟩
        simp at this
      have := key _ he0 hA hC (hT.tz_surplus_hat (by omega) hb (by omega) (by omega))
      omega
    · by_cases hx : ∃ x : Fin n → K, x ≠ 0 ∧ T.A *ᵥ x = 0 ∧ T.C *ᵥ x = x
      · obtain ⟨x, hx0, hA, hC⟩ := hx
        have hFh := hT.finrank_Fhat_ge (j := q) (by omega) (by omega)
        simp only [hb, ne_eq, not_false_eq_true, ite_true] at hFh
        have := key x hx0 hA hC (by omega)
        omega
      · have hker : ∀ x, T.A *ᵥ x = 0 → T.C *ᵥ x = x → x = 0 := fun x hA hC => by
          by_contra h
          exact hx ⟨x, h, hA, hC⟩
        have h4 := hT.typezero (by omega) hb hker
        have hq := hT.tz_Fhat_chain (j := 4) (k := q) (by norm_num) (by omega) (by omega) h4
        have hcut := hT.1.cut_E (k := q) (ℓ := q) (by omega)
        omega

/-- **`thm:general`** (TeX 1080–1092): every generalized tableau of order `p ≥ 11` over a field
of characteristic 0 has at least `⌈3p/2⌉` stages. -/
theorem HasOrder.general [CharZero K] {s : ℕ} {T : GTab K s} (hT : T.HasOrder p) (hp : 11 ≤ p) :
    (3 * p + 1) / 2 ≤ s := by
  obtain ⟨m, hm, T', hT'⟩ := exists_isMinimal T hT
  have := hT'.general hp
  omega

end GTab

/-- **`thm:general`** (TeX 1080–1092) for classical explicit methods: a strictly lower triangular
`M` with `s` stages and weights `b` satisfying the caterpillar conditions through order `p ≥ 11`,
over a field of characteristic 0, has at least `⌈3p/2⌉` stages. -/
theorem classical_general [CharZero K] {s p : ℕ} {M : Matrix (Fin s) (Fin s) K}
    (hM : RK.StrictLower M) {b : Fin s → K} (h : RK.MCaterpillarOrder M b p) (hp : 11 ≤ p) :
    (3 * p + 1) / 2 ≤ s :=
  ((hasOrder_classicalTab_iff M hM b p).2 h).general hp

end RKShort

end
