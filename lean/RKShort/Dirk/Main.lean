import RKShort.Dirk.Small

/-!
# `thm:low` and `thm:main` for DIRK methods (TeX 45–51, 179–197)

Blueprint: `lean/notes/dirk/blueprint.md`, step N. Helper prefix `dk_`.

Public statements, over every field `K` of characteristic 0:

* `DTab.HasOrder.main_even`, `DTab.HasOrder.main_odd` (`thm:main`): a DIRK tableau of order
  `p = 2q ≥ 12` has at least `5q - 15` stages, of order `p = 2q + 1 ≥ 13` at least `5q - 12`
  (written `5 * q ≤ n + 15`, `5 * q ≤ n + 12`).
* `DTab.HasOrder.low_odd`, `low_even`, `low_small` (`thm:low`): `3q - 2` for `p = 2q + 1 ≥ 5`,
  `3q - 4` for `p = 2q ≥ 6`, and `1, 1, 2, 3` for `p = 1, …, 4`.
* `dirk_main_even`, `dirk_main_odd`, `dirk_low_odd`, `dirk_low_even`, `dirk_low_small`: the same
  for a DIRK method `(M, b)` with `M` lower triangular (`RK.LowerTri`, `c = M 𝟙`) satisfying the
  caterpillar conditions through order `p` (`RK.MCaterpillarOrder`); `RK.MHasOrder` (all rooted
  trees) implies them (`dk_mHasOrder_cat`).
-/

open Matrix Module

noncomputable section

universe u

namespace RKShort

open RK (Word Letter RTree)

variable {K : Type u} [Field K]

namespace DTab

variable {n p : ℕ}

/-- **`thm:main`, odd orders** (TeX 49–51, 192–194): a minimal DIRK tableau of order
`p = 2q + 1 ≥ 13` has at least `5q - 12` stages. -/
theorem IsMinimal.main_odd [CharZero K] {T : DTab K n} (hT : T.IsMinimal p) {q : ℕ}
    (hpq : p = 2 * q + 1) (hp : 13 ≤ p) : 5 * q ≤ n + 12 := by
  obtain ⟨T', hT', hN, hι, hι', hF, hFh⟩ := hT.exists_normalized
  have hc := hT'.count_odd hN hpq
  rw [hF, hFh, hι, hι', finrank_Fhat] at hc
  have hd := hT.dims (by omega) (k := q) (by omega) (by omega)
  have hdr := hT.refl.dims (by omega) (k := q) (by omega) (by omega)
  have h1 := T.iota_le_one
  have h2 := T.refl.iota_le_one
  split_ifs at hc with h
  · omega
  · have : T.iota + T.refl.iota ≤ 1 := by omega
    omega

/-- **`thm:main`, even orders** (TeX 49–51, 192–196): a minimal DIRK tableau of order
`p = 2q ≥ 12` has at least `5q - 15` stages. -/
theorem IsMinimal.main_even [CharZero K] {T : DTab K n} (hT : T.IsMinimal p) {q : ℕ}
    (hpq : p = 2 * q) (hp : 12 ≤ p) : 5 * q ≤ n + 15 := by
  obtain ⟨T', hT', hN, hι, -, hF, hFh⟩ := hT.exists_normalized
  have hc := hT'.count_even hN hpq (by omega)
  rw [hF, hFh, hι, finrank_Fhat] at hc
  have hd := hT.dims (by omega) (k := q) (by omega) (by omega)
  have h2 := T.refl.iota_le_one
  rcases Nat.lt_or_ge q 7 with hq | hq
  · have hq6 : q = 6 := by omega
    subst hq6
    have hdr : 4 ≤ finrank K (T.refl.F (6 - 1)) + T.refl.iota := hT.refl.dims5 (by omega)
    omega
  · have hdr := hT.refl.dims (by omega) (k := q - 1) (by omega) (by omega)
    omega

/-- **`thm:main`, odd orders** (TeX 49–51): every DIRK tableau of order `p = 2q + 1 ≥ 13` over a
field of characteristic 0 has at least `5q - 12` stages. -/
theorem HasOrder.main_odd [CharZero K] {T : DTab K n} (hT : T.HasOrder p) {q : ℕ}
    (hpq : p = 2 * q + 1) (hp : 13 ≤ p) : 5 * q ≤ n + 12 := by
  obtain ⟨m, hm, T', hT'⟩ := exists_isMinimal T hT
  have := hT'.main_odd hpq hp
  omega

/-- **`thm:main`, even orders** (TeX 49–51): every DIRK tableau of order `p = 2q ≥ 12` over a
field of characteristic 0 has at least `5q - 15` stages. -/
theorem HasOrder.main_even [CharZero K] {T : DTab K n} (hT : T.HasOrder p) {q : ℕ}
    (hpq : p = 2 * q) (hp : 12 ≤ p) : 5 * q ≤ n + 15 := by
  obtain ⟨m, hm, T', hT'⟩ := exists_isMinimal T hT
  have := hT'.main_even hpq hp
  omega

/-- **`thm:low`, odd orders** (TeX 45–47): `n ≥ 3q - 2` for `p = 2q + 1 ≥ 5`. -/
theorem HasOrder.low_odd [CharZero K] {T : DTab K n} (hT : T.HasOrder p) {q : ℕ}
    (hpq : p = 2 * q + 1) (hq : 2 ≤ q) : 3 * q ≤ n + 2 := by
  obtain ⟨m, hm, T', hT'⟩ := exists_isMinimal T hT
  have := hT'.low_odd hpq hq
  omega

/-- **`thm:low`, even orders** (TeX 45–47): `n ≥ 3q - 4` for `p = 2q ≥ 6`. -/
theorem HasOrder.low_even [CharZero K] {T : DTab K n} (hT : T.HasOrder p) {q : ℕ}
    (hpq : p = 2 * q) (hq : 3 ≤ q) : 3 * q ≤ n + 4 := by
  obtain ⟨m, hm, T', hT'⟩ := exists_isMinimal T hT
  have := hT'.low_even hpq hq
  omega

/-- **`thm:low`, orders 1 to 4** (TeX 45–47): `n ≥ 1, 1, 2, 3`. -/
theorem HasOrder.low_small [CharZero K] {T : DTab K n} (hT : T.HasOrder p) (hp1 : 1 ≤ p)
    (hp4 : p ≤ 4) : (if p ≤ 2 then 1 else p - 1) ≤ n := by
  obtain ⟨m, hm, T', hT'⟩ := exists_isMinimal T hT
  have := hT'.low_small hp1 hp4
  omega

end DTab

/-! ## DIRK methods in matrix form -/

section Matrix

variable {s p : ℕ}

theorem dk_mEw_node_single (M : Matrix (Fin s) (Fin s) K) (t : RTree) :
    RK.mEw M (RTree.node [t]) = M *ᵥ RK.mEw M t := by
  funext i; simp [RK.mEw, RK.mEwL]

theorem dk_mEw_addLeaf (M : Matrix (Fin s) (Fin s) K) (t : RTree) (i : Fin s) :
    RK.mEw M (RK.addLeaf t) i = (M *ᵥ fun _ => 1) i * RK.mEw M t i := by
  cases t with
  | node ts => simp [RK.addLeaf, RK.mEw, RK.mEwL, RK.leaf]

/-- The word column `w 𝟙` of the DIRK tableau is the vector of stage elementary weights of
`τ_w`. -/
theorem dk_dirkTab_word_mulVec_one (M : Matrix (Fin s) (Fin s) K) (hM : RK.LowerTri M)
    (b : Fin s → K) (w : Word) :
    (dirkTab M hM b).word w *ᵥ (fun _ => 1) = RK.mEw M (tau w) := by
  induction w with
  | nil => funext i; simp [tau, RK.leaf, RK.mEw, RK.mEwL]
  | cons Z w ih =>
    rw [DTab.word_cons, ← mulVec_mulVec, ih]
    cases Z with
    | A => rw [DTab.letter_A, tau, dk_mEw_node_single]; rfl
    | C =>
      funext i
      rw [DTab.letter_C, DTab.C_mulVec, tau, dk_mEw_addLeaf]
      rfl

/-- **Bridge**: the caterpillar conditions through order `p` give the order conditions of the
DIRK tableau. -/
theorem dk_hasOrder_of_cat (M : Matrix (Fin s) (Fin s) K) (hM : RK.LowerTri M) (b : Fin s → K)
    (h : RK.MCaterpillarOrder M b p) : (dirkTab M hM b).HasOrder p := by
  intro w hw
  show b ⬝ᵥ ((dirkTab M hM b).word w *ᵥ (fun _ => 1)) = _
  rw [dk_dirkTab_word_mulVec_one]
  exact h (tau w) (tau_isCat w) (by rw [order_tau]; exact hw)

/-- All rooted-tree conditions imply the caterpillar conditions. -/
theorem dk_mHasOrder_cat {M : Matrix (Fin s) (Fin s) K} {b : Fin s → K}
    (h : RK.MHasOrder M b p) : RK.MCaterpillarOrder M b p :=
  fun t _ ht => h t ht

/-- **`thm:main`, even orders**, for DIRK methods: a lower triangular `M` with `s` stages
satisfying the caterpillar conditions through order `p = 2q ≥ 12`, over a field of
characteristic 0, has at least `5q - 15` stages. -/
theorem dirk_main_even [CharZero K] {M : Matrix (Fin s) (Fin s) K} (hM : RK.LowerTri M)
    {b : Fin s → K} (h : RK.MCaterpillarOrder M b p) {q : ℕ} (hpq : p = 2 * q) (hp : 12 ≤ p) :
    5 * q ≤ s + 15 :=
  (dk_hasOrder_of_cat M hM b h).main_even hpq hp

/-- **`thm:main`, odd orders**, for DIRK methods: a lower triangular `M` with `s` stages
satisfying the caterpillar conditions through order `p = 2q + 1 ≥ 13`, over a field of
characteristic 0, has at least `5q - 12` stages. -/
theorem dirk_main_odd [CharZero K] {M : Matrix (Fin s) (Fin s) K} (hM : RK.LowerTri M)
    {b : Fin s → K} (h : RK.MCaterpillarOrder M b p) {q : ℕ} (hpq : p = 2 * q + 1)
    (hp : 13 ≤ p) : 5 * q ≤ s + 12 :=
  (dk_hasOrder_of_cat M hM b h).main_odd hpq hp

/-- **`thm:low`, odd orders**, for DIRK methods: `s ≥ 3q - 2` for `p = 2q + 1 ≥ 5`. -/
theorem dirk_low_odd [CharZero K] {M : Matrix (Fin s) (Fin s) K} (hM : RK.LowerTri M)
    {b : Fin s → K} (h : RK.MCaterpillarOrder M b p) {q : ℕ} (hpq : p = 2 * q + 1)
    (hq : 2 ≤ q) : 3 * q ≤ s + 2 :=
  (dk_hasOrder_of_cat M hM b h).low_odd hpq hq

/-- **`thm:low`, even orders**, for DIRK methods: `s ≥ 3q - 4` for `p = 2q ≥ 6`. -/
theorem dirk_low_even [CharZero K] {M : Matrix (Fin s) (Fin s) K} (hM : RK.LowerTri M)
    {b : Fin s → K} (h : RK.MCaterpillarOrder M b p) {q : ℕ} (hpq : p = 2 * q)
    (hq : 3 ≤ q) : 3 * q ≤ s + 4 :=
  (dk_hasOrder_of_cat M hM b h).low_even hpq hq

/-- **`thm:low`, orders 1 to 4**, for DIRK methods: `s ≥ 1, 1, 2, 3`. -/
theorem dirk_low_small [CharZero K] {M : Matrix (Fin s) (Fin s) K} (hM : RK.LowerTri M)
    {b : Fin s → K} (h : RK.MCaterpillarOrder M b p) (hp1 : 1 ≤ p) (hp4 : p ≤ 4) :
    (if p ≤ 2 then 1 else p - 1) ≤ s :=
  (dk_hasOrder_of_cat M hM b h).low_small hp1 hp4

end Matrix

end RKShort

end
