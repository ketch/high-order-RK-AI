import RKShort.Superlinear.Instances
import RKShort.Cut
import RKShort.Bridge
import RKShort.Minimal

/-!
# Superlinear bound: Corollary 2

Blueprint: `lean/notes/superlinear/blueprint.md`, Section 5. Source: `realization/superlinear/PROOF.md`,
Corollary 2: `d_k ≥ (k-2)^{3/2}/3 - 3k/4` for `k ≥ 2`, `2k ≤ p`, and order `p` needs at least
`(2/3)(q-3)^{3/2} - q/2` stages, `q = ⌊p/2⌋ ≥ 3`. Here `x^{3/2}` is written `x * √x`.
-/

open Matrix Module

noncomputable section

namespace RKShort

/-- **Corollary 2, first part (the recursion).** If `d` grows (`d k ≤ d (k+2)`) and satisfies the
conclusion of Theorem 1 for `k + 2 ≤ K0`, then `(k-2)√(k-2)/3 - 3k/4 ≤ d k` for `2 ≤ k ≤ K0`. -/
theorem sl_cor_real {d : ℕ → ℕ} {K0 : ℕ}
    (hmono : ∀ k, k + 2 ≤ K0 → d k ≤ d (k + 2))
    (h : ∀ k δ, k + 2 ≤ K0 → d (k + 2) = d k + δ → k + 1 ≤ δ ^ 2 + 3 * δ + 1) :
    ∀ k, 2 ≤ k → k ≤ K0 →
      ((k : ℝ) - 2) * Real.sqrt ((k : ℝ) - 2) / 3 - 3 * (k : ℝ) / 4 ≤ d k := by
  intro k
  induction k using Nat.strong_induction_on with
  | _ k ih =>
    intro hk2 hkK
    by_cases hk4 : k < 4
    · have h0 : ((k : ℝ) - 2) * Real.sqrt ((k : ℝ) - 2) / 3 - 3 * (k : ℝ) / 4 ≤ 0 := by
        interval_cases k
        · norm_num
        · norm_num
      exact h0.trans (Nat.cast_nonneg _)
    · replace hk4 : 4 ≤ k := by omega
      obtain ⟨j, rfl⟩ : ∃ j, k = j + 2 := ⟨k - 2, by omega⟩
      have hIH := ih j (by omega) (by omega) (by omega)
      have hm := hmono j hkK
      obtain ⟨δ, hδ⟩ : ∃ δ, d (j + 2) = d j + δ := ⟨d (j + 2) - d j, by omega⟩
      have hT := h j δ hkK hδ
      rw [hδ, show (((j + 2 : ℕ) : ℝ) - 2) = (j : ℝ) by push_cast; ring]
      push_cast
      have hx : (2 : ℝ) ≤ j := by exact_mod_cast (by omega : 2 ≤ j)
      have ha2 : Real.sqrt (j : ℝ) ^ 2 = j := Real.sq_sqrt (by linarith)
      have hb2 : Real.sqrt ((j : ℝ) - 2) ^ 2 = (j : ℝ) - 2 := Real.sq_sqrt (by linarith)
      have ha0 : 0 ≤ Real.sqrt (j : ℝ) := Real.sqrt_nonneg _
      have hb0 : 0 ≤ Real.sqrt ((j : ℝ) - 2) := Real.sqrt_nonneg _
      have hba : Real.sqrt ((j : ℝ) - 2) ≤ Real.sqrt (j : ℝ) := Real.sqrt_le_sqrt (by linarith)
      have hT' : (j : ℝ) + 1 ≤ (δ : ℝ) ^ 2 + 3 * δ + 1 := by exact_mod_cast hT
      have hδ0 : (0 : ℝ) ≤ δ := Nat.cast_nonneg _
      set a := Real.sqrt (j : ℝ) with ha
      set b := Real.sqrt ((j : ℝ) - 2) with hb
      have hδa : a ≤ δ + 3 / 2 := by nlinarith
      have h3 : a * (a ^ 2 - b ^ 2) = a * 2 := by rw [ha2, hb2]; ring
      have key : a ^ 2 * a - b ^ 2 * b ≤ 3 * a := by
        nlinarith [mul_nonneg (sq_nonneg (a - b)) (by linarith : 0 ≤ a + 2 * b)]
      rw [ha2, hb2] at key
      linarith

namespace GTab

variable {K : Type*} [Field K]

/-- **Corollary 2, first part, columns** (PROOF.md): for a generalized tableau of order `p` with
`η₁ ≠ 0` (e.g. a minimal one), `d_k = dim F_k ≥ (k-2)^{3/2}/3 - 3k/4` for `2 ≤ k`, `2k ≤ p`. -/
theorem HasOrder.sl_dF_bound [CharZero K] {n p k : ℕ} {T : GTab K n} (hT : T.HasOrder p) (hn : 0 < n)
    (hη : T.η ⟨0, hn⟩ ≠ 0) (hk2 : 2 ≤ k) (hkp : 2 * k ≤ p) :
    ((k : ℝ) - 2) * Real.sqrt ((k : ℝ) - 2) / 3 - 3 * (k : ℝ) / 4 ≤ finrank K (T.F k) :=
  sl_cor_real (d := fun k => finrank K (T.F k)) (K0 := k)
    (fun i _ => Submodule.finrank_mono (T.pair_F_mono (by omega)))
    (fun i δ hi hδ => hT.sl_thm1_cols hn hη (by omega) hδ) k hk2 le_rfl

/-- **Corollary 2, first part, rows** (PROOF.md): for a generalized tableau of order `p`,
`dim F̂_k ≥ (k-2)^{3/2}/3 - 3k/4` for `2 ≤ k`, `2k ≤ p - 1`. -/
theorem HasOrder.sl_dFhat_bound [CharZero K] {n p k : ℕ} {T : GTab K n} (hT : T.HasOrder p)
    (hk2 : 2 ≤ k) (hkp : 2 * k + 1 ≤ p) :
    ((k : ℝ) - 2) * Real.sqrt ((k : ℝ) - 2) / 3 - 3 * (k : ℝ) / 4 ≤ finrank K (T.Fhat k) :=
  sl_cor_real (d := fun k => finrank K (T.Fhat k)) (K0 := k)
    (fun i _ => Submodule.finrank_mono (T.pair_Fhat_mono (by omega)))
    (fun i δ hi hδ => hT.sl_thm1_rows (by omega) hδ) k hk2 le_rfl

/-- **Corollary 2, stage bound** (PROOF.md): a generalized tableau of order `p` over a field of
characteristic 0 with `s` stages, `q = ⌊p/2⌋ ≥ 3`, has `s ≥ (2/3)(q-3)^{3/2} - q/2`. -/
theorem HasOrder.sl_stages [CharZero K] {s p q : ℕ} {T : GTab K s} (hT : T.HasOrder p)
    (hq : q = p / 2) (h3 : 3 ≤ q) :
    (2 : ℝ) / 3 * (((q : ℝ) - 3) * Real.sqrt ((q : ℝ) - 3)) - (q : ℝ) / 2 ≤ s := by
  obtain ⟨m, hm, T', hT'⟩ := exists_isMinimal T hT
  have hn := hT'.pos (by omega)
  have hη := hT'.eta_first_ne hn
  have hO := hT'.1
  -- columns: `d_k = dim F_k`, `K0 = q`
  have hcol := sl_cor_real (d := fun k => finrank K (T'.F k)) (K0 := q)
    (fun k _ => Submodule.finrank_mono (T'.pair_F_mono (by omega)))
    (fun k δ hk hδ => hO.sl_thm1_cols hn hη (by omega) hδ) q (by omega) le_rfl
  -- rows: `dim F̂_k`, `K0 = r = ⌊(p-1)/2⌋`
  set r := (p - 1) / 2 with hr
  have hrow := sl_cor_real (d := fun k => finrank K (T'.Fhat k)) (K0 := r)
    (fun k _ => Submodule.finrank_mono (T'.pair_Fhat_mono (by omega)))
    (fun k δ hk hδ => hO.sl_thm1_rows (by omega) hδ) r (by omega) le_rfl
  have hcut := hO.cut_E (k := r) (ℓ := q) (by omega)
  have hE := hO.finrank_E hn hη (ℓ := q) (by omega)
  have hsum : (q : ℝ) + 1 + finrank K (T'.F q) + finrank K (T'.Fhat r) ≤ s := by
    have : q + 1 + finrank K (T'.F q) + finrank K (T'.Fhat r) ≤ s := by omega
    exact_mod_cast this
  -- `x √x` is monotone
  have hmono : ∀ x y : ℝ, 0 ≤ y → y ≤ x → y * Real.sqrt y ≤ x * Real.sqrt x := fun x y hy hyx =>
    mul_le_mul hyx (Real.sqrt_le_sqrt hyx) (Real.sqrt_nonneg _) (by linarith)
  have hq3 : (3 : ℝ) ≤ q := by exact_mod_cast h3
  have hrq1 : (q : ℝ) - 1 ≤ r := by
    have : q - 1 ≤ r := by omega
    have h' : ((q - 1 : ℕ) : ℝ) = (q : ℝ) - 1 := by push_cast [show 1 ≤ q by omega]; ring
    rw [← h']; exact_mod_cast this
  have hrq : (r : ℝ) ≤ q := by exact_mod_cast (show r ≤ q by omega)
  have m1 := hmono ((q : ℝ) - 2) ((q : ℝ) - 3) (by linarith) (by linarith)
  have m2 := hmono ((r : ℝ) - 2) ((q : ℝ) - 3) (by linarith) (by linarith)
  linarith

end GTab

/-- **Corollary 2 for explicit methods** (caterpillar conditions): a strictly lower triangular `M`
with `s` stages satisfying the caterpillar conditions through order `p`, `q = ⌊p/2⌋ ≥ 3`, has
`s ≥ (2/3)(q-3)^{3/2} - q/2`. -/
theorem sl_classical_stages_cat {K : Type*} [Field K] [CharZero K] {s p q : ℕ}
    {M : Matrix (Fin s) (Fin s) K} (hM : RK.StrictLower M) {b : Fin s → K}
    (h : RK.MCaterpillarOrder M b p) (hq : q = p / 2) (h3 : 3 ≤ q) :
    (2 : ℝ) / 3 * (((q : ℝ) - 3) * Real.sqrt ((q : ℝ) - 3)) - (q : ℝ) / 2 ≤ s :=
  ((hasOrder_classicalTab_iff M hM b p).2 h).sl_stages hq h3

/-- **Corollary 2 for explicit methods of order `p`** (`RK.MHasOrder`). -/
theorem sl_classical_stages {K : Type*} [Field K] [CharZero K] {s p q : ℕ}
    {M : Matrix (Fin s) (Fin s) K} (hM : RK.StrictLower M) {b : Fin s → K}
    (h : RK.MHasOrder M b p) (hq : q = p / 2) (h3 : 3 ≤ q) :
    (2 : ℝ) / 3 * (((q : ℝ) - 3) * Real.sqrt ((q : ℝ) - 3)) - (q : ℝ) / 2 ≤ s :=
  sl_classical_stages_cat hM h.mCaterpillarOrder hq h3

/-- **Superlinear growth**: for every constant `C` there is `p0` such that every explicit method of
order `p ≥ p0` (over a field of characteristic 0) has more than `C p` stages. -/
theorem sl_classical_superlinear (K : Type*) [Field K] [CharZero K] :
    ∀ C : ℝ, ∃ p0 : ℕ, ∀ p, p0 ≤ p → ∀ (s : ℕ) (M : Matrix (Fin s) (Fin s) K) (b : Fin s → K),
      RK.StrictLower M → RK.MHasOrder M b p → C * p < s := by
  intro C
  -- `x = q - 3` with `√x ≥ 6 (|C| + 1)` suffices
  obtain ⟨N, hN⟩ := exists_nat_ge (36 * (|C| + 1) ^ 2 + 7)
  refine ⟨2 * N, fun p hp s M b hM h => ?_⟩
  have hst := sl_classical_stages hM h rfl (by
    have : (36 * (|C| + 1) ^ 2 + 7 : ℝ) ≤ N := hN
    have h7 : (7 : ℝ) ≤ N := by nlinarith [sq_nonneg (|C| + 1)]
    have : 7 ≤ N := by exact_mod_cast h7
    omega)
  set q := p / 2 with hq
  have hqN : N ≤ q := by omega
  have hqR : (N : ℝ) ≤ q := by exact_mod_cast hqN
  have hpq : (p : ℝ) ≤ 2 * q + 1 := by
    have : p ≤ 2 * q + 1 := by omega
    exact_mod_cast this
  set x : ℝ := (q : ℝ) - 3 with hx
  have hx0 : 36 * (|C| + 1) ^ 2 ≤ x := by linarith
  have hC1 : 0 < |C| + 1 := by positivity
  have hsx : 6 * (|C| + 1) ≤ Real.sqrt x := by
    rw [show 6 * (|C| + 1) = Real.sqrt ((6 * (|C| + 1)) ^ 2) by
      rw [Real.sqrt_sq (by positivity)]]
    exact Real.sqrt_le_sqrt (by nlinarith)
  have hx36 : 36 ≤ x := by nlinarith [abs_nonneg C]
  have hCp : C * p ≤ |C| * (2 * x + 7) := by
    calc C * p ≤ |C| * p := mul_le_mul_of_nonneg_right (le_abs_self C) (Nat.cast_nonneg _)
      _ ≤ |C| * (2 * x + 7) := mul_le_mul_of_nonneg_left (by linarith) (abs_nonneg C)
  have hxs : 4 * (|C| + 1) * x ≤ 2 / 3 * (x * Real.sqrt x) := by
    nlinarith [mul_le_mul_of_nonneg_left hsx (by linarith : (0 : ℝ) ≤ x)]
  nlinarith [abs_nonneg C]

end RKShort

end
