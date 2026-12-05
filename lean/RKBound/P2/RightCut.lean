import RKBound.P2.Weight
import RKBound.P2.Right

/-!
# Phase II, part a: `lem:rightcut` (proof.tex §5.3)

Blueprint: `p2a_tools_blueprint.md` nodes 67–69; interface fix 5 / p2c (the `r = 7` instance).
* `Tsp K k = T_k = span{t, …, t^{k+1}}`;
* `Esp a r k = E = {h_y : |y| ≤ k, v_y vanishes on stages 2..r}` (a span; `mem_Esp` says the set is
  already a subspace);
* `rightcut`: `dim T_k - dim E ≤ dim P W_{k+2}(A_{1:r})`; with `Wdim`, `rightcut_dim`:
  `dim E ≥ k + 1 - (r - k - 1)`; `rightcut_exists` gives a nonzero element when `r ≤ 2k + 1`.
Instances: `rightcut_B` (thm:B, `k = 3`, `r = 7`, p2c's T-right) and `rightcut_A` (thm:A Step 2(a),
`k = 2`, `r = 5`, p2d's T-rightcut). Supports are bounded (`i ≤ 6`, `i ≤ 4`), fix 3.
-/

open Polynomial Finset BigOperators

noncomputable section

namespace RK

variable {K : Type*} [Field K]

/-- `T_k = span{t^{i+1} : i ≤ k}`. -/
def Tsp (K : Type*) [Field K] (k : ℕ) : Submodule K K[X] :=
  Submodule.span K (Set.range fun i : Fin (k + 1) => (X : K[X]) ^ (i.1 + 1))

/-- `E`: polynomials of right combinations of length `≤ k` that vanish on stages `2..r`. -/
def Esp (a : Tab K) (r k : ℕ) : Submodule K K[X] :=
  Submodule.span K {h | ∃ v : Vec K, IsRight a k v h ∧ ∀ i, 1 ≤ i → i < r → v i = 0}

theorem Tsp_finrank (k : ℕ) : Module.finrank K (Tsp K k) = k + 1 := by
  sorry

theorem mem_Esp (a : Tab K) (r k : ℕ) (h : K[X]) :
    h ∈ Esp a r k ↔ ∃ v : Vec K, IsRight a k v h ∧ ∀ i, 1 ≤ i → i < r → v i = 0 := by
  sorry

theorem Esp_le_Tsp (a : Tab K) (r k : ℕ) : Esp a r k ≤ Tsp K k := by
  sorry

/-- lem:rightcut: `dim T_k - dim E ≤ dim P W_{k+2}(A_{1:r})` (node 68). -/
theorem rightcut {a : Tab K} {r k : ℕ} (hI : Irred a r) (hk : k + 2 ≤ r) :
    Module.finrank K (Tsp K k) ≤ Module.finrank K (Esp a r k) + Module.finrank K (PW a r (k + 2)) := by
  sorry

/-- lem:rightcut with cor:Wdim: `k + 1 ≤ dim E + (r - k - 1)`. -/
theorem rightcut_dim {a : Tab K} {r k : ℕ} (hI : Irred a r) (hk : k + 2 ≤ r) :
    k + 1 ≤ Module.finrank K (Esp a r k) + (r - k - 1) := by
  have h1 := rightcut hI hk
  have h2 := Wdim hI hk
  rw [Tsp_finrank] at h1
  omega

/-- A nonzero `h ∈ E` when `dim T_k > r - k - 1`. -/
theorem rightcut_exists {a : Tab K} {r k : ℕ} (hI : Irred a r) (hk : k + 2 ≤ r) (hr : r ≤ 2 * k + 1) :
    ∃ (v : Vec K) (h : K[X]), IsRight a k v h ∧ h ≠ 0 ∧ ∀ i, i < r → v i = 0 := by
  have hd := rightcut_dim hI hk
  have hne : Esp a r k ≠ ⊥ := by
    intro h0
    rw [h0] at hd
    simp only [finrank_bot] at hd
    omega
  obtain ⟨h, hh, h0⟩ := Submodule.exists_mem_ne_zero_of_ne_bot hne
  obtain ⟨v, hR, hv⟩ := (mem_Esp a r k h).1 hh
  refine ⟨v, h, hR, h0, fun i hi => ?_⟩
  rcases Nat.eq_zero_or_pos i with rfl | hi0
  · exact hR.zero_at
  · exact hv i hi0 hi

/-- lem:rightcut at thm:B (p2c's T-right, `k' = 3`, `r = 7`). -/
theorem rightcut_B {a : Tab K} (hI : Irred a 12) :
    ∃ y : Word → K, (∀ i, i ≤ 6 → rcomb a y 3 i = 0) ∧ rpoly y 3 ≠ 0 := by
  obtain ⟨v, h, ⟨y, rfl, rfl⟩, h0, hv⟩ :=
    rightcut_exists (r := 7) (k := 3) (hI.mono (by norm_num)) (by norm_num) (by norm_num)
  exact ⟨y, fun i hi => hv i (by omega), h0⟩

/-- lem:rightcut at thm:A Step 2(a) (p2d's T-rightcut, `k' = 2`, `r = 5`). -/
theorem rightcut_A {a : Tab K} (hI : Irred a 11) :
    ∃ (v : Vec K) (h : K[X]), IsRight a 2 v h ∧ h ≠ 0 ∧ ∀ i, i ≤ 4 → v i = 0 := by
  obtain ⟨v, h, hR, h0, hv⟩ :=
    rightcut_exists (r := 5) (k := 2) (hI.mono (by norm_num)) (by norm_num) (by norm_num)
  exact ⟨v, h, hR, h0, fun i hi => hv i (by omega)⟩

end RK

end
