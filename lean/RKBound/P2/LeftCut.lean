import RKBound.P2.Left
import RKBound.P2.Irred
import RKBound.P2.Rk

/-!
# Phase II, part a: `lem:rank`, `lem:orbit`, `cor:leftcut` (proof.tex §5.2)

Blueprint: `p2a_tools_blueprint.md` nodes 53–61; interface fixes 3 (bounded supports: the block
outputs use `cut`), 9 (hypotheses `b_s ≠ 0`, `c_s ≠ 1`), 19 (no `rank_66b`).

Finite-dimensional bookkeeping: `LComb K k = (wordsLe k → K)` (proof.tex `K^{Λ_k}`); `lvecL`, `rhoL`
are `x ↦ u_x`, `x ↦ r_x` as linear maps, `tauL` the restriction of `u_x` to the last `j` stages
(`s-j..s-1`, 0-based), `piL x = P u_x`, `Dk = P(u(ker ρ))` (proof.tex `D_k`), and
`Uk a s d k = span{P(w^T d) : |w| + 1 ≤ k}` (proof.tex `U_k(d)`). `LComb.toFun` turns `x` into a
`Word → K` coefficient function for `lvec`/`lmom`.
-/

open Polynomial Finset BigOperators

noncomputable section

namespace RK

variable {K : Type*} [Field K]

/-- Coefficient vectors on the words of length `≤ k`. -/
abbrev LComb (K : Type*) [Field K] (k : ℕ) := (wordsLe k) → K

/-- Extension by zero to all words. -/
def LComb.toFun {k : ℕ} (x : LComb K k) : Word → K := fun w => if h : w ∈ wordsLe k then x ⟨w, h⟩ else 0

/-- `x ↦ u_x`. -/
def lvecL (a : Tab K) (s : ℕ) (b : Vec K) (k : ℕ) : LComb K k →ₗ[K] Vec K :=
  ∑ w : wordsLe k, (LinearMap.proj w : LComb K k →ₗ[K] K).smulRight (lactG a (nodes a) s w.1 b)

/-- `x ↦ r_x` (proof.tex `ρ`). -/
def rhoL (m : ℕ → K) (k : ℕ) : LComb K k →ₗ[K] (ℕ → K) :=
  ∑ w : wordsLe k, (LinearMap.proj w : LComb K k →ₗ[K] K).smulRight (adjW w.1 m)

/-- `x ↦ (u_x)_{s-j..s-1}` (proof.tex `τ`). -/
def tauL (a : Tab K) (s : ℕ) (b : Vec K) (k j : ℕ) : LComb K k →ₗ[K] (Fin j → K) :=
  (LinearMap.pi fun i : Fin j => (LinearMap.proj (s - j + i.1) : Vec K →ₗ[K] K)) ∘ₗ lvecL a s b k

/-- `x ↦ P u_x`. -/
def piL (a : Tab K) (s : ℕ) (b : Vec K) (k : ℕ) : LComb K k →ₗ[K] (Fin (s - 1) → K) :=
  projP s ∘ₗ lvecL a s b k

/-- proof.tex `D_k = P u(ker ρ)`. -/
def Dk (a : Tab K) (s : ℕ) (m : ℕ → K) (b : Vec K) (k : ℕ) : Submodule K (Fin (s - 1) → K) :=
  (LinearMap.ker (rhoL m k)).map (piL a s b k)

/-- proof.tex `U_k(d) = span{P(w^T d) : |w| ≤ k - 1}`. -/
def Uk (a : Tab K) (s : ℕ) (d : Vec K) (k : ℕ) : Submodule K (Fin (s - 1) → K) :=
  Submodule.span K {y | ∃ w : Word, w.length + 1 ≤ k ∧ y = projP s (lactG a (nodes a) s w d)}

theorem lvecL_apply (a : Tab K) (s : ℕ) (b : Vec K) (k : ℕ) (x : LComb K k) :
    lvecL a s b k x = lvec a s b x.toFun k := by
  sorry

theorem rhoL_apply (m : ℕ → K) (k : ℕ) (x : LComb K k) : rhoL m k x = lmom m x.toFun k := by
  sorry

theorem tauL_ker_vanish {a : Tab K} {s : ℕ} {b : Vec K} {k j : ℕ} {x : LComb K k}
    (hx : x ∈ LinearMap.ker (tauL a s b k j)) : ∀ i, s - j ≤ i → i < s → lvec a s b x.toFun k i = 0 := by
  sorry

/-- `range ρ = R_k` for `m = ω_n` (node 53). -/
theorem range_rhoL [CharZero K] (n k : ℕ) : LinearMap.range (rhoL (catMom n : ℕ → K) k) = Rspace K n k := by
  sorry

/-! ## lem:rank -/

/-- lem:rank (a): for `x ∈ ker τ`, `(A_{1:s-j}, u_x)` is a point of `G(r_x; p-k, s-j)`. -/
theorem rank_a {m : ℕ → K} {p s k j : ℕ} {a : Tab K} {b : Vec K} (hG : IsG m p s a b)
    {x : LComb K k} (hx : x ∈ LinearMap.ker (tauL a s b k j)) :
    IsG (lmom m x.toFun k) (p - k) (s - j) a (lvec a s b x.toFun k) :=
  (leftid_isG hG x.toFun k).trunc (Nat.sub_le s j) fun i h1 h2 => tauL_ker_vanish hx i h1 h2

/-- lem:rank (b): `dim D_k + dim ρ(K^{Λ_k}) ≤ j + dim ρ(ker τ)` (node 55). -/
theorem rank_b {m : ℕ → K} {p s k j : ℕ} {a : Tab K} {b : Vec K} (hG : IsG m p s a b) (hI : Irred a s)
    (hj : j ≤ s) (hsj : s - j + k ≤ p) :
    Module.finrank K (Dk a s m b k) + Module.finrank K (LinearMap.range (rhoL m k))
      ≤ j + Module.finrank K ((LinearMap.ker (tauL a s b k j)).map (rhoL m k)) := by
  sorry

/-! ## lem:orbit -/

/-- lem:orbit (a): an `Â^T`- and `Ĉ`-invariant subspace orthogonal to `Pc` is zero (node 56). -/
theorem orbit_a {a : Tab K} {s : ℕ} (hI : Irred a s) (U : Submodule K (Fin (s - 1) → K))
    (hA : ∀ y ∈ U, hatAT a s y ∈ U) (hC : ∀ y ∈ U, hatC a s y ∈ U)
    (hc : ∀ y ∈ U, ∑ i : Fin (s - 1), y i * nodes a (i.1 + 1) = 0) : U = ⊥ := by
  sorry

/-- The recursion `U_{k+1} = U_1 + Â^T U_k + Ĉ U_k` (node 57). -/
theorem Uk_succ (a : Tab K) (s : ℕ) (d : Vec K) (k : ℕ) :
    Uk a s d (k + 1) = Uk a s d 1 ⊔ (Uk a s d k).map (hatAT a s) ⊔ (Uk a s d k).map (hatC a s) := by
  sorry

/-- `U_2(d) = span{Pd, P A^T d, P C d}`. -/
theorem Uk_two (a : Tab K) (s : ℕ) (d : Vec K) :
    Uk a s d 2 = Submodule.span K {projP s d, projP s (peelB a s d), projP s (mulCv (nodes a) d)} := by
  sorry

/-- lem:orbit (b): `dim U_k(d) ≥ k` for `1 ≤ k ≤ p - 1 - k₀` (node 58). -/
theorem orbit_b {a : Tab K} {s p k₀ k : ℕ} {d : Vec K} (hI : Irred a s) (hd : projP s d ≠ 0)
    (horth : ∀ w : Word, w.length + 2 + k₀ ≤ p → dot s d (wvec a w) = 0) (hk : 1 ≤ k)
    (hkp : k + 1 + k₀ ≤ p) : k ≤ Module.finrank K (Uk a s d k) := by
  sorry

/-- `U_k(δ) ⊆ D_k` (node 59). -/
theorem Uk_delta_le_Dk [CharZero K] (a : Tab K) (s n : ℕ) (b : Vec K) (k : ℕ) :
    Uk a s (defect a s n b) k ≤ Dk a s (catMom n) b k := by
  sorry

/-! ## cor:leftcut -/

/-- cor:leftcut (node 60, with fix 9): a left combination `u_x`, `|x| ≤ k`, vanishing on the last `j`
stages, whose weight `r_x = q ω_n` is nonzero with `deg q ≤ k`, and `(A_{1:s-j}, u_x)` is a point of
`G(r_x; p-k, s-j)`. -/
theorem leftcut [CharZero K] {n p s k j : ℕ} {a : Tab K} {b : Vec K} (hG : Cat n p s a b) (hI : Irred a s)
    (hb : b (s - 1) ≠ 0) (hc : nodes a (s - 1) ≠ 1) (hs : 2 ≤ s) (hk1 : 1 ≤ k) (hkp : k + 2 ≤ p)
    (hj : j ≤ s) (hj2 : j ≤ 2 * k) (hsj : s - j + k ≤ p) :
    ∃ x : Word → K, (∀ i, s - j ≤ i → i < s → lvec a s b x k i = 0) ∧
      ∃ q : K[X], q ≠ 0 ∧ q.natDegree ≤ k ∧ lmom (catMom n) x k = momR n q ∧
        IsG (momR n q) (p - k) (s - j) a (lvec a s b x k) := by
  have hδ := defect_last_ne (a := a) n hb hc
  have hP : projP s (defect a s n b) ≠ 0 := by
    intro h0
    have := congrFun h0 ⟨s - 2, by omega⟩
    rw [projP_apply, show s - 2 + 1 = s - 1 by omega] at this
    exact hδ this
  have hU : k ≤ Module.finrank K (Uk a s (defect a s n b) k) :=
    orbit_b (k₀ := 1) (p := p) hI hP (fun w hw => defect_zero hG (by omega)) hk1 (by omega)
  have hUD : Module.finrank K (Uk a s (defect a s n b) k) ≤ Module.finrank K (Dk a s (catMom n) b k) :=
    Submodule.finrank_mono (Uk_delta_le_Dk a s n b k)
  have hR : Module.finrank K (LinearMap.range (rhoL (catMom n : ℕ → K) k)) = k + 1 := by
    rw [range_rhoL, Rspace_finrank]
  have hB := rank_b (j := j) hG hI hj hsj
  by_cases hz : (LinearMap.ker (tauL a s b k j)).map (rhoL (catMom n : ℕ → K) k) = ⊥
  · rw [hz] at hB
    simp only [finrank_bot] at hB
    omega
  · obtain ⟨y, hy, hy0⟩ := Submodule.exists_mem_ne_zero_of_ne_bot hz
    obtain ⟨x, hx, rfl⟩ := Submodule.mem_map.1 hy
    have hmem : rhoL (catMom n : ℕ → K) k x ∈ Rspace K n k := by
      rw [← range_rhoL]; exact LinearMap.mem_range_self _ x
    obtain ⟨q, hq, hqe⟩ := (mem_Rspace_iff n k _).1 hmem
    refine ⟨x.toFun, tauL_ker_vanish hx, q, ?_, hq, by rw [← rhoL_apply, hqe], ?_⟩
    · rintro rfl
      exact hy0 (by rw [hqe, momR_zero_poly])
    · have := rank_a hG hx
      rwa [← rhoL_apply, hqe] at this

/-- cor:leftcut, block form (fix 3): `u := cut (s-j) u_x` vanishes at every index `≥ s-j`. -/
theorem leftcut_block [CharZero K] {n p s k j : ℕ} {a : Tab K} {b : Vec K} (hG : Cat n p s a b)
    (hI : Irred a s) (hb : b (s - 1) ≠ 0) (hc : nodes a (s - 1) ≠ 1) (hs : 2 ≤ s) (hk1 : 1 ≤ k)
    (hkp : k + 2 ≤ p) (hj : j ≤ s) (hj2 : j ≤ 2 * k) (hsj : s - j + k ≤ p) :
    ∃ (u : Vec K) (q : K[X]), q ≠ 0 ∧ q.natDegree ≤ k ∧ IsG (momR n q) (p - k) (s - j) a u ∧
      (∀ i, s - j ≤ i → u i = 0) ∧ IsG (momR n q) (p - k) s a u := by
  obtain ⟨x, -, q, hq0, hq, -, hG'⟩ := leftcut hG hI hb hc hs hk1 hkp hj hj2 hsj
  have hv : ∀ i, s - j ≤ i → cut (s - j) (lvec a s b x k) i = 0 := fun i hi => by
    simp [cut, show ¬ i < s - j by omega]
  have h1 : IsG (momR n q) (p - k) (s - j) a (cut (s - j) (lvec a s b x k)) := fun w hw => by
    rw [dot_cut le_rfl]; exact hG' w hw
  exact ⟨_, q, hq0, hq, h1, hv, h1.untrunc (Nat.sub_le s j) fun i h _ => hv i h⟩

/-- cor:leftcut at thm:B Step 1 (p2c's T-left): `p = 9, s = 12, k = 3, j = 6`. -/
theorem leftcut_B [CharZero K] {n : ℕ} {a : Tab K} {b : Vec K} (hG : Cat n 9 12 a b) (hI : Irred a 12)
    (hb : b 11 ≠ 0) (hc : nodes a 11 ≠ 1) :
    ∃ (u : Vec K) (q : K[X]), q.natDegree ≤ 3 ∧ q ≠ 0 ∧ Irred a 6 ∧ IsG (momR n q) 6 6 a u := by
  obtain ⟨u, q, hq0, hq, h1, -, -⟩ :=
    leftcut_block (k := 3) (j := 6) hG hI hb hc (by norm_num) (by norm_num) (by norm_num)
      (by norm_num) (by norm_num) (by norm_num)
  exact ⟨u, q, hq, hq0, hI.mono (by norm_num), h1⟩

/-- cor:leftcut at thm:A Step 1 (p2d's T-left, with fix 3): `p = 8, s = 11, k = 3, j = 6`. -/
theorem leftcut_A [CharZero K] {n : ℕ} {a : Tab K} {b : Vec K} (hG : Cat n 8 11 a b) (hI : Irred a 11)
    (hb : b 10 ≠ 0) (hc : nodes a 10 ≠ 1) :
    ∃ (u : Vec K) (q : K[X]), q ≠ 0 ∧ q.natDegree ≤ 3 ∧ IsG (momR n q) 5 11 a u ∧
      (∀ i, 5 ≤ i → u i = 0) ∧ IsG (momR n q) 5 5 a u ∧ Irred a 5 := by
  obtain ⟨u, q, hq0, hq, h1, hv, h2⟩ :=
    leftcut_block (k := 3) (j := 6) hG hI hb hc (by norm_num) (by norm_num) (by norm_num)
      (by norm_num) (by norm_num) (by norm_num)
  exact ⟨u, q, hq0, hq, h2, hv, h1, hI.mono (by norm_num)⟩

/-- lem:orbit (b) at thm:A Step 2(b) (p2d's T-orbit): `δ, A^Tδ, Cδ` span a space of dimension `≥ 2`
in `K^{10}` (stages 2..11). -/
theorem orbit_A2b [CharZero K] {n : ℕ} {a : Tab K} {b : Vec K} (hG : Cat n 8 11 a b) (hI : Irred a 11)
    (hb : b 10 ≠ 0) (hc : nodes a 10 ≠ 1) :
    2 ≤ Module.finrank K (Submodule.span K {projP 11 (defect a 11 n b),
      projP 11 (peelB a 11 (defect a 11 n b)), projP 11 (mulCv (nodes a) (defect a 11 n b))}) := by
  have hδ := defect_last_ne (a := a) (s := 11) n hb hc
  have hP : projP 11 (defect a 11 n b) ≠ 0 := by
    intro h0
    have := congrFun h0 ⟨9, by norm_num⟩
    rw [projP_apply] at this
    exact hδ this
  rw [← Uk_two]
  exact orbit_b (k₀ := 1) (p := 8) hI hP (fun w hw => defect_zero hG (by omega)) (by norm_num)
    (by norm_num)

end RK

end
