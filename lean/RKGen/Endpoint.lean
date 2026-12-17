import RKGen.EndpointAux

/-!
# The endpoint (PROOF.md step 5) and the assembly (step 7); part bpN

Blueprint: `lean/notes/gen/nonlinear_blueprint.md`, Sections 5 and 6. Source:
`realization/nonlinear/PROOF.md` lines 69–81 (step 5) and 85–87 (step 7).

* Rows in the linear sense are bpL's `gL_LinRow` (rows `ℕ →₀ K`); `gN_second_system` is the second system
  (step 3, linear sense, `q = 0`, `S = {0}`, `K' = e`: bpL's `gL_linear_system` for `e ≥ 1`, one stage for
  `e = 0`) with (a), (b), nodes `≠ 1`, `1 + Δ(0, e) + e` stages.
* `gN_act2`: words in `A2 = Π Atᵀ Π`, `X2 = 1 - Π Ct Π` acting on columns of the reflected second
  system; `gN_adjAct`: the polynomial side; `refl_row` and `adj_ang`: the two halves of (2).
* `EndData`: the data of the construction (dense method, second system, rows `Bt_d`, `ρ`, nodes
  `x_i`), and the explicit method `EndData.tab`, `EndData.weights` with `s₀ + n + n₂` stages
  (PROOF lines 72–76): dense stages, then `U = Y(x_i)` (`i = 2..n+1`), then the second-system
  stages `U_s = Y(X2_s) + w_s/z_s` in reflected order.
* `EndData.hasOrder`: classical order `n + e + 2` (PROOF lines 77–81).
* `endpoint`, `general_exact_field`, `general_exact`.

Index conventions (0-based): `x_1 = 0` is `xs 0` and belongs to stage `0` (`k₁ = h f(y₀)`);
`x_i` for `i = 1..n` (PROOF's `x_2..x_{n+1}`) is the node of stage `s₀ + i - 1`; the reflected
second-system stage `σ < n₂` is the original stage `n₂ - 1 - σ` and sits at index `s₀ + n + σ`.
-/

open Polynomial Finset BigOperators

noncomputable section

namespace RKGen

open RK (RTree Tab Vec Word Letter)

variable {K : Type*} [Field K]

/-! ## The second system (PROOF line 70) -/

/-- The second system (PROOF line 70): step 3 in the linear sense with `q = 0`, `S = {stage 0}`, `K' = e`
(bpL's `gL_linear_system` for `e ≥ 1`; for `e = 0` the one-stage system). A tableau with `n₂ = 1 + Δ(0, e) + e`
stages and nodes `≠ 1` with (a) and (b) at `e` on all its stages. -/
theorem gN_second_system [CharZero K] (e : ℕ) :
    ∃ aT : Tab K, (∀ s < 1 + (Delta 0 e + e), RK.nodes aT s ≠ 1) ∧
      FrontA gL_linNotion aT (range (1 + (Delta 0 e + e))) e ∧
      FrontB gL_linNotion aT (range (1 + (Delta 0 e + e))) e := by
  rcases Nat.eq_zero_or_pos e with rfl | he
  · have hD : Delta 0 0 = 0 := by simp [Delta, Ucnt, rnum, tri]
    have hr : range (1 + (Delta 0 0 + 0)) = {0} := by rw [hD]; rfl
    refine ⟨fun _ _ => 0, fun s hs => ?_, ?_, ?_⟩
    · obtain rfl : s = 0 := by rw [hD] at hs; omega
      simp [RK.nodes, RK.mulA]
    · rw [hr]; exact gL_start_frontA _ _
    · rw [hr]; exact gL_start_frontB _ _
  · obtain ⟨a, -, havoid, hA, hB, -⟩ := gL_linear_system (K := K) e he {1}
    refine ⟨a, fun s hs => ?_, hA, hB⟩
    rcases Nat.eq_zero_or_pos s with rfl | hs0
    · simp [RK.nodes, RK.mulA]
    · simpa using havoid s (Finset.mem_Ico.2 ⟨hs0, hs⟩)

/-! ## Reflection and (2) (PROOF lines 72–73) -/

/-- Words acting on columns of the reflected second system (`σ < n₂`): `A ↦ A2`,
`A2 σ σ' = At (n₂-1-σ') (n₂-1-σ)` for `σ' < σ`, and `C ↦ X2 = 1 - c(n₂-1-σ)`. -/
def gN_act2 (aT : Tab K) (n2 : ℕ) : Word → Vec K → Vec K
  | [], v => v
  | Letter.A :: w, v => fun σ =>
      ∑ σ' ∈ range σ, aT (n2 - 1 - σ') (n2 - 1 - σ) * gN_act2 aT n2 w v σ'
  | Letter.C :: w, v => fun σ => (1 - RK.nodes aT (n2 - 1 - σ)) * gN_act2 aT n2 w v σ

/-- The polynomial side of the reflection: for `u = Z₁ ⋯ Zₗ`, `gN_adjAct u f = Zₗ(⋯(Z₁ f))` with
`A ↦ J`, `C ↦ (1 - t)·` (the word read backwards, `C` replaced by `1 - C`). -/
def gN_adjAct : Word → K[X] → K[X]
  | [], f => f
  | Letter.A :: u, f => gN_adjAct u (RK.polyJ f)
  | Letter.C :: u, f => gN_adjAct u ((1 - X) * f)

/-- `f ↦ f(1 - t)` as a linear map. -/
def gN_reflPoly : K[X] →ₗ[K] K[X] := (Polynomial.aeval (1 - X : K[X])).toLinearMap

/-- `ψ(f) = ⟨π(t) f(1 - t)⟩` (PROOF line 70). -/
def gN_psi (π : K[X]) : K[X] →ₗ[K] K :=
  RKShort.ang ∘ₗ (LinearMap.mulLeft K π) ∘ₗ gN_reflPoly

/-! ### Helpers for `gN_act2` and `gN_adjAct` -/

theorem gE_act2_append (aT : Tab K) (n2 : ℕ) (w v : Word) (x : Vec K) :
    gN_act2 aT n2 (w ++ v) x = gN_act2 aT n2 w (gN_act2 aT n2 v x) := by
  induction w with
  | nil => rfl
  | cons Z w ih => cases Z <;> simp only [List.cons_append, gN_act2, ih]

theorem gE_act2_add (aT : Tab K) (n2 : ℕ) (w : Word) (x y : Vec K) :
    gN_act2 aT n2 w (x + y) = gN_act2 aT n2 w x + gN_act2 aT n2 w y := by
  induction w with
  | nil => rfl
  | cons Z w ih =>
    cases Z <;> funext σ <;> simp only [gN_act2, ih, Pi.add_apply, mul_add, Finset.sum_add_distrib]

theorem gE_act2_smul (aT : Tab K) (n2 : ℕ) (w : Word) (c : K) (x : Vec K) :
    gN_act2 aT n2 w (c • x) = c • gN_act2 aT n2 w x := by
  induction w with
  | nil => rfl
  | cons Z w ih =>
    cases Z <;> funext σ <;> simp only [gN_act2, ih, Pi.smul_apply, smul_eq_mul, Finset.mul_sum] <;>
      first | (refine Finset.sum_congr rfl fun _ _ => by ring) | ring

/-- `gN_act2 aT n2 w` as a linear map. -/
def gE_act2L (aT : Tab K) (n2 : ℕ) (w : Word) : Vec K →ₗ[K] Vec K where
  toFun := gN_act2 aT n2 w
  map_add' := gE_act2_add aT n2 w
  map_smul' := gE_act2_smul aT n2 w

theorem gE_act2_sum {ι : Type*} (aT : Tab K) (n2 : ℕ) (w : Word) (s : Finset ι) (f : ι → Vec K) :
    gN_act2 aT n2 w (∑ i ∈ s, f i) = ∑ i ∈ s, gN_act2 aT n2 w (f i) :=
  map_sum (gE_act2L aT n2 w) f s

theorem gE_act2_zero (aT : Tab K) (n2 : ℕ) (w : Word) : gN_act2 aT n2 w (fun _ => (0 : K)) = fun _ => 0 :=
  map_zero (gE_act2L aT n2 w)

/-- `gN_act2 w x σ` for `σ < n₂` only reads `x` on `range n₂`. -/
theorem gE_act2_congr (aT : Tab K) (n2 : ℕ) (w : Word) {x y : Vec K} (h : ∀ τ < n2, x τ = y τ) :
    ∀ σ < n2, gN_act2 aT n2 w x σ = gN_act2 aT n2 w y σ := by
  induction w with
  | nil => exact h
  | cons Z w ih =>
    cases Z <;> intro σ hσ <;> simp only [gN_act2]
    · exact Finset.sum_congr rfl fun σ' hσ' => by rw [ih σ' (by simp at hσ'; omega)]
    · rw [ih σ hσ]

theorem gE_act2_Cpow (aT : Tab K) (n2 l : ℕ) (x : Vec K) (σ : ℕ) :
    gN_act2 aT n2 (List.replicate l Letter.C) x σ = (1 - RK.nodes aT (n2 - 1 - σ)) ^ l * x σ := by
  induction l with
  | zero => simp [gN_act2]
  | succ l ih => simp only [List.replicate_succ, gN_act2]; rw [ih, pow_succ]; ring

/-- A polynomial multiplier `P(X2)` expands into the words `C^l`. -/
theorem gE_mult (aT : Tab K) (n2 : ℕ) (v : Word) (P : K[X]) (N : ℕ) (hN : P.natDegree < N) (x : Vec K) :
    ∑ σ ∈ range n2, gN_act2 aT n2 v (fun σ => P.eval (1 - RK.nodes aT (n2 - 1 - σ)) * x σ) σ =
      ∑ l ∈ range N, P.coeff l *
        ∑ σ ∈ range n2, gN_act2 aT n2 (v ++ List.replicate l Letter.C) x σ := by
  have hvec : (fun σ => P.eval (1 - RK.nodes aT (n2 - 1 - σ)) * x σ) =
      ∑ l ∈ range N, P.coeff l • gN_act2 aT n2 (List.replicate l Letter.C) x := by
    funext σ
    rw [eval_eq_sum_range' hN, Finset.sum_apply, Finset.sum_mul]
    refine Finset.sum_congr rfl fun l _ => ?_
    rw [Pi.smul_apply, gE_act2_Cpow, smul_eq_mul]
    ring
  rw [hvec, gE_act2_sum]
  simp only [Finset.sum_apply, gE_act2_smul, Pi.smul_apply, smul_eq_mul]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun l _ => ?_
  rw [Finset.mul_sum]
  refine Finset.sum_congr rfl fun σ _ => ?_
  rw [gE_act2_append]

theorem gE_adjAct_append (w v : Word) (f : K[X]) : gN_adjAct (w ++ v) f = gN_adjAct v (gN_adjAct w f) := by
  induction w generalizing f with
  | nil => rfl
  | cons Z w ih => cases Z <;> simp only [List.cons_append, gN_adjAct, ih]

theorem gE_reflPoly_apply (f : K[X]) : gN_reflPoly f = f.comp (1 - X) := rfl

theorem gE_natDegree_one_sub_X : (1 - X : K[X]).natDegree ≤ 1 :=
  (natDegree_sub_le _ _).trans (by simp)

theorem gE_adjAct_natDegree (u : Word) : ∀ f : K[X], (gN_adjAct u f).natDegree ≤ f.natDegree + u.length := by
  induction u with
  | nil => intro f; simp [gN_adjAct]
  | cons Z u ih =>
    intro f
    cases Z
    · simp only [gN_adjAct, List.length_cons]
      exact (ih _).trans (by have := gR_natDegree_polyJ_le f; omega)
    · simp only [gN_adjAct, List.length_cons]
      refine (ih _).trans ?_
      have := (natDegree_mul_le (p := (1 - X : K[X])) (q := f)).trans
        (Nat.add_le_add_right (gE_natDegree_one_sub_X (K := K)) _)
      omega

/-- `(r A)` read backwards is `A2` applied to `r` read backwards. -/
theorem gE_act2_A_rev (aT : Tab K) {n2 : ℕ} {r : ℕ →₀ K} (hr : ∀ i ∈ r.support, i < n2) {σ : ℕ}
    (hσ : σ < n2) :
    gN_act2 aT n2 [Letter.A] (fun τ => r (n2 - 1 - τ)) σ = gL_rowA aT r (n2 - 1 - σ) := by
  rw [gR_rowA_apply, gR_pair_eq_sum (S := range n2) (fun i hi => Finset.mem_range.2 (hr i hi))]
  simp only [gN_act2]
  have h := Finset.sum_range_reflect
    (fun i => r i * (if n2 - 1 - σ < i then aT i (n2 - 1 - σ) else 0)) n2
  beta_reduce at h
  rw [← h, ← Finset.sum_range_add_sum_Ico _ (le_of_lt hσ)]
  rw [Finset.sum_eq_zero (s := Ico σ n2) (fun j hj => by
    simp only [Finset.mem_Ico] at hj; rw [ite_eq_right (by omega), mul_zero]), add_zero]
  refine Finset.sum_congr rfl fun j hj => ?_
  simp only [Finset.mem_range] at hj
  rw [ite_eq_left (by omega), mul_comm]

theorem gE_act2_C_rev (aT : Tab K) (n2 : ℕ) (r : ℕ →₀ K) (σ : ℕ) :
    gN_act2 aT n2 [Letter.C] (fun τ => r (n2 - 1 - τ)) σ =
      gL_scale r (fun i => 1 - RK.nodes aT i) (n2 - 1 - σ) := by
  simp only [gN_act2, gR_scale_apply]
  ring

/-- (2), row side: a row `r` of order `e` (linear sense), read backwards, satisfies
`b2 u(A2, X2) r = ν(u^rev(J, 1 - t) 1)` for `|u| ≤ e` (`b2 = (1, …, 1)`). -/
theorem gN_refl_row {aT : Tab K} {n2 e : ℕ} {r : ℕ →₀ K} {ν : Fnl K}
    (hr : gL_LinRow aT r e ν) (hsupp : ∀ s ∈ r.support, s < n2) (u : Word) (hu : u.length ≤ e) :
    ∑ σ ∈ range n2, gN_act2 aT n2 u (fun σ => r (n2 - 1 - σ)) σ = ν (gN_adjAct u 1) := by
  suffices H : ∀ (u : Word) (r : ℕ →₀ K) (ν : Fnl K) (j : ℕ), gL_LinRow aT r j ν →
      (∀ s ∈ r.support, s < n2) → u.length ≤ j →
      ∑ σ ∈ range n2, gN_act2 aT n2 u (fun σ => r (n2 - 1 - σ)) σ = ν (gN_adjAct u 1) from
    H u r ν e hr hsupp hu
  intro u
  induction u using List.reverseRecOn with
  | nil =>
    intro r ν j hr hs _
    have h0 := hr [] (Nat.zero_le _)
    simp only [RK.act, RK.wpoly] at h0
    rw [gR_pair_eq_sum (S := range n2) (fun i hi => Finset.mem_range.2 (hs i hi))] at h0
    simp only [gN_act2, gN_adjAct, mul_one] at h0 ⊢
    rw [Finset.sum_range_reflect r n2]
    exact h0
  | append_singleton w Z ih =>
    intro r ν j hr hs hlen
    simp only [List.length_append, List.length_singleton] at hlen
    obtain ⟨j', rfl⟩ : ∃ j', j = j' + 1 := ⟨j - 1, by omega⟩
    rw [Finset.sum_congr rfl fun σ _ => congrFun (gE_act2_append aT n2 w [Z] _) σ, gE_adjAct_append]
    cases Z with
    | A =>
      rw [Finset.sum_congr rfl fun σ hσ => gE_act2_congr aT n2 w
        (y := fun τ => gL_rowA aT r (n2 - 1 - τ)) (fun τ hτ => gE_act2_A_rev aT hs hτ) σ
        (Finset.mem_range.1 hσ)]
      rw [ih _ _ _ (gL_LinRow_mulA hr) (gR_rowA_supp aT hs) (by omega)]
      rfl
    | C =>
      rw [Finset.sum_congr rfl fun σ hσ => gE_act2_congr aT n2 w
        (y := fun τ => gL_scale r (fun i => 1 - RK.nodes aT i) (n2 - 1 - τ))
        (fun τ _ => gE_act2_C_rev aT n2 r τ) σ (Finset.mem_range.1 hσ)]
      rw [ih _ _ _ (gL_LinRow_mulIC hr) (fun s hs' => hs s (gR_scale_support _ _ hs')) (by omega)]
      rfl

/-- (2), polynomial side: `⟨(u^rev(J, 1 - t) 1)(1 - t) · a⟩ = ⟨u(J, t) a⟩`
(`RKShort.refl_Jstar_comp`, `RKShort.ang_mul_polyJ`). -/
theorem gN_adj_ang [CharZero K] (u : Word) (a : K[X]) :
    RKShort.ang (gN_reflPoly (gN_adjAct u 1) * a) = RKShort.ang (RK.wpoly u a) := by
  have H : ∀ (u : Word) (f a : K[X]), RKShort.ang (gN_reflPoly (gN_adjAct u f) * a) =
      RKShort.ang (gN_reflPoly f * RK.wpoly u a) := by
    intro u
    induction u with
    | nil => intro f a; rfl
    | cons Z u ih =>
      intro f a
      cases Z
      · simp only [gN_adjAct, RK.wpoly]
        rw [ih, gE_reflPoly_apply, gE_reflPoly_apply, RKShort.ang_mul_polyJ, RKShort.refl_Jstar_comp]
      · simp only [gN_adjAct, RK.wpoly]
        rw [ih]
        congr 1
        simp only [gE_reflPoly_apply, mul_comp, sub_comp, one_comp, X_comp]
        ring
  rw [H, gE_reflPoly_apply, one_comp, one_mul]

/-- The adjoint polynomial has degree `≤ |u|`. -/
theorem gN_adjAct_natDegree (u : Word) : (gN_adjAct u (1 : K[X])).natDegree ≤ u.length :=
  (gE_adjAct_natDegree u 1).trans (by simp)

/-! ## The row `ρ` (PROOF line 71) -/

/-- The pairing `(a, g) ↦ ⟨t a(t) g(1 - t)⟩` on `P_n × P_e` (`e ≤ n`) is nondegenerate in `g`
(over `ℚ`: `a = g(1 - t)` gives `⟨t g(1-t)²⟩ > 0`; over any `K` of characteristic 0 since the Gram
matrix is rational). -/
theorem gN_pairing_nondeg [CharZero K] {e n : ℕ} (he : e ≤ n) {g : K[X]} (hg : g.natDegree ≤ e)
    (hg0 : g ≠ 0) :
    ∃ a : K[X], a.natDegree ≤ n ∧ RKShort.ang (X * a * gN_reflPoly g) ≠ 0 := by
  by_contra hcon
  push Not at hcon
  have hrd : (gN_reflPoly g).natDegree ≤ e := by
    rw [gE_reflPoly_apply]
    refine natDegree_comp_le.trans ?_
    calc g.natDegree * (1 - X : K[X]).natDegree ≤ e * 1 := Nat.mul_le_mul hg gE_natDegree_one_sub_X
      _ = e := mul_one e
  have hu : X * gN_reflPoly g = 0 := by
    refine gE_orth_zero (m := e) ?_ (by simp) fun a ha => ?_
    · refine natDegree_mul_le.trans ?_
      rw [natDegree_X]; omega
    · rw [show a * (X * gN_reflPoly g) = X * a * gN_reflPoly g by ring]
      exact hcon a (ha.trans he)
  have h0 : gN_reflPoly g = 0 := (mul_eq_zero.1 hu).resolve_left X_ne_zero
  apply hg0
  have hgg : g = gN_reflPoly (gN_reflPoly g) := (RKShort.refl_comp_comp g).symm
  rw [hgg, h0, map_zero]

/-- `f = ∑_{d<N} f_d t^d`, applied to a functional. -/
theorem gE_fnl_expand (ν : Fnl K) (f : K[X]) (N : ℕ) (hN : f.natDegree < N) :
    ν f = ∑ d ∈ range N, f.coeff d * ν (X ^ d) := by
  conv_lhs => rw [f.as_sum_range' N hN]
  rw [map_sum]
  refine Finset.sum_congr rfl fun d _ => ?_
  rw [← C_mul_X_pow_eq_monomial, ← smul_eq_C_mul, map_smul, smul_eq_mul]

/-- The node choice of E5 (PROOF line 71): `x_1 = 0`, the other nodes generic, so that `ψ(g_s) ≠ 0`
for finitely many nonzero `g_s ∈ P_e`. Invariant after choosing `x_2, …, x_{m+1}`: the functional
`a ↦ ⟨a · t ∏ (t - x_i) · g_s(1-t)⟩` is nonzero on `P_{n-m}`. -/
theorem gE_nodes [CharZero K] {n e : ℕ} (he : e ≤ n) (T : Finset ℕ) (g : ℕ → K[X])
    (hg : ∀ s ∈ T, g s ≠ 0 ∧ (g s).natDegree ≤ e) (Avoid : Finset K) (h0 : (0 : K) ∉ Avoid) :
    ∃ xs : ℕ → K, xs 0 = 0 ∧ Set.InjOn xs ↑(range (n + 1)) ∧ (∀ i ∈ range (n + 1), xs i ∉ Avoid) ∧
      ∀ s ∈ T, gN_psi (∏ i ∈ range (n + 1), (X - C (xs i))) (g s) ≠ 0 := by
  classical
  have key : ∀ m, m ≤ n → ∃ xs : ℕ → K, xs 0 = 0 ∧ Set.InjOn xs ↑(range (m + 1)) ∧
      (∀ i ∈ range (m + 1), xs i ∉ Avoid) ∧ ∀ s ∈ T, ∃ a : K[X], a.natDegree ≤ n - m ∧
        RKShort.ang (a * (X * (∏ i ∈ range m, (X - C (xs (i + 1)))) * gN_reflPoly (g s))) ≠ 0 := by
    intro m
    induction m with
    | zero =>
      intro _
      refine ⟨fun _ => 0, rfl, ?_, fun _ _ => h0, fun s hs => ?_⟩
      · intro i hi j hj _
        simp only [coe_range, Set.mem_Iio] at hi hj
        omega
      · obtain ⟨a, ha, hne⟩ := gN_pairing_nondeg he (hg s hs).2 (hg s hs).1
        refine ⟨a, by simpa using ha, ?_⟩
        rw [prod_range_zero, mul_one, show a * (X * gN_reflPoly (g s)) = X * a * gN_reflPoly (g s) by ring]
        exact hne
    | succ m ih =>
      intro hm
      obtain ⟨xs, hx0, hinj, hav, hW⟩ := ih (by omega)
      set W : ℕ → K[X] := fun s => X * (∏ i ∈ range m, (X - C (xs (i + 1)))) * gN_reflPoly (g s) with hWdef
      let bad : ℕ → Set K := fun s =>
        {x | ∀ a : K[X], a.natDegree ≤ n - (m + 1) → RKShort.ang ((X - C x) * a * W s) = 0}
      have hsub : ∀ s ∈ T, (bad s).Subsingleton := by
        intro s hs x hx x' hx'
        by_contra hxx
        obtain ⟨a, ha, hne⟩ := hW s hs
        obtain ⟨q₁, q₂, hq₁, hq₂, hdec⟩ := gE_decomp hxx (k := n - (m + 1)) (a := a) (by omega)
        apply hne
        rw [hdec, add_mul, map_add]
        have e1 := hx q₁ hq₁
        have e2 := hx' q₂ hq₂
        simp only [hWdef] at e1 e2
        rw [e1, e2, add_zero]
      have hfin : (⋃ s ∈ (T : Set ℕ), bad s).Finite :=
        (T.finite_toSet).biUnion fun s hs => (hsub s (Finset.mem_coe.1 hs)).finite
      obtain ⟨x, hx⟩ := Infinite.exists_notMem_finset
        (hfin.toFinset ∪ ((range (m + 1)).image xs ∪ Avoid))
      have hxbad : ∀ s ∈ T, x ∉ bad s := fun s hs hxs =>
        hx (Finset.mem_union_left _ (hfin.mem_toFinset.2 (Set.mem_biUnion (Finset.mem_coe.2 hs) hxs)))
      have hxold : ∀ i < m + 1, xs i ≠ x := fun i hi h =>
        hx (Finset.mem_union_right _ (Finset.mem_union_left _
          (Finset.mem_image.2 ⟨i, Finset.mem_range.2 hi, h⟩)))
      have hxav : x ∉ Avoid := fun h => hx (Finset.mem_union_right _ (Finset.mem_union_right _ h))
      refine ⟨fun i => if i = m + 1 then x else xs i, by simp [hx0], ?_, ?_, ?_⟩
      · intro i hi j hj hij
        simp only [coe_range, Set.mem_Iio] at hi hj
        simp only at hij
        by_cases hi' : i = m + 1 <;> by_cases hj' : j = m + 1
        · omega
        · rw [ite_eq_left hi', ite_eq_right hj'] at hij; exact absurd hij.symm (hxold j (by omega))
        · rw [ite_eq_right hi', ite_eq_left hj'] at hij; exact absurd hij (hxold i (by omega))
        · rw [ite_eq_right hi', ite_eq_right hj'] at hij
          exact hinj (by simp only [coe_range, Set.mem_Iio]; omega)
            (by simp only [coe_range, Set.mem_Iio]; omega) hij
      · intro i hi
        simp only [Finset.mem_range] at hi
        dsimp only
        by_cases hi' : i = m + 1
        · rw [ite_eq_left hi']; exact hxav
        · rw [ite_eq_right hi']; exact hav i (Finset.mem_range.2 (by omega))
      · intro s hs
        have hb := hxbad s hs
        simp only [bad, Set.mem_ofPred_eq, not_forall] at hb
        obtain ⟨a, ha, hne⟩ := hb
        refine ⟨a, ha, ?_⟩
        have hprod : ∏ i ∈ range m, (X - C (if i + 1 = m + 1 then x else xs (i + 1))) =
            ∏ i ∈ range m, (X - C (xs (i + 1))) :=
          Finset.prod_congr rfl fun i hi => by rw [ite_eq_right (by simp at hi; omega)]
        dsimp only
        rw [prod_range_succ, ite_eq_left rfl, hprod]
        convert hne using 2
        simp only [hWdef]
        ring
  obtain ⟨xs, hx0, hinj, hav, hW⟩ := key n le_rfl
  refine ⟨xs, hx0, hinj, hav, fun s hs => ?_⟩
  obtain ⟨a, ha, hne⟩ := hW s hs
  rw [Nat.sub_self] at ha
  rw [eq_C_of_natDegree_le_zero ha, ← smul_eq_C_mul, map_smul, smul_eq_mul] at hne
  have hne' := right_ne_zero_of_mul hne
  show RKShort.ang ((∏ i ∈ range (n + 1), (X - C (xs i))) * gN_reflPoly (g s)) ≠ 0
  rw [prod_range_succ', hx0, C_0, sub_zero]
  convert hne' using 2
  ring

/-- **PROOF line 71**: for generic nodes `x_2, …, x_{n+1}` (with `x_1 = 0`; distinct, and different
from the numbers `1 - ct_s`) there is a row `ρ` of order `e` for `ψ` with `ρ_s ≠ 0` for all `s`. -/
theorem gN_exists_xs_rho [CharZero K] {aT : Tab K} {n2 e n : ℕ} (he : e ≤ n)
    (hA : FrontA gL_linNotion aT (range n2) e) (hB : FrontB gL_linNotion aT (range n2) e)
    (hnode : ∀ s < n2, RK.nodes aT s ≠ 1) :
    ∃ xs : ℕ → K, xs 0 = 0 ∧ Set.InjOn xs ↑(range (n + 1)) ∧
      (∀ i ∈ range (n + 1), ∀ s < n2, xs i ≠ 1 - RK.nodes aT s) ∧
      ∃ ρ : ℕ →₀ K, ρ.support ⊆ range n2 ∧
        gL_LinRow aT ρ e (gN_psi (∏ i ∈ range (n + 1), (X - C (xs i)))) ∧ ∀ s < n2, ρ s ≠ 0 := by
  classical
  choose R hRsupp hRrow using fun d => hA (Polynomial.lcoeff K d)
  have hRrow' : ∀ d, gL_LinRow aT (R d) e (Polynomial.lcoeff K d) := hRrow
  -- the row of a functional, built from the rows for the coefficients
  let rowOf : Fnl K → ℕ →₀ K := fun ν => ∑ d ∈ range (e + 1), ν (X ^ d) • R d
  have hrowOf : ∀ ν, gL_LinRow aT (rowOf ν) e ν := by
    intro ν
    have h := gL_row_sum gL_linNotion (range (e + 1)) (fun d => ν (X ^ d) • R d)
      (fun d => ν (X ^ d) • Polynomial.lcoeff K d) (fun d _ => gL_lin_smul _ (hRrow' d))
    refine gL_lin_congr_fn (fun f hf => ?_) h
    rw [gE_fnl_expand ν f (e + 1) (by omega), LinearMap.sum_apply]
    refine Finset.sum_congr rfl fun d _ => ?_
    simp only [LinearMap.smul_apply, Polynomial.lcoeff_apply, smul_eq_mul, mul_comm]
  have hRzero : ∀ d, ∀ k, n2 ≤ k → R d k = 0 := fun d k hk =>
    Finsupp.notMem_support_iff.1 fun h => by have := Finset.mem_range.1 (hRsupp d h); omega
  have hrowOf_supp : ∀ ν, (rowOf ν).support ⊆ range n2 := fun ν i hi =>
    Finset.mem_range.2 (gR_supp_lt (fun k hk => by
      simp only [rowOf, Finsupp.finsetSum_apply, Finsupp.smul_apply, hRzero _ k hk, smul_zero,
        Finset.sum_const_zero]) i hi)
  let g : ℕ → K[X] := fun s => ∑ d ∈ range (e + 1), C (R d s) * X ^ d
  have hg_deg : ∀ s, (g s).natDegree ≤ e := fun s =>
    natDegree_sum_le_of_forall_le _ _ fun d hd =>
      (natDegree_C_mul_X_pow_le _ _).trans (by simp at hd; omega)
  have hrowOf_apply : ∀ ν s, rowOf ν s = ν (g s) := by
    intro ν s
    simp only [rowOf, g, Finsupp.finsetSum_apply, Finsupp.smul_apply, smul_eq_mul, map_sum]
    refine Finset.sum_congr rfl fun d _ => ?_
    rw [← smul_eq_C_mul, map_smul, smul_eq_mul, mul_comm]
  -- null rows
  let NR : (ℕ →₀ K) → Prop := fun ε => ε.support ⊆ range n2 ∧ gL_LinRow aT ε e 0
  have hU : ∀ r ν, r.support ⊆ range n2 → gL_LinRow aT r e ν → NR (r + (-1 : K) • rowOf ν) := by
    intro r ν hrs hrr
    refine ⟨Finsupp.support_add.trans (Finset.union_subset hrs
      (Finsupp.support_smul.trans (hrowOf_supp ν))), ?_⟩
    exact gL_lin_congr_fn (fun f _ => by simp) (gL_lin_add hrr (gL_lin_smul (-1) (hrowOf ν)))
  have hUv : ∀ r ν v, r.support ⊆ range n2 → gL_LinRow aT r e ν → (∀ ε, NR ε → ε v = 0) →
      r v = ν (g v) := by
    intro r ν v hrs hrr hall
    have h := hall _ (hU r ν hrs hrr)
    rw [Finsupp.add_apply, Finsupp.smul_apply, smul_eq_mul, hrowOf_apply] at h
    linear_combination h
  have hBv : ∀ v < n2, (∀ ε, NR ε → ε v = 0) → g v ≠ 0 := by
    intro v hv hall hg0
    obtain ⟨r, ν, hrs, hrr, hrv⟩ := hB v (Finset.mem_range.2 hv)
    exact hrv (by rw [hUv r ν v hrs hrr hall, hg0, map_zero])
  -- the nodes
  obtain ⟨xs, hxs0, hxsinj, hxsav, hpsi⟩ := gE_nodes he ((range n2).filter fun s => g s ≠ 0) g
    (fun s hs => ⟨(Finset.mem_filter.1 hs).2, hg_deg s⟩) ((range n2).image fun s => 1 - RK.nodes aT s)
    (by
      simp only [Finset.mem_image, Finset.mem_range, not_exists, not_and]
      intro s hs h
      exact hnode s hs (by linear_combination -h))
  set ψ := gN_psi (∏ i ∈ range (n + 1), (X - C (xs i))) with hψ
  -- the row ρ: adjust by null rows, one stage at a time
  have hρ : ∀ S : Finset ℕ, (∀ v ∈ S, ∃ ε, NR ε ∧ ε v ≠ 0) →
      ∃ ρ : ℕ →₀ K, ρ.support ⊆ range n2 ∧ gL_LinRow aT ρ e ψ ∧ ∀ v ∈ S, ρ v ≠ 0 := by
    intro S
    induction S using Finset.induction_on with
    | empty => intro _; exact ⟨rowOf ψ, hrowOf_supp ψ, hrowOf ψ, by simp⟩
    | @insert k S hk ih =>
      intro hS
      obtain ⟨ρ, hρs, hρr, hρne⟩ := ih fun v hv => hS v (Finset.mem_insert_of_mem hv)
      obtain ⟨ε, ⟨hεs, hεr⟩, hεk⟩ := hS k (Finset.mem_insert_self k S)
      obtain ⟨θ, hθ⟩ := gE_exists_avoid (insert k S) (fun v => ρ v) (fun v => ε v) (by
        intro v hv
        rcases Finset.mem_insert.1 hv with rfl | hv
        · exact Or.inr hεk
        · exact Or.inl (hρne v hv))
      refine ⟨ρ + θ • ε, Finsupp.support_add.trans (Finset.union_subset hρs
        (Finsupp.support_smul.trans hεs)), ?_, fun v hv => ?_⟩
      · exact gL_lin_congr_fn (fun f _ => by simp) (gL_lin_add hρr (gL_lin_smul θ hεr))
      · have := hθ v hv
        simpa [mul_comm] using this
  obtain ⟨ρ, hρs, hρr, hρne⟩ := hρ ((range n2).filter fun v => ∃ ε, NR ε ∧ ε v ≠ 0)
    (fun v hv => (Finset.mem_filter.1 hv).2)
  refine ⟨xs, hxs0, hxsinj, fun i hi s hs h => hxsav i hi (Finset.mem_image.2 ⟨s, Finset.mem_range.2 hs,
    h.symm⟩), ρ, hρs, hρr, fun s hs => ?_⟩
  by_cases hex : ∃ ε, NR ε ∧ ε s ≠ 0
  · exact hρne s (Finset.mem_filter.2 ⟨Finset.mem_range.2 hs, hex⟩)
  · push Not at hex
    rw [hUv ρ ψ s hρs hρr hex]
    exact hpsi s (Finset.mem_filter.2 ⟨Finset.mem_range.2 hs, hBv s hs hex⟩)

/-! ## The construction (PROOF lines 72–76) -/

/-- Data of the endpoint construction. -/
structure EndData (K : Type*) [Field K] where
  /-- dense order of the predictor -/
  n : ℕ
  /-- order of the second system -/
  e : ℕ
  /-- number of stages of the dense method -/
  s0 : ℕ
  /-- the dense method -/
  a0 : Tab K
  /-- its dense-output weights `bⱼ(τ)` -/
  bp : ℕ → K[X]
  /-- number of stages of the second system -/
  n2 : ℕ
  /-- the second system (`At`, with `ct = At 1`), unreflected -/
  aT : Tab K
  /-- `Bt_d`: rows of order `e` for the coefficient of `t^d` -/
  Bt : ℕ → ℕ →₀ K
  /-- the row `ρ` of order `e` for `ψ` -/
  ρ : ℕ →₀ K
  /-- the nodes `x_1 = 0, x_2, …, x_{n+1}` (`xs 0, …, xs n`) -/
  xs : ℕ → K

namespace EndData

variable (D : EndData K)

/-- `X2_σ = 1 - ct_{n₂-1-σ}`. -/
def X2 (σ : ℕ) : K := 1 - RK.nodes D.aT (D.n2 - 1 - σ)

/-- `A2 σ σ' = At_{n₂-1-σ', n₂-1-σ}` (used for `σ' < σ`). -/
def A2 (σ σ' : ℕ) : K := D.aT (D.n2 - 1 - σ') (D.n2 - 1 - σ)

/-- `π(t) = ∏ (t - x_i)`. -/
def piPoly : K[X] := ∏ i ∈ range (D.n + 1), (X - C (D.xs i))

/-- `z_σ = ρ_σ / π(X2_σ)` (reflected). -/
def z2 (σ : ℕ) : K := D.ρ (D.n2 - 1 - σ) / D.piPoly.eval (D.X2 σ)

/-- The column `y(a)_σ = ∑_{d ≤ e} ⟨(1 - t)^d a⟩ (Bt_d)_{n₂-1-σ}` (PROOF line 72). -/
def ycol (P : K[X]) (σ : ℕ) : K :=
  ∑ d ∈ range (D.e + 1), RKShort.ang ((1 - X) ^ d * P) * D.Bt d (D.n2 - 1 - σ)

/-- `Y(τ) - y₀` as a combination of the `k_j`. -/
def Ycoef (τ : K) : Vec K := fun j => if j < D.s0 then (D.bp j).eval τ else 0

/-- `Y'(τ)` as a combination of the `k_j`. -/
def Ydcoef (τ : K) : Vec K := fun j => if j < D.s0 then (derivative (D.bp j)).eval τ else 0

/-- The stage that evaluates `f` at `x_i`: stage `0` for `x_1 = 0`, stage `s₀ + i - 1` for `i ≥ 1`. -/
def xStage (i : ℕ) : ℕ := if i = 0 then 0 else D.s0 + i - 1

/-- `F(x_i) = k_{xStage i} - Y'(x_i)`. -/
def Fcoef (i : ℕ) : Vec K := fun j => (if j = D.xStage i then 1 else 0) - D.Ydcoef (D.xs i) j

/-- `F_π`, the interpolant of degree `≤ n` of the `F(x_i)`, coefficient of `k_j`. -/
def Fpi (j : ℕ) : K[X] := Lagrange.interpolate (range (D.n + 1)) D.xs (fun i => D.Fcoef i j)

/-- Index of the reflected second-system stage `σ`. -/
def sStage (σ : ℕ) : ℕ := D.s0 + D.n + σ

/-- `G_σ = z_σ (k_σ - Y'(X2_σ) - F_π(X2_σ))`. -/
def Gcoef (σ : ℕ) : Vec K := fun j =>
  D.z2 σ * ((if j = D.sStage σ then 1 else 0) - D.Ydcoef (D.X2 σ) j - (D.Fpi j).eval (D.X2 σ))

/-- `w_σ = y(J F_π)_σ + (A2 G)_σ`. -/
def Wcoef (σ : ℕ) : Vec K := fun j =>
  D.ycol (RK.polyJ (D.Fpi j)) σ + ∑ σ' ∈ range σ, D.A2 σ σ' * D.Gcoef σ' j

/-- The `A`-row of the stage `U_σ = Y(X2_σ) + w_σ / z_σ`. -/
def secRow (σ : ℕ) : Vec K := fun j => D.Ycoef (D.X2 σ) j + D.Wcoef σ j / D.z2 σ

/-- The method: dense stages, then `U = Y(x_i)`, then the second-system stages. -/
def tab : Tab K := fun i j =>
  if i < D.s0 then D.a0 i j
  else if i < D.s0 + D.n then gN_predRow D.s0 D.bp (D.xs (i - D.s0 + 1)) j
  else D.secRow (i - D.s0 - D.n) j

/-- `y₁ = Y(1) + ⟨F_π⟩ + b2 G`. -/
def weights : Vec K := fun j =>
  D.Ycoef 1 j + RKShort.ang (D.Fpi j) + ∑ σ ∈ range D.n2, D.Gcoef σ j

/-- `D(n) + n + n₂` stages. -/
def stages : ℕ := D.s0 + D.n + D.n2

/-- Hypotheses of PROOF step 5. -/
structure Valid : Prop where
  hn : 1 ≤ D.n
  he : D.e ≤ D.n
  dense : IsDense D.a0 D.s0 D.bp D.n
  n2pos : 1 ≤ D.n2
  Brow : ∀ d ≤ D.e, gL_LinRow D.aT (D.Bt d) D.e (Polynomial.lcoeff K d)
  Bsupp : ∀ d ≤ D.e, (D.Bt d).support ⊆ range D.n2
  rhoRow : gL_LinRow D.aT D.ρ D.e (gN_psi D.piPoly)
  rhosupp : D.ρ.support ⊆ range D.n2
  rho_ne : ∀ s < D.n2, D.ρ s ≠ 0
  xs0 : D.xs 0 = 0
  xs_inj : Set.InjOn D.xs ↑(range (D.n + 1))
  xs_ne : ∀ i ∈ range (D.n + 1), ∀ s < D.n2, D.xs i ≠ 1 - RK.nodes D.aT s

/-! ### Series of the construction (PROOF line 77) -/

/-- `Y`. -/
def Ys : RTree → K[X] := Yser D.a0 D.s0 D.bp

/-- `Z = y - Y`. -/
def Zs : RTree → K[X] := fun t => ysol t - D.Ys t

/-- `F = h f(Y) - Y'`. -/
def Fs : RTree → K[X] := defect D.Ys

/-- `k_j` of the method. -/
def kS (j : ℕ) : RTree → K := kser D.tab j

/-- `w_σ` as a series. -/
def wS (σ : ℕ) : RTree → K := fun t => ∑ j ∈ range D.stages, D.Wcoef σ j * D.kS j t

/-- `Q` with `F - F_π = π Q` (PROOF line 77). -/
def Qs : RTree → K[X] := fun t => D.Fs t /ₘ D.piPoly

/-! ### Helpers (part endpt): the dense stages, `F_π`, `y(J ·)` -/

theorem gE_s0_le : D.s0 ≤ D.stages := by unfold stages; omega

theorem gE_sStage_lt {σ : ℕ} (hσ : σ < D.n2) : D.sStage σ < D.stages := by unfold sStage stages; omega

theorem gE_xStage_lt (hD : D.Valid) {i : ℕ} (hi : i ≤ D.n) : D.xStage i < D.stages := by
  have := hD.n2pos
  unfold xStage stages
  split_ifs <;> omega

theorem gE_ew_dense (t : RTree) {j : ℕ} (hj : j < D.s0) :
    RK.RTree.ew D.tab t j = RK.RTree.ew D.a0 t j :=
  ew_congr (fun i k _ hi => by simp only [tab, ite_eq_left hi]) t hj

theorem gE_sum_dense (N : ℕ) (hN : D.s0 ≤ N) (f : ℕ → K) (t : RTree) :
    ∑ j ∈ range N, (if j < D.s0 then f j else 0) * RK.RTree.ew D.tab t j =
      ∑ j ∈ range D.s0, f j * RK.RTree.ew D.a0 t j := by
  rw [← Finset.sum_range_add_sum_Ico _ hN, Finset.sum_eq_zero (s := Ico D.s0 N) (fun j hj => by
    simp only [Finset.mem_Ico] at hj; rw [ite_eq_right (by omega), zero_mul]), add_zero]
  refine Finset.sum_congr rfl fun j hj => ?_
  have hj' := Finset.mem_range.1 hj
  rw [ite_eq_left hj', D.gE_ew_dense t hj']

theorem gE_Ys_eval (τ : K) (t : RTree) :
    (D.Ys t).eval τ = ∑ j ∈ range D.s0, (D.bp j).eval τ * RK.RTree.ew D.a0 t j := by
  simp [Ys, Yser, eval_finsetSum]

theorem gE_Yd_eval (τ : K) (t : RTree) :
    (derivative (D.Ys t)).eval τ = ∑ j ∈ range D.s0, (derivative (D.bp j)).eval τ * RK.RTree.ew D.a0 t j := by
  simp [Ys, Yser, eval_finsetSum]

theorem gE_sum_Ycoef (τ : K) (t : RTree) :
    ∑ j ∈ range D.stages, D.Ycoef τ j * RK.RTree.ew D.tab t j = (D.Ys t).eval τ := by
  rw [gE_Ys_eval]; exact D.gE_sum_dense _ D.gE_s0_le _ t

theorem gE_sum_Ydcoef (τ : K) (t : RTree) :
    ∑ j ∈ range D.stages, D.Ydcoef τ j * RK.RTree.ew D.tab t j = (derivative (D.Ys t)).eval τ := by
  rw [gE_Yd_eval]; exact D.gE_sum_dense _ D.gE_s0_le _ t

theorem gE_Fpi_zero (hn : 1 ≤ D.n) {j : ℕ} (hj : D.s0 + D.n ≤ j) : D.Fpi j = 0 := by
  unfold Fpi
  rw [Lagrange.interpolate_apply]
  refine Finset.sum_eq_zero fun i hi => ?_
  have hi' := Finset.mem_range.1 hi
  have h0 : D.Fcoef i j = 0 := by
    unfold Fcoef Ydcoef xStage
    rw [ite_eq_right (by split_ifs <;> omega), ite_eq_right (by omega)]
    simp
  rw [h0, C_0, zero_mul]

/-- `P ↦ y(J P)_σ` as a linear functional. -/
def gE_ycolJ (σ : ℕ) : K[X] →ₗ[K] K where
  toFun P := D.ycol (RK.polyJ P) σ
  map_add' P Q := by simp only [ycol, map_add, mul_add, add_mul, Finset.sum_add_distrib]
  map_smul' c P := by
    simp only [ycol, map_smul, mul_smul_comm, smul_eq_mul, Finset.mul_sum, RingHom.id_apply]
    exact Finset.sum_congr rfl fun d _ => by ring

theorem gE_ycolJ_apply (σ : ℕ) (P : K[X]) : D.gE_ycolJ σ P = D.ycol (RK.polyJ P) σ := rfl

/-- `G_σ` as a series. -/
def gE_Gs (σ : ℕ) (t : RTree) : K := ∑ j ∈ range D.stages, D.Gcoef σ j * RK.RTree.ew D.tab t j

theorem gE_pi_X2_ne (hD : D.Valid) {σ : ℕ} (hσ : σ < D.n2) : D.piPoly.eval (D.X2 σ) ≠ 0 := by
  unfold piPoly
  rw [eval_prod]
  refine Finset.prod_ne_zero_iff.2 fun i hi => ?_
  rw [eval_sub, eval_X, eval_C, sub_ne_zero]
  intro h
  exact hD.xs_ne i hi (D.n2 - 1 - σ) (by omega) h.symm

theorem gE_z2_ne (hD : D.Valid) {σ : ℕ} (hσ : σ < D.n2) : D.z2 σ ≠ 0 :=
  div_ne_zero (hD.rho_ne _ (by omega)) (D.gE_pi_X2_ne hD hσ)

theorem gE_rho_eq (hD : D.Valid) {σ : ℕ} (hσ : σ < D.n2) :
    D.ρ (D.n2 - 1 - σ) = D.z2 σ * D.piPoly.eval (D.X2 σ) := by
  unfold z2
  rw [div_mul_cancel₀ _ (D.gE_pi_X2_ne hD hσ)]

/-! ### Explicitness and the stage values -/

/-- The method is explicit: the row of the second-system stage `σ` vanishes at `j ≥ s₀ + n + σ`
(so the stage identities below hold for `RK.RTree.ew`, which reads only `j < i`). -/
theorem secRow_supp (hD : D.Valid) (σ j : ℕ) (hj : D.sStage σ ≤ j) : D.secRow σ j = 0 := by
  have hn := hD.hn
  have hs0 : ¬ j < D.s0 := by unfold sStage at hj; omega
  have hF : D.Fpi j = 0 := D.gE_Fpi_zero hn (by unfold sStage at hj; omega)
  have hG : ∀ σ' ∈ range σ, D.A2 σ σ' * D.Gcoef σ' j = 0 := fun σ' hσ' => by
    have := Finset.mem_range.1 hσ'
    unfold Gcoef Ydcoef
    rw [ite_eq_right (by unfold sStage at hj ⊢; omega), ite_eq_right hs0, hF]
    simp
  unfold secRow Ycoef Wcoef
  rw [ite_eq_right hs0, hF, Finset.sum_eq_zero hG]
  simp [ycol]

/-- The weights vanish beyond the last stage. -/
theorem weights_supp (hD : D.Valid) (j : ℕ) (hj : D.stages ≤ j) : D.weights j = 0 := by
  have hn := hD.hn
  have hs0 : ¬ j < D.s0 := by unfold stages at hj; omega
  have hF : D.Fpi j = 0 := D.gE_Fpi_zero hn (by unfold stages at hj; omega)
  have hG : ∀ σ ∈ range D.n2, D.Gcoef σ j = 0 := fun σ hσ => by
    have := Finset.mem_range.1 hσ
    unfold Gcoef Ydcoef
    rw [ite_eq_right (by unfold sStage; unfold stages at hj; omega), ite_eq_right hs0, hF]
    simp
  unfold weights Ycoef
  rw [ite_eq_right hs0, hF, map_zero, Finset.sum_eq_zero hG]
  simp

/-- `U = Y(x_i)` exactly at the stages `s₀ + i - 1`, and these have node `x_i`. -/
theorem user_pred (hD : D.Valid) {i : ℕ} (hi1 : 1 ≤ i) (hin : i ≤ D.n) :
    user D.tab (D.xStage i) = evalSer (D.xs i) D.Ys := by
  funext t
  have hN : D.xStage i = D.s0 + i - 1 := by unfold xStage; rw [ite_eq_right (by omega)]
  have htab : ∀ j, D.tab (D.xStage i) j = gN_predRow D.s0 D.bp (D.xs i) j := fun j => by
    rw [hN]
    unfold tab
    rw [ite_eq_right (by omega), ite_eq_left (by omega), show D.s0 + i - 1 - D.s0 + 1 = i by omega]
  have hpred : ∀ j, gN_predRow D.s0 D.bp (D.xs i) j = if j < D.s0 then (D.bp j).eval (D.xs i) else 0 :=
    fun j => by
      unfold gN_predRow
      rw [Finsupp.finsetSum_apply]
      simp [Finsupp.single_apply]
  simp only [user, RK.mulA, htab, hpred, evalSer]
  rw [D.gE_Ys_eval, hN]
  exact D.gE_sum_dense _ (by omega) _ t

/-- `k` at the stage that evaluates `f` at `x_i` is `(h f(Y))(x_i)`. -/
theorem gE_k_xStage (hD : D.Valid) {i : ℕ} (hi : i ≤ D.n) (t : RTree) :
    RK.RTree.ew D.tab t (D.xStage i) = (hf D.Ys t).eval (D.xs i) := by
  have hU : user D.tab (D.xStage i) = evalSer (D.xs i) D.Ys := by
    rcases Nat.eq_zero_or_pos i with rfl | hi1
    · rw [show D.xStage 0 = 0 from ite_eq_left rfl, user_zero, hD.xs0]
      funext t'
      exact (hD.dense.eval_zero t').symm
    · exact D.user_pred hD hi1 hi
  have h1 : RK.RTree.ew D.tab t (D.xStage i) = hf (user D.tab (D.xStage i)) t :=
    congrFun (kser_eq_hf D.tab (D.xStage i)) t
  rw [h1, hU, ← evalSer_hf]
  rfl

/-- `F_π` is the interpolant of `F`, i.e. `F mod π`, exactly (on every tree). -/
theorem Fpi_eq (hD : D.Valid) (t : RTree) :
    ∑ j ∈ range D.stages, D.Fpi j * C (D.kS j t) = D.Fs t %ₘ D.piPoly := by
  simp only [kS, kser]
  have hm : D.piPoly.Monic := Lagrange.nodal_monic
  have hval : ∀ i ∈ range (D.n + 1), (D.Fs t %ₘ D.piPoly).eval (D.xs i) =
      ∑ j ∈ range D.stages, D.Fcoef i j * RK.RTree.ew D.tab t j := by
    intro i hi
    have hi' : i ≤ D.n := Nat.lt_succ_iff.1 (Finset.mem_range.1 hi)
    have h1 : (D.Fs t).eval (D.xs i) = (D.Fs t %ₘ D.piPoly).eval (D.xs i) := by
      conv_lhs => rw [← modByMonic_add_div (D.Fs t) D.piPoly]
      rw [eval_add, eval_mul, show D.piPoly = Lagrange.nodal (range (D.n + 1)) D.xs from rfl,
        Lagrange.eval_nodal_at_node hi, zero_mul, add_zero]
    rw [← h1]
    simp only [Fcoef, sub_mul, Finset.sum_sub_distrib, ite_mul, one_mul, zero_mul, Finset.sum_ite_eq',
      Finset.mem_range, D.gE_xStage_lt hD hi', ite_true]
    rw [D.gE_sum_Ydcoef, D.gE_k_xStage hD hi' t]
    simp [Fs, defect]
  rw [Lagrange.eq_interpolate_of_eval_eq (s := range (D.n + 1)) (v := D.xs) _ hD.xs_inj ?_ hval]
  · simp only [Fpi, Lagrange.interpolate_apply, Finset.sum_mul, map_sum, C_mul]
    rw [Finset.sum_comm]
    exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => by ring
  · rw [card_range]
    refine (degree_modByMonic_lt _ hm).trans_le ?_
    rw [show D.piPoly = Lagrange.nodal (range (D.n + 1)) D.xs from rfl, Lagrange.degree_nodal, card_range]

/-- Any linear functional applied to `F_π`, through `Fpi_eq`. -/
theorem gE_sum_fn (hD : D.Valid) (φ : K[X] →ₗ[K] K) (t : RTree) :
    ∑ j ∈ range D.stages, φ (D.Fpi j) * RK.RTree.ew D.tab t j = φ (D.Fs t %ₘ D.piPoly) := by
  rw [← D.Fpi_eq hD t, map_sum]
  refine Finset.sum_congr rfl fun j _ => ?_
  rw [mul_comm (D.Fpi j), ← smul_eq_C_mul, map_smul, smul_eq_mul, mul_comm]
  rfl

theorem gE_sum_eval (hD : D.Valid) (x : K) (t : RTree) :
    ∑ j ∈ range D.stages, (D.Fpi j).eval x * RK.RTree.ew D.tab t j = (D.Fs t %ₘ D.piPoly).eval x :=
  D.gE_sum_fn hD (Polynomial.leval x) t

theorem gE_Gs_eq (hD : D.Valid) {σ : ℕ} (hσ : σ < D.n2) (t : RTree) :
    D.gE_Gs σ t = D.z2 σ * (RK.RTree.ew D.tab t (D.sStage σ) - (derivative (D.Ys t)).eval (D.X2 σ) -
      (D.Fs t %ₘ D.piPoly).eval (D.X2 σ)) := by
  unfold gE_Gs Gcoef
  simp only [mul_assoc, ← Finset.mul_sum]
  congr 1
  simp only [sub_mul, Finset.sum_sub_distrib, ite_mul, one_mul, zero_mul, Finset.sum_ite_eq',
    Finset.mem_range, D.gE_sStage_lt hσ, ite_true]
  rw [D.gE_sum_Ydcoef, D.gE_sum_eval hD]

theorem gE_wS_eq (hD : D.Valid) (σ : ℕ) (t : RTree) :
    D.wS σ t = D.gE_ycolJ σ (D.Fs t %ₘ D.piPoly) + ∑ σ' ∈ range σ, D.A2 σ σ' * D.gE_Gs σ' t := by
  simp only [wS, kS, kser, Wcoef, gE_Gs, add_mul, Finset.sum_add_distrib]
  congr 1
  · exact D.gE_sum_fn hD (D.gE_ycolJ σ) t
  · simp only [Finset.sum_mul, Finset.mul_sum, mul_assoc]
    exact Finset.sum_comm

/-- `U_σ = Y(X2_σ) + w_σ / z_σ` (by definition and `tab_explicit`). -/
theorem user_sec (hD : D.Valid) {σ : ℕ} (hσ : σ < D.n2) (t : RTree) :
    user D.tab (D.sStage σ) t = (D.Ys t).eval (D.X2 σ) + D.wS σ t / D.z2 σ := by
  have htab : ∀ j, D.tab (D.sStage σ) j = D.secRow σ j := fun j => by
    unfold tab sStage
    rw [ite_eq_right (by omega), ite_eq_right (by omega), show D.s0 + D.n + σ - D.s0 - D.n = σ by omega]
  simp only [user, RK.mulA, htab]
  rw [Finset.sum_subset (Finset.range_mono (D.gE_sStage_lt hσ).le) (fun j _ hj' => by
    rw [D.secRow_supp hD σ j (by simpa using hj'), zero_mul])]
  simp only [secRow, add_mul, Finset.sum_add_distrib]
  rw [D.gE_sum_Ycoef]
  congr 1
  simp only [wS, kS, kser, Finset.sum_div]
  exact Finset.sum_congr rfl fun j _ => by ring

/-- `G_σ = P_σ + ρ_σ Q(X2_σ)` with `P_σ = M(X2_σ) w_σ` (PROOF line 78), from `U_σ = Y(X2_σ) + w_σ/z_σ`, the
one-error expansion and `F - F_π = π Q`. -/
theorem gE_Gform [CharZero K] (hD : D.Valid) {σ : ℕ} (hσ : σ < D.n2) (hW : VanBelow (D.n + 1) (D.wS σ))
    (t : RTree) (ht : t.order ≤ 2 * (D.n + 1)) :
    D.gE_Gs σ t = hfLin (evalSer (D.X2 σ) D.Ys) (D.wS σ) t + D.ρ (D.n2 - 1 - σ) * (D.Qs t).eval (D.X2 σ) := by
  have hz := D.gE_z2_ne hD hσ
  have hU : user D.tab (D.sStage σ) = evalSer (D.X2 σ) D.Ys + fun t' => (D.z2 σ)⁻¹ * D.wS σ t' := by
    funext t'
    rw [D.user_sec hD hσ t', Pi.add_apply, div_eq_inv_mul]
    rfl
  have hZ : VanBelow (D.n + 1) (fun t' => (D.z2 σ)⁻¹ * D.wS σ t') := fun t' h => by
    simp only; rw [hW t' h, mul_zero]
  have hk : RK.RTree.ew D.tab t (D.sStage σ) =
      (hf D.Ys t).eval (D.X2 σ) + (D.z2 σ)⁻¹ * hfLin (evalSer (D.X2 σ) D.Ys) (D.wS σ) t := by
    have h1 : RK.RTree.ew D.tab t (D.sStage σ) = hf (user D.tab (D.sStage σ)) t :=
      congrFun (kser_eq_hf D.tab (D.sStage σ)) t
    rw [h1, hU, hf_add_eq hZ t ht, gE_hfLin_smul, ← evalSer_hf]
    rfl
  have hF : (D.Fs t).eval (D.X2 σ) = (hf D.Ys t).eval (D.X2 σ) - (derivative (D.Ys t)).eval (D.X2 σ) := by
    simp only [Fs, defect, eval_sub]
  have hF2 : (D.Fs t).eval (D.X2 σ) =
      (D.Fs t %ₘ D.piPoly).eval (D.X2 σ) + D.piPoly.eval (D.X2 σ) * (D.Qs t).eval (D.X2 σ) := by
    conv_lhs => rw [← modByMonic_add_div (D.Fs t) D.piPoly]
    rw [eval_add, eval_mul]
    rfl
  have hzz : D.z2 σ * (D.z2 σ)⁻¹ = 1 := mul_inv_cancel₀ hz
  rw [D.gE_Gs_eq hD hσ, hk, D.gE_rho_eq hD hσ]
  linear_combination (-(D.z2 σ)) * hF + (D.z2 σ) * hF2 + hfLin (evalSer (D.X2 σ) D.Ys) (D.wS σ) t * hzz

/-! ### The order argument (PROOF lines 77–81), with `p = n + e + 2` -/

/-- `F, w, Z = O(h^(n+1))`. -/
theorem vanBelow_FwZ [CharZero K] (hD : D.Valid) :
    VanBelow (D.n + 1) D.Fs ∧ (∀ σ < D.n2, VanBelow (D.n + 1) (D.wS σ)) ∧
      VanBelow (D.n + 1) D.Zs := by
  have hF : VanBelow (D.n + 1) D.Fs := hD.dense.defect_vanBelow
  refine ⟨hF, ?_, fun t ht => ?_⟩
  · intro σ
    induction σ using Nat.strong_induction_on with
    | _ σ ih =>
      intro hσ t ht
      have hFt : D.Fs t = 0 := hF t ht
      have hQt : D.Qs t = 0 := by simp only [Qs, hFt, zero_divByMonic]
      rw [D.gE_wS_eq hD σ t, hFt, zero_modByMonic, map_zero, zero_add]
      refine Finset.sum_eq_zero fun σ' hσ' => ?_
      have hσ'' := Finset.mem_range.1 hσ'
      have hW' := ih σ' hσ'' (by omega)
      rw [D.gE_Gform hD (by omega) hW' t (by omega), hQt, eval_zero, mul_zero, add_zero,
        hfLin_vanBelow hW' t (by omega), mul_zero]
  · simp only [Zs, Ys]
    rw [hD.dense.order t (by omega), sub_self]

/-- `Z' = F + M Z`, `Z(0) = 0` modulo `h^(p+1)` (`hf_add_eq` with `v = n + 1`, `p ≤ 2n + 2`). -/
theorem Z_ode [CharZero K] (hD : D.Valid) (t : RTree) (ht : t.order ≤ D.n + D.e + 2) :
    derivative (D.Zs t) = D.Fs t + hfLin D.Ys D.Zs t ∧ (D.Zs t).eval 0 = 0 := by
  obtain ⟨-, -, hZ⟩ := D.vanBelow_FwZ hD
  have he := hD.he
  constructor
  · have h1 := hf_add_eq (Y := D.Ys) hZ t (by omega)
    rw [show D.Ys + D.Zs = ysol from funext fun t' => by simp [Zs]] at h1
    simp only [Zs, Fs, defect, derivative_sub, ysol_ode, h1]
    ring
  · have hpos := gE_order_pos t
    simp only [Zs, eval_sub, ysol, eval_mul, eval_C, eval_pow, eval_X]
    rw [zero_pow (by omega), mul_zero, zero_sub, neg_eq_zero]
    exact hD.dense.eval_zero t

/-- `F - F_π = π Q` with `deg Q_m ≤ m - n - 2` and `Q_{m} = 0` for `m ≤ n + 1`. -/
theorem Q_spec [CharZero K] (hD : D.Valid) (t : RTree) :
    D.Fs t = D.Fs t %ₘ D.piPoly + D.piPoly * D.Qs t ∧
      (D.Qs t = 0 ∨ (D.Qs t).natDegree + D.n + 2 ≤ t.order) := by
  have hm : D.piPoly.Monic := Lagrange.nodal_monic
  have hdeg : D.piPoly.natDegree = D.n + 1 := by
    rw [show D.piPoly = Lagrange.nodal (range (D.n + 1)) D.xs from rfl, Lagrange.natDegree_nodal, card_range]
  refine ⟨(modByMonic_add_div _ _).symm, ?_⟩
  by_cases hQ : D.Qs t = 0
  · exact Or.inl hQ
  · right
    have hF : (D.Fs t).natDegree ≤ t.order - 1 := hD.dense.defect_natDegree t
    have h1 : (D.Qs t).natDegree = (D.Fs t).natDegree - (D.n + 1) := by
      rw [Qs, natDegree_divByMonic _ hm, hdeg]
    have h2 : D.n + 1 ≤ (D.Fs t).natDegree := by
      by_contra hlt
      push Not at hlt
      apply hQ
      rw [Qs, divByMonic_eq_zero_iff hm, degree_eq_natDegree hm.ne_zero, hdeg]
      exact degree_le_natDegree.trans_lt (by exact_mod_cast hlt)
    have hpos := gE_order_pos t
    omega

/-! ### (2) in the form used below, and the expansion of `P = M(X2) w` -/

/-- (2a) of PROOF line 73: `b2 u y(a) = ⟨u(J, t) a⟩` for `|u| ≤ e`. -/
theorem gE_2a [CharZero K] (hD : D.Valid) (u : Word) (hu : u.length ≤ D.e) (a : K[X]) :
    ∑ σ ∈ range D.n2, gN_act2 D.aT D.n2 u (fun σ => D.ycol a σ) σ = RKShort.ang (RK.wpoly u a) := by
  have hvec : (fun σ => D.ycol a σ) =
      ∑ d ∈ range (D.e + 1), RKShort.ang ((1 - X) ^ d * a) • (fun σ => D.Bt d (D.n2 - 1 - σ)) := by
    funext σ
    simp only [ycol, Finset.sum_apply, Pi.smul_apply, smul_eq_mul]
  rw [hvec, gE_act2_sum]
  simp only [Finset.sum_apply, gE_act2_smul, Pi.smul_apply, smul_eq_mul]
  rw [Finset.sum_comm]
  simp only [← Finset.mul_sum]
  have hrow : ∀ d ∈ range (D.e + 1), ∑ σ ∈ range D.n2,
      gN_act2 D.aT D.n2 u (fun σ => D.Bt d (D.n2 - 1 - σ)) σ = (gN_adjAct u 1).coeff d := by
    intro d hd
    have hd' : d ≤ D.e := Nat.lt_succ_iff.1 (Finset.mem_range.1 hd)
    exact gN_refl_row (hD.Brow d hd') (fun s hs => Finset.mem_range.1 (hD.Bsupp d hd' hs)) u hu
  have hdeg : (gN_adjAct u (1 : K[X])).natDegree < D.e + 1 := by
    have := gN_adjAct_natDegree (K := K) u; omega
  calc _ = ∑ d ∈ range (D.e + 1), RKShort.ang ((1 - X) ^ d * a) * (gN_adjAct u 1).coeff d :=
        Finset.sum_congr rfl fun d hd => by rw [hrow d hd]
    _ = _ := by
      rw [← gN_adj_ang u a, gE_reflPoly_apply, Polynomial.comp, eval₂_eq_sum_range' C hdeg,
        Finset.sum_mul, map_sum]
      refine Finset.sum_congr rfl fun d _ => ?_
      rw [mul_assoc, ← smul_eq_C_mul, map_smul, smul_eq_mul, mul_comm]

/-- (2b) of PROOF line 73: `b2 u ρ = ⟨u(J, t) π⟩` for `|u| ≤ e`. -/
theorem gE_2b [CharZero K] (hD : D.Valid) (u : Word) (hu : u.length ≤ D.e) :
    ∑ σ ∈ range D.n2, gN_act2 D.aT D.n2 u (fun σ => D.ρ (D.n2 - 1 - σ)) σ =
      RKShort.ang (RK.wpoly u D.piPoly) := by
  rw [gN_refl_row hD.rhoRow (fun s hs => Finset.mem_range.1 (hD.rhosupp hs)) u hu]
  show RKShort.ang (D.piPoly * gN_reflPoly (gN_adjAct u 1)) = _
  rw [mul_comm, gN_adj_ang]

/-- `b2 v (ρ Q(X2)) = ⟨v(J, t) (Q π)⟩` for `|v| + deg Q ≤ e` (the `ξ` and `⟨π Q⟩` terms, PROOF lines 78–80). -/
theorem gE_Qsum [CharZero K] (hD : D.Valid) (v : Word) (Q : K[X]) (hQ : v.length + Q.natDegree ≤ D.e) :
    ∑ σ ∈ range D.n2, gN_act2 D.aT D.n2 v (fun σ => D.ρ (D.n2 - 1 - σ) * Q.eval (D.X2 σ)) σ =
      RKShort.ang (RK.wpoly v (Q * D.piPoly)) := by
  have hvec : (fun σ => D.ρ (D.n2 - 1 - σ) * Q.eval (D.X2 σ)) =
      fun σ => Q.eval (1 - RK.nodes D.aT (D.n2 - 1 - σ)) * D.ρ (D.n2 - 1 - σ) := by
    funext σ; rw [mul_comm]; rfl
  rw [hvec, gE_mult D.aT D.n2 v Q (Q.natDegree + 1) (by omega) (fun σ => D.ρ (D.n2 - 1 - σ)),
    ← gE_coeff_sum_ang v Q D.piPoly (Q.natDegree + 1) (by omega)]
  refine Finset.sum_congr rfl fun l hl => ?_
  have hl' := Finset.mem_range.1 hl
  rw [D.gE_2b hD _ (by simp only [List.length_append, List.length_replicate]; omega)]

theorem gE_natDegree_prod (hD : D.Valid) :
    ∀ ts : List RTree, ((ts.map D.Ys).prod).natDegree ≤ RK.RTree.orderL ts
  | [] => by simp
  | t :: ts => by
    rw [List.map_cons, List.prod_cons]
    refine natDegree_mul_le.trans ?_
    have h1 : (D.Ys t).natDegree ≤ t.order := (hD.dense.natDegree_le t).trans (min_le_left _ _)
    have h2 := gE_natDegree_prod hD ts
    show _ ≤ t.order + RK.RTree.orderL ts
    omega

/-- **The expansion of `P = M(X2) w`** (PROOF line 80): if the words `v C^l` act on the children's `w` as on
`Z`, then `v` acts on `P` as on `M Z`. -/
theorem gE_Plist [CharZero K] (hD : D.Valid) (Z : RTree → K[X]) :
    ∀ (ts : List RTree) (v : Word),
      (∀ c ∈ ts, ∀ l, l + c.order ≤ RK.RTree.orderL ts →
        ∑ σ ∈ range D.n2, gN_act2 D.aT D.n2 (v ++ List.replicate l Letter.C) (fun σ => D.wS σ c) σ =
          RKShort.ang (RK.wpoly (v ++ List.replicate l Letter.C) (Z c))) →
      ∑ σ ∈ range D.n2, gN_act2 D.aT D.n2 v (fun σ => linL (evalSer (D.X2 σ) D.Ys) (D.wS σ) ts) σ =
        RKShort.ang (RK.wpoly v (linL D.Ys Z ts))
  | [], v, _ => by
    simp only [linL]
    rw [gE_act2_zero, gE_wpoly_zero, map_zero]
    simp
  | t₁ :: ts, v, H => by
    have ho : RK.RTree.orderL (t₁ :: ts) = t₁.order + RK.RTree.orderL ts := rfl
    have hprod : ∀ x : K, (ts.map (evalSer x D.Ys)).prod = ((ts.map D.Ys).prod).eval x := by
      intro x; rw [eval_list_prod, List.map_map]; rfl
    have hvec : (fun σ => linL (evalSer (D.X2 σ) D.Ys) (D.wS σ) (t₁ :: ts)) =
        (fun σ => ((ts.map D.Ys).prod).eval (1 - RK.nodes D.aT (D.n2 - 1 - σ)) * D.wS σ t₁) +
        (fun σ => (D.Ys t₁).eval (1 - RK.nodes D.aT (D.n2 - 1 - σ)) *
          linL (evalSer (D.X2 σ) D.Ys) (D.wS σ) ts) := by
      funext σ
      simp only [linL, Pi.add_apply, hprod]
      simp only [evalSer, X2]
      ring
    rw [hvec]
    simp only [gE_act2_add, Pi.add_apply, Finset.sum_add_distrib]
    rw [gE_mult D.aT D.n2 v _ (RK.RTree.orderL ts + 1)
        (by have := D.gE_natDegree_prod hD ts; omega) (fun σ => D.wS σ t₁),
      gE_mult D.aT D.n2 v _ (t₁.order + 1)
        (by have := (hD.dense.natDegree_le t₁).trans (min_le_left _ _); exact Nat.lt_succ_of_le this)
        (fun σ => linL (evalSer (D.X2 σ) D.Ys) (D.wS σ) ts)]
    have e1 : ∑ l ∈ range (RK.RTree.orderL ts + 1), ((ts.map D.Ys).prod).coeff l *
        ∑ σ ∈ range D.n2, gN_act2 D.aT D.n2 (v ++ List.replicate l Letter.C) (fun σ => D.wS σ t₁) σ =
        RKShort.ang (RK.wpoly v ((ts.map D.Ys).prod * Z t₁)) := by
      rw [← gE_coeff_sum_ang v _ (Z t₁) (RK.RTree.orderL ts + 1)
        (by have := D.gE_natDegree_prod hD ts; omega)]
      refine Finset.sum_congr rfl fun l hl => ?_
      have hl' := Finset.mem_range.1 hl
      rw [H t₁ List.mem_cons_self l (by omega)]
    have e2 : ∑ l ∈ range (t₁.order + 1), (D.Ys t₁).coeff l *
        ∑ σ ∈ range D.n2, gN_act2 D.aT D.n2 (v ++ List.replicate l Letter.C)
          (fun σ => linL (evalSer (D.X2 σ) D.Ys) (D.wS σ) ts) σ =
        RKShort.ang (RK.wpoly v (D.Ys t₁ * linL D.Ys Z ts)) := by
      rw [← gE_coeff_sum_ang v _ _ (t₁.order + 1)
        (by have := (hD.dense.natDegree_le t₁).trans (min_le_left _ _); exact Nat.lt_succ_of_le this)]
      refine Finset.sum_congr rfl fun l hl => ?_
      have hl' := Finset.mem_range.1 hl
      rw [gE_Plist hD Z ts (v ++ List.replicate l Letter.C) (fun c hc l' hl'' => by
        rw [List.append_assoc, ← List.replicate_add]
        exact H c (List.mem_cons_of_mem _ hc) (l + l') (by omega))]
    rw [e1, e2, ← map_add, ← gE_wpoly_add]
    congr 2
    simp only [linL]
    ring

/-- **"Insert `w` repeatedly"** (PROOF line 80), as one strong induction on the tree:
`b2 u w = ⟨u(J, t) Z⟩` on trees `t` with `|t| + |u| ≤ p - 1`. The step expands `w = y(JF) + A2 P - ξ`,
`P = M(X2) w` (`linL_eq_sum`), uses (2) for `y(JF)` and for `ξ` (`b2 u ξ = 0`), and the induction
hypothesis on the children. -/
theorem key [CharZero K] (hD : D.Valid) (u : Word) (t : RTree)
    (ht : t.order + u.length + 1 ≤ D.n + D.e + 2) :
    ∑ σ ∈ range D.n2, gN_act2 D.aT D.n2 u (fun σ => D.wS σ t) σ =
      RKShort.ang (RK.wpoly u (D.Zs t)) := by
  obtain ⟨hFv, hWv, -⟩ := D.vanBelow_FwZ hD
  have he := hD.he
  suffices H : ∀ N, ∀ t : RTree, t.order ≤ N → ∀ u : Word, t.order + u.length + 1 ≤ D.n + D.e + 2 →
      ∑ σ ∈ range D.n2, gN_act2 D.aT D.n2 u (fun σ => D.wS σ t) σ = RKShort.ang (RK.wpoly u (D.Zs t)) from
    H _ t le_rfl u ht
  intro N
  induction N with
  | zero => intro t h0; have := gE_order_pos t; omega
  | succ N ih =>
    intro t htN u ht
    cases t with
    | node ts =>
    have hord : (RTree.node ts).order = 1 + RK.RTree.orderL ts := rfl
    have hW : ∀ σ < D.n2, D.wS σ (.node ts) = D.ycol (RK.polyJ (D.Fs (.node ts) %ₘ D.piPoly)) σ +
        gN_act2 D.aT D.n2 [Letter.A] (fun σ' => linL (evalSer (D.X2 σ') D.Ys) (D.wS σ') ts +
          D.ρ (D.n2 - 1 - σ') * (D.Qs (.node ts)).eval (D.X2 σ')) σ := by
      intro σ hσ
      rw [D.gE_wS_eq hD σ, gE_ycolJ_apply]
      congr 1
      simp only [gN_act2]
      refine Finset.sum_congr rfl fun σ' hσ' => ?_
      have hσ'' := Finset.mem_range.1 hσ'
      rw [D.gE_Gform hD (by omega) (hWv _ (by omega)) _ (by omega)]
      rfl
    have hsum : ∑ σ ∈ range D.n2, gN_act2 D.aT D.n2 u (fun σ => D.wS σ (.node ts)) σ =
        ∑ σ ∈ range D.n2, gN_act2 D.aT D.n2 u
          (fun σ => D.ycol (RK.polyJ (D.Fs (.node ts) %ₘ D.piPoly)) σ) σ +
        ∑ σ ∈ range D.n2, gN_act2 D.aT D.n2 (u ++ [Letter.A])
          (fun σ => linL (evalSer (D.X2 σ) D.Ys) (D.wS σ) ts) σ +
        ∑ σ ∈ range D.n2, gN_act2 D.aT D.n2 (u ++ [Letter.A])
          (fun σ => D.ρ (D.n2 - 1 - σ) * (D.Qs (.node ts)).eval (D.X2 σ)) σ := by
      rw [Finset.sum_congr rfl fun σ hσ => gE_act2_congr D.aT D.n2 u
        (y := (fun σ => D.ycol (RK.polyJ (D.Fs (.node ts) %ₘ D.piPoly)) σ) +
          gN_act2 D.aT D.n2 [Letter.A] ((fun σ' => linL (evalSer (D.X2 σ') D.Ys) (D.wS σ') ts) +
            (fun σ' => D.ρ (D.n2 - 1 - σ') * (D.Qs (.node ts)).eval (D.X2 σ'))))
        (fun τ hτ => hW τ hτ) σ (Finset.mem_range.1 hσ)]
      simp only [gE_act2_add, Pi.add_apply, Finset.sum_add_distrib, gE_act2_append]
      ring
    have hT13 : ∑ σ ∈ range D.n2, gN_act2 D.aT D.n2 u
          (fun σ => D.ycol (RK.polyJ (D.Fs (.node ts) %ₘ D.piPoly)) σ) σ +
        ∑ σ ∈ range D.n2, gN_act2 D.aT D.n2 (u ++ [Letter.A])
          (fun σ => D.ρ (D.n2 - 1 - σ) * (D.Qs (.node ts)).eval (D.X2 σ)) σ =
        RKShort.ang (RK.wpoly u (RK.polyJ (D.Fs (.node ts)))) := by
      obtain ⟨hFQ, hQ⟩ := D.Q_spec hD (.node ts)
      rcases hQ with hQ0 | hQdeg
      · have hz : (fun σ => D.ρ (D.n2 - 1 - σ) * (D.Qs (.node ts)).eval (D.X2 σ)) = fun _ => 0 := by
          funext σ; rw [hQ0, eval_zero, mul_zero]
        rw [hz, gE_act2_zero]
        simp only [Finset.sum_const_zero, add_zero]
        have hFF : D.Fs (.node ts) %ₘ D.piPoly = D.Fs (.node ts) := by
          rw [hQ0, mul_zero, add_zero] at hFQ; exact hFQ.symm
        rw [hFF]
        by_cases hu : u.length ≤ D.e
        · exact D.gE_2a hD u hu _
        · have hF0 : D.Fs (.node ts) = 0 := hFv _ (by omega)
          have hy : (fun σ => D.ycol (RK.polyJ (D.Fs (.node ts))) σ) = fun _ => 0 := by
            funext σ; rw [hF0]; simp [ycol]
          rw [hy, gE_act2_zero, hF0, map_zero, gE_wpoly_zero, map_zero]
          simp
      · have hlen : (u ++ [Letter.A]).length + (D.Qs (.node ts)).natDegree ≤ D.e := by
          simp only [List.length_append, List.length_singleton]; omega
        rw [D.gE_2a hD u (by omega), D.gE_Qsum hD _ _ hlen, RK.wpoly_append]
        simp only [RK.wpoly]
        rw [← map_add, ← gE_wpoly_add, ← map_add]
        congr 3
        rw [mul_comm]
        exact hFQ.symm
    have hT2 : ∑ σ ∈ range D.n2, gN_act2 D.aT D.n2 (u ++ [Letter.A])
          (fun σ => linL (evalSer (D.X2 σ) D.Ys) (D.wS σ) ts) σ =
        RKShort.ang (RK.wpoly u (RK.polyJ (linL D.Ys D.Zs ts))) := by
      rw [D.gE_Plist hD D.Zs ts (u ++ [Letter.A]) (fun c hc l hl => ih c (by omega) _
        (by simp only [List.length_append, List.length_singleton, List.length_replicate]; omega)),
        RK.wpoly_append]
      rfl
    obtain ⟨hZ1, hZ2⟩ := D.Z_ode hD (.node ts) (by omega)
    rw [hsum, add_right_comm, hT13, hT2, ← map_add, ← gE_wpoly_add, ← map_add]
    rw [show D.Fs (.node ts) + linL D.Ys D.Zs ts = derivative (D.Zs (.node ts)) from hZ1.symm,
      RKShort.open_polyJ_derivative, hZ2, C_0, sub_zero]

/-- **Step 5, order** (PROOF line 81): `y₁ = Y(1) + ⟨F + M Z⟩ = y(1) mod h^(p+1)`. -/
theorem hasOrder [CharZero K] (hD : D.Valid) :
    RK.HasOrder D.tab D.weights D.stages (D.n + D.e + 2) := by
  intro t ht
  obtain ⟨-, hWv, -⟩ := D.vanBelow_FwZ hD
  have he := hD.he
  cases t with
  | node ts =>
  have hord : (RTree.node ts).order = 1 + RK.RTree.orderL ts := rfl
  have hdot : RK.dot D.stages D.weights (RK.RTree.ew D.tab (.node ts)) =
      (D.Ys (.node ts)).eval 1 + RKShort.ang (D.Fs (.node ts) %ₘ D.piPoly) +
        ∑ σ ∈ range D.n2, D.gE_Gs σ (.node ts) := by
    unfold RK.dot weights gE_Gs
    simp only [add_mul, Finset.sum_add_distrib, Finset.sum_mul]
    rw [D.gE_sum_Ycoef 1, D.gE_sum_fn hD RKShort.ang]
    congr 1
    exact Finset.sum_comm
  have hG : ∑ σ ∈ range D.n2, D.gE_Gs σ (.node ts) =
      ∑ σ ∈ range D.n2, gN_act2 D.aT D.n2 [] (fun σ => linL (evalSer (D.X2 σ) D.Ys) (D.wS σ) ts) σ +
      ∑ σ ∈ range D.n2, gN_act2 D.aT D.n2 []
        (fun σ => D.ρ (D.n2 - 1 - σ) * (D.Qs (.node ts)).eval (D.X2 σ)) σ := by
    rw [← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl fun σ hσ => ?_
    have hσ' := Finset.mem_range.1 hσ
    rw [D.gE_Gform hD hσ' (hWv σ hσ') _ (by omega)]
    rfl
  have hP := D.gE_Plist hD D.Zs ts [] (fun c hc l hl => by
    simp only [List.nil_append]
    exact D.key hD _ c (by simp only [List.length_replicate]; omega))
  have hQ : ∑ σ ∈ range D.n2, gN_act2 D.aT D.n2 []
      (fun σ => D.ρ (D.n2 - 1 - σ) * (D.Qs (.node ts)).eval (D.X2 σ)) σ =
      RKShort.ang (D.Qs (.node ts) * D.piPoly) := by
    rcases (D.Q_spec hD (.node ts)).2 with hQ0 | hQdeg
    · rw [hQ0]; simp [gN_act2]
    · exact D.gE_Qsum hD [] _ (by simp only [List.length_nil]; omega)
  rw [hdot, hG, hP, hQ]
  obtain ⟨hZ1, hZ2⟩ := D.Z_ode hD (.node ts) ht
  have hFQ := (D.Q_spec hD (.node ts)).1
  have hang : RKShort.ang (D.Fs (.node ts) %ₘ D.piPoly) + RKShort.ang (RK.wpoly [] (linL D.Ys D.Zs ts)) +
      RKShort.ang (D.Qs (.node ts) * D.piPoly) = RKShort.ang (derivative (D.Zs (.node ts))) := by
    rw [hZ1]
    conv_rhs => rw [hFQ]
    simp only [RK.wpoly, map_add, hfLin_node]
    rw [mul_comm D.piPoly]
    ring
  have h1 := RKShort.refl_eval_one_polyJ (derivative (D.Zs (.node ts)))
  rw [RKShort.open_polyJ_derivative, hZ2, C_0, sub_zero] at h1
  have hy : (D.Zs (.node ts)).eval 1 = 1 / ((RTree.node ts).gamma : K) - (D.Ys (.node ts)).eval 1 := by
    simp [Zs, ysol]
  linear_combination hang - h1 + hy

end EndData

/-! ## Step 5 and the assembly -/

/-- **Step 5** (PROOF line 69): `a(n + e + 2) ≤ D(n) + n + 1 + Δ(0, e) + e` for `0 ≤ e ≤ n`,
`n ≥ 1`, in the form: a dense method of order `n` with `s₀` stages gives a method of order
`n + e + 2` with `s₀ + n + (1 + Δ(0, e) + e)` stages. -/
theorem gN_endpoint [CharZero K] {n e s₀ : ℕ} (hn : 1 ≤ n) (he : e ≤ n) (hD : HasDense K n s₀) :
    s₀ + n + (1 + (Delta 0 e + e)) ∈ Stages K (n + e + 2) := by
  classical
  obtain ⟨a0, bp, hdense⟩ := hD
  obtain ⟨aT, hnode, hA, hB⟩ := gN_second_system (K := K) e
  choose Bt hBsupp hBrow using fun d => hA (Polynomial.lcoeff K d)
  obtain ⟨xs, hxs0, hinj, hne, ρ, hρs, hρr, hρne⟩ := gN_exists_xs_rho he hA hB hnode
  let D : EndData K := ⟨n, e, s₀, a0, bp, 1 + (Delta 0 e + e), aT, Bt, ρ, xs⟩
  have hV : D.Valid :=
    { hn := hn, he := he, dense := hdense, n2pos := by simp [D], Brow := fun d _ => hBrow d,
      Bsupp := fun d _ => hBsupp d, rhoRow := hρr, rhosupp := hρs, rho_ne := hρne, xs0 := hxs0,
      xs_inj := hinj, xs_ne := hne }
  have hord := D.hasOrder hV
  have hmem : D.stages ∈ Stages K (D.n + D.e + 2) := by
    simp only [Stages, Set.mem_ofPred_eq]
    refine ⟨RK.ofTab D.stages D.tab, RK.ofVec D.stages D.weights, RK.strictLower_ofTab _, ?_⟩
    rw [RK.mHasOrder_iff (RK.strictLower_ofTab _)]
    intro t htp
    rw [← hord t htp]
    unfold RK.dot
    refine Finset.sum_congr rfl fun i hi => ?_
    have hi' := Finset.mem_range.1 hi
    congr 1
    · simp [RK.toVec, RK.ofVec, hi']
    · exact ew_congr (fun i j hji hi => RK.toTab_ofTab D.tab hji hi) t hi'
  exact hmem

/-- **The construction over every field of characteristic 0** (steps 3', 4, 5, 7). -/
theorem general_exact_field : GeneralExactFieldStatement := by
  intro K _ _ p hp
  have hn1 : 1 ≤ (p - 1) / 2 := by omega
  have he : p - (p - 1) / 2 - 2 ≤ (p - 1) / 2 := by omega
  have h := gN_endpoint (K := K) hn1 he (gN_hasDense_Dcount (K := K) _ hn1)
  rw [show (p - 1) / 2 + (p - (p - 1) / 2 - 2) + 2 = p by omega] at h
  have hcount : Dcount ((p - 1) / 2) + ((p - 1) / 2 + 1) +
      (if p - (p - 1) / 2 - 2 = 0 then 0 else Delta 0 (p - (p - 1) / 2 - 2) + (p - (p - 1) / 2 - 2)) =
      Dcount ((p - 1) / 2) + (p - 1) / 2 + (1 + (Delta 0 (p - (p - 1) / 2 - 2) + (p - (p - 1) / 2 - 2))) := by
    split_ifs with h0
    · rw [h0]
      have : Delta 0 0 = 0 := by simp [Delta, Ucnt, rnum, tri]
      omega
    · omega
  rw [ga_Ngen_eq_Dcount, hcount]
  exact h

/-- **The construction** (GENERAL_PLAN.md Section 1, `general_exact`). -/
theorem general_exact : GeneralExactStatement := fun p hp => general_exact_field ℚ p hp

end RKGen

end
