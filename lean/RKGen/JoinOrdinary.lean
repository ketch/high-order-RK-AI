import RKGen.JoinCore

/-!
# Joining with all `η_s ≠ 0` (part joinB)

Sources: ORDINARY (`realization/quadratic/construct/ORDINARY.md`), "Joining" (line 23); its check
(`realization/checks/quadratic_construct/CHECK.md`, lines 56–58). Blueprint: `lean/notes/gen/join_blueprint.md`,
Section 2 (the algebraic form of the limit `h1 → 0`) and Section 4.3; independent check
`lean/notes/gen/CHECK-join-ordinary.md`.

* `gK_beta`, `gK_beta_ne_zero`: `⟨t^m (1-t)^d⟩ = m! d!/(m+d+1)! ≠ 0` (blueprint 2.5).
* `gK_cf`: the closed form (CF) of the second-block start column (blueprint 2.2);
  `gK_P`, `gK_P_eval`, `gK_P_eval_zero`: the polynomial `P_σ` in the first scale `h` (blueprint 2.3);
  `gK_eta_generic`: `η_σ(h) ≠ 0` outside a finite set of `h` when `Y_σ(t^(e+1)) ≠ 0`.
* `gK_join_ordinary`: the statement of `gL_join_ordinary` (blueprint 2.4 and 2.6): coefficient rows of the second
  system with null rows added with weights `μ^(e'+1+s)` (`μ = 1/h2`), a generic `μ`, then a generic `h`, then `gJ_core`.
-/

open Polynomial Finset Matrix

noncomputable section

namespace RKGen

open RK (Tab Vec Word Letter)

variable {K : Type*} [Field K]

/-! ## `⟨t^m (1-t)^d⟩` (blueprint 2.5) -/

theorem gK_ang_X_pow (m : ℕ) : RKShort.ang ((X : K[X]) ^ m) = ((m : K) + 1)⁻¹ := by
  rw [← monomial_one_right_eq_X_pow]
  simp [RKShort.ang, Polynomial.lsum_apply, Polynomial.sum_monomial_index]

/-- `⟨t^m (1-t)^d⟩ = m! d! / (m+d+1)!`. -/
theorem gK_beta [CharZero K] (m d : ℕ) :
    RKShort.ang ((X : K[X]) ^ m * (1 - X) ^ d) =
      ((m.factorial : K) * (d.factorial : K)) / ((m + d + 1).factorial : K) := by
  induction d generalizing m with
  | zero =>
    rw [pow_zero, mul_one, gK_ang_X_pow, Nat.factorial_zero, Nat.add_zero, Nat.factorial_succ]
    have : (m.factorial : K) ≠ 0 := by exact_mod_cast m.factorial_ne_zero
    have h1 : (m : K) + 1 ≠ 0 := Nat.cast_add_one_ne_zero m
    push_cast
    field_simp
  | succ d ih =>
    have e : (X : K[X]) ^ m * (1 - X) ^ (d + 1) = X ^ m * (1 - X) ^ d - X ^ (m + 1) * (1 - X) ^ d := by ring
    rw [e, map_sub, ih, ih, show m + 1 + d + 1 = (m + d + 1) + 1 by omega,
      show m + (d + 1) + 1 = (m + d + 1) + 1 by omega, Nat.factorial_succ (m + d + 1), Nat.factorial_succ m,
      Nat.factorial_succ d]
    have h1 : ((m + d + 1).factorial : K) ≠ 0 := by exact_mod_cast Nat.factorial_ne_zero _
    have h2 : ((m + d + 1 : ℕ) : K) + 1 ≠ 0 := Nat.cast_add_one_ne_zero _
    push_cast at h2 ⊢
    field_simp
    ring

/-- `⟨t^m (1-t)^d⟩ ≠ 0` in characteristic 0. -/
theorem gK_beta_ne_zero [CharZero K] (m d : ℕ) : RKShort.ang ((X : K[X]) ^ m * (1 - X) ^ d) ≠ 0 := by
  rw [gK_beta]
  exact div_ne_zero (mul_ne_zero (by exact_mod_cast m.factorial_ne_zero)
    (by exact_mod_cast d.factorial_ne_zero)) (by exact_mod_cast Nat.factorial_ne_zero _)

/-! ## Linear-algebra helpers -/

theorem gK_lin_sum {a : Tab K} {j : ℕ} {ι : Type*} (s : Finset ι) (r : ι → ℕ →₀ K) (ν : ι → Fnl K)
    (h : ∀ i ∈ s, gL_LinRow a (r i) j (ν i)) : gL_LinRow a (∑ i ∈ s, r i) j (∑ i ∈ s, ν i) := by
  intro w hw
  rw [gR_pair_sum, LinearMap.sum_apply]
  exact Finset.sum_congr rfl fun i hi => h i hi w hw

theorem gK_act_C_pow (a : Tab K) (j i : ℕ) :
    RK.act a (List.replicate j Letter.C) (fun _ => 1) i = RK.nodes a i ^ j := by
  induction j with
  | zero => simp [RK.act]
  | succ j ih =>
    rw [List.replicate_succ]
    simp only [RK.act, RK.mulC]
    rw [ih, pow_succ, mul_comm]

theorem gK_wpoly_C_pow (j : ℕ) : RK.wpoly (List.replicate j Letter.C) (1 : K[X]) = X ^ j := by
  induction j with
  | zero => simp [RK.wpoly]
  | succ j ih =>
    rw [List.replicate_succ]
    simp only [RK.wpoly]
    rw [ih, pow_succ, mul_comm]

/-- Moments of coefficient rows: `Σ_v (B_d)_v c_v^j = δ_{dj}` for `j ≤ e` (word `C^j`). -/
theorem gK_mom {a : Tab K} {N e d j : ℕ} {r : ℕ →₀ K} (hS : r.support ⊆ range N)
    (hr : gL_LinRow a r e (Polynomial.lcoeff K d)) (hj : j ≤ e) :
    ∑ v : Fin N, r v * RK.nodes a v ^ j = if d = j then 1 else 0 := by
  have h := hr (List.replicate j Letter.C) (by simpa using hj)
  rw [gK_wpoly_C_pow, Polynomial.lcoeff_apply, coeff_X_pow, gR_pair_eq_sum hS] at h
  rw [← h, Fin.sum_univ_eq_sum_range (fun i => r i * RK.nodes a i ^ j) N]
  exact Finset.sum_congr rfl fun i _ => by rw [gK_act_C_pow]

/-! ## The closed form (CF) (blueprint 2.2) -/

/-- `1/(x - y) = Σ_{j ≤ e} y^j/x^(j+1) + y^(e+1)/(x^(e+1) (x - y))`. -/
theorem gK_geom (x y : K) (hx : x ≠ 0) (hxy : x - y ≠ 0) (e : ℕ) :
    (x - y)⁻¹ = ∑ j ∈ range (e + 1), y ^ j / x ^ (j + 1) + y ^ (e + 1) / (x ^ (e + 1) * (x - y)) := by
  induction e with
  | zero =>
    simp only [zero_add, pow_zero, pow_one, Finset.sum_range_one]
    field_simp
    ring
  | succ e ih =>
    rw [ih, Finset.sum_range_succ _ (e + 1), add_assoc]
    congr 1
    field_simp
    ring

/-- `t^(e+1) = x^(e+1) + Σ_{d ≤ e} x^(e-d) (t - x) t^d`. -/
theorem gK_poly_id (x : K) (e : ℕ) : (X : K[X]) ^ (e + 1) =
    C (x ^ (e + 1)) + ∑ d ∈ range (e + 1), C (x ^ (e - d)) * ((X - C x) * X ^ d) := by
  have g := geom_sum₂_mul (X : K[X]) (C x) (e + 1)
  rw [Finset.sum_mul] at g
  have : ∑ d ∈ range (e + 1), C (x ^ (e - d)) * ((X - C x) * X ^ d) =
      ∑ i ∈ range (e + 1), X ^ i * C x ^ (e + 1 - 1 - i) * (X - C x) := by
    refine Finset.sum_congr rfl fun d _ => ?_
    rw [show e + 1 - 1 - d = e - d by omega, C_pow]
    ring
  rw [this, g, C_pow]
  ring

theorem gK_Y_C_mul (Y : K[X] →ₗ[K] K) (a : K) (p : K[X]) : Y (C a * p) = a * Y p := by
  rw [← smul_eq_C_mul, map_smul, smul_eq_mul]

/-- The second-block start column as a function of the first scale `h` (formula (E) of the blueprint with the
rows `h^{-d} B_d` of `h a1` and the nodes `h c_v`): `η = Σ_v Y((t - h c_v) Σ_d h^{-d} (B_d)_v t^d) / (x - h c_v)`. -/
def gK_eta (Y : K[X] →ₗ[K] K) (B : ℕ → ℕ →₀ K) (c : ℕ → K) (N e : ℕ) (h x : K) : K :=
  ∑ v : Fin N, Y ((X - C (h * c v)) * ∑ d ∈ range (e + 1), C ((h ^ d)⁻¹ * B d v) * X ^ d) / (x - h * c v)

theorem gK_term (Y : K[X] →ₗ[K] K) (B : ℕ → ℕ →₀ K) (c : ℕ → K) {N : ℕ} (e : ℕ) (h x : K) (v : Fin N)
    (hv : x - h * c v ≠ 0) :
    Y ((X - C (h * c v)) * ∑ d ∈ range (e + 1), C ((h ^ d)⁻¹ * B d v) * X ^ d) / (x - h * c v) =
      ∑ d ∈ range (e + 1), (h ^ d)⁻¹ * B d v * (Y ((X - C x) * X ^ d) / (x - h * c v) + Y (X ^ d)) := by
  rw [Finset.mul_sum, map_sum, Finset.sum_div]
  refine Finset.sum_congr rfl fun d _ => ?_
  have e1 : (X - C (h * c v)) * (C ((h ^ d)⁻¹ * B d v) * X ^ d) =
      C ((h ^ d)⁻¹ * B d v) * ((X - C x) * X ^ d) + C ((h ^ d)⁻¹ * B d v * (x - h * c v)) * X ^ d := by
    simp only [C_mul, C_sub]
    ring
  rw [e1, map_add, gK_Y_C_mul, gK_Y_C_mul]
  field_simp

/-- **(CF)**: `x^(e+1) η = Y(t^(e+1)) + Σ_{d ≤ e} h^(e+1-d) Y((t - x) t^d) β_d`,
`β_d = Σ_v (B_d)_v c_v^(e+1) / (x - h c_v)`. -/
theorem gK_cf (Y : K[X] →ₗ[K] K) (B : ℕ → ℕ →₀ K) (c : ℕ → K) (N e : ℕ) (h x : K) (hh : h ≠ 0) (hx : x ≠ 0)
    (hxc : ∀ v : Fin N, x - h * c v ≠ 0)
    (hmom : ∀ d ≤ e, ∀ j ≤ e, ∑ v : Fin N, B d v * c v ^ j = if d = j then 1 else 0) :
    x ^ (e + 1) * gK_eta Y B c N e h x = Y (X ^ (e + 1)) +
      ∑ d ∈ range (e + 1), h ^ (e + 1 - d) * Y ((X - C x) * X ^ d) *
        ∑ v : Fin N, B d v * c v ^ (e + 1) / (x - h * c v) := by
  have hsumB : ∀ d ≤ e, ∑ v : Fin N, B d v / (x - h * c v) =
      h ^ d / x ^ (d + 1) + h ^ (e + 1) / x ^ (e + 1) * ∑ v : Fin N, B d v * c v ^ (e + 1) / (x - h * c v) := by
    intro d hd
    have hv : ∀ v : Fin N, B d v / (x - h * c v) =
        ∑ j ∈ range (e + 1), h ^ j / x ^ (j + 1) * (B d v * c v ^ j) +
          h ^ (e + 1) / x ^ (e + 1) * (B d v * c v ^ (e + 1) / (x - h * c v)) := by
      intro v
      rw [div_eq_mul_inv, gK_geom x (h * c v) hx (hxc v) e, mul_add, Finset.mul_sum]
      congr 1
      · exact Finset.sum_congr rfl fun j _ => by ring
      · have := hxc v
        field_simp
        ring
    rw [Finset.sum_congr rfl fun v _ => hv v, Finset.sum_add_distrib, Finset.sum_comm, ← Finset.mul_sum]
    congr 1
    simp_rw [← Finset.mul_sum]
    calc ∑ j ∈ range (e + 1), h ^ j / x ^ (j + 1) * ∑ v : Fin N, B d v * c v ^ j
        = ∑ j ∈ range (e + 1), h ^ j / x ^ (j + 1) * (if d = j then 1 else 0) :=
          Finset.sum_congr rfl fun j hj => by
            rw [hmom d hd j (Nat.lt_succ_iff.mp (Finset.mem_range.mp hj))]
      _ = h ^ d / x ^ (d + 1) := by
          simp only [mul_ite, mul_one, mul_zero]
          rw [Finset.sum_ite_eq]
          simp [Nat.lt_succ_iff.mpr hd]
  have hsum0 : ∀ d ≤ e, ∑ v : Fin N, B d v = if d = 0 then 1 else 0 := fun d hd => by
    simpa using hmom d hd 0 (Nat.zero_le _)
  have hYtop : Y (X ^ (e + 1)) = x ^ (e + 1) * Y 1 + ∑ d ∈ range (e + 1), x ^ (e - d) * Y ((X - C x) * X ^ d) := by
    conv_lhs => rw [gK_poly_id x e]
    rw [map_add, map_sum, ← mul_one (C (x ^ (e + 1))), gK_Y_C_mul]
    simp only [gK_Y_C_mul]
  have hS : gK_eta Y B c N e h x = ∑ d ∈ range (e + 1),
      ((h ^ d)⁻¹ * Y ((X - C x) * X ^ d) * ∑ v : Fin N, B d v / (x - h * c v) +
        (h ^ d)⁻¹ * Y (X ^ d) * ∑ v : Fin N, B d v) := by
    unfold gK_eta
    rw [Finset.sum_congr rfl fun v _ => gK_term Y B c e h x v (hxc v), Finset.sum_comm]
    refine Finset.sum_congr rfl fun d _ => ?_
    rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl fun v _ => ?_
    ring
  have key : ∀ d ∈ range (e + 1), x ^ (e + 1) *
      ((h ^ d)⁻¹ * Y ((X - C x) * X ^ d) * ∑ v : Fin N, B d v / (x - h * c v) +
        (h ^ d)⁻¹ * Y (X ^ d) * ∑ v : Fin N, B d v) =
      x ^ (e - d) * Y ((X - C x) * X ^ d) + h ^ (e + 1 - d) * Y ((X - C x) * X ^ d) *
        ∑ v : Fin N, B d v * c v ^ (e + 1) / (x - h * c v) + (if d = 0 then x ^ (e + 1) * Y 1 else 0) := by
    intro d hd
    have hd' : d ≤ e := Nat.lt_succ_iff.mp (Finset.mem_range.mp hd)
    rw [hsumB d hd', hsum0 d hd']
    obtain ⟨k, rfl⟩ : ∃ k, e = d + k := ⟨e - d, by omega⟩
    rw [show d + k + 1 - d = k + 1 by omega, show d + k - d = k by omega]
    split_ifs with h0
    · subst h0
      simp only [pow_zero, inv_one, one_mul, zero_add, mul_one]
      field_simp
      ring
    · field_simp
      ring
  rw [hS, Finset.mul_sum, Finset.sum_congr rfl key, Finset.sum_add_distrib, Finset.sum_add_distrib,
    Finset.sum_ite_eq', ite_eq_left (Finset.mem_range.mpr (Nat.succ_pos e)), hYtop]
  ring

/-! ## The polynomial `P_σ` (blueprint 2.3) -/

/-- `P(h) = Y(t^(e+1)) Q(h) + Σ_d Σ_v Y((t-x)t^d) (B_d)_v c_v^(e+1) h^(e+1-d) Q_v(h)`, `Q(h) = ∏_v (x - h c_v)`,
`Q_v` the product without the factor `v` (a polynomial in the scale `h`). -/
def gK_P (Y : K[X] →ₗ[K] K) (B : ℕ → ℕ →₀ K) (c : ℕ → K) (N e : ℕ) (x : K) : K[X] :=
  C (Y (X ^ (e + 1))) * ∏ v : Fin N, (C x - X * C (c v)) +
    ∑ d ∈ range (e + 1), ∑ v : Fin N, C (Y ((X - C x) * X ^ d) * (B d v * c v ^ (e + 1))) *
      X ^ (e + 1 - d) * ∏ u ∈ univ.erase v, (C x - X * C (c u))

theorem gK_P_eval (Y : K[X] →ₗ[K] K) (B : ℕ → ℕ →₀ K) (c : ℕ → K) (N e : ℕ) (h x : K) (hh : h ≠ 0)
    (hx : x ≠ 0) (hxc : ∀ v : Fin N, x - h * c v ≠ 0)
    (hmom : ∀ d ≤ e, ∀ j ≤ e, ∑ v : Fin N, B d v * c v ^ j = if d = j then 1 else 0) :
    (gK_P Y B c N e x).eval h = x ^ (e + 1) * (∏ v : Fin N, (x - h * c v)) * gK_eta Y B c N e h x := by
  have hQ : ∀ v : Fin N, ∏ u : Fin N, (x - h * c u) = (x - h * c v) * ∏ u ∈ univ.erase v, (x - h * c u) :=
    fun v => (Finset.mul_prod_erase univ (fun u : Fin N => x - h * c u) (mem_univ v)).symm
  simp only [gK_P, eval_add, eval_mul, eval_C, eval_prod, eval_finsetSum, eval_pow, eval_X, eval_sub]
  rw [show x ^ (e + 1) * (∏ v : Fin N, (x - h * c v)) * gK_eta Y B c N e h x =
      (∏ v : Fin N, (x - h * c v)) * (x ^ (e + 1) * gK_eta Y B c N e h x) by ring,
    gK_cf Y B c N e h x hh hx hxc hmom, mul_add, mul_comm (Y _)]
  congr 1
  simp_rw [Finset.mul_sum]
  refine Finset.sum_congr rfl fun d _ => Finset.sum_congr rfl fun v _ => ?_
  have := hxc v
  rw [hQ v]
  field_simp

theorem gK_P_eval_zero (Y : K[X] →ₗ[K] K) (B : ℕ → ℕ →₀ K) (c : ℕ → K) (N e : ℕ) (x : K) :
    (gK_P Y B c N e x).eval 0 = Y (X ^ (e + 1)) * x ^ N := by
  simp only [gK_P, eval_add, eval_mul, eval_C, eval_prod, eval_finsetSum, eval_pow, eval_X, eval_sub, zero_mul,
    sub_zero, Finset.prod_const, Finset.card_univ, Fintype.card_fin]
  rw [Finset.sum_eq_zero, add_zero]
  intro d hd
  refine Finset.sum_eq_zero fun v _ => ?_
  rw [zero_pow (by have := Finset.mem_range.mp hd; omega)]
  ring

/-- **Generic first scale**: if `x ≠ 0` and `Y(t^(e+1)) ≠ 0`, then `η(h) ≠ 0` for all admissible `h` outside a finite
set. -/
theorem gK_eta_generic (Y : K[X] →ₗ[K] K) (B : ℕ → ℕ →₀ K) (c : ℕ → K) (N e : ℕ) (x : K) (hx : x ≠ 0)
    (htop : Y (X ^ (e + 1)) ≠ 0)
    (hmom : ∀ d ≤ e, ∀ j ≤ e, ∑ v : Fin N, B d v * c v ^ j = if d = j then 1 else 0) :
    ∃ F : Finset K, ∀ h : K, h ∉ F → h ≠ 0 → (∀ v : Fin N, x - h * c v ≠ 0) → gK_eta Y B c N e h x ≠ 0 := by
  classical
  have hP : gK_P Y B c N e x ≠ 0 := by
    intro h0
    have := gK_P_eval_zero Y B c N e x
    rw [h0, eval_zero] at this
    exact mul_ne_zero htop (pow_ne_zero _ hx) this.symm
  refine ⟨(gK_P Y B c N e x).roots.toFinset, fun h hF hh hxc hη => hF ?_⟩
  rw [Multiset.mem_toFinset, mem_roots hP, IsRoot.def, gK_P_eval Y B c N e h x hh hx hxc hmom, hη, mul_zero]

/-! ## The joining theorem with all `η_s ≠ 0` (blueprint 2.4, 2.6) -/

/-- **ORDINARY line 23** (the statement of `gL_join_ordinary`). -/
theorem gK_join_ordinary [CharZero K] {N1 N2 e e' : ℕ} {a1 a2 : Tab K}
    (h1 : FrontA gL_linNotion a1 (range N1) e) (h2 : FrontA gL_linNotion a2 (range N2) e')
    (hB2 : FrontB gL_linNotion a2 (range N2) e') :
    ∃ T : RKShort.GTab K (N1 + N2), T.HasOrder (e + e' + 2) ∧ ∀ s, T.η s ≠ 0 := by
  classical
  -- a vanishing lemma for rows on `range N`
  have zero_out : ∀ {N : ℕ} (r : ℕ →₀ K), r.support ⊆ range N → ∀ i, N ≤ i → r i = 0 :=
    fun r hr i hi => Finsupp.notMem_support_iff.mp fun h => by have := mem_range.1 (hr h); omega
  -- first system: coefficient rows `B_d` and their moments
  choose B hBS hB using fun d => h1 (Polynomial.lcoeff K d)
  have hB' : ∀ d, gL_LinRow a1 (B d) e (Polynomial.lcoeff K d) := hB
  have hmom : ∀ d ≤ e, ∀ j ≤ e, ∑ v : Fin N1, B d v * RK.nodes a1 v ^ j = if d = j then 1 else 0 :=
    fun d _ j hj => gK_mom (hBS d) (hB' d) hj
  -- second system: coefficient rows `B2_d`, FrontB rows `R_s`, null rows `ε_s`
  choose B2 hB2S hB2r using fun d => h2 (Polynomial.lcoeff K d)
  have hB2r' : ∀ d, gL_LinRow a2 (B2 d) e' (Polynomial.lcoeff K d) := hB2r
  have hFB : ∀ s : ℕ, ∃ (r : ℕ →₀ K) (ν : Fnl K), r.support ⊆ range N2 ∧ gL_LinRow a2 r e' ν ∧
      (s < N2 → r s ≠ 0) := by
    intro s
    by_cases hs : s < N2
    · obtain ⟨r, ν, hrS, hr, hrs⟩ := hB2 s (mem_range.2 hs)
      exact ⟨r, ν, hrS, hr, fun _ => hrs⟩
    · exact ⟨0, 0, by simp, gL_lin_zero a2 e', fun h => absurd h hs⟩
  choose R ν hRS hR hRs using hFB
  obtain ⟨ε, hεdef⟩ : ∃ ε : ℕ → ℕ →₀ K,
      ε = fun s => R s - ∑ d ∈ range (e' + 1), ν s (X ^ d) • B2 d := ⟨_, rfl⟩
  have hεnull : ∀ s, gL_LinRow a2 (ε s) e' 0 := by
    intro s w hw
    have hdeg : (RK.wpoly w (1 : K[X])).natDegree < e' + 1 := by
      have := gL_natDegree_wpoly_le (K := K) w; omega
    rw [hεdef, LinearMap.zero_apply, gR_pair_sub, gR_pair_sum, hR s w hw,
      gE_fnl_expand (ν s) _ (e' + 1) hdeg, sub_eq_zero]
    refine Finset.sum_congr rfl fun d _ => ?_
    rw [gR_pair_smul, hB2r' d w hw, Polynomial.lcoeff_apply, mul_comm]
  have hεv : ∀ s i, ε s i = R s i - ∑ d ∈ range (e' + 1), ν s (X ^ d) * B2 d i := by
    intro s i
    rw [hεdef, Finsupp.sub_apply, Finset.sum_apply']
    simp only [Finsupp.smul_apply, smul_eq_mul]
  have hεS : ∀ s i, N2 ≤ i → ε s i = 0 := by
    intro s i hi
    rw [hεv, zero_out _ (hRS s) i hi,
      Finset.sum_eq_zero fun d _ => by rw [zero_out _ (hB2S d) i hi, mul_zero], sub_zero]
  have hεs : ∀ s < N2, (∀ d ≤ e', B2 d s = 0) → ε s s ≠ 0 := by
    intro s hs hall
    rw [hεv, Finset.sum_eq_zero fun d hd => by
      rw [hall d (Nat.lt_succ_iff.mp (mem_range.mp hd)), mul_zero], sub_zero]
    exact hRs s hs
  -- the polynomials `G_s` in `μ = 1/h2`
  obtain ⟨κ, hκdef⟩ : ∃ κ : ℕ → K, κ = fun d => RKShort.ang ((1 - X) ^ d * X ^ (e + 1)) := ⟨_, rfl⟩
  have hκ : ∀ d, κ d ≠ 0 := fun d => by
    rw [hκdef]; dsimp only; rw [mul_comm]; exact gK_beta_ne_zero (e + 1) d
  obtain ⟨G, hGdef⟩ : ∃ G : ℕ → K[X], G = fun s => ∑ d ∈ range (e' + 1), C (κ d * B2 d s) * X ^ d +
      ∑ s' ∈ range N2, C (κ 0 * ε s' s) * X ^ (e' + 1 + s') := ⟨_, rfl⟩
  have hG : ∀ s < N2, G s ≠ 0 := by
    intro s hs hG0
    by_cases hall : ∀ d ≤ e', B2 d s = 0
    · have hc := congrArg (fun p => p.coeff (e' + 1 + s)) hG0
      simp only [hGdef, coeff_add, finsetSum_coeff, coeff_C_mul_X_pow, coeff_zero] at hc
      rw [Finset.sum_eq_zero (fun d hd => ite_eq_right (by have := mem_range.1 hd; omega)), zero_add,
        Finset.sum_eq_single s (fun s' _ hs' => ite_eq_right (by omega)) (fun h => absurd (mem_range.2 hs) h),
        ite_eq_left rfl] at hc
      exact mul_ne_zero (hκ 0) (hεs s hs hall) hc
    · push Not at hall
      obtain ⟨d, hd, hBd⟩ := hall
      have hc := congrArg (fun p => p.coeff d) hG0
      simp only [hGdef, coeff_add, finsetSum_coeff, coeff_C_mul_X_pow, coeff_zero] at hc
      rw [Finset.sum_eq_single d (fun d' _ hd' => ite_eq_right (fun h => hd' h.symm))
          (fun h => absurd (mem_range.2 (Nat.lt_succ_of_le hd)) h), ite_eq_left rfl,
        Finset.sum_eq_zero (fun s' _ => ite_eq_right (by omega)), add_zero] at hc
      exact mul_ne_zero (hκ d) hBd hc
  -- choice of `μ`
  obtain ⟨μ, hμ⟩ := Infinite.exists_notMem_finset
    ({0} ∪ (range N2).image (RK.nodes a2) ∪ (range N2).biUnion fun s => (G s).roots.toFinset)
  simp only [mem_union, mem_singleton, mem_image, mem_biUnion, Multiset.mem_toFinset, not_or, not_exists,
    not_and] at hμ
  obtain ⟨⟨hμ0, hμc⟩, hμG⟩ := hμ
  -- coefficient rows of the scaled second system, with the null rows added
  obtain ⟨E, hEdef⟩ : ∃ E : ℕ →₀ K, E = ∑ s' ∈ range N2, μ ^ (e' + 1 + s') • ε s' := ⟨_, rfl⟩
  obtain ⟨Bt, hBtdef⟩ : ∃ Bt : ℕ → ℕ →₀ K,
      Bt = fun d => ((μ⁻¹) ^ d)⁻¹ • B2 d + if d = 0 then E else 0 := ⟨_, rfl⟩
  have hBtv : ∀ d i, Bt d i =
      μ ^ d * B2 d i + if d = 0 then ∑ s' ∈ range N2, μ ^ (e' + 1 + s') * ε s' i else 0 := by
    intro d i
    rw [hBtdef]
    dsimp only
    rw [Finsupp.add_apply, Finsupp.smul_apply, smul_eq_mul, inv_pow, inv_inv]
    split_ifs
    · rw [hEdef, Finset.sum_apply']
      simp only [Finsupp.smul_apply, smul_eq_mul]
    · simp
  have hBtS : ∀ d ≤ e', (Bt d).support ⊆ range N2 := by
    intro d _ i hi
    rw [mem_range]
    by_contra hni
    push Not at hni
    apply Finsupp.mem_support_iff.mp hi
    have hz : ∀ s', ε s' i = 0 := fun s' => hεS s' i hni
    rw [hBtv, zero_out _ (hB2S d) i hni]
    simp [hz]
  have hBt : ∀ d ≤ e', gL_LinRow (gJ_smulTab μ⁻¹ a2) (Bt d) e' (Polynomial.lcoeff K d) := by
    intro d _
    have hEnull : gL_LinRow a2 E e' 0 := by
      have := gK_lin_sum (a := a2) (j := e') (range N2) (fun s' => μ ^ (e' + 1 + s') • ε s') (fun _ => 0)
        (fun s' _ => by simpa using gL_lin_smul (μ ^ (e' + 1 + s')) (hεnull s'))
      rw [hEdef]
      simpa using this
    have hE2 : gL_LinRow (gJ_smulTab μ⁻¹ a2) E e' 0 := by
      simpa using gJ_linRow_smulTab μ⁻¹ hEnull
    have hif : gL_LinRow (gJ_smulTab μ⁻¹ a2) (if d = 0 then E else 0) e' 0 := by
      split_ifs
      exacts [hE2, gL_lin_zero _ _]
    have := gL_lin_add (gJ_coeffRow_smulTab (inv_ne_zero hμ0) (hB2r' d)) hif
    rw [add_zero] at this
    rw [hBtdef]
    exact this
  -- the functionals `Y_σ` and the second-block nodes `x_σ = 1 - ct_{N2-1-σ}/μ`
  obtain ⟨Y, hYdef⟩ : ∃ Y : Fin N2 → K[X] →ₗ[K] K,
      Y = fun σ => (LinearMap.proj σ : (Fin N2 → K) →ₗ[K] K) ∘ₗ gJ_yL Bt N2 e' := ⟨_, rfl⟩
  have hYapp : ∀ σ q, Y σ q = gJ_y Bt N2 e' q σ := by
    intro σ q; rw [hYdef]; rfl
  obtain ⟨xs, hxsdef⟩ : ∃ xs : Fin N2 → K,
      xs = fun σ : Fin N2 => 1 - RK.nodes (gJ_smulTab μ⁻¹ a2) (N2 - 1 - (σ : ℕ)) := ⟨_, rfl⟩
  have hx : ∀ σ : Fin N2, xs σ ≠ 0 := by
    intro σ h0
    rw [hxsdef] at h0
    dsimp only at h0
    rw [gJ_nodes_smulTab, sub_eq_zero] at h0
    apply hμc (N2 - 1 - σ) (mem_range.2 (by omega))
    calc RK.nodes a2 (N2 - 1 - σ) = μ * (μ⁻¹ * RK.nodes a2 (N2 - 1 - σ)) := by field_simp
      _ = μ := by rw [← h0, mul_one]
  have htop : ∀ σ : Fin N2, Y σ (X ^ (e + 1)) = (G (N2 - 1 - σ)).eval μ := by
    intro σ
    rw [hYapp, gJ_y, hGdef]
    dsimp only
    simp only [hBtv, eval_add, eval_finsetSum, eval_mul, eval_C, eval_pow, eval_X, mul_add,
      Finset.sum_add_distrib, mul_ite, mul_zero]
    rw [Finset.sum_ite_eq', ite_eq_left (mem_range.2 (Nat.succ_pos e')), hκdef]
    congr 1
    · exact Finset.sum_congr rfl fun d _ => by ring
    · rw [Finset.mul_sum]
      exact Finset.sum_congr rfl fun d _ => by ring
  have htopne : ∀ σ : Fin N2, Y σ (X ^ (e + 1)) ≠ 0 := by
    intro σ h0
    rw [htop] at h0
    have hs : N2 - 1 - (σ : ℕ) < N2 := by omega
    exact hμG _ (mem_range.2 hs) ((mem_roots (hG _ hs)).2 h0)
  -- choice of the first scale `h`
  have hgen := fun σ : Fin N2 =>
    gK_eta_generic (Y σ) B (RK.nodes a1) N1 e (xs σ) (hx σ) (htopne σ) hmom
  choose F hF using hgen
  obtain ⟨h, hh⟩ := Infinite.exists_notMem_finset
    ({0} ∪ univ.biUnion F ∪ (univ ×ˢ univ).image (fun p : Fin N2 × Fin N1 => xs p.1 / RK.nodes a1 p.2))
  simp only [mem_union, mem_singleton, mem_biUnion, mem_univ, true_and, mem_image, mem_product, and_self,
    not_or, not_exists, Prod.exists] at hh
  obtain ⟨⟨hh0, hhF⟩, hhx⟩ := hh
  have hxc : ∀ σ : Fin N2, ∀ v : Fin N1, xs σ - h * RK.nodes a1 v ≠ 0 := by
    intro σ v hz
    by_cases hc : RK.nodes a1 v = 0
    · rw [hc, mul_zero, sub_zero] at hz
      exact hx σ hz
    · apply hhx σ v
      rw [div_eq_iff hc]
      linear_combination hz
  have hnode : ∀ v < N1, ∀ σ < N2,
      RK.nodes (gJ_smulTab h a1) v ≠ 1 - RK.nodes (gJ_smulTab μ⁻¹ a2) (N2 - 1 - σ) := by
    intro v hv σ hσ heq
    apply hxc ⟨σ, hσ⟩ ⟨v, hv⟩
    rw [hxsdef]
    show 1 - RK.nodes (gJ_smulTab μ⁻¹ a2) (N2 - 1 - σ) - h * RK.nodes a1 v = 0
    rw [← heq, gJ_nodes_smulTab]
    ring
  obtain ⟨T, hT, hη1, hη2⟩ := gJ_core (b1 := gJ_smulTab h a1) (b2 := gJ_smulTab μ⁻¹ a2)
    (B := fun d => (h ^ d)⁻¹ • B d) (Bt := Bt) (e := e) (e' := e')
    (fun d _ => Finsupp.support_smul.trans (hBS d))
    (fun d _ => gJ_coeffRow_smulTab hh0 (hB' d)) hBtS hBt hnode
  refine ⟨T, hT, fun s => ?_⟩
  induction s using Fin.addCases with
  | left v => rw [hη1 v]; exact one_ne_zero
  | right σ =>
    rw [hη2 σ]
    refine fun h0 => hF σ h (hhF σ) hh0 (hxc σ) (Eq.trans ?_ h0)
    unfold gK_eta
    refine Finset.sum_congr rfl fun v _ => ?_
    rw [hYapp, gJ_nodes_smulTab h a1, gJ_phi_single, hxsdef]
    simp only [Finsupp.smul_apply, smul_eq_mul]

end RKGen

end
