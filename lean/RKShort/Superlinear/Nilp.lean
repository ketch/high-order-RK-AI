import Mathlib

/-!
# Superlinear bound: the Lemma (`A^2 = 0`) and eigenvector decompositions

Blueprint: `lean/notes/superlinear/blueprint.md`, Section 3. Source: `realization/superlinear/PROOF.md`, Lemma.

"`C` is diagonalizable" is expressed as `p(C) = 0` for `p = ∏_{μ ∈ S} (X - μ)`, `S` a finite set of
scalars.
-/

open Module

namespace RKShort

variable {K : Type*} [Field K] {V : Type*} [AddCommGroup V] [Module K V]

/-- Every vector is a sum of eigenvectors of `C` if `∏_{μ ∈ S} (C - μ) = 0` (Lagrange basis). -/
theorem sl_eigen_decomp (C : Module.End K V) (S : Finset K)
    (hS : Polynomial.aeval C (∏ μ ∈ S, (Polynomial.X - Polynomial.C μ)) = 0) (v : V) :
    ∃ t : K → V, (∀ μ ∈ S, C (t μ) = μ • t μ) ∧ v = ∑ μ ∈ S, t μ ∧
      ∀ μ, ∃ q : Polynomial K, t μ = Polynomial.aeval C q v := by
  classical
  rcases S.eq_empty_or_nonempty with rfl | hne
  · -- `p = 1`, so `1 = 0` on `V` and `v = 0`
    simp only [Finset.prod_empty, map_one] at hS
    refine ⟨fun _ => 0, by simp, ?_, fun _ => ⟨0, by simp⟩⟩
    have : v = (1 : Module.End K V) v := rfl
    rw [this, hS]
    simp
  · refine ⟨fun μ => Polynomial.aeval C (Lagrange.basis S id μ) v, fun μ hμ => ?_, ?_,
      fun μ => ⟨_, rfl⟩⟩
    · -- `(X - μ) · basis_μ` is a constant multiple of `p`
      have hfac : (Polynomial.X - Polynomial.C μ) * Lagrange.basis S id μ =
          Polynomial.C (∏ ν ∈ S.erase μ, (μ - ν)⁻¹) * ∏ ν ∈ S, (Polynomial.X - Polynomial.C ν) := by
        unfold Lagrange.basis Lagrange.basisDivisor
        rw [Finset.prod_mul_distrib, map_prod, ← Finset.mul_prod_erase S _ hμ]
        simp only [id]
        ring
      have h1 := congrArg (fun q => Polynomial.aeval C q v) hfac
      simp only [map_mul, Module.End.mul_apply, hS, LinearMap.zero_apply, map_zero,
        map_sub, Polynomial.aeval_X, Polynomial.aeval_C, LinearMap.sub_apply] at h1
      rw [sub_eq_zero] at h1
      simpa [Module.algebraMap_end_apply] using h1
    · have hsum := Lagrange.sum_basis (s := S) (v := id) (Set.injOn_id _) hne
      have := congrArg (fun q => Polynomial.aeval C q v) hsum
      simp only [map_sum, map_one] at this
      rw [LinearMap.sum_apply] at this
      exact this.symm

/-- `ker (C - λ)^2 = ker (C - λ)` if `∏_{μ ∈ S} (C - μ) = 0`. -/
theorem sl_ker_sq (C : Module.End K V) (S : Finset K)
    (hS : Polynomial.aeval C (∏ μ ∈ S, (Polynomial.X - Polynomial.C μ)) = 0) (lam : K) (y : V)
    (hy : (C - algebraMap K (Module.End K V) lam) ((C - algebraMap K (Module.End K V) lam) y) = 0) :
    (C - algebraMap K (Module.End K V) lam) y = 0 := by
  classical
  set w := (C - algebraMap K (Module.End K V) lam) y with hw
  by_contra hne
  set q : Polynomial K := ∏ μ ∈ S.erase lam, (Polynomial.X - Polynomial.C μ) with hq
  have hdiv : Polynomial.aeval C (q * (Polynomial.X - Polynomial.C lam)) = 0 := by
    by_cases hl : lam ∈ S
    · rw [hq, mul_comm, Finset.mul_prod_erase S (fun μ => Polynomial.X - Polynomial.C μ) hl]
      exact hS
    · rw [Finset.erase_eq_of_notMem hl] at hq
      rw [map_mul, hq, hS, zero_mul]
  have h1 : Polynomial.aeval C q w = 0 := by
    have := congrArg (fun f => f y) hdiv
    simp only [map_mul, Module.End.mul_apply, map_sub, Polynomial.aeval_X,
      Polynomial.aeval_C, LinearMap.zero_apply] at this
    rw [hw]
    exact this
  have hev : C.HasEigenvector lam w := by
    refine ⟨?_, hne⟩
    rw [Module.End.mem_eigenspace_iff]
    have := sub_eq_zero.mp hy
    simpa [Module.algebraMap_end_apply] using this
  rw [Module.End.aeval_apply_of_hasEigenvector hev] at h1
  have hq0 : q.eval lam ≠ 0 := by
    rw [hq, Polynomial.eval_prod]
    refine Finset.prod_ne_zero_iff.mpr fun μ hμ => ?_
    simp only [Polynomial.eval_sub, Polynomial.eval_X, Polynomial.eval_C]
    exact sub_ne_zero.mpr (Finset.ne_of_mem_erase hμ).symm
  exact hne ((smul_eq_zero.mp h1).resolve_left hq0)

/-- `C A^m - A^m C = m A^(m+1)` if `C A - A C = A^2`. -/
theorem sl_comm_pow (C A : Module.End K V) (hrel : C * A - A * C = A * A) (m : ℕ) :
    C * A ^ m - A ^ m * C = (m : K) • A ^ (m + 1) := by
  induction m with
  | zero => simp
  | succ m ih =>
    have e : C * A ^ (m + 1) - A ^ (m + 1) * C =
        (C * A ^ m - A ^ m * C) * A + A ^ m * (C * A - A * C) := by
      rw [pow_succ]; noncomm_ring
    rw [e, ih, hrel, smul_mul_assoc, ← pow_succ, ← mul_assoc, ← pow_succ, ← pow_succ,
      Nat.cast_succ, add_smul, one_smul]

/-- **Lemma** (PROOF.md): if `C` is diagonalizable (`∏_{μ ∈ S} (C - μ) = 0`), `A` is nilpotent and
`C A - A C = A^2`, then `A^2 = 0` (characteristic 0). -/
theorem sl_sq_eq_zero [CharZero K] (C A : Module.End K V) (S : Finset K)
    (hS : Polynomial.aeval C (∏ μ ∈ S, (Polynomial.X - Polynomial.C μ)) = 0) (hA : IsNilpotent A)
    (hrel : C * A - A * C = A * A) : A * A = 0 := by
  classical
  by_contra hAA
  obtain ⟨k0, hk0⟩ := hA
  have hex : ∃ k, A ^ k = 0 := ⟨k0, hk0⟩
  set N1 := Nat.find hex with hN1
  have hN1spec : A ^ N1 = 0 := Nat.find_spec hex
  have hle : ∀ k, A ^ k = 0 → N1 ≤ k := fun k hk => Nat.find_min' hex hk
  -- `N1 ≥ 3`
  have h3 : 3 ≤ N1 := by
    by_contra hc
    have : A ^ 2 = 0 := by
      have e : A ^ 2 = A ^ (2 - N1) * A ^ N1 := by rw [← pow_add]; congr 1; omega
      rw [e, hN1spec, mul_zero]
    exact hAA (by rw [← sq]; exact this)
  set N := N1 - 1 with hN
  have hAN : A ^ N ≠ 0 := fun h => by have := hle N h; omega
  have hAN1 : A ^ (N + 1) = 0 := by rw [show N + 1 = N1 by omega]; exact hN1spec
  -- an eigenvector `x` with `A^N x ≠ 0`
  obtain ⟨v, hv⟩ : ∃ v, (A ^ N) v ≠ 0 := by
    by_contra hc
    push Not at hc
    exact hAN (LinearMap.ext hc)
  obtain ⟨t, ht, hvt, -⟩ := sl_eigen_decomp C S hS v
  rw [hvt, map_sum] at hv
  obtain ⟨μ, hμ, hx⟩ := Finset.exists_ne_zero_of_sum_ne_zero hv
  set x := t μ with hxdef
  have hCx : C x = μ • x := ht μ hμ
  set L := C - algebraMap K (Module.End K V) μ with hL
  have hLapp : ∀ u, L u = C u - μ • u := fun u => by simp [hL, Module.algebraMap_end_apply]
  -- `(C - μ) A^m x = m A^(m+1) x`
  have hcomm : ∀ m : ℕ, L ((A ^ m) x) = (m : K) • (A ^ (m + 1)) x := by
    intro m
    have := congrArg (fun f => f x) (sl_comm_pow C A hrel m)
    simp only [LinearMap.sub_apply, Module.End.mul_apply, LinearMap.smul_apply, hCx,
      map_smul] at this
    rw [hLapp, ← this]
  have hz : L ((A ^ N) x) = 0 := by rw [hcomm N, hAN1, LinearMap.zero_apply, smul_zero]
  have hy : L (L ((A ^ (N - 1)) x)) = 0 := by
    rw [hcomm (N - 1), map_smul, show N - 1 + 1 = N by omega, hz, smul_zero]
  have := sl_ker_sq C S hS μ _ hy
  rw [hcomm (N - 1), show N - 1 + 1 = N by omega] at this
  have hN0 : ((N - 1 : ℕ) : K) ≠ 0 := Nat.cast_ne_zero.mpr (by omega)
  exact hx ((smul_eq_zero.mp this).resolve_left hN0)

/-! ## The same, relative to invariant subspaces `G ≤ W` (the space `T = W / G` of Step 2) -/

/-- Polynomials in `C` preserve a `C`-invariant subspace. -/
theorem sl_aeval_mem (C : Module.End K V) (W : Submodule K V) (hW : ∀ w ∈ W, C w ∈ W)
    (q : Polynomial K) {w : V} (hw : w ∈ W) : Polynomial.aeval C q w ∈ W := by
  have hpow : ∀ k : ℕ, ∀ w ∈ W, (C ^ k) w ∈ W := by
    intro k
    induction k with
    | zero => intro w hw; simpa using hw
    | succ k ih => intro w hw; rw [pow_succ', Module.End.mul_apply]; exact hW _ (ih w hw)
  induction q using Polynomial.induction_on' with
  | add p q hp hq => rw [map_add, LinearMap.add_apply]; exact W.add_mem hp hq
  | monomial k a =>
    rw [Polynomial.aeval_monomial, Module.End.mul_apply, Module.algebraMap_end_apply]
    exact W.smul_mem _ (hpow k w hw)

/-- Eigenvector decomposition inside a `C`-invariant subspace. -/
theorem sl_eigen_decomp_mem (C : Module.End K V) (S : Finset K)
    (hS : Polynomial.aeval C (∏ μ ∈ S, (Polynomial.X - Polynomial.C μ)) = 0) (W : Submodule K V)
    (hW : ∀ w ∈ W, C w ∈ W) {v : V} (hv : v ∈ W) :
    ∃ t : K → V, (∀ μ ∈ S, t μ ∈ W ∧ C (t μ) = μ • t μ) ∧ v = ∑ μ ∈ S, t μ := by
  obtain ⟨t, ht, hvt, hq⟩ := sl_eigen_decomp C S hS v
  refine ⟨t, fun μ hμ => ⟨?_, ht μ hμ⟩, hvt⟩
  obtain ⟨q, hq⟩ := hq μ
  rw [hq]
  exact sl_aeval_mem C W hW q hv

/-- If `(C - μ) w ∈ G` and `G` is `C`-invariant, then `q(C) w ≡ q(μ) w` modulo `G`. -/
theorem sl_aeval_mod (C : Module.End K V) (G : Submodule K V) (hCG : ∀ g ∈ G, C g ∈ G) (μ : K)
    {w : V} (hw : C w - μ • w ∈ G) (q : Polynomial K) :
    Polynomial.aeval C q w - q.eval μ • w ∈ G := by
  have hpow : ∀ k : ℕ, (C ^ k) w - μ ^ k • w ∈ G := by
    intro k
    induction k with
    | zero => simp
    | succ k ih =>
      have e : (C ^ (k + 1)) w - μ ^ (k + 1) • w = C ((C ^ k) w - μ ^ k • w) + μ ^ k • (C w - μ • w) := by
        rw [pow_succ', Module.End.mul_apply, map_sub, map_smul, smul_sub, smul_smul, pow_succ]
        abel
      rw [e]
      exact G.add_mem (hCG _ ih) (G.smul_mem _ hw)
  induction q using Polynomial.induction_on' with
  | add p q hp hq =>
    have e : Polynomial.aeval C (p + q) w - (p + q).eval μ • w =
        (Polynomial.aeval C p w - p.eval μ • w) + (Polynomial.aeval C q w - q.eval μ • w) := by
      rw [map_add, LinearMap.add_apply, Polynomial.eval_add, add_smul]; abel
    rw [e]; exact G.add_mem hp hq
  | monomial k a =>
    rw [Polynomial.aeval_monomial, Module.End.mul_apply, Module.algebraMap_end_apply,
      Polynomial.eval_monomial, mul_smul, ← smul_sub]
    exact G.smul_mem _ (hpow k)

/-- `ker (C - μ)^2 = ker (C - μ)` on `W / G`. -/
theorem sl_ker_sq_rel (C : Module.End K V) (S : Finset K)
    (hS : Polynomial.aeval C (∏ μ ∈ S, (Polynomial.X - Polynomial.C μ)) = 0) (G : Submodule K V)
    (hCG : ∀ g ∈ G, C g ∈ G) (μ : K) (y : V)
    (hy : C (C y - μ • y) - μ • (C y - μ • y) ∈ G) : C y - μ • y ∈ G := by
  classical
  set w := C y - μ • y with hw
  set q : Polynomial K := ∏ ν ∈ S.erase μ, (Polynomial.X - Polynomial.C ν) with hq
  have hdiv : Polynomial.aeval C (q * (Polynomial.X - Polynomial.C μ)) = 0 := by
    by_cases hl : μ ∈ S
    · rw [hq, mul_comm, Finset.mul_prod_erase S (fun ν => Polynomial.X - Polynomial.C ν) hl]
      exact hS
    · rw [Finset.erase_eq_of_notMem hl] at hq
      rw [map_mul, hq, hS, zero_mul]
  have h1 : Polynomial.aeval C q w = 0 := by
    have := congrArg (fun f => f y) hdiv
    simp only [map_mul, Module.End.mul_apply, map_sub, Polynomial.aeval_X,
      Polynomial.aeval_C, LinearMap.zero_apply, LinearMap.sub_apply,
      Module.algebraMap_end_apply] at this
    rw [hw, map_sub]
    exact this
  have h2 := sl_aeval_mod C G hCG μ hy q
  rw [h1, zero_sub, neg_mem_iff] at h2
  have hq0 : q.eval μ ≠ 0 := by
    rw [hq, Polynomial.eval_prod]
    refine Finset.prod_ne_zero_iff.mpr fun ν hν => ?_
    simp only [Polynomial.eval_sub, Polynomial.eval_X, Polynomial.eval_C]
    exact sub_ne_zero.mpr (Finset.ne_of_mem_erase hν).symm
  have := G.smul_mem (q.eval μ)⁻¹ h2
  rwa [smul_smul, inv_mul_cancel₀ hq0, one_smul] at this

/-- **Lemma** (PROOF.md) on `T = W / G`: if `C` is diagonalizable, `A` nilpotent, `W ⊇ G` invariant
under both, and `C A - A C ≡ A^2` modulo `G` on `W`, then `A^2 W ⊆ G` (characteristic 0). -/
theorem sl_sq_rel [CharZero K] (C A : Module.End K V) (S : Finset K)
    (hS : Polynomial.aeval C (∏ μ ∈ S, (Polynomial.X - Polynomial.C μ)) = 0) (W G : Submodule K V)
    (hCW : ∀ w ∈ W, C w ∈ W) (hCG : ∀ g ∈ G, C g ∈ G) (hAW : ∀ w ∈ W, A w ∈ W)
    (hAG : ∀ g ∈ G, A g ∈ G) (hA : IsNilpotent A)
    (hrel : ∀ w ∈ W, C (A w) - A (C w) - A (A w) ∈ G) : ∀ w ∈ W, A (A w) ∈ G := by
  classical
  have hApow : ∀ k : ℕ, ∀ w ∈ W, (A ^ k) w ∈ W := by
    intro k
    induction k with
    | zero => intro w hw; simpa using hw
    | succ k ih => intro w hw; rw [pow_succ', Module.End.mul_apply]; exact hAW _ (ih w hw)
  have hApowG : ∀ k : ℕ, ∀ g ∈ G, (A ^ k) g ∈ G := by
    intro k
    induction k with
    | zero => intro g hg; simpa using hg
    | succ k ih => intro g hg; rw [pow_succ', Module.End.mul_apply]; exact hAG _ (ih g hg)
  -- `C A^m u ≡ A^m C u + m A^(m+1) u` modulo `G`
  have hcomm : ∀ m : ℕ, ∀ u ∈ W, C ((A ^ m) u) - (A ^ m) (C u) - (m : K) • (A ^ (m + 1)) u ∈ G := by
    intro m
    induction m with
    | zero => intro u hu; simp
    | succ m ih =>
      intro u hu
      have h1 := hrel _ (hApow m u hu)
      have h2 := hAG _ (ih u hu)
      have e : C ((A ^ (m + 1)) u) - (A ^ (m + 1)) (C u) - ((m + 1 : ℕ) : K) • (A ^ (m + 1 + 1)) u =
          (C (A ((A ^ m) u)) - A (C ((A ^ m) u)) - A (A ((A ^ m) u))) +
            A (C ((A ^ m) u) - (A ^ m) (C u) - (m : K) • (A ^ (m + 1)) u) := by
        simp only [pow_succ', Module.End.mul_apply, map_sub, map_smul, Nat.cast_succ, add_smul,
          one_smul]
        abel
      rw [e]
      exact G.add_mem h1 h2
  intro w0 hw0
  by_contra hcon
  obtain ⟨k0, hk0⟩ := hA
  have hex : ∃ k, ∀ w ∈ W, (A ^ k) w ∈ G := ⟨k0, fun w _ => by rw [hk0]; exact G.zero_mem⟩
  set N1 := Nat.find hex with hN1
  have hN1spec : ∀ w ∈ W, (A ^ N1) w ∈ G := Nat.find_spec hex
  have hle : ∀ k, (∀ w ∈ W, (A ^ k) w ∈ G) → N1 ≤ k := fun k hk => Nat.find_min' hex hk
  have h3 : 3 ≤ N1 := by
    by_contra hc
    apply hcon
    have e : A (A w0) = (A ^ (2 - N1) * A ^ N1) w0 := by
      rw [← pow_add, show 2 - N1 + N1 = 2 by omega, sq]; rfl
    rw [e, Module.End.mul_apply]
    exact hApowG _ _ (hN1spec w0 hw0)
  set N := N1 - 1 with hN
  have hN1' : ∀ w ∈ W, (A ^ (N + 1)) w ∈ G := by
    intro w hw
    have e : N + 1 = N1 := by omega
    rw [e]
    exact hN1spec w hw
  obtain ⟨w, hw, hwG⟩ : ∃ w ∈ W, (A ^ N) w ∉ G := by
    by_contra hc
    push Not at hc
    have := hle N hc
    omega
  obtain ⟨t, ht, hwt⟩ := sl_eigen_decomp_mem C S hS W hCW hw
  obtain ⟨μ, hμ, hx⟩ : ∃ μ ∈ S, (A ^ N) (t μ) ∉ G := by
    by_contra hc
    push Not at hc
    apply hwG
    rw [hwt, map_sum]
    exact G.sum_mem fun μ hμ => hc μ hμ
  obtain ⟨hxW, hCx⟩ := ht μ hμ
  set x := t μ with hxdef
  -- `L u = C u - μ u`
  have hAC : ∀ m : ℕ, (A ^ m) (C x) = μ • (A ^ m) x := fun m => by rw [hCx, map_smul]
  set y := (A ^ (N - 1)) x with hy
  set z := (A ^ N) x with hz
  have hyW : y ∈ W := hApow _ _ hxW
  have hLy : (C y - μ • y) - ((N - 1 : ℕ) : K) • z ∈ G := by
    have := hcomm (N - 1) x hxW
    rw [hAC, show N - 1 + 1 = N by omega] at this
    exact this
  have hLz : C z - μ • z ∈ G := by
    have := hcomm N x hxW
    rw [hAC] at this
    have h2 := hN1' x hxW
    have e : C z - μ • z = (C ((A ^ N) x) - μ • (A ^ N) x - (N : K) • (A ^ (N + 1)) x) +
        (N : K) • (A ^ (N + 1)) x := by abel
    rw [e]
    exact G.add_mem this (G.smul_mem _ h2)
  have hLLy : C (C y - μ • y) - μ • (C y - μ • y) ∈ G := by
    set g := (C y - μ • y) - ((N - 1 : ℕ) : K) • z with hg
    have e : C (C y - μ • y) - μ • (C y - μ • y) =
        (C g - μ • g) + ((N - 1 : ℕ) : K) • (C z - μ • z) := by
      simp only [hg, map_sub, map_smul]
      module
    rw [e]
    exact G.add_mem (G.sub_mem (hCG _ hLy) (G.smul_mem _ hLy)) (G.smul_mem _ hLz)
  have hLy' := sl_ker_sq_rel C S hS G hCG μ y hLLy
  have hzG : ((N - 1 : ℕ) : K) • z ∈ G := by
    have := G.sub_mem hLy' hLy
    rwa [sub_sub_cancel] at this
  have hN0 : ((N - 1 : ℕ) : K) ≠ 0 := Nat.cast_ne_zero.mpr (by omega)
  have := G.smul_mem (((N - 1 : ℕ) : K))⁻¹ hzG
  rw [smul_smul, inv_mul_cancel₀ hN0, one_smul] at this
  exact hx this

end RKShort
