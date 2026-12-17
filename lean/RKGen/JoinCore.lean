import RKGen.Endpoint

/-!
# Joining two systems: the shared construction `gJ_core` (part joinA)

Sources: CONSTRUCT (`realization/quadratic/construct/NOTES.md`), Theorem 2 (lines 71–82). Blueprint:
`lean/notes/gen/join_blueprint.md`, Sections 1 and 4.2.

* Scaling a tableau by `h` (`gJ_smulTab`): word columns scale by `h^|w|`, and coefficient rows `B_d` become
  `h^{-d} B_d` (`gJ_coeffRow_smulTab`); every row keeps its order with the dilated functional `f ↦ ν(f(h t))`
  (`gJ_linRow_smulTab`, so null rows stay null).
* The join (`gJ_Data`): the first system (`b1`, `N1` stages, coefficient rows `B_d`, `d ≤ e`) and the reflection of the
  second (`b2`, `N2` stages, coefficient rows `Bt_d`, `d ≤ e'`), coupled by `L'(x, s) = (L1 x, y(L^ φ(x) - φ(L1 x)) + L2 s)`
  on `Fin N1 ⊕ Fin N2`, made diagonal by the Sylvester change of coordinates `T = [[1, 0], [W, 1]]`.
* `gJ_core`: a generalized tableau of order `e + e' + 2` with `N1 + N2` stages whose start column `η` is `1` on the first
  block and given by formula (E) of the blueprint on the second block.

Index conventions: the reflected second-system stage `σ < N2` is the original stage `N2 - 1 - σ`; in `Fin (N1 + N2)` the
first block is `Fin.castAdd N2 v`, the second `Fin.natAdd N1 σ`.
-/

open Polynomial Finset Matrix

noncomputable section

namespace RKGen

open RK (Tab Vec Word Letter)

variable {K : Type*} [Field K]

/-! ## Scaling a tableau -/

/-- The tableau `h a` (all entries multiplied by `h`). -/
def gJ_smulTab (h : K) (a : Tab K) : Tab K := fun i j => h * a i j

theorem gJ_nodes_smulTab (h : K) (a : Tab K) (i : ℕ) :
    RK.nodes (gJ_smulTab h a) i = h * RK.nodes a i := by
  simp only [RK.nodes, RK.mulA, gJ_smulTab, mul_one, Finset.mul_sum]

/-- Word columns of `h a`: `w(hA, hC) u = h^|w| w(A, C) u`. -/
theorem gJ_act_smulTab (h : K) (a : Tab K) (w : Word) (u : Vec K) (i : ℕ) :
    RK.act (gJ_smulTab h a) w u i = h ^ w.length * RK.act a w u i := by
  induction w generalizing i with
  | nil => simp [RK.act]
  | cons Z w ih =>
    cases Z with
    | A =>
      simp only [RK.act, RK.mulA, gJ_smulTab, ih, List.length_cons, Finset.mul_sum]
      exact Finset.sum_congr rfl fun j _ => by ring
    | C =>
      simp only [RK.act, RK.mulC, gJ_nodes_smulTab, ih, List.length_cons]
      ring

/-- The dilation `f(t) ↦ f(h t)`. -/
def gJ_dil (h : K) : K[X] →ₗ[K] K[X] := (Polynomial.aeval (C h * X)).toLinearMap

theorem gJ_dil_apply (h : K) (f : K[X]) : gJ_dil h f = f.comp (C h * X) := by
  simp [gJ_dil, Polynomial.comp_eq_aeval]

theorem gJ_dil_wpoly [CharZero K] (h : K) (w : Word) :
    gJ_dil h (RK.wpoly w (1 : K[X])) = h ^ w.length • RK.wpoly w (1 : K[X]) := by
  rw [gJ_dil_apply, RKShort.wpoly_one_eq, mul_comp, C_comp, X_pow_comp, mul_pow, ← C_pow, smul_eq_C_mul]
  ring

/-- A row of order `j` of `a` with functional `ν` is a row of order `j` of `h a` with functional `f ↦ ν(f(h t))`. -/
theorem gJ_linRow_smulTab [CharZero K] (h : K) {a : Tab K} {r : ℕ →₀ K} {j : ℕ} {ν : Fnl K}
    (hr : gL_LinRow a r j ν) : gL_LinRow (gJ_smulTab h a) r j (ν ∘ₗ gJ_dil h) := by
  intro w hw
  have hv : RK.act (gJ_smulTab h a) w (fun _ => 1) = h ^ w.length • RK.act a w (fun _ => 1) := by
    funext i; rw [gJ_act_smulTab, Pi.smul_apply, smul_eq_mul]
  rw [hv, LinearMap.comp_apply, gJ_dil_wpoly, map_smul, ← hr w hw, smul_eq_mul]
  simp only [gL_pair, Pi.smul_apply, smul_eq_mul, Finsupp.sum, Finset.mul_sum]
  exact Finset.sum_congr rfl fun i _ => by ring

/-- Coefficient rows of `a` give coefficient rows of `h a`: `B_d ↦ h^{-d} B_d`. -/
theorem gJ_coeffRow_smulTab [CharZero K] {h : K} (hh : h ≠ 0) {a : Tab K} {r : ℕ →₀ K} {j d : ℕ}
    (hr : gL_LinRow a r j (Polynomial.lcoeff K d)) :
    gL_LinRow (gJ_smulTab h a) ((h ^ d)⁻¹ • r) j (Polynomial.lcoeff K d) := by
  refine gL_lin_congr_fn (fun f _ => ?_) (gL_lin_smul (h ^ d)⁻¹ (gJ_linRow_smulTab h hr))
  rw [LinearMap.smul_apply, LinearMap.comp_apply, gJ_dil_apply, Polynomial.lcoeff_apply,
    Polynomial.lcoeff_apply, smul_eq_mul, Polynomial.comp_C_mul_X_coeff]
  field_simp

/-! ## The maps `φ` and `y` (CONSTRUCT lines 73–74) -/

/-- `φ(x) = Σ_{d ≤ e} (B_d · x) t^d` (CONSTRUCT line 73). -/
def gJ_phi (B : ℕ → ℕ →₀ K) (N1 e : ℕ) (x : Fin N1 → K) : K[X] :=
  ∑ d ∈ range (e + 1), C (∑ v : Fin N1, B d v * x v) * X ^ d

/-- `y(q)_σ = Σ_{d ≤ e'} ⟨(1 - t)^d q⟩ (Bt_d)_{N2-1-σ}` (CONSTRUCT line 74; the same form as `EndData.ycol`). -/
def gJ_y (Bt : ℕ → ℕ →₀ K) (N2 e' : ℕ) (q : K[X]) (σ : ℕ) : K :=
  ∑ d ∈ range (e' + 1), RKShort.ang ((1 - X) ^ d * q) * Bt d (N2 - 1 - σ)

theorem gJ_phi_add (B : ℕ → ℕ →₀ K) (N1 e : ℕ) (x x' : Fin N1 → K) :
    gJ_phi B N1 e (x + x') = gJ_phi B N1 e x + gJ_phi B N1 e x' := by
  simp only [gJ_phi, Pi.add_apply, mul_add, Finset.sum_add_distrib, C_add, add_mul]

theorem gJ_phi_smul (B : ℕ → ℕ →₀ K) (N1 e : ℕ) (c : K) (x : Fin N1 → K) :
    gJ_phi B N1 e (c • x) = C c * gJ_phi B N1 e x := by
  simp only [gJ_phi, Pi.smul_apply, smul_eq_mul, Finset.mul_sum (a := C c)]
  refine Finset.sum_congr rfl fun d _ => ?_
  rw [← mul_assoc, ← C_mul, Finset.mul_sum]
  congr 2
  exact Finset.sum_congr rfl fun v _ => by ring

/-- `φ` as a linear map. -/
def gJ_phiL (B : ℕ → ℕ →₀ K) (N1 e : ℕ) : (Fin N1 → K) →ₗ[K] K[X] where
  toFun := gJ_phi B N1 e
  map_add' := gJ_phi_add B N1 e
  map_smul' c x := by rw [gJ_phi_smul, RingHom.id_apply, smul_eq_C_mul]

theorem gJ_phiL_apply (B : ℕ → ℕ →₀ K) (N1 e : ℕ) (x : Fin N1 → K) :
    gJ_phiL B N1 e x = gJ_phi B N1 e x := rfl

/-- `φ(e_v) = Σ_{d ≤ e} (B_d)_v t^d`. -/
theorem gJ_phi_single (B : ℕ → ℕ →₀ K) (N1 e : ℕ) (v : Fin N1) :
    gJ_phi B N1 e (Pi.single v 1) = ∑ d ∈ range (e + 1), C (B d v) * X ^ d := by
  simp [gJ_phi, Pi.single_apply]

theorem gJ_y_add (Bt : ℕ → ℕ →₀ K) (N2 e' : ℕ) (p q : K[X]) (σ : ℕ) :
    gJ_y Bt N2 e' (p + q) σ = gJ_y Bt N2 e' p σ + gJ_y Bt N2 e' q σ := by
  simp only [gJ_y, mul_add, map_add, add_mul, Finset.sum_add_distrib]

theorem gJ_y_smul (Bt : ℕ → ℕ →₀ K) (N2 e' : ℕ) (c : K) (q : K[X]) (σ : ℕ) :
    gJ_y Bt N2 e' (c • q) σ = c * gJ_y Bt N2 e' q σ := by
  simp only [gJ_y, mul_smul_comm, map_smul, smul_eq_mul, Finset.mul_sum, mul_assoc]

/-- `y` as a linear map into the columns of the second block. -/
def gJ_yL (Bt : ℕ → ℕ →₀ K) (N2 e' : ℕ) : K[X] →ₗ[K] (Fin N2 → K) where
  toFun q σ := gJ_y Bt N2 e' q σ
  map_add' p q := by funext σ; exact gJ_y_add Bt N2 e' p q σ
  map_smul' c q := by funext σ; exact gJ_y_smul Bt N2 e' c q σ

theorem gJ_yL_apply (Bt : ℕ → ℕ →₀ K) (N2 e' : ℕ) (q : K[X]) (σ : Fin N2) :
    gJ_yL Bt N2 e' q σ = gJ_y Bt N2 e' q σ := rfl

/-! ## Words over letter matrices -/

/-- The matrix of a word over letter matrices `L`: `[] ↦ 1`, `Z :: w ↦ L Z * (w)`. -/
def gJ_wd {ι : Type*} [Fintype ι] [DecidableEq ι] (L : Letter → Matrix ι ι K) : Word → Matrix ι ι K
  | [] => 1
  | Z :: w => L Z * gJ_wd L w

section Wd

variable {ι κ : Type*} [Fintype ι] [DecidableEq ι] [Fintype κ] [DecidableEq κ]

theorem gJ_wd_append (L : Letter → Matrix ι ι K) (u w : Word) :
    gJ_wd L (u ++ w) = gJ_wd L u * gJ_wd L w := by
  induction u with
  | nil => simp [gJ_wd]
  | cons Z u ih => simp [gJ_wd, ih, Matrix.mul_assoc]

theorem gJ_wd_single (L : Letter → Matrix ι ι K) (Z : Letter) : gJ_wd L [Z] = L Z := by
  rw [gJ_wd, gJ_wd, Matrix.mul_one]

/-- Words of conjugated letters are conjugated words. -/
theorem gJ_wd_conj (L : Letter → Matrix ι ι K) {T Ti : Matrix ι ι K} (h1 : T * Ti = 1) (h2 : Ti * T = 1)
    (w : Word) : gJ_wd (fun Z => T * L Z * Ti) w = T * gJ_wd L w * Ti := by
  induction w with
  | nil => simp [gJ_wd, h1]
  | cons Z w ih =>
    simp only [gJ_wd, ih]
    calc T * L Z * Ti * (T * gJ_wd L w * Ti) = T * L Z * (Ti * T) * gJ_wd L w * Ti := by
          simp only [Matrix.mul_assoc]
      _ = T * (L Z * gJ_wd L w) * Ti := by rw [h2, Matrix.mul_one]; simp only [Matrix.mul_assoc]

theorem gJ_wd_submatrix (L : Letter → Matrix ι ι K) (f : κ ≃ ι) (w : Word) :
    gJ_wd (fun Z => (L Z).submatrix f f) w = (gJ_wd L w).submatrix f f := by
  induction w with
  | nil => simp [gJ_wd]
  | cons Z w ih => simp only [gJ_wd, ih, submatrix_mul_equiv]

omit [DecidableEq ι] [DecidableEq κ] in
theorem gJ_dot_comp (u x : ι → K) (f : ι ≃ κ) : (u ∘ f.symm) ⬝ᵥ (x ∘ f.symm) = u ⬝ᵥ x := by
  simp only [dotProduct, Function.comp]
  exact Equiv.sum_comp f.symm (fun j => u j * x j)

omit [DecidableEq ι] [DecidableEq κ] in
theorem gJ_submatrix_mulVec (M : Matrix ι ι K) (x : ι → K) (f : ι ≃ κ) :
    M.submatrix f.symm f.symm *ᵥ (x ∘ f.symm) = (M *ᵥ x) ∘ f.symm := by
  rw [submatrix_mulVec_equiv]
  congr 2
  funext j
  simp

end Wd

theorem gJ_word_eq {n : ℕ} (T : RKShort.GTab K n) (w : Word) : T.word w = gJ_wd T.letter w := by
  induction w with
  | nil => rfl
  | cons Z w ih => rw [RKShort.GTab.word_cons, ih]; rfl

/-! ## The data of the join -/

/-- The data of the join: the two (scaled) tableaux, their numbers of stages, the orders `e`, `e'` and the coefficient
rows `B_d` of the first and `Bt_d` of the second system. -/
structure gJ_Data (K : Type*) [Field K] where
  N1 : ℕ
  N2 : ℕ
  e : ℕ
  e' : ℕ
  b1 : Tab K
  b2 : Tab K
  B : ℕ → ℕ →₀ K
  Bt : ℕ → ℕ →₀ K

namespace gJ_Data

variable (D : gJ_Data K)

/-- The hypotheses of `gJ_core`. -/
structure Valid : Prop where
  B_supp : ∀ d ≤ D.e, (D.B d).support ⊆ range D.N1
  B_row : ∀ d ≤ D.e, gL_LinRow D.b1 (D.B d) D.e (Polynomial.lcoeff K d)
  Bt_supp : ∀ d ≤ D.e', (D.Bt d).support ⊆ range D.N2
  Bt_row : ∀ d ≤ D.e', gL_LinRow D.b2 (D.Bt d) D.e' (Polynomial.lcoeff K d)
  node : ∀ v < D.N1, ∀ σ < D.N2, RK.nodes D.b1 v ≠ 1 - RK.nodes D.b2 (D.N2 - 1 - σ)

/-- `φ`. -/
def phiL : (Fin D.N1 → K) →ₗ[K] K[X] := gJ_phiL D.B D.N1 D.e

/-- `y`. -/
def yL : K[X] →ₗ[K] (Fin D.N2 → K) := gJ_yL D.Bt D.N2 D.e'

/-- The nodes `X_σ = 1 - ct_{N2-1-σ}` of the reflected second system. -/
def X2 (σ : ℕ) : K := 1 - RK.nodes D.b2 (D.N2 - 1 - σ)

/-- The reflected second tableau, `σ' < σ ↦ bt_{N2-1-σ', N2-1-σ}`. -/
def reflTab : Tab K := fun σ σ' => D.b2 (D.N2 - 1 - σ') (D.N2 - 1 - σ)

/-- The nodes of the first system as a column. -/
def c1 : Fin D.N1 → K := fun v => RK.nodes D.b1 v

/-- The nodes of the reflected second system as a column. -/
def x2 : Fin D.N2 → K := fun σ => D.X2 σ

/-- Letters of the first system. -/
def L1 : Letter → Matrix (Fin D.N1) (Fin D.N1) K
  | Letter.A => RK.ofTab D.N1 D.b1
  | Letter.C => diagonal D.c1

/-- Letters of the reflected second system. -/
def L2 : Letter → Matrix (Fin D.N2) (Fin D.N2) K
  | Letter.A => RK.ofTab D.N2 D.reflTab
  | Letter.C => diagonal D.x2

/-- The coupling block `R_L x = y(L^ φ(x) - φ(L1 x))`. -/
def R (Z : Letter) : Matrix (Fin D.N2) (Fin D.N1) K :=
  LinearMap.toMatrix' (D.yL ∘ₗ (gE_wpolyL [Z] ∘ₗ D.phiL - D.phiL ∘ₗ (D.L1 Z).mulVecLin))

/-- The letters `L'` of the joined system. -/
def Lp (Z : Letter) : Matrix (Fin D.N1 ⊕ Fin D.N2) (Fin D.N1 ⊕ Fin D.N2) K :=
  fromBlocks (D.L1 Z) 0 (D.R Z) (D.L2 Z)

/-- The Sylvester solution `W_{σv} = (R_C)_{σv} / (X_σ - c_v)`. -/
def W : Matrix (Fin D.N2) (Fin D.N1) K := fun σ v => D.R Letter.C σ v / (D.X2 σ - RK.nodes D.b1 v)

/-- `T = [[1, 0], [W, 1]]`. -/
def T : Matrix (Fin D.N1 ⊕ Fin D.N2) (Fin D.N1 ⊕ Fin D.N2) K := fromBlocks 1 0 D.W 1

/-- `T⁻¹ = [[1, 0], [-W, 1]]`. -/
def Ti : Matrix (Fin D.N1 ⊕ Fin D.N2) (Fin D.N1 ⊕ Fin D.N2) K := fromBlocks 1 0 (-D.W) 1

/-- `z' = (𝟙, 0)`. -/
def zp : Fin D.N1 ⊕ Fin D.N2 → K := Sum.elim 1 0

/-- `b'(x, s) = ⟨φ(x)⟩ + Σ s`. -/
def bp : Fin D.N1 ⊕ Fin D.N2 → K := Sum.elim (fun v => RKShort.ang (D.phiL (Pi.single v 1))) 1

/-! ### Bridges to the tableau calculus -/

theorem wd1_mulVec (w : Word) {u : Vec K} {x : Fin D.N1 → K} (hux : ∀ i : Fin D.N1, u i = x i)
    (v : Fin D.N1) : (gJ_wd D.L1 w *ᵥ x) v = RK.act D.b1 w u v := by
  induction w generalizing v with
  | nil => rw [gJ_wd, Matrix.one_mulVec]; exact (hux v).symm
  | cons Z w ih =>
    rw [gJ_wd, ← Matrix.mulVec_mulVec]
    cases Z with
    | A =>
      show (RK.ofTab D.N1 D.b1 *ᵥ (gJ_wd D.L1 w *ᵥ x)) v = RK.mulA D.b1 (RK.act D.b1 w u) v
      rw [RK.mulVec_eq_mulA (RK.strictLower_ofTab D.b1) (u := RK.act D.b1 w u) (fun i => (ih i).symm) v]
      exact RK.mulA_congr (fun i j hji hi => RK.toTab_ofTab D.b1 hji hi) (fun _ _ => rfl) v.isLt
    | C =>
      show (diagonal D.c1 *ᵥ (gJ_wd D.L1 w *ᵥ x)) v =
        RK.mulC D.b1 (RK.act D.b1 w u) v
      rw [mulVec_diagonal, ih]; rfl

theorem wd2_mulVec (w : Word) {u : Vec K} {x : Fin D.N2 → K} (hux : ∀ i : Fin D.N2, u i = x i)
    (σ : Fin D.N2) : (gJ_wd D.L2 w *ᵥ x) σ = gN_act2 D.b2 D.N2 w u σ := by
  induction w generalizing σ with
  | nil => rw [gJ_wd, Matrix.one_mulVec]; exact (hux σ).symm
  | cons Z w ih =>
    rw [gJ_wd, ← Matrix.mulVec_mulVec]
    cases Z with
    | A =>
      show (RK.ofTab D.N2 D.reflTab *ᵥ (gJ_wd D.L2 w *ᵥ x)) σ = RK.mulA D.reflTab (gN_act2 D.b2 D.N2 w u) σ
      rw [RK.mulVec_eq_mulA (RK.strictLower_ofTab D.reflTab) (u := gN_act2 D.b2 D.N2 w u)
        (fun i => (ih i).symm) σ]
      exact RK.mulA_congr (fun i j hji hi => RK.toTab_ofTab D.reflTab hji hi) (fun _ _ => rfl) σ.isLt
    | C =>
      show (diagonal D.x2 *ᵥ (gJ_wd D.L2 w *ᵥ x)) σ =
        (1 - RK.nodes D.b2 (D.N2 - 1 - σ)) * gN_act2 D.b2 D.N2 w u σ
      rw [mulVec_diagonal, ih]; rfl

/-- `φ(w(A1, C1)𝟙) = w(J, t)1` for `|w| ≤ e` (CONSTRUCT line 73). -/
theorem phi_wd (hV : D.Valid) (w : Word) (hw : w.length ≤ D.e) :
    D.phiL (gJ_wd D.L1 w *ᵥ 1) = RK.wpoly w 1 := by
  have hc : ∀ d ∈ range (D.e + 1),
      (∑ v : Fin D.N1, D.B d v * (gJ_wd D.L1 w *ᵥ 1) v) = (RK.wpoly w (1 : K[X])).coeff d := by
    intro d hd
    have hd' : d ≤ D.e := Nat.lt_succ_iff.1 (mem_range.1 hd)
    rw [← Polynomial.lcoeff_apply, ← hV.B_row d hd' w hw, gR_pair_eq_sum (hV.B_supp d hd'),
      ← Fin.sum_univ_eq_sum_range (fun i => D.B d i * RK.act D.b1 w (fun _ => 1) i) D.N1]
    refine Finset.sum_congr rfl fun v _ => ?_
    rw [D.wd1_mulVec w (u := fun _ => 1) (x := 1) (fun _ => rfl) v]
  show ∑ d ∈ range (D.e + 1), C (∑ v : Fin D.N1, D.B d v * (gJ_wd D.L1 w *ᵥ 1) v) * X ^ d = _
  rw [Finset.sum_congr rfl fun d hd => congrArg (fun z => C z * X ^ d) (hc d hd)]
  exact (as_sum_range_C_mul_X_pow' _ (by have := gL_natDegree_wpoly_le (K := K) w; omega)).symm

theorem phi_one (hV : D.Valid) : D.phiL 1 = 1 := by
  have h := D.phi_wd hV [] (Nat.zero_le _)
  rwa [gJ_wd, Matrix.one_mulVec] at h

/-- (1) of CONSTRUCT (line 74): `b2 u(A2, X2) y(q) = ⟨u(J, t) q⟩` for `|u| ≤ e'`. -/
theorem sum_wd2_y [CharZero K] (hV : D.Valid) (u : Word) (hu : u.length ≤ D.e') (q : K[X]) :
    ∑ σ : Fin D.N2, (gJ_wd D.L2 u *ᵥ D.yL q) σ = RKShort.ang (RK.wpoly u q) := by
  set r : ℕ →₀ K := ∑ d ∈ range (D.e' + 1), RKShort.ang ((1 - X) ^ d * q) • D.Bt d with hr_def
  set ν : Fnl K := ∑ d ∈ range (D.e' + 1), RKShort.ang ((1 - X) ^ d * q) • Polynomial.lcoeff K d with hν_def
  have hrow : gL_LinRow D.b2 r D.e' ν := by
    intro w hw
    rw [hr_def, gR_pair_sum, hν_def, LinearMap.sum_apply]
    refine Finset.sum_congr rfl fun d hd => ?_
    rw [gR_pair_smul, hV.Bt_row d (Nat.lt_succ_iff.1 (mem_range.1 hd)) w hw, LinearMap.smul_apply, smul_eq_mul]
  have hsupp : ∀ s ∈ r.support, s < D.N2 := by
    intro s hs
    obtain ⟨d, hd, hs'⟩ := Finsupp.mem_support_finsetSum s hs
    exact mem_range.1 (hV.Bt_supp d (Nat.lt_succ_iff.1 (mem_range.1 hd)) (Finsupp.support_smul hs'))
  have hx : ∀ i : Fin D.N2, (fun τ => r (D.N2 - 1 - τ)) (i : ℕ) = D.yL q i := by
    intro i
    show r (D.N2 - 1 - (i : ℕ)) = gJ_y D.Bt D.N2 D.e' q i
    rw [hr_def, Finsupp.finsetSum_apply]
    simp only [Finsupp.smul_apply, smul_eq_mul]
    rfl
  rw [Finset.sum_congr rfl fun σ _ => D.wd2_mulVec u (u := fun τ => r (D.N2 - 1 - τ)) hx σ,
    Fin.sum_univ_eq_sum_range (fun σ => gN_act2 D.b2 D.N2 u (fun τ => r (D.N2 - 1 - τ)) σ) D.N2,
    gN_refl_row hrow hsupp u hu, ← gN_adj_ang u q]
  have hf : (gN_adjAct u (1 : K[X])).natDegree < D.e' + 1 := by
    have := gN_adjAct_natDegree (K := K) u; omega
  rw [gE_reflPoly_apply, Polynomial.comp_eq_sum_left,
    Polynomial.sum_over_range' _ (fun n => by simp) _ hf, Finset.sum_mul, map_sum, hν_def, LinearMap.sum_apply]
  refine Finset.sum_congr rfl fun d _ => ?_
  rw [LinearMap.smul_apply, Polynomial.lcoeff_apply, smul_eq_mul, mul_assoc, ← smul_eq_C_mul, map_smul,
    smul_eq_mul, mul_comm]

/-! ### The joined system in the coordinates `(x, s)` -/

theorem Lp_mulVec (Z : Letter) (x : Fin D.N1 → K) (s : Fin D.N2 → K) :
    D.Lp Z *ᵥ Sum.elim x s = Sum.elim (D.L1 Z *ᵥ x)
      (D.yL (gE_wpolyL [Z] (D.phiL x) - D.phiL (D.L1 Z *ᵥ x)) + D.L2 Z *ᵥ s) := by
  rw [Lp, fromBlocks_mulVec, Sum.elim_comp_inl, Sum.elim_comp_inr, zero_mulVec, add_zero, R,
    LinearMap.toMatrix'_mulVec]
  simp only [LinearMap.comp_apply, LinearMap.sub_apply, Matrix.mulVecLin_apply]

/-- (a) of CONSTRUCT (line 77): `w'(v) z' = (v 𝟙, 0)` for `|v| ≤ e`. -/
theorem wdp_zp (hV : D.Valid) (v : Word) (hv : v.length ≤ D.e) :
    gJ_wd D.Lp v *ᵥ D.zp = Sum.elim (gJ_wd D.L1 v *ᵥ 1) 0 := by
  induction v with
  | nil => simp [gJ_wd, zp]
  | cons Z v ih =>
    have hv' : v.length ≤ D.e := by simp only [List.length_cons] at hv; omega
    have hx : D.L1 Z *ᵥ (gJ_wd D.L1 v *ᵥ 1) = gJ_wd D.L1 (Z :: v) *ᵥ 1 := by
      rw [Matrix.mulVec_mulVec]; rfl
    rw [gJ_wd, ← Matrix.mulVec_mulVec, ih hv', D.Lp_mulVec, hx, D.phi_wd hV _ hv, D.phi_wd hV _ hv',
      gE_wpolyL_apply, ← RK.wpoly_append, List.singleton_append, sub_self, map_zero, Matrix.mulVec_zero,
      add_zero]

theorem ang_phi (x : Fin D.N1 → K) :
    RKShort.ang (D.phiL x) = ∑ v, RKShort.ang (D.phiL (Pi.single v 1)) * x v := by
  have h := LinearMap.pi_apply_eq_sum_univ (RKShort.ang ∘ₗ D.phiL) x
  simp only [LinearMap.comp_apply, smul_eq_mul] at h
  rw [h]
  refine Finset.sum_congr rfl fun v _ => ?_
  have hs : (fun j => if v = j then (1 : K) else 0) = Pi.single v 1 := by
    funext j; simp [Pi.single_apply, eq_comm]
  rw [hs, mul_comm]

/-- (b) of CONSTRUCT (lines 78–79): `b' u' (x, s) = ⟨u(J, t) φ(x)⟩ + b2 u(A2, X2) s` for `|u| ≤ e' + 1`. -/
theorem bp_wdp [CharZero K] (hV : D.Valid) (u : Word) (hu : u.length ≤ D.e' + 1) (x : Fin D.N1 → K)
    (s : Fin D.N2 → K) :
    D.bp ⬝ᵥ (gJ_wd D.Lp u *ᵥ Sum.elim x s) =
      RKShort.ang (RK.wpoly u (D.phiL x)) + ∑ σ, (gJ_wd D.L2 u *ᵥ s) σ := by
  suffices H : ∀ u : Word, u.length ≤ D.e' + 1 → ∀ (x : Fin D.N1 → K) (s : Fin D.N2 → K),
      D.bp ⬝ᵥ (gJ_wd D.Lp u *ᵥ Sum.elim x s) =
        RKShort.ang (RK.wpoly u (D.phiL x)) + ∑ σ, (gJ_wd D.L2 u *ᵥ s) σ from H u hu x s
  intro u
  induction u using List.reverseRecOn with
  | nil =>
    intro _ x s
    rw [gJ_wd, Matrix.one_mulVec, gJ_wd, Matrix.one_mulVec]
    simp only [dotProduct, Fintype.sum_sum_type, bp, Sum.elim_inl, Sum.elim_inr, Pi.one_apply, one_mul]
    show _ = RKShort.ang (D.phiL x) + _
    rw [D.ang_phi]
  | append_singleton u0 Z ih =>
    intro hu x s
    have hu0 : u0.length ≤ D.e' := by
      simp only [List.length_append, List.length_singleton] at hu; omega
    have e1 : RK.wpoly u0 (gE_wpolyL [Z] (D.phiL x) - D.phiL (D.L1 Z *ᵥ x)) =
        RK.wpoly (u0 ++ [Z]) (D.phiL x) - RK.wpoly u0 (D.phiL (D.L1 Z *ᵥ x)) := by
      rw [RK.wpoly_append]
      simp only [← gE_wpolyL_apply, map_sub]
    rw [gJ_wd_append, ← Matrix.mulVec_mulVec, gJ_wd_single, D.Lp_mulVec, ih (by omega), Matrix.mulVec_add]
    simp only [Pi.add_apply, Finset.sum_add_distrib]
    rw [D.sum_wd2_y hV u0 hu0, e1, map_sub, gJ_wd_append, gJ_wd_single, ← Matrix.mulVec_mulVec]
    ring

/-- Total (CONSTRUCT line 80): `b' w' z' = ⟨w(J, t)1⟩` for `|w| ≤ e + e' + 1`. -/
theorem order_p [CharZero K] (hV : D.Valid) (w : Word) (hw : w.length + 1 ≤ D.e + D.e' + 2) :
    D.bp ⬝ᵥ (gJ_wd D.Lp w *ᵥ D.zp) = RKShort.ang (RK.wpoly w 1) := by
  obtain ⟨k, hk⟩ : ∃ k, k = w.length - D.e := ⟨_, rfl⟩
  have hsplit := List.take_append_drop k w
  have hd : (w.drop k).length ≤ D.e := by rw [List.length_drop]; omega
  have ht : (w.take k).length ≤ D.e' + 1 := by rw [List.length_take]; omega
  rw [← hsplit, gJ_wd_append, ← Matrix.mulVec_mulVec, D.wdp_zp hV _ hd, D.bp_wdp hV _ ht,
    D.phi_wd hV _ hd, Matrix.mulVec_zero, ← RK.wpoly_append]
  simp

/-! ### The change of coordinates (CONSTRUCT line 82) -/

theorem T_mul_Ti : D.T * D.Ti = 1 := by
  simp [T, Ti, fromBlocks_multiply, fromBlocks_one]

theorem Ti_mul_T : D.Ti * D.T = 1 := by
  simp [T, Ti, fromBlocks_multiply, fromBlocks_one]

theorem conj_cancel (M : Matrix (Fin D.N1 ⊕ Fin D.N2) (Fin D.N1 ⊕ Fin D.N2) K) :
    D.Ti * (D.T * M * D.Ti) * D.T = M := by
  calc D.Ti * (D.T * M * D.Ti) * D.T = (D.Ti * D.T) * M * (D.Ti * D.T) := by simp only [Matrix.mul_assoc]
    _ = M := by rw [D.Ti_mul_T, Matrix.one_mul, Matrix.mul_one]

theorem conj_mulVec (M : Matrix (Fin D.N1 ⊕ Fin D.N2) (Fin D.N1 ⊕ Fin D.N2) K) (x : Fin D.N1 ⊕ Fin D.N2 → K) :
    (D.T * M * D.Ti) *ᵥ (D.T *ᵥ x) = D.T *ᵥ (M *ᵥ x) := by
  rw [Matrix.mulVec_mulVec, Matrix.mulVec_mulVec, Matrix.mul_assoc, Matrix.mul_assoc, D.Ti_mul_T,
    Matrix.mul_one]

theorem X2_sub_ne (hV : D.Valid) (v : Fin D.N1) (σ : Fin D.N2) : D.X2 σ - RK.nodes D.b1 v ≠ 0 :=
  sub_ne_zero.2 (Ne.symm (hV.node v v.isLt σ σ.isLt))

/-- The Sylvester equation: `T C' T⁻¹ = diag(c, X)`. -/
theorem conj_C (hV : D.Valid) :
    D.T * D.Lp Letter.C * D.Ti = diagonal (Sum.elim D.c1 D.x2) := by
  rw [← fromBlocks_diagonal, T, Ti, Lp, fromBlocks_multiply, fromBlocks_multiply]
  simp only [Matrix.one_mul, Matrix.mul_one, Matrix.zero_mul, Matrix.mul_zero, add_zero, zero_add]
  refine Matrix.fromBlocks_inj.2 ⟨rfl, rfl, ?_, rfl⟩
  ext σ v
  have h := D.X2_sub_ne hV v σ
  simp only [Matrix.add_apply, Matrix.mul_neg, Matrix.neg_apply, L1, L2, mul_diagonal, diagonal_mul, W,
    Matrix.zero_apply, c1, x2]
  field_simp
  ring

theorem conj_A_blocks :
    (∀ v v', (D.T * D.Lp Letter.A * D.Ti) (Sum.inl v) (Sum.inl v') = RK.ofTab D.N1 D.b1 v v') ∧
    (∀ v σ, (D.T * D.Lp Letter.A * D.Ti) (Sum.inl v) (Sum.inr σ) = 0) ∧
    (∀ σ σ', (D.T * D.Lp Letter.A * D.Ti) (Sum.inr σ) (Sum.inr σ') = RK.ofTab D.N2 D.reflTab σ σ') := by
  rw [T, Ti, Lp, fromBlocks_multiply, fromBlocks_multiply]
  simp only [Matrix.one_mul, Matrix.mul_one, Matrix.zero_mul, Matrix.mul_zero, add_zero, zero_add]
  exact ⟨fun _ _ => rfl, fun _ _ => rfl, fun _ _ => rfl⟩

theorem L1_one (Z : Letter) : D.L1 Z *ᵥ 1 = D.c1 := by
  funext v
  cases Z with
  | A =>
    have h := D.wd1_mulVec [Letter.A] (u := fun _ => 1) (x := 1) (fun _ => rfl) v
    rw [gJ_wd_single] at h
    rw [h]; rfl
  | C => simp [L1, mulVec_diagonal, c1]

theorem polyJ_one : RK.polyJ (1 : K[X]) = X := by
  have h := RK.polyJ_X_pow (K := K) 0
  simpa using h

theorem Lp_zp (hV : D.Valid) (Z : Letter) :
    D.Lp Z *ᵥ D.zp = Sum.elim D.c1 (D.yL (X - D.phiL D.c1)) := by
  rw [zp, Lp_mulVec, L1_one, phi_one D hV, Matrix.mulVec_zero, add_zero]
  cases Z with
  | A => simp only [gE_wpolyL, LinearMap.comp_apply, LinearMap.id_apply, polyJ_one]
  | C => simp only [gE_wpolyL, LinearMap.comp_apply, LinearMap.id_apply, LinearMap.mulLeft_apply, mul_one]

theorem T_zp : D.T *ᵥ D.zp = Sum.elim (1 : Fin D.N1 → K) (D.W *ᵥ 1) := by
  rw [T, zp, fromBlocks_mulVec]
  simp

/-! ### The generalized tableau -/

theorem gtab_strictLower :
    RK.StrictLower ((D.T * D.Lp Letter.A * D.Ti).submatrix finSumFinEquiv.symm finSumFinEquiv.symm) := by
  obtain ⟨h11, h12, h22⟩ := D.conj_A_blocks
  intro i j hij
  obtain ⟨p, rfl⟩ := finSumFinEquiv.surjective i
  obtain ⟨p', rfl⟩ := finSumFinEquiv.surjective j
  simp only [submatrix_apply, Equiv.symm_apply_apply]
  have hij' := Fin.le_def.1 hij
  rcases p with v | σ <;> rcases p' with v' | σ' <;>
    simp only [finSumFinEquiv_apply_left, finSumFinEquiv_apply_right, Fin.val_castAdd, Fin.val_natAdd] at hij'
  · rw [h11]
    exact RK.strictLower_ofTab D.b1 v v' (Fin.le_def.2 hij')
  · exact h12 v σ'
  · exfalso
    have := v'.isLt
    omega
  · rw [h22]
    exact RK.strictLower_ofTab D.reflTab σ σ' (Fin.le_def.2 (by omega))

theorem gtab_C (hV : D.Valid) :
    diagonal (Sum.elim D.c1 D.x2 ∘ finSumFinEquiv.symm) =
      (D.T * D.Lp Letter.C * D.Ti).submatrix finSumFinEquiv.symm finSumFinEquiv.symm := by
  rw [D.conj_C hV, submatrix_diagonal_equiv]

theorem gtab_eta (hV : D.Valid) :
    (D.T * D.Lp Letter.A * D.Ti).submatrix finSumFinEquiv.symm finSumFinEquiv.symm *ᵥ
        ((D.T *ᵥ D.zp) ∘ finSumFinEquiv.symm) =
      diagonal (Sum.elim D.c1 D.x2 ∘ finSumFinEquiv.symm) *ᵥ
        ((D.T *ᵥ D.zp) ∘ finSumFinEquiv.symm) := by
  rw [D.gtab_C hV, gJ_submatrix_mulVec, gJ_submatrix_mulVec, D.conj_mulVec, D.conj_mulVec, D.Lp_zp hV,
    D.Lp_zp hV]

/-- The joined generalized tableau (CONSTRUCT Theorem 2). -/
def gtab (hV : D.Valid) : RKShort.GTab K (D.N1 + D.N2) where
  A := (D.T * D.Lp Letter.A * D.Ti).submatrix finSumFinEquiv.symm finSumFinEquiv.symm
  c := Sum.elim D.c1 D.x2 ∘ finSumFinEquiv.symm
  η := (D.T *ᵥ D.zp) ∘ finSumFinEquiv.symm
  b := (D.bp ᵥ* D.Ti) ∘ finSumFinEquiv.symm
  strictLower := D.gtab_strictLower
  eta := D.gtab_eta hV

theorem gtab_letter (hV : D.Valid) (Z : Letter) :
    (D.gtab hV).letter Z = (D.T * D.Lp Z * D.Ti).submatrix finSumFinEquiv.symm finSumFinEquiv.symm := by
  cases Z with
  | A => rfl
  | C => exact D.gtab_C hV

theorem gtab_hasOrder [CharZero K] (hV : D.Valid) : (D.gtab hV).HasOrder (D.e + D.e' + 2) := by
  intro w hw
  rw [gJ_word_eq, show (D.gtab hV).letter = fun Z =>
      (D.T * D.Lp Z * D.Ti).submatrix finSumFinEquiv.symm finSumFinEquiv.symm from funext (D.gtab_letter hV),
    gJ_wd_submatrix (fun Z => D.T * D.Lp Z * D.Ti), gJ_wd_conj D.Lp D.T_mul_Ti D.Ti_mul_T]
  show ((D.bp ᵥ* D.Ti) ∘ finSumFinEquiv.symm) ⬝ᵥ
    ((D.T * gJ_wd D.Lp w * D.Ti).submatrix finSumFinEquiv.symm finSumFinEquiv.symm *ᵥ
      ((D.T *ᵥ D.zp) ∘ finSumFinEquiv.symm)) = _
  rw [gJ_submatrix_mulVec, gJ_dot_comp, ← dotProduct_mulVec, Matrix.mulVec_mulVec, Matrix.mulVec_mulVec,
    D.conj_cancel, D.order_p hV w hw, RKShort.ang_wpoly_one]

theorem gtab_eta_first (hV : D.Valid) (v : Fin D.N1) : (D.gtab hV).η (Fin.castAdd D.N2 v) = 1 := by
  show (D.T *ᵥ D.zp) (finSumFinEquiv.symm (Fin.castAdd D.N2 v)) = 1
  rw [finSumFinEquiv_symm_apply_castAdd, T_zp]
  rfl

theorem gtab_eta_second (hV : D.Valid) (σ : Fin D.N2) :
    (D.gtab hV).η (Fin.natAdd D.N1 σ) =
      ∑ v : Fin D.N1, gJ_y D.Bt D.N2 D.e' ((X - C (RK.nodes D.b1 v)) * gJ_phi D.B D.N1 D.e (Pi.single v 1)) σ /
        (1 - RK.nodes D.b2 (D.N2 - 1 - σ) - RK.nodes D.b1 v) := by
  show (D.T *ᵥ D.zp) (finSumFinEquiv.symm (Fin.natAdd D.N1 σ)) = _
  rw [finSumFinEquiv_symm_apply_natAdd, T_zp, Sum.elim_inr]
  simp only [mulVec, dotProduct, Pi.one_apply, mul_one]
  refine Finset.sum_congr rfl fun v _ => ?_
  have hs : (D.L1 Letter.C) *ᵥ Pi.single v 1 = RK.nodes D.b1 v • Pi.single v 1 := by
    rw [L1, diagonal_mulVec_single]
    funext j
    by_cases h : j = v
    · subst h; simp [c1]
    · simp [h]
  show D.R Letter.C σ v / (D.X2 σ - RK.nodes D.b1 v) = _
  rw [R, LinearMap.toMatrix'_apply]
  simp only [LinearMap.comp_apply, LinearMap.sub_apply, Matrix.mulVecLin_apply, hs, map_smul, gE_wpolyL_apply]
  show gJ_y D.Bt D.N2 D.e' (X * gJ_phi D.B D.N1 D.e (Pi.single v 1) -
    RK.nodes D.b1 v • gJ_phi D.B D.N1 D.e (Pi.single v 1)) σ / (D.X2 σ - RK.nodes D.b1 v) = _
  rw [smul_eq_C_mul, ← sub_mul]
  rfl

end gJ_Data


/-! ## The shared construction (CONSTRUCT Theorem 2) -/

/-- **CONSTRUCT Theorem 2, with the start column.** Let `b1`, `b2` be tableaux (already scaled), `B_d` (`d ≤ e`)
coefficient rows of `b1` at `e` on `range N1`, `Bt_d` (`d ≤ e'`) coefficient rows of `b2` at `e'` on `range N2`, and
assume no node of the first system equals a node `1 - ct_{N2-1-σ}` of the reflected second system. Then the join is a
generalized tableau of order `e + e' + 2` with `N1 + N2` stages; its start column is `1` on the first block and, on the
second block, formula (E) of the blueprint:
`η_σ = Σ_v y_σ((t - c_v) φ(e_v)) / (1 - ct_{N2-1-σ} - c_v)`. -/
theorem gJ_core [CharZero K] {N1 N2 e e' : ℕ} {b1 b2 : Tab K} {B Bt : ℕ → ℕ →₀ K}
    (hBS : ∀ d ≤ e, (B d).support ⊆ range N1)
    (hB : ∀ d ≤ e, gL_LinRow b1 (B d) e (Polynomial.lcoeff K d))
    (hBtS : ∀ d ≤ e', (Bt d).support ⊆ range N2)
    (hBt : ∀ d ≤ e', gL_LinRow b2 (Bt d) e' (Polynomial.lcoeff K d))
    (hnode : ∀ v < N1, ∀ σ < N2, RK.nodes b1 v ≠ 1 - RK.nodes b2 (N2 - 1 - σ)) :
    ∃ T : RKShort.GTab K (N1 + N2), T.HasOrder (e + e' + 2) ∧
      (∀ v : Fin N1, T.η (Fin.castAdd N2 v) = 1) ∧
      ∀ σ : Fin N2, T.η (Fin.natAdd N1 σ) =
        ∑ v : Fin N1, gJ_y Bt N2 e' ((X - C (RK.nodes b1 v)) * gJ_phi B N1 e (Pi.single v 1)) σ /
          (1 - RK.nodes b2 (N2 - 1 - σ) - RK.nodes b1 v) := by
  let D : gJ_Data K := ⟨N1, N2, e, e', b1, b2, B, Bt⟩
  have hV : D.Valid := ⟨hBS, hB, hBtS, hBt, hnode⟩
  exact ⟨D.gtab hV, D.gtab_hasOrder hV, D.gtab_eta_first hV, D.gtab_eta_second hV⟩

end RKGen

end
