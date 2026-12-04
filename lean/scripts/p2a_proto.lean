import RKBound.Peel
import RKBound.Gen.Pairing

/-!
Phase II part (a) interface prototype (NOT part of the library; compiled once to check that the
proposed definitions and a few base lemmas typecheck against the pinned Mathlib).
Blueprint: `lean/notes/p2a_tools_blueprint.md`.
-/

open Polynomial Finset BigOperators

noncomputable section

namespace RK.P2proto

open RK

variable {K : Type*} [Field K]

/-- Formal integration from 0: `J t^k = t^(k+1)/(k+1)`. -/
def Jp : K[X] →ₗ[K] K[X] :=
  Polynomial.lsum (fun k => ((k : K) + 1)⁻¹ • Polynomial.monomial (k + 1))

theorem Jp_monomial (k : ℕ) (c : K) :
    Jp (monomial k c) = monomial (k + 1) (((k : K) + 1)⁻¹ * c) := by
  simp [Jp, Polynomial.lsum_apply, Polynomial.sum_monomial_index, smul_monomial]

/-- `∫₀¹ ω f` for the weight `ω` given by its moment sequence `m k = ∫₀¹ ω t^k`. -/
def pair (m : ℕ → K) : K[X] →ₗ[K] K := Polynomial.lsum (fun k => m k • LinearMap.id)

theorem pair_monomial (m : ℕ → K) (k : ℕ) (c : K) : pair m (monomial k c) = m k * c := by
  simp [pair, Polynomial.lsum_apply, Polynomial.sum_monomial_index]

/-- Adjoint letters on moment sequences. -/
def adjA (m : ℕ → K) : ℕ → K := fun k => m (k + 1) / ((k : K) + 1)
def adjC (m : ℕ → K) : ℕ → K := fun k => m (k + 1)

/-- Words acting on polynomials: `w·f = Z₁(Z₂(⋯(Zₗ f)))`. -/
def wpoly : Word → K[X] → K[X]
  | [], f => f
  | Letter.A :: w, f => Jp (wpoly w f)
  | Letter.C :: w, f => X * wpoly w f

/-- Adjoint action `w^* m = Zₗ^* ⋯ Z₁^* m` (`Z₁` applied first). -/
def adjW : Word → (ℕ → K) → (ℕ → K)
  | [], m => m
  | Letter.A :: w, m => adjW w (adjA m)
  | Letter.C :: w, m => adjW w (adjC m)

/-- lem:calc (i), letter A. -/
theorem pair_Jp (m : ℕ → K) (f : K[X]) : pair m (Jp f) = pair (adjA m) f := by
  have : (pair m).comp Jp = pair (adjA m) := by
    refine Polynomial.lhom_ext' fun k => LinearMap.ext fun c => ?_
    simp only [LinearMap.comp_apply, Jp_monomial, pair_monomial, adjA]
    ring
  exact congrArg (fun F : K[X] →ₗ[K] K => F f) this

/-- lem:calc (i), letter C. -/
theorem pair_X (m : ℕ → K) (f : K[X]) : pair m (X * f) = pair (adjC m) f := by
  have : (pair m).comp (LinearMap.mulLeft K X) = pair (adjC m) := by
    refine Polynomial.lhom_ext' fun k => LinearMap.ext fun c => ?_
    simp only [LinearMap.comp_apply, LinearMap.mulLeft_apply, pair_monomial, adjC]
    rw [X_mul_monomial, pair_monomial]
  exact congrArg (fun F : K[X] →ₗ[K] K => F f) this

/-- lem:calc (i) for words. -/
theorem pair_wpoly (w : Word) : ∀ (m : ℕ → K) (f : K[X]), pair m (wpoly w f) = pair (adjW w m) f := by
  induction w with
  | nil => intro m f; rfl
  | cons Z w ih =>
    intro m f
    cases Z
    · simp only [wpoly, adjW]; rw [pair_Jp, ih]
    · simp only [wpoly, adjW]; rw [pair_X, ih]

/-- Exact images (eq:lambda): `w·t = lam w t^(|w|+1)`. -/
theorem wpoly_X (w : Word) : wpoly w (X : K[X]) = monomial (w.length + 1) (lam w) := by
  induction w with
  | nil => simp [wpoly, lam, monomial_one_one_eq_X]
  | cons Z w ih =>
    cases Z
    · simp only [wpoly, ih, Jp_monomial, lam, List.length_cons]
      congr 1
      push_cast
      rw [div_eq_inv_mul]
      congr 2
      ring
    · simp only [wpoly, ih, lam, List.length_cons, X_mul_monomial]

/-- eq:G in pairing form. -/
theorem isG_iff_pair (m : ℕ → K) (p s : ℕ) (a : Tab K) (b : Vec K) :
    IsG m p s a b ↔ ∀ w : Word, w.length + 2 ≤ p → dot s b (wvec a w) = pair m (wpoly w X) := by
  simp only [IsG, wpoly_X, pair_monomial, mul_comm]

/-- lem:calc (iii) in moment form. -/
theorem adjA_catMom [CharZero K] (n : ℕ) : adjA (catMom n : ℕ → K) = catMom (n + 1) := by
  funext k; exact catMom_succ_div n k

/-- lem:calc (iv). -/
theorem pair_Jp_iter [CharZero K] (j : ℕ) : ∀ (n : ℕ) (f : K[X]),
    pair (catMom n) (Jp^[j] f) = pair (catMom (n + j)) f := by
  induction j with
  | zero => intro n f; rfl
  | succ j ih =>
    intro n f
    rw [Function.iterate_succ_apply, ih, pair_Jp, adjA_catMom, add_assoc]

/-- Irreducibility (dual form of `M(A) = K^{s-1}`). -/
def Irred (a : Tab K) (s : ℕ) : Prop :=
  ∀ x : Fin (s - 1) → K, (∀ w : Word, ∑ i : Fin (s - 1), x i * wvec a w (i + 1) = 0) → x = 0

/-- The defect vector (eq:delta), 0-based. -/
def defect (a : Tab K) (s n : ℕ) (b : Vec K) : Vec K :=
  fun i => peelB a s b i - (1 - nodes a i) * b i / ((n : K) + 1)

theorem peelB_last (a : Tab K) (s : ℕ) (b : Vec K) : peelB a s b (s - 1) = 0 := by
  unfold peelB
  apply Finset.sum_eq_zero
  intro i hi
  simp only [Finset.mem_filter, Finset.mem_range] at hi
  omega

end RK.P2proto
