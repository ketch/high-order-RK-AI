import RKShort.Situation
import RKShort.Pair
import RKShort.Superlinear.Pivot

/-!
# Growth bounds: definitions (skeleton)

Blueprint: `lean/notes/growth/blueprint.md`, Section 4. Sources: `realization/superlinear/step_two/NOTES.md`
([S2]), `realization/growth10/NOTES.md` ([G10]) with `realization/checks/growth10/CHECK.md` ([C10]).

For a `S : Sit K n` (TeX situations (i)–(iii)) and a degree `j`:
* `grRows S j s`: rows on the relevant stages with index `< s` that annihilate `F_j` (the notes' `R_j(s)`);
* `grAct S u f = u (f(D) z)`: the action of a row on polynomials;
* `grV j`: polynomials of degree `≤ j` with constant term `0` (`V_j`);
* `grU S j s`: the polynomials of `V_j` killed by `grRows S j s` (`U_j(s)`);
* `grX S j s`: the rows of `grRows S j s` that act as `0` on `V_j` (`X(s)`, `K_j(s)`);
* `grJump S j i`: stage `i` adds a row to `R_j` (it is relevant and not a pivot of `F_j`);
* `grExh S j s`: `F_j` is exhausted at `s` (no nonzero column of `F_j` vanishes at all indices `< s`);
* `GSit`: a `Sit` with the separation of polynomials (`U_j(n) = 0` for `2j + 1 ≤ p`).

Helper prefix `gr_`. Stages are 0-based (`Fin n`).
-/

open Matrix Module Polynomial

noncomputable section

namespace RKShort

variable {K : Type*} [Field K] {n : ℕ}

namespace Sit

variable (S : Sit K n)

/-- `D = diag(d)`. -/
def grD : Matrix (Fin n) (Fin n) K := diagonal S.d

/-- The matrix of a letter in the situation: `A ↦ A`, `C ↦ D`. -/
def grLetter : RK.Letter → Matrix (Fin n) (Fin n) K
  | RK.Letter.A => S.A
  | RK.Letter.C => S.grD

/-- The matrix of a word in the situation, as `GTab.word`. -/
def grWord : RK.Word → Matrix (Fin n) (Fin n) K
  | [] => 1
  | Z :: w => S.grLetter Z * grWord w

/-- `E_j` of the situation: the span of the columns `w z`, `|w| ≤ j`. -/
def grE (j : ℕ) : Submodule K (Fin n → K) :=
  Submodule.span K {x | ∃ w : RK.Word, w.length ≤ j ∧ S.grWord w *ᵥ S.z = x}

/-- The column of a word expression in the situation. -/
def grCol : (RK.Word →₀ K) →ₗ[K] (Fin n → K) :=
  Finsupp.lsum K fun w => LinearMap.smulRight (LinearMap.id : K →ₗ[K] K) (S.grWord w *ᵥ S.z)

/-- The rows on the relevant stages with index `< s` that annihilate `F_j` (`R_j(s)`). -/
def grRows (j s : ℕ) : Submodule K (Fin n → K) where
  carrier := {u | (∀ i : Fin n, (i : ℕ) < S.s0 → u i = 0) ∧ (∀ i : Fin n, s ≤ (i : ℕ) → u i = 0) ∧
    Annihilates u (S.F j)}
  add_mem' {u v} hu hv := ⟨fun i hi => by simp [hu.1 i hi, hv.1 i hi],
    fun i hi => by simp [hu.2.1 i hi, hv.2.1 i hi],
    fun x hx => by rw [add_dotProduct, hu.2.2 x hx, hv.2.2 x hx, add_zero]⟩
  zero_mem' := ⟨fun _ _ => rfl, fun _ _ => rfl, fun x _ => zero_dotProduct x⟩
  smul_mem' a u hu := ⟨fun i hi => by simp [hu.1 i hi], fun i hi => by simp [hu.2.1 i hi],
    fun x hx => by rw [smul_dotProduct, hu.2.2 x hx, smul_zero]⟩

/-- The action of a row on polynomials: `f ↦ u (f(D) z)`. -/
def grAct (u : Fin n → K) : K[X] →ₗ[K] K where
  toFun f := u ⬝ᵥ (aeval S.grD f *ᵥ S.z)
  map_add' f g := by rw [map_add, add_mulVec, dotProduct_add]
  map_smul' a f := by
    simp only [map_smul, RingHom.id_apply, smul_eq_mul]
    rw [Matrix.smul_mulVec, dotProduct_smul, smul_eq_mul]

end Sit

/-- `V_j`: polynomials of degree `≤ j` with constant term `0`. -/
def grV (j : ℕ) : Submodule K K[X] :=
  Polynomial.degreeLE K j ⊓ LinearMap.ker (Polynomial.lcoeff K 0)

/-- `Q_1(W) = W + tW + JW`. -/
def grQ1 (W : Submodule K K[X]) : Submodule K K[X] :=
  W ⊔ W.map (LinearMap.mulLeft K (X : K[X])) ⊔ W.map RK.polyJ

namespace Sit

variable (S : Sit K n)

/-- `U_j(s)`: the polynomials of `V_j` killed by every row of `R_j(s)`. -/
def grU (j s : ℕ) : Submodule K K[X] where
  carrier := {f | f ∈ grV (K := K) j ∧ ∀ u ∈ S.grRows j s, S.grAct u f = 0}
  add_mem' {f g} hf hg := ⟨add_mem hf.1 hg.1, fun u hu => by rw [map_add, hf.2 u hu, hg.2 u hu, add_zero]⟩
  zero_mem' := ⟨zero_mem _, fun u _ => map_zero _⟩
  smul_mem' a f hf := ⟨Submodule.smul_mem _ a hf.1, fun u hu => by rw [map_smul, hf.2 u hu, smul_zero]⟩

/-- `X(s)` (`K_j(s)`): the rows of `R_j(s)` that act as `0` on `V_j`. -/
def grX (j s : ℕ) : Submodule K (Fin n → K) where
  carrier := {u | u ∈ S.grRows j s ∧ ∀ f ∈ grV (K := K) j, S.grAct u f = 0}
  add_mem' {u v} hu hv := ⟨add_mem hu.1 hv.1, fun f hf => by
    simp only [grAct, LinearMap.coe_mk, AddHom.coe_mk, add_dotProduct] at hu hv ⊢
    rw [hu.2 f hf, hv.2 f hf, add_zero]⟩
  zero_mem' := ⟨zero_mem _, fun f _ => by simp [grAct]⟩
  smul_mem' a u hu := ⟨Submodule.smul_mem _ a hu.1, fun f hf => by
    simp only [grAct, LinearMap.coe_mk, AddHom.coe_mk, smul_dotProduct] at hu ⊢
    rw [hu.2 f hf, smul_zero]⟩

/-- Stage `i` adds a row to `R_j` (it is relevant and not a pivot of `F_j`). -/
def grJump (j i : ℕ) : Prop :=
  finrank K (S.grRows j (i + 1)) = finrank K (S.grRows j i) + 1

/-- For a fixed `k`: stage `i` has order exactly `k` (an *alpha*). -/
def grAlpha (k i : ℕ) : Prop := S.grJump k i ∧ ¬ S.grJump (k + 1) i

/-- For a fixed `k`: stage `i` has order exactly `k + 1` (a *beta*). -/
def grBeta (k i : ℕ) : Prop := S.grJump (k + 1) i ∧ ¬ S.grJump (k + 2) i

/-- For a fixed `k`: stage `i` has order `≥ k + 2` (a *rho*). -/
def grRho (k i : ℕ) : Prop := S.grJump (k + 2) i

/-- `F_j` is exhausted at `s`: no nonzero column of `F_j` vanishes at all indices `< s`. -/
def grExh (j s : ℕ) : Prop := slDim (S.F j) s = 0

/-- A *down* stage for `k`: `U_k` does not change and `U_(k+1)` loses one dimension. -/
def grDown (k i : ℕ) : Prop :=
  finrank K (S.grU k (i + 1)) = finrank K (S.grU k i) ∧
    finrank K (S.grU (k + 1) (i + 1)) + 1 = finrank K (S.grU (k + 1) i)

end Sit

variable (K) in
/-- A situation with the separation of polynomials ([S2], "N ≥ min(k, p-k)"): a polynomial
`f ∈ V_j` with `f(D) z ∈ F_j` is zero, for `2j + 1 ≤ p`. Instances: blueprint, Section 4. -/
structure GSit (n : ℕ) extends Sit K n where
  sep : ∀ j : ℕ, 2 * j + 1 ≤ p → ∀ f : K[X], f.natDegree ≤ j → f.coeff 0 = 0 →
    aeval (diagonal d) f *ᵥ z ∈ F j → f = 0

end RKShort

end
