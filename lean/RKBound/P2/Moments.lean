import RKBound.P2.CalcJ

/-!
# Phase II, part a: polynomial weights `q·ω_ν` and their moments

Blueprint: `p2a_tools_blueprint.md` node 14 (`polyMom`, renamed `momR`, interface fix 1), the missing
interface lemma `momR_peel` (fix 4 = p2d's A0m, `peelPoly`), the identities of fixes 13–14 that belong to
part a (`Lmom_X_sub_C_mul`, `Lmom_one_sub_pow_mul`), p2d's A0l (`momR_shift`), and the bridge of fix 15
(`momR_eq_sum_coeff`: `momR ν q = momP ν d q.coeff` in part b's notation).

Normalization (fix 11): a polynomial weight is `q·ω_ν = q (1-t)^ν/ν!`, i.e. its moments are
`momR ν q k = Lmom ν (q * X^k)`. proof.tex writes `(1-t)^ν q`; the two differ by the nonzero
constant `ν!`, and every statement that uses them is homogeneous. Parts b, c, d all use `momR`.
-/

open Polynomial Finset BigOperators

noncomputable section

namespace RK

variable {K : Type*} [Field K]

/-- Moments of the weight `q·ω_ν = q (1-t)^ν/ν!`: `momR ν q k = L_ν(q t^k)` (p2c/p2d `momR`). -/
def momR (ν : ℕ) (q : K[X]) : ℕ → K := fun k => Lmom ν (q * X ^ k)

/-- The polynomial `q'` with `J^*((1-t)^n q ω) = (1-t)^{n+1} q'` (p2d's `peelPoly`, A0m): writing
`q = ∑ β_j (1-t)^j`, `q' = ∑ β_j (n+1)/(n+j+1) (1-t)^j`. -/
def peelPoly (n : ℕ) (q : K[X]) : K[X] :=
  (∑ j ∈ range (q.natDegree + 1),
    C ((q.comp (1 - X)).coeff j * ((n : K) + 1) / ((n : K) + j + 1)) * X ^ j).comp (1 - X)

theorem momR_def (ν : ℕ) (q : K[X]) (k : ℕ) : momR ν q k = Lmom ν (q * X ^ k) := rfl

theorem momR_zero_poly (ν : ℕ) : momR ν (0 : K[X]) = 0 := by
  funext k; simp [momR]

theorem momR_add (ν : ℕ) (q q' : K[X]) : momR ν (q + q') = momR ν q + momR ν q' := by
  funext k; simp [momR, add_mul]

theorem momR_smul (ν : ℕ) (c : K) (q : K[X]) : momR ν (c • q) = c • momR ν q := by
  funext k; simp [momR]

theorem momR_sub (ν : ℕ) (q q' : K[X]) : momR ν (q - q') = momR ν q - momR ν q' := by
  funext k; simp [momR, sub_mul]

theorem momR_X_mul (ν : ℕ) (q : K[X]) (k : ℕ) : momR ν (X * q) k = momR ν q (k + 1) := by
  simp only [momR, pow_succ]
  congr 1
  ring

/-- `C^*` on a polynomial weight: `t·(q ω_ν) = (t q) ω_ν`. -/
theorem adjC_momR (ν : ℕ) (q : K[X]) : adjC (momR ν q) = momR ν (X * q) := by
  funext k; exact (momR_X_mul ν q k).symm

/-- p2d's A0l: the weight of `(C - y) u` is `(t - y) q ω_ν`. -/
theorem momR_shift (ν : ℕ) (q : K[X]) (y : K) (k : ℕ) :
    momR ν q (k + 1) - y * momR ν q k = momR ν ((X - C y) * q) k := by
  rw [← momR_X_mul]
  simp only [momR, sub_mul, map_sub, mul_assoc, Lmom_C_mul]

/-- `∫ (q ω_ν) h = L_ν(q h)`. -/
theorem pair_momR (ν : ℕ) (q h : K[X]) : pair (momR ν q) h = Lmom ν (q * h) := by
  sorry

/-- Bridge to part b's `momP ν d q k = ∑_{i ≤ d} q_i catMom ν (k+i)` (interface fix 15). -/
theorem momR_eq_sum_coeff (ν d : ℕ) (q : K[X]) (hq : q.natDegree ≤ d) (k : ℕ) :
    momR ν q k = ∑ i ∈ range (d + 1), q.coeff i * catMom ν (k + i) := by
  sorry

/-- `(t - c)` against `ω_N`: `L_N((t-c)h) = (1-c) L_N h - (N+1) L_{N+1} h` (fix 14; with `N = n+j`
this is `(1-c)H_j - (n+j+1)H_{j+1}` for `H_j = Lmom (n+j) h`). -/
theorem Lmom_X_sub_C_mul [CharZero K] (N : ℕ) (c : K) (h : K[X]) :
    Lmom N ((X - C c) * h) = (1 - c) * Lmom N h - ((N : K) + 1) * Lmom (N + 1) h := by
  rw [sub_mul, map_sub, Lmom_X_mul, Lmom_C_mul]
  ring

/-- `(1-t) ω_n = (n+1) ω_{n+1}` paired with `g`. -/
theorem Lmom_one_sub_mul [CharZero K] (n : ℕ) (g : K[X]) :
    Lmom n ((1 - X) * g) = ((n : K) + 1) * Lmom (n + 1) g := by
  rw [sub_mul, one_mul, map_sub, Lmom_X_mul]
  ring

/-- `L_n((1-t)^j g) = (n+j)!/n! · L_{n+j}(g)` (fix 14). -/
theorem Lmom_one_sub_pow_mul [CharZero K] (n j : ℕ) (g : K[X]) :
    Lmom n ((1 - X) ^ j * g) = (((n + j).factorial : K) / (n.factorial : K)) * Lmom (n + j) g := by
  sorry

/-- The weight `(1-t) q ω_ν` is `(ν+1) q ω_{ν+1}`. -/
theorem momR_one_sub [CharZero K] (ν : ℕ) (q : K[X]) :
    momR ν ((1 - X) * q) = ((ν : K) + 1) • momR (ν + 1) q := by
  funext k
  simp only [momR, Pi.smul_apply, smul_eq_mul, mul_assoc, Lmom_one_sub_mul]

/-- p2d's A0m (interface fix 4), `J^*` on a polynomial weight: `J^*((1-t)^n q) = (1-t)^{n+1} q'`. -/
theorem momR_peel [CharZero K] (n : ℕ) (q : K[X]) (k : ℕ) :
    momR n q (k + 1) / ((k : K) + 1) = momR (n + 1) (peelPoly n q) k := by
  sorry

theorem adjA_momR [CharZero K] (n : ℕ) (q : K[X]) : adjA (momR n q) = momR (n + 1) (peelPoly n q) := by
  funext k; exact momR_peel n q k

theorem peelPoly_natDegree_le (n : ℕ) (q : K[X]) : (peelPoly n q).natDegree ≤ q.natDegree := by
  sorry

theorem peelPoly_ne_zero [CharZero K] (n : ℕ) {q : K[X]} (hq : q ≠ 0) : peelPoly n q ≠ 0 := by
  sorry

end RK

end
