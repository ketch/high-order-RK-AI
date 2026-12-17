import Mathlib
import RKBound.Matrix

/-!
# Attainment of the stage bounds of orders 5–8: statements (part att)

Written by `lean/notes/short/attain/gen_spec.py` (the tableau entries come from the input files by program).

* `RealStages p`: the numbers of stages of explicit real Runge–Kutta methods (strictly lower triangular `M`)
  satisfying every rooted-tree order condition through order `p` (`RK.MHasOrder`).
* Explicit tableaux: Lawson's (6, 5) (member gamma = 1/4, sigma = 1/32 of his family, as given by Ruuth and Spiteri; `erk5` of `figures/structure/rkstruct.py`), Butcher's (7, 6), F4 of rk79-structure (9, 7), Cooper–Verner (11, 8) with
  `Real.sqrt 21`.
* Targets: `OrderStatement p M b` (`StrictLower` and `MHasOrder`) for each tableau, and
  `IsLeast (RealStages p) n` for `(p, n) = (5, 6), (6, 7), (7, 9), (8, 11)`.
-/

namespace RKShort.Attain

noncomputable section

/-- Stage numbers of explicit real Runge–Kutta methods of order (at least) `p`, all rooted trees. -/
def RealStages (p : ℕ) : Set ℕ :=
  {s | ∃ (M : Matrix (Fin s) (Fin s) ℝ) (b : Fin s → ℝ), RK.StrictLower M ∧ RK.MHasOrder M b p}

/-- The tableau `(M, b)` is explicit and has order (at least) `p`, all rooted trees. -/
def OrderStatement {s : ℕ} (p : ℕ) (M : Matrix (Fin s) (Fin s) ℝ) (b : Fin s → ℝ) : Prop :=
  RK.StrictLower M ∧ RK.MHasOrder M b p


/-- Coefficient matrix `A` of the 6-stage method of order 5 `erk5`.
Source: the member gamma = 1/4, sigma = 1/32 of the 6-stage order-5 family of J. D. Lawson (SIAM J. Numer. Anal. 3 (1966) 593–597), as given by Ruuth and Spiteri (SIAM J. Numer. Anal. 42 (2004), eq. (2.4)); `erk5` in figures/structure/rkstruct.py: `_classical("erk5")` (lines 113–116), via `lean/notes/short/attain/erk5.txt` (written by `mk_rkstruct_inputs.py`) (data lines 1–17 of the input file, md5 6e2286d67e87e9876717d85b6c5e50c2).
Entries written by `lean/notes/short/attain/gen_spec.py` from the input file. -/
def erk5A : Matrix (Fin 6) (Fin 6) ℝ := !![
  0, 0, 0, 0, 0, 0;
  1/4, 0, 0, 0, 0, 0;
  1/8, 1/8, 0, 0, 0, 0;
  0, -1/2, 1, 0, 0, 0;
  3/16, 0, 0, 9/16, 0, 0;
  -3/7, 2/7, 12/7, -12/7, 8/7, 0]

/-- Weights `b` of `erk5` (same source as `erk5A`). -/
def erk5b : Fin 6 → ℝ := ![7/90, 0, 16/45, 2/15, 16/45, 7/90]

/-- Coefficient matrix `A` of the 7-stage method of order 6 `butcher6`.
Source: Butcher's 7-stage method of order 6: `figures/structure/rkstruct.py`, `_classical("erk6")` (lines 117–120), via `lean/notes/short/attain/erk6.txt` (written by `mk_rkstruct_inputs.py`) (data lines 1–24 of the input file, md5 c13d1265ea802cf2c040c4a6dd834ee2).
Entries written by `lean/notes/short/attain/gen_spec.py` from the input file. -/
def butcher6A : Matrix (Fin 7) (Fin 7) ℝ := !![
  0, 0, 0, 0, 0, 0, 0;
  1/3, 0, 0, 0, 0, 0, 0;
  0, 2/3, 0, 0, 0, 0, 0;
  1/12, 1/3, -1/12, 0, 0, 0, 0;
  -1/16, 9/8, -3/16, -3/8, 0, 0, 0;
  0, 9/8, -3/8, -3/4, 1/2, 0, 0;
  9/44, -9/11, 63/44, 18/11, 0, -16/11, 0]

/-- Weights `b` of `butcher6` (same source as `butcher6A`). -/
def butcher6b : Fin 7 → ℝ := ![11/120, 0, 27/40, 27/40, -4/15, -4/15, 11/120]

/-- Coefficient matrix `A` of the 9-stage method of order 7 `rk79F4`.
Source: F4 of github.com/Shonanu/rk79-structure, commit ef605e6a, Apache-2.0, via data/rk79_F4_order7.txt (data lines 7–51 of the input file, md5 373434bd86842c2e03d4b3061af3b172).
Entries written by `lean/notes/short/attain/gen_spec.py` from the input file. -/
def rk79F4A : Matrix (Fin 9) (Fin 9) ℝ := !![
  0, 0, 0, 0, 0, 0, 0, 0, 0;
  3/4, 0, 0, 0, 0, 0, 0, 0, 0;
  31/270, 7/135, 0, 0, 0, 0, 0, 0, 0;
  -1/12, 1/21, 15/28, 0, 0, 0, 0, 0, 0;
  -136391/329280, -336023/1152480, 205755/153664, -22011/54880, 0, 0, 0, 0, 0;
  -4147489/23671443, 8852980/12952299, 5144370/7890481, -5775528/7890481, -67784640/228823949, 0, 0, 0, 0;
  14051/18750, -781008028/9224446875, 12117858/19586875, 7144/9375, -107370368/243436875, -8845229201/10996631250, 0, 0, 0;
  107/810, -215635661/1195488315, -2642588/5358969, 784/1215, 35177967104/135441655767, 861761264447/3405427968195, 28153750/129936231, 0, 0;
  -11/18, 18536/34191, 3635/2299, -16/27, -638912960/4564433511, 6046639355/101356081002, -809375/1604151, 14985/22523, 0]

/-- Weights `b` of `rk79F4` (same source as `rk79F4A`). -/
def rk79F4b : Fin 9 → ℝ := ![1/20, -2368/132965, 8991/32186, 16/45, 68841472/4564433511, -22164361129/1013560810020, 578125/6416604, 8991/45046, 1/20]

/-- Coefficient matrix `A` of the 11-stage method of order 8 `cooperVerner8`.
Source: Cooper and Verner's 11-stage method of order 8 (1972), entries `u + v √21`: `figures/structure/rkstruct.py`, `_classical` default branch (lines 121–134), via `lean/notes/short/attain/erk8.txt` (written by `mk_rkstruct_inputs.py`, with `w = √21`) (data lines 1–45 of the input file, md5 1c71f2c03cb05a79f2825de54ca2bf20).
Entries written by `lean/notes/short/attain/gen_spec.py` from the input file. -/
def cooperVerner8A : Matrix (Fin 11) (Fin 11) ℝ := !![
  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0;
  1/2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0;
  1/4, 1/4, 0, 0, 0, 0, 0, 0, 0, 0, 0;
  1/7, -1/14 - 3/98 * Real.sqrt 21, 3/7 + 5/49 * Real.sqrt 21, 0, 0, 0, 0, 0, 0, 0, 0;
  11/84 + 1/84 * Real.sqrt 21, 0, 2/7 + 4/63 * Real.sqrt 21, 1/12 - 1/252 * Real.sqrt 21, 0, 0, 0, 0, 0, 0, 0;
  5/48 + 1/48 * Real.sqrt 21, 0, 1/4 + 1/36 * Real.sqrt 21, -77/120 + 7/180 * Real.sqrt 21, 63/80 - 7/80 * Real.sqrt 21, 0, 0, 0, 0, 0, 0;
  5/21 - 1/42 * Real.sqrt 21, 0, -48/35 + 92/315 * Real.sqrt 21, 211/30 - 29/18 * Real.sqrt 21, -36/5 + 23/14 * Real.sqrt 21, 9/5 - 13/35 * Real.sqrt 21, 0, 0, 0, 0, 0;
  1/14, 0, 0, 0, 1/9 - 1/42 * Real.sqrt 21, 13/63 - 1/21 * Real.sqrt 21, 1/9, 0, 0, 0, 0;
  1/32, 0, 0, 0, 91/576 - 7/192 * Real.sqrt 21, 11/72, -385/1152 - 25/384 * Real.sqrt 21, 63/128 + 13/128 * Real.sqrt 21, 0, 0, 0;
  1/14, 0, 0, 0, 1/9, -733/2205 - 1/15 * Real.sqrt 21, 515/504 + 37/168 * Real.sqrt 21, -51/56 - 11/56 * Real.sqrt 21, 132/245 + 4/35 * Real.sqrt 21, 0, 0;
  0, 0, 0, 0, -7/3 + 7/18 * Real.sqrt 21, -2/5 + 28/45 * Real.sqrt 21, -91/24 - 53/72 * Real.sqrt 21, 301/72 + 53/72 * Real.sqrt 21, 28/45 - 28/45 * Real.sqrt 21, 49/18 - 7/18 * Real.sqrt 21, 0]

/-- Weights `b` of `cooperVerner8` (same source as `cooperVerner8A`). -/
def cooperVerner8b : Fin 11 → ℝ := ![1/20, 0, 0, 0, 0, 0, 0, 49/180, 16/45, 49/180, 1/20]

/-! ## Targets -/

/-- `erk5A`, `erk5b` is explicit and has order 5. -/
def erk5Statement : Prop := OrderStatement 5 erk5A erk5b

/-- `butcher6A`, `butcher6b` is explicit and has order 6. -/
def butcher6Statement : Prop := OrderStatement 6 butcher6A butcher6b

/-- `rk79F4A`, `rk79F4b` is explicit and has order 7. -/
def rk79F4Statement : Prop := OrderStatement 7 rk79F4A rk79F4b

/-- `cooperVerner8A`, `cooperVerner8b` is explicit and has order 8. -/
def cooperVerner8Statement : Prop := OrderStatement 8 cooperVerner8A cooperVerner8b

/-- The fewest stages of an explicit real method of order 5 is 6. -/
def Least5Statement : Prop := IsLeast (RealStages 5) 6

/-- The fewest stages of an explicit real method of order 6 is 7. -/
def Least6Statement : Prop := IsLeast (RealStages 6) 7

/-- The fewest stages of an explicit real method of order 7 is 9. -/
def Least7Statement : Prop := IsLeast (RealStages 7) 9

/-- The fewest stages of an explicit real method of order 8 is 11. -/
def Least8Statement : Prop := IsLeast (RealStages 8) 11

end

end RKShort.Attain
