# Blueprint: the growth bounds of FINDINGS 153, 160, 163 in Lean

Date: 2026-12-18. One agent (blueprint only; not checked). Folder for the Lean files: `lean/RKShort/Growth/` (library
`RKShort`, helper prefix `gr_`, public names `Gr…`/`gr…` in namespace `RKShort`). Field: every field `K` of
characteristic 0. Note: `RKShort/Growth.lean` (lem:growth) already exists; the new modules are `RKShort.Growth.*`.

Labels: [P] proved by hand in the source; [X] exact computation; [Q] quoted; [B] statement made for this blueprint
(a reformulation that the Lean proof will have to establish). Sources, with the short names used below:

| short | file | checked in |
|---|---|---|
| [SP] | `writeup/proof/short_proofs.tex` (in Lean: `RKShort`) | Lean |
| [S2] | `realization/superlinear/step_two/NOTES.md` | `realization/checks/step_two/CHECK.md` |
| [CE] | `realization/checks/order16_end/CHECK.md` (the first ten stages, Sections 1, 3, 6) | (is itself a check; reread in [16b] and [G9b]) |
| [16b] | `realization/one_more/order16_29b/NOTES.md` (Sections 1, 3.1-3.3, Lemma 3, Lemma 4) | `checks/order16_lower_a,b`, `cgpt/order16-proof-check` |
| [O12] | `realization/order12/NOTES.md`, Section 2 (h != 0 gives dim hat-F_5 >= 6) | `realization/checks/order12/CHECK_ORDER12.md` (Section 4 writes out step (iv)) |
| [G9] | `realization/growth9/NOTES.md` (Lemmas 1-3, Propositions 4, 5) | `checks/growth9`, `checks/growth9b`, `cgpt/growth9-proof-check` |
| [G9b] | `realization/growth9b/NOTES.md` (Theorem 1: d_9 >= 14) | same |
| [G10] | `realization/growth10/NOTES.md` (Theorem 1: d_(k+2) >= d_k+5, k >= 9) | `checks/growth10/CHECK.md` = [C10], `cgpt/growth10-proof-check` |
| [C11] | `realization/checks/growth11a/CHECK.md` (Sections 2.2, 3) | |
| [G12] | `realization/growth12/NOTES.md` (Theorem 1: d_10 >= 17; Theorem 2: d_10 >= d_8+5) | `checks/growth12a,b` |

## 0. Summary and recommendation

* **The three bounds are not independent.** FINDINGS 160 (6q-19) = [G10] Theorem 1 *plus* d_9 >= 14 (FINDINGS 153);
  FINDINGS 163 (6q-18) = 153 + 160 + both theorems of [G12]. Section 2 gives the bound obtained from each subset.
* **Recommendation: formalize [G10] Theorem 1 first, for k >= 9, by hand** (with the repairs [C10] 2.1 and 2.2, which make
  Section 6 of [G10] and its Groebner computation unnecessary). It is stated and proved for any `Sit` (TeX situations
  (i)-(iii)) plus one extra field (polynomial separation, Section 4), so it applies at both ends without the
  case analysis of the first stages. Alone it gives, by the count of `Higher.lean`,
  **6q - 21 for p = 2q >= 20 and 6q - 18 + (q mod 2) for p = 2q+1 >= 19** [X, `count_check.py`], i.e. q - 10 more
  stages than the 5q - 11 now in Lean (p = 22: 45 instead of 44; p = 40: 99 instead of 89; p = 100: 279 instead of 239).
  FINDINGS 153 alone gives only +2 at every order and needs far more case-specific work (Section 6).
* Second step (Section 7.1): [G12] Theorem 2 (no growth 2, 2 at k = 8), also general in `Sit`: with it 6q - 20 and
  6q - 16 - (q mod 2). Only after that the end-specific parts: [G9b] (d_9 >= 14) and [G12] Theorem 1 (d_10 >= 17).
* Size estimates (Section 9): [G10] part about 7,000 Lean lines (range 5,500-9,000); [G12] Theorem 2 about +2,500;
  [G9b] about 8,000-11,000 (plus the hat-side lemma of [O12], about 1,500); [G12] Theorem 1 about +4,000.
  For comparison: all of `RKShort` now has about 12,500 lines.
* The superlinear bound being formalized in `RKShort/Superlinear/` ((2/3)(q-3)^(3/2) - q/2) is larger than 6q - 21
  only from q = 98 (p = 196) on [P, arithmetic], so the linear bounds are the stronger Lean results for p < 196.
* Gaps (Section 8): no error found; three places in [G10]/[S2] need statements that the notes leave implicit
  (exhaustion of F_(k+2), multiplicities in (Q5), the event bookkeeping of [G10] Section 5). All are closed in the
  checks or by short arguments given below.

## 1. Setting of the notes vs. RKShort

The notes work with a triple (A, D, z) ("types I, II, III" of `realization/growth/PROOF.md`), F_k, and rows on the stages
after o (o = 1 or 0). This is exactly `RKShort.Sit` (`RKShort/Situation.lean`, frozen):

| notes | Lean (`Sit` field or existing declaration) |
|---|---|
| A, D = diag(d), z, F_k, p, o | `S.A`, `diagonal S.d`, `S.z`, `S.F k`, `S.p`, `S.s0` (0-based; relevant stages are the indices `i >= s0`) |
| (F1) column eigenvector in F_k is 0 | `S.col_eig` |
| (F2) = (K0): row orthogonal to F_2 with uA = 0, uD = la u is 0 | `S.row_eig` |
| (F3) the zero column does not have the polynomial t^l | `S.pow_notMem` |
| (F4) A F_k, D F_k in F_(k+1); residuals | `S.A_mem`, `S.D_mem`, `S.resid`, `S.delta` |
| lem:growth, lem:two | `S.growth`, `S.two` (`Two.lean`), iterated: `Sit.tz_iter` (`Higher.lean`) |
| rows uA, u(D - c) on relevant stages, orthogonality | `restrFrom`, `relAnn`, `Annihilates`; `two_annih_A`, `two_annih_D`, `two_supp_A`, `two_supp_D` (`OneStep.lean`) |
| moments nu_j(r) = r D^j z / j! and (1) of [S2] | `Sit.twoMom`, `two_mom_succ`, `two_shift` (`Two.lean`); `two_z_irrel` (D^j z = 0 at irrelevant stages, j >= 1) |
| situations of a minimal tableau | `IsMinimal.exists_sit` (i), `IsMinimal.exists_moved` + `IsMinimal.exists_sit_last` (ii), `IsMinimal.exists_sit_noEig` (iii); `GTab.trA/trD/trZ/trF` (`SitTr.lean`) |
| pivots, M_s, dim(U cap M_s) | `slM`, `slDim`, `sl_dim_succ_le`, `sl_dim_antitone`, `sl_finrank_restr` (`Superlinear/Pivot.lean`) |
| C diagonalizable + A nilpotent + CA - AC = A^2 => A^2 = 0 | `sl_sq_eq_zero`, `sl_eigen_decomp`, `sl_comm_pow` (`Superlinear/Nilp.lean`) |
| J, the relation tJ - Jt = J^2 | `RK.polyJ` (a linear map), `RK.polyJ_X_mul`, `sl_X_pow_dvd_J` |
| lem:sep (polynomials unique) | `HasOrder.colPoly_unique` (2l <= p), `HasOrder.rowPoly_unique` (2k+1 <= p) (`Sep.lean`) |
| count | `HasOrder.cut_E`, `HasOrder.finrank_E`, `IsMinimal.end_a/end_b`, `cnt_finrank_sup_span`, `IsMinimal.typezero`, `tz_Fhat_chain`, `refl_isMinimal`, `finrank_refl_F`, `exists_isMinimal`, `hasOrder_classicalTab_iff` |

What `Sit` lacks for the growth proofs is the separation of polynomials (U_j(n) = 0 for 2j <= p: "N >= min(k, p-k)"
of [S2]). Section 4 adds it as one field.

Index conventions for the blueprint: stages are 0-based `Fin n`; "R_j(s)" below means rows supported on the relevant
stages with index `< s` (the notes' R_j(s) with 1-based s inclusive). "Stage s" means index s.

## 2. Which facts give which bound [X]

`count_check.py` (this folder) redoes the count of `Higher.lean` with optional facts; it reproduces the current Lean
bounds and FINDINGS 153, 160, 163 exactly (controls in the file), and checks the closed forms for 18 <= p <= 100.

| facts added to Lean's lem:two count | p = 18..24 | p = 40 | p = 100 | closed form |
|---|---|---|---|---|
| none (Lean now) | 34 37 39 42 44 47 49 | 89 | 239 | 5q-11, 5q-8 |
| [G10] Thm 1, k >= 9 ("g10") | 34 37 39 42 45 49 51 | 99 | 279 | **6q-21**; 6q-18+(q mod 2) |
| g10 + [G12] Thm 2 ("k8") | 34 37 40 44 46 49 52 | 100 | 280 | 6q-20; 6q-16-(q mod 2) |
| d_9 >= 14 at the left end only | 35 38 40 43 45 48 50 | 90 | 240 | 5q-10, 5q-7 |
| d_9 >= 14 at both ends (FINDINGS 153) | 35 39 41 44 46 49 51 | 91 | 241 | 5q-9, 5q-6 |
| 153 + g10 (FINDINGS 160) | 35 39 41 44 47 51 53 | 101 | 281 | 6q-19, ... |
| 153 + g10 + k8 + d_10 >= 17 (FINDINGS 163) | 35 39 42 46 48 51 54 | 102 | 282 | 6q-18, ... |

"Both ends" for d_9 >= 14 needs, at the right end: h = 0, the reflection (`refl_isMinimal`); h != 0 with an end column,
the lemma of [O12] (dim hat-F_5 >= 6, then lem:two); h != 0 without one, `IsMinimal.typezero` (already in Lean) and, for
odd p, lem:two at k = 4 in situation (iii) ([CE], Section 6). The general facts g10 and k8 hold in every `Sit` and need
none of this.

## 3. Dependency graph

```
                         Sit (Lean) + sep (Sec. 4) + lifts (Sec. 4)
                                        |
             [S2] Sec. 1-3: kinds of stages, (Q1)-(Q6), blocks (Q5)        [G9] Lemma 1 (monomials)
                     |                       \                                   |
   [G10] Lemmas 1, 2, 3 (+[C10] 2.1)   [G10] Lemma 6 (4.3)  [C10] Lemma 6'      [G10] Lemma 5 (+[C11] 2.2 exhaustion)
                     \                         |               |                 /
                      [G10] Lemma 4 (ii) ------+---------------+----------------+
                                               |
                         [G10] Theorem 1, k >= 9  ==>  count: 6q-21 / 6q-18+(q mod 2)      <-- RECOMMENDED (Sec. 5)
                                               |
   [G9] Lemma 3 (a) (special planes) + [C11] Sec. 3 (annihilators) + [G12] Lemmas 3, 4 + [G9] Prop. 4 level 1
                                               |
                         [G12] Theorem 2 (k = 8)   ==>  6q-20 / 6q-16-(q mod 2)                (Sec. 7.1)

   [SP] lem:opening, lem:six, lem:onestep (Lean) -> [CE] Sec. 3 (stages 6..10, Lemmas 1-3, Cor.) -> [16b] 3.2(a), 3.3
   [16b] Lemma 3 (2nd-order relations) -> [G9] Lemma 2 (L2);  [G9] (F), (Inj), (E), (Z0), Lemma 3 (a)(b), Prop. 4, Prop. 5 (P5)
        -> [G9b] Prop. 2, Sec. 2 (O2), Sec. 3 (O1), Sec. 4.1 [X], 4.2 [X]  -> [G9b] Theorem 1: d_9 >= 14 (left end)  (Sec. 6)
   [O12] Sec. 2 (shifted opening + six in situation (ii)) ; [CE] Sec. 6 (lem:two at k = 4, situation (iii))  -> right end
        => FINDINGS 153: 35, 5q-9, 5q-6;  with g10: FINDINGS 160
   [G9b] (up to (P5)) + [16b] Lemma 4 + [G9] Props. 4, 5 + [G12] Sec. 4-5 [X: algebra.py] -> [G12] Theorem 1 (d_10 >= 17)
        => FINDINGS 163 (with 153, g10, k8)                                                          (Sec. 7.2)
```

## 4. Common Lean setting (file `Growth/Defs.lean`)

All definitions for a `S : Sit K n` and a degree j; no `sorry` in definitions.

* `grD S := diagonal S.d`; `grJ := RK.polyJ`; `grV j : Submodule K K[X]` = polynomials of degree <= j with constant
  term 0 (V_j, dimension j).
* `grRows S j s : Submodule K (Fin n → K)`: rows `u` with `u i = 0` for `i < S.s0` and for `s <= i`, and
  `Annihilates u (S.F j)` (R_j(s)). Inclusions `grRows (j+1) s ≤ grRows j s` from `F_mono`.
* `grAct S u : K[X] →ₗ[K] K`, `f ↦ u ⬝ᵥ (aeval (grD S) f *ᵥ S.z)` (the action of a row on V_j).
* `grU S j s : Submodule K K[X]` := `{f ∈ grV j | ∀ u ∈ grRows S j s, grAct S u f = 0}` (U_j(s)).
* `grX S j s` := `{u ∈ grRows S j s | ∀ f ∈ grV j, grAct S u f = 0}` (X(s), K_j(s) of [G9]).
* `grJump S j i : Prop` := `finrank (grRows S j (i+1)) = finrank (grRows S j i) + 1` (stage i is relevant and not a pivot
  of F_j). Kinds for fixed k: `grAlpha` (jump at k, not at k+1), `grBeta` (jump at k+1, not k+2), `grRho` (jump at k+2).
* `grExh S j s : Prop` := `slDim (S.F j) s = 0` (F_j exhausted at s: every column of F_j vanishing before s is 0).
* `grQ1 W := W ⊔ W.map (lmul X) ⊔ W.map grJ`; `grQ2 W := grQ1 (grQ1 W)`.
* `grE S j : Submodule K (Fin n → K)` := span of `word_S w *ᵥ S.z`, |w| <= j, with `word_S` built from `S.A`,
  `grD S` as `GTab.word` is.
* **`GSit K n`** := `Sit K n` plus one field
  `sep : ∀ j, 2 * j + 1 ≤ p → ∀ f : K[X], f.natDegree ≤ j → f.coeff 0 = 0 → aeval (diagonal d) f *ᵥ z ∈ F j → f = 0`
  ([S2], "N >= min(k,p-k)"; [C10] "U_j(n) = 0 for 2j <= p"). `2j + 1 <= p` (not 2j <= p) because Lean's
  `rowPoly_unique` has it; it is enough for every use in the count (Section 5.6).

Basic API (file `Growth/Basic.lean`), all [B] reformulations of facts used silently in the notes:

| Lean name | statement | source / proof | size |
|---|---|---|---|
| `gr_rows_succ` | `finrank (grRows j (i+1)) ≤ finrank (grRows j i) + 1`, with equality iff `s0 ≤ i` and `slDim (F j) i = slDim (F j) (i+1)` | duality of `sl_finrank_restr`; [S2] Sec. 1 "last stages" | 150 |
| `gr_rows_total` | `finrank (grRows j n) + finrank (F j) = n - s0` | `relAnn` dimension, `F_irrel` | 80 |
| `gr_act_A`, `gr_act_D` | for `u ∈ grRows (j+1) s`, `f ∈ grV j`: `grAct (restrFrom s0 (u ᵥ* A)) f = grAct u (grJ f)`, `grAct (restrFrom s0 (u ᵥ* D)) f = grAct u (X * f)` | (1) of [S2]; from `two_shift`, `two_mom_succ`, `two_z_irrel` | 150 |
| `gr_U_end` | `GSit`: `2j+1 ≤ p → grU j n = ⊥` | `sep` + finite duality (a vector vanishing at irrelevant stages that every row of `relAnn s0 (F j)` kills lies in `F j`) | 150 |
| `gr_lift` | if `grExh (j') s` for some j' >= j, then for `f ∈ grU j s` there is a unique x with `x i = 0` for `i < s` and `x - aeval D f *ᵥ z ∈ F j` (no claim x ∈ `grE j`: checker's R1); `A x`, `D x` are the lifts of `grJ f`, `X * f` | duality + `gr_alg` below; [G9b] Sec. 1, [G10] Lemma 5 | 250 |
| `gr_alg` | for every word expression y of length <= l: `col_S y - aeval D (colPoly y) *ᵥ z ∈ F l` (no order needed) | rewriting with `resid`, `delta`, `A_mem`, `D_mem`; pattern of `Pair.lean` | 200 |
| `gr_Z_mem` | `(A^2 - D A + A D) *ᵥ x ∈ F (l+2)` for `x ∈ grE l` | `gr_alg`, `RK.polyJ_X_mul` (J^2 - tJ + Jt = 0) | 80 |
| `gr_node` ((D) of [G9b], (N) of [G11]) | if `u` ends at `e` and `restrFrom s0 (u ᵥ* D) = c • u + u'` with `u'` ending before `e`, then `c = d e` and `u' i = 0` whenever `d i = c` | diagonal D | 60 |
| `gr_exh_last` ([C11] 2.2) | `j + 1 ≤ p - 1`: the last pivot of `F (j+1)` is after the last pivot of `F j`; hence F_(k+2) is exhausted at s once the last beta (for k) is before s | `col_eig` (F1) | 120 |

Instances (file `Growth/Instances.lean`): `IsMinimal.exists_gsit` (situation (i): `sep` from `colPoly_unique`, since
`aeval C f *ᵥ η` is the column of the expression `∑ f_a [C^a]` with `colPoly = f`); `IsMinimal.exists_gsit_eig` and
`exists_gsit_noEig` (situations (ii), (iii): `sep` from `rowPoly_unique` for `T'` resp. `T`, with the mirror
`f ↦ f.comp (1 - X)` because D = I - C in transposed coordinates; cf. `refl_Jstar_comp` used by the Superlinear row
instance). Each returns the `GSit` together with the `finrank` equalities that `Higher.lean` uses. Size about 500.

## 5. Part G10 (recommended): d_(k+2) >= d_k + 5 for k >= 9

Public statement (file `Growth/Thm.lean`):

```lean
def GrowthFiveStatement (S : GSit K n) : Prop :=
  ∀ k, 9 ≤ k → 2 * (k + 1) + 1 ≤ S.p → finrank K (S.F k) + 5 ≤ finrank K (S.F (k + 2))
theorem GSit.growth_five [CharZero K] (S : GSit K n) : GrowthFiveStatement S
```

Throughout 5.1-5.5: k >= 9, 2(k+1)+1 <= p, and (by contradiction) d_(k+2) <= d_k + 4; by `S.two` at k and k+1
(k+6 <= p) there are exactly two alpha and two beta stages. x(s) = finrank (grU k s), b(s) = finrank (grU (k+1) s) - x(s);
x(s0) = k, b(s0) = 1, x(n) = 0 (`gr_U_end`).

### 5.1 Events and [S2] facts (file `Growth/Events.lean`)

| name | statement [B unless noted] | source | size |
|---|---|---|---|
| `gr_event` | for a relevant stage s, (x, b) changes from s to s+1 in one of the ways of the table of [G10] Sec. 1 (alpha new: x-1, b+1; alpha old: x, b unchanged and X(s+1) != 0; beta/rho new: x-1; beta/rho down: x, b-1; no effect only if X(s) != 0); pivots of F_k change nothing | [G10] Sec. 1, [S2] Sec. 1 "kinds"; [C10] table row 1 | 300 |
| `gr_new_count` | k = number of new stages (all kinds) | x goes from k to 0 | 50 |
| (Q1) `gr_first_X` | X(s) = 0 and X(s+1) != 0 => stage s is an old alpha or a down stage; R_k(s) = 0 before the first alpha; the first stage of R_(k+1) is a beta | [S2] 3(a)-(c) | 150 |
| (Q6) `gr_inj_A`, `gr_Q6` | X(s) = 0 => `u ↦ restrFrom s0 (u ᵥ* A)` is injective on R_(k+1)(s); for f in R_(k+2)(s): `fDA = fAD + fA^2` on relevant stages | [S2] 3(d) | 150 |
| (Q2) `gr_one_beta` | X(s) = 0 and exactly one beta < s => dim R_(k+1)(s) <= 2; if = 2 (rows g, rho): rho A = g, rho D = xi rho, g D = xi g - g A | [S2] Lemma 3 in the sharpened form of `checks/step_two/CHECK.md` | 250 |
| (Q3) `gr_one_alpha` | X(s) = 0 and exactly one alpha < s, at most two beta => dim R_k(s) <= 3; if the rows are alpha, beta, rho, rho acts on V_k as a multiple of f ↦ f(xi), xi != 0 | [S2] Lemma 4 (case (a) uses Step 5 of lem:two: reuse `two_step5_alg`, `TwoAlg.lean`; case (b) moment recurrences (4), (5)) | 600 |
| (Q4) `gr_monomial_block` | W ≤ grV k, W != 0, finrank (grQ1 W) = finrank W + 1 => W = X^d · P_m (d >= 1); in a block with b = 1 at most one stage is new | [S2] Lemma 2 (pure polynomial algebra; roots in an algebraic closure: use `Polynomial.Splits` over `AlgebraicClosure K` or argue with multiplicities over K) | 350 |
| (Q5) `gr_block` | if no stage in [s1, s2) is alpha or down: (a) U_k(s1) ∩ U_(k+1)(s2) = U_k(s2), U_(k+1)(s1) = U_k(s1) + U_(k+1)(s2); (b) every u in U_k(s1) is v + sum over the nodes lam of new stages of u_lam, v in U_k(s2), u_lam in U_k(s1), (X - lam) u_lam in U_(k+1)(s2); (c) for each lam, the dimension of {u in U_k(s1): (X-lam)u in U_(k+1)(s2)} modulo U_k(s2) is at most the number of new stages with node lam | [S2] Sec. 1 "blocks", [C10] table row (Q5); `sl_eigen_decomp` on the quotient. (c) is needed in [G10] Lemma 4 (ii) and is only implicit there | 500 |

### 5.2 Polynomial lemmas (file `Growth/Poly.lean`; no tableau)

A *state* is a pair W ≤ W1 of subspaces of K[X] with W ≤ grV k, W1 ≤ grV (k+1), grQ1 W ≤ W1,
finrank W1 = finrank W + 2. `Phi c W : Submodule K (Module.Dual K W1)` := the f with f(Jw) = 0 and f((X - c)w) = 0
for w in W; `Sigma W` := the c with some f in Phi c W not 0 on W; *regular* := W1 = grQ1 W. A *run* is a finite
sequence of states with functionals f_i in Phi c_i W_i, f_i not 0 on W_i, W_(i+1) = W_i ∩ ker f_i,
W1_(i+1) = W1_i ∩ ker f_i.

| name | statement | source | size |
|---|---|---|---|
| `gr_L1` | W regular, dim W >= 2: (i) for c != c', nonzero f in Phi c, f' in Phi c' are independent on W; (ii) Sigma W has at most two elements, 0 is one of them, and f_0 = "coefficient of t^o" (o the least order in W) is in Phi 0; (iii) dim Phi 0 W = 2 => W is spanned by monomials | [G10] Lemma 1; [C10] 1.1 | 400 |
| `gr_L2` | W regular, dim W >= 3, c in Sigma W, c != 0, f in Phi c W => Sigma (W ∩ ker f) ⊆ {0, c} | [G10] Lemma 2 (downward induction on dim W inside a fixed V_D; Case 2 is the recurrence (2.2), divisions checked in [C10] 1.1) | 700 |
| `gr_mono_run` | a run that reaches a state spanned by monomials uses only the node 0 at later states with dim W >= 2 | [C10] 2.1 (replaces the false sentence of [G10] Lemma 4 (ii)) | 300 |
| `gr_L3` | in a run, all nonzero nodes used at states with dim W >= 2 are equal | [G10] Lemma 3 + `gr_mono_run` | 400 |
| `gr_L4i` | in a run (no alpha, no down), if the node 0 is used twice, W is spanned by monomials at one of the two states | [G10] Lemma 4 (i) (uses (Q5) (b) only through orders at 0) | 250 |

Bridge `gr_run_of_stages` [B] (file `Growth/Bridge.lean`, about 250 lines): while b = 2 and no alpha comes, the new
beta/rho stages after s give a run starting at (U_k(s), U_(k+1)(s)): the row of the new stage, restricted to
U_(k+1)(s), lies in Phi c (c its node) by `gr_act_A`, `gr_act_D` and `two_annih_A/D`.

### 5.3 x <= 4 and x <= 2 (file `Growth/Tail.lean`)

| name | statement | source | size |
|---|---|---|---|
| `gr_L4` | b(s) = 2, no alpha at or after s, and U_k(n) = 0 => x(s) <= 4 | [G10] Lemma 4 (ii) with [C10] 2.1 (the bound by multiplicities uses `gr_block` (c)) | 400 |
| `gr_monomial` | F_(j+2) exhausted at s, j + 2 <= p - 1 => no monomial t^a is in U_j(s) | [G9] Lemma 1: lift y of t^a, y' = Dy, D y' = (a+2) A y', y' = 0 at 0-nodes, so y' = (a+2) D^+ A y' = 0, against `pow_notMem` | 200 |
| `gr_L5` | b(s) = 2, F_(k+2) exhausted at s, and U_(k+1)(n) = 0 => x(s) <= 2 | [G10] Lemma 5 ((3.1) is row i of Z y = 0, `gr_Z_mem`, `gr_lift`; claim "all f_i in <f_0, f_X, psi>"; [C10] 1.2 and the ChatGPT check for the rank bookkeeping) | 500 |

### 5.4 Seven rows (file `Growth/Seven.lean`)

| name | statement | source | size |
|---|---|---|---|
| `gr_L6` | X(s) = 0, both alpha and both beta < s => dim R_k(s) <= 7 (with the normal form (4.3) when e0 = 0, q = 3) | [G10] Lemma 6 (quotient Q = R_(k+1)(s)/G with `sl_sq_eq_zero`; (4.1), (4.2); entries at the last stages e, e' by `gr_node`) | 600 |
| `gr_L6'` | both alpha and both beta < s, stage s a rho, X(s) = 0 => dim R_k(s+1) <= 7 (X(s+1) may be != 0) | [C10] 2.2 (Lemma 6'); uses that y'(xi), y'(0), y(xi), (Jy)(xi), (J^2y)(xi) are independent on V_k for k >= 5 | 400 |

### 5.5 The theorem (file `Growth/Thm.lean`)

Let s_X be the first stage with X(s_X + 1) != 0 (or none). Then k = dim R_k(s_X) + x(s_X) (rows before s_X are
independent on V_k, X = 0 there), and x(s_X + 1) = x(s_X) (s_X is old or down by (Q1)). Cases ([G10] Sec. 5 with
[C10] 2.2; exhaustive by [C10] `cases.py` [X] and the ChatGPT check):

| before s_X | rows | at s_X and after | k <= |
|---|---|---|---|
| X = 0 throughout | `gr_L6` at s = n, `gr_U_end` | | 7 |
| both alpha, both beta | <= 6 (`gr_L6'`: s_X is a rho) | down, b = 2, F_(k+2) exhausted (`gr_exh_last`): x <= 2 (`gr_L5`) | 8 |
| both alpha, <= 1 beta | <= 2+2 ((Q2)) | down, b = 2: x <= 4 (`gr_L4`) | 8 |
| one alpha | <= 3 ((Q3)) | old alpha, b = 2: x <= 4 | 7 |
| one alpha | <= 3 | down, b = 1: <= 1 new ((Q4)); then alpha old: <= 1 | 5 |
| one alpha, <= 1 more row | 2 | down, b = 1: 1; alpha new: 1; b = 2: 4 | 8 |
| one alpha, two beta | 3 | down, b = 1: 1; alpha new: 1; F_(k+2) exhausted: 2 | 7 |
| one alpha, beta, rho | 3 | down: W = X^d P_m killed by f(xi), xi != 0 ((Q3)): W = 0 | 3 |
| no alpha | 0 | old alpha, b = 1: 1; alpha: 1; b = 2: 4 | 6 |

So k <= 8 < 9. Size about 450.

### 5.6 Count (file `Growth/Count.lean`)

```lean
theorem IsMinimal.growth_even (hT : T.IsMinimal p) (hpq : p = 2 * q) (hp : 20 ≤ p) : 6 * q ≤ n + 21
theorem IsMinimal.growth_odd  (hT : T.IsMinimal p) (hpq : p = 2 * q + 1) (hp : 19 ≤ p) : 6 * q + q % 2 ≤ n + 18
```
plus `HasOrder.*` and `classical_*` versions as in `Higher.lean`. Proof: `Sit.tz_iter` gives d_k >= 2k-5 (and 2k-4 in
situation (iii)); `GSit.growth_five` gives `5k ≤ 2 d_k + 20 - (k mod 2)` for 9 <= k (k + 4 <= p, 2(k-1)+1 <= p) by
two-step induction (base k = 9, 10 from 2k-5); then the cuts of `higher_even`/`higher_odd`. Uses of `growth_five`: at
k = q-2 (columns, 2(q-1)+1 <= 2q) and k = q-3 (rows, even p) or q-2 (rows, odd p): all satisfy 2(k+1)+1 <= p.
Size about 250. The arithmetic was checked in `count_check.py` [X] (the closed forms are exactly the count for
18 <= p <= 100).

**Part G10 total: about 7,000 lines** (Defs/Basic 1,300; Events 2,350; Poly + Bridge 2,300; Tail 1,100; Seven 1,000;
Thm 450; Instances 500; Count 250 - overlaps make 6,000-8,000 likely). No computer algebra.

## 6. Part G9b: d_9 >= 14 (FINDINGS 153)

Public statements:
`IsMinimal.d9 (hT : T.IsMinimal p) (hp : 18 ≤ p) : 14 ≤ finrank K (T.F 9)` (left end, situation (i));
right end: `IsMinimal.Fhat5_of_h (hp : 9 ≤ p) (hb : T.b ᵥ* T.muHat 1 ≠ 0) : 6 ≤ finrank K (T.Fhat 5)` ([O12]) and
`Sit.two_four` (lem:two at k = 4 when s0 = 0, [CE] Sec. 6); count `IsMinimal.g9_even (p = 2q ≥ 20) : 5q ≤ n + 9`,
`g9_odd (p = 2q+1 ≥ 19) : 5q ≤ n + 6`, `IsMinimal.order18 : 35 ≤ n` (left end only).

Everything below is in situation (i) of a minimal tableau with p >= 18 (polynomials unique in E_9) and uses the
row framework of Section 4 with `s0 = 1` plus the column lifts.

| step | statement (short) | source | computation | size |
|---|---|---|---|---|
| setup | d_9 = 13 forces d_5..d_9 = 5, 7, 9, 11, 13 and d_4 in {3, 4} | [G9b] Sec. 1 | | 150 |
| (F), (Inj), (E), (Z), (Z0) | faithfulness propagates; A injective; eigenrows; rZ = L(C-y)+(L-m)A acts as 0 | [G9] Sec. 1, [CE] Lemma 1 | | 400 |
| (L1) | = `gr_monomial` | [G9] Lemma 1 | | (shared) |
| [16b] Lemma 3 | no 2nd-order relation a(C)x+b(C)Ax+gA^2x = 0 for x with Zx = ZAx = ZCx = 0 and (H) | [16b] Sec. 3 | | 450 |
| (L2) | v != 0 in U_j(m), F_(j+3) exhausted => dim Q_2(v) = 6 | [G9] Lemma 2 / [16b] Lemma 3 | | 300 |
| [G9] Lemma 3 (a), (b) | planes with dim Q_1(U) <= 4: the pencil (tB + A0)y + G Jy = 0; special form t z1' = a z1 - g z2, (t-X) z2' = -g' z1 | [G9] Sec. 2 (+ omissions closed in `checks/growth9/CHECK.md` Sec. 2 and [G9b] Sec. 5) | | 900 |
| Prop. 4 (ladder) | six non-pivots b1..b6 of F_k with orders k, k, k+1, k+1 and faithfulness => b5, b6 not both of order >= k+2; cases (S1)/(S2) x (O1)/(O2) | [G9] Sec. 3 (+ [G9b] Sec. 5 detail) | | 900 |
| Prop. 5 (P5) | F_7, F_8 exhausted at 12, K_6(12) = 0 => d_9 = 13 impossible | [G9] Sec. 3 | | 400 |
| Prop. 2 | Piv F_7 = {2..10}, K_5(9) = K_5(10) = 0 => contradiction | [G9b] Sec. 1 | | 300 |
| openings | stages 6, 7 (openings I, II), Piv F_6 = {2..8}, states alpha/beta/gamma, Lemma 3 (E), Piv F_7 = {2..10} | [CE] Sec. 3 (on top of Lean's `opening`, `six_*`, `onestep`) | | 1,500 |
| O2 (d_4 = 4) | [16b] 3.3 (r_6, r_7, r_8 = I_2, I_1, I_0 at x != 0; Piv F_7 = {2..10}); K_5(10) = 0 by the pencil argument | [16b] 3.3, [G9b] Sec. 2 | | 900 |
| O1 | opening I, gamma, q_9 = 0: Steps 1-3 | [G9b] Sec. 3 | relation (3.1) for q = t^2(t-1)^2 [X, by hand] | 500 |
| 4.1 | opening II, gamma, q_9 = 0 | [G9b] Sec. 4.1 | [X] `exact.py` part 1: dim Q_2(q) <= 5 iff 18k^3-39k^2+25k-3 = 0, relation a q + b Jq + g J^2q = 0 with b(z) != 0, dim Q_3(q) = 7 | 700 |
| 4.2 | K_5(9) = 0 (alpha, beta, gamma with q_9 != 0); stage 10 of order 7 or 6 | [G9b] Sec. 4.2 | [X] `exact.py` part 3 (opening II): for n = 6, a = 2..5 no special plane contains Jq or (t-h)q and is killed by r_7 (Groebner over Q) | 1,000 |
| right end | [O12] Sec. 2 (i)-(iv): shifted lem:opening and lem:six in situation (ii) | [O12], `CHECK_ORDER12.md` Sec. 4 | | 1,500 |
| odd p, no end column | lem:two at k = 4 when s0 = 0 (moments from j = 0) | [CE] Sec. 6 (the checker's addition; no second check found) | | 300 |
| count | 5q-9, 5q-6, 35 | [G9b] Sec. 6 | | 200 |

**Part G9b total: about 10,000 lines** (8,000-12,000). Two [X] computations. The [O12] step is needed only for the
right end; without it one gets 5q-10 / 5q-7 (and 35 at p = 18, which needs only the left end).

## 7. Part G12

### 7.1 Theorem 2: d_10 >= d_8 + 5 in every `Sit` with p >= 18 (second step after Part G10)

Uses the Part G10 lemmas at k = 8 (check each statement's range: (Q3) and Lemma 6' need k >= 5, Lemma 5 needs
F_10 exhausted), plus:

| name | statement | source | size |
|---|---|---|---|
| `gr_fact_abc` | (a) one beta before s8, s8 a rho: dim R_9(s8) <= 2; (b) one alpha, one beta, then s8 = rho is impossible; (c) both alpha and beta: dim R_8(s8) <= 7 | [G12] Sec. 3, [C10] Lemma 6' | 300 |
| `gr_special_plane` | [G9] Lemma 3 (a) in `GSit` form (special planes, pencil) | [G9] Sec. 2 | (shared with G9b, 900) |
| `gr_annih_plane` | the functionals on <t^d..t^D> that kill a special plane U are the combinations of I_2(X), ..., I_(N+1)(X) | [C11] Sec. 3 | 400 |
| `gr_G12L3` | F kills Q_2(U), F(T-x)(T-x') = ka F S^2 on t^d..t^D, x != x' => F = 0 on t^d..t^(D+2) and all F S^i T^j (i+j <= 2) are 0 there | [G12] Lemma 3 | 300 |
| `gr_G12L4` | chi A = rho psi with h != 0, j0 <= k-2 is impossible | [G12] Lemma 4 (the moment computation; [G12b] lists the exceptions) | 300 |
| `gr_prop4_level1` | level 1 and (P) of [G9] Prop. 4 in `GSit` form, with the corrected m2 of (5.1) (S2) | [G9] Sec. 3, `checks/growth12a` 2.1 | 500 |
| `gr_k8` | the case list of [G12] Sec. 3 and the remaining case r = 6 | [G12] Sec. 3; [C12a] 2.4 for case 3 | 600 |

About 2,500 lines beyond Part G10 (plus the special-plane lemma if Part G9b is not done first).

### 7.2 Theorem 1: d_10 >= 17 at the left end (p >= 20)

Cases B-E of [G12] Sec. 1 follow from Theorem 2 (d_8 >= 12). Case A (5, 7, 9, 11, 14, 16) needs [G9b] up to (P5)
(Sec. 4.1 there: "the parts of [G9b] before (P5) use only d_5..d_8"), [16b] Lemma 4, [G9] Props. 4, 5, and [G12] Secs.
4.2-5.5: K_6(13) = 0, type A, K_6(14) = 0, stage 15 of order 9 ((5.1) normal form), stages 16, 17, then 18-21 with
the linear system (5.4) and the identities of 5.3, 5.5 ([X] `algebra.py`, sympy; in Lean: `field_simp; ring` /
`linear_combination` on rational functions of x, y, z, x2 with the nonvanishing denominators x-z, y-z). Right end:
h = 0 reflection; h != 0: [O12] gives dim hat-F_5 >= 6, hence hat-F_8 >= 12, and Theorem 2 gives hat-F_10 >= 17.
About 4,000 lines beyond Parts G9b and 7.1.

## 8. Computations and how to certify them in Lean

* Part G10 and [G12] Theorem 2: **none** (with [C10] 2.2; the Groebner computation `seven_rows.py` of [G10] Sec. 6 is
  not needed).
* [G9b] 4.1 (`exact.py` part 1): "dim Q_2(q) <= 5 => 18k^3 - 39k^2 + 25k - 3 = 0" for q = t(t-1)(t-1/2)(t-k). Certify
  by an elimination certificate: from the six linear equations of a nontrivial relation c_1..c_6, derive
  (cubic(k)) * c_i = 0 for each i with explicit polynomial multipliers computed offline; Lean checks each by
  `linear_combination` (exact, kernel-checked `ring`). The facts about the unique relation (b(z) != 0, dim Q_3(q) = 7)
  are rank statements over Q(k)/(cubic): certify with explicit nonzero minors reduced modulo the cubic.
* [G9b] 4.2 (`exact.py` part 3): emptiness of four polynomial systems over Q (a = 2..5, n = 6). Certify by
  ideal-membership certificates 1 = sum g_i h_i (or "a nonzero product of variables that is nonzero by hypothesis
  lies in the ideal"), produced with Singular `lift` or sympy, verified in Lean by `linear_combination`. **Risk:**
  certificate size is unknown; it must be computed before committing to this route (the hand proof for opening I in
  4.2 suggests the opening II case might also be done by hand).
* [G12] 5.2-5.5 (`algebra.py`): a 5x5 linear system with rational-function coefficients and two identities: closed
  forms (5.4) are checked by `field_simp; ring`.
* No `decide +kernel` is needed: nothing reduces to a finite table. (`native_decide` is not allowed anyway.)

## 9. Gaps in the source (things that do not translate directly)

1. **[G10] Theorem 1 lacks the hypothesis "fewest stages"** ([C10], verdicts). In Lean it is part of `Sit` (`row_eig`,
   `col_eig` come from minimality). No change needed.
2. **[G10] Lemma 4 (ii): the sentence "all later nodes are 0, also the last one" is false** ([C10] 2.1 gives a
   counterexample and a repair; the ChatGPT check repairs it differently). The blueprint follows [C10] 2.1
   (`gr_mono_run`, `gr_L4`).
3. **[G10] Section 6 (k = 9): "deg U <= 8" is not proved.** Replaced by [C10] Lemma 6' (2.2), read by one more agent
   ([G10] header). Lemma 6' has been checked only by its author and that reader; in Lean it gets a full proof anyway.
4. **[G10] Section 5 needs "F_(k+2) is exhausted after the last beta"** (lines 1 and 6 of its table); not said in
   [G10] or [C10], stated without proof in the ChatGPT check. Proved in [C11] 2.2 from (F1); here `gr_exh_last`
   (`Sit.gr_exh_of_beta` in the skeleton).
5. **(Q5) multiplicities.** [G10] Lemma 4 (ii) bounds "the multiplicity of X in (Q5)" by dim{e in E: e(X) = 0} - 1; the
   statement that the eigenvalue multiplicities of t on the quotient are at most the numbers of new stages with that
   node (filtration by stages, [C10] table) is used but not stated as a lemma. Here `gr_block` (c) [B].
6. **The event bookkeeping of [G10] Section 5** is a table of informal counts; [C10] confirmed it by enumeration
   (`cases.py` [X]). Section 5.5 above restates it with k = dim R_k(s_X) + x(s_X) and one lemma per line; no
   automaton is needed.
7. **[S2] "N >= min(k, p-k)" vs. Lean's `rowPoly_unique` (2k+1 <= p).** At 2k = p the notes use the nondegenerate
   pairing of tP_(k-1) with P_(k-1) ([C10]); Lean only has 2k+1 <= p for rows. Harmless: `GSit.sep` is stated with
   2j+1 <= p and every use in the count satisfies it (Section 5.6).
8. **[O12] Section 2 (iv)** ("the proofs of Opening and Six stages apply with every stage index raised by one") is a
   sketch; `CHECK_ORDER12.md` Section 4 writes it out. In Lean it means re-proving `opening`/`six` (about 1,300 Lean
   lines in `Opening.lean`, `OpeningCor.lean`, `Six.lean`) for situation (ii), or generalizing them to a `Sit`. Only
   needed for the right end of [G9b]/[G12].
9. **[CE] Section 6, lem:two at k = 4 in situation (iii)** is the checker's own addition, not checked by a second
   person as far as I found. Only needed for odd p without an end column in Part G9b (and the bound 5q-6).
10. **[G9b] Section 4.2, opening II [X]:** a Groebner computation (`exact.py` part 3); see Section 8 for the
   certificate route and its risk.

No mathematical error was found while preparing this blueprint (I did not re-derive the proofs line by line).

## 10. Order of work for Part G10 (suggested rounds)

1. Defs + Basic + Instances + statements of all lemmas with `sorry` (skeleton), and the count `Growth/Count.lean`
   proved from `growth_five` (this already shows the payoff).
2. Poly (5.2) and (Q4): pure polynomial algebra, independent of tableaux; can run in parallel with 3.
3. Events (5.1): (Q1), (Q6), (Q2), (Q3), (Q5).
4. Tail (5.3), Seven (5.4), Thm (5.5).

## 11. Statement changes after the independent check (`CHECK-blueprint.md`)

Statements were frozen after these changes (2026-12-18, about 01:50):

1. **B1** `gr_L4`: added `hend : S.grU k n = ⊥`; `gr_L5`: added `hend : S.grU (k + 1) n = ⊥` (both false without
   the end condition; counterexamples from stored order-9 and order-11 methods in the check). In `growth_five` both
   follow from `GSit.gr_U_end`.
2. **B2** `gr_first_X`: added `(hk : 1 ≤ k)` (false at k = 0).
3. **R1** `gr_lift` (blueprint only, not stated in Lean): no claim that the lift lies in `grE j`.
4. **R2, R3** new statements: `gr_one_alpha_eval` ((Q3), second part), `gr_block_one_new` ((Q4), second part),
   `gr_block_mult` ((Q5) (c)), `gr_L6_form` (normal form of [G10] Lemma 6). `gr_L6'` will be proved together with
   `gr_L6` through a shared internal helper.
5. `grDown` moved from `Thm.lean` to `Defs.lean` (definition unchanged).

Change after freezing (reported by the prover, needed for the proof):

6. `gr_first_X`: added `[CharZero K]` (the proof uses `gr_act_A`, which divides moments by j+1). Every use has
   `CharZero`.

File layout (statements moved without change): `Defs`, `Basic`, `Poly`, `Rows`, `Block`, `Seven`, `Tail`
(= `Tail4` + `Tail5`), `Mono`, `L4i`, `Assemble`, `Thm`, `Count` in `lean/RKShort/Growth/`.

## 12. Status

Status at 03:10 (+03), 2026-12-18 (after commit f61b6264: `Mono.lean` and `L4i.lean` added). Everything builds as a module on the workstation (`lake build
RKShort.Growth.Count`, EXIT=0). Lean files: about 7,550 lines in `lean/RKShort/Growth/`. No axiom or native_decide was
added. Every `sorry` is in a proof body or in a named helper lemma; no definition contains one.

**Proved (no `sorry` in the proof or its dependencies):**
* `Defs` (all definitions), `Basic` (`gr_rows_succ`, `gr_act_A`, `gr_act_D`, `gr_node`), `Poly` (`gr_L1_zero`,
  `gr_L1_two`, `gr_monomial_block`, `gr_L2`), `Rows` (`gr_first_X`, `gr_inj_A`, `gr_Q6`, `gr_one_beta`,
  `GSit.gr_U_end`), `Block` (`gr_exh_of_beta`, `gr_monomial`, `gr_block_decomp`, `gr_block_mult`,
  `gr_block_one_new`), `Seven` (`gr_one_alpha`, `gr_one_alpha_eval`), `Assemble` (`gr_finrank_grV`,
  `gr_dim_identity`, `gr_dim_identity_X`: x(s) + dim R_k(s) = k + dim X(s)), `Mono` (new, prefix `grH_`:
  `grH_monomial_of_JX` (JW ⊆ tW implies W is spanned by monomials), `grH_JX_of_finrank`, `grH_L1iii`
  ([G10] Lemma 1 (iii)), `grH_phi0_coeff` (for regular W not spanned by monomials, every f in Φ_0(W) is on
  Q_1(W) a multiple of the coefficient of the lowest order; the step of [G10] Lemma 4 (i) and Lemma 3 that
  identifies the node-0 functionals)), `L4i` (new, prefix `grH_`: **`grH_L4i`, [G10] Lemma 4 (i)**: in a block
  without alpha and down stages, two new stages i < j that both add a row to R_(k+1), both with node 0, at regular
  states (b = 2, dim Q_1(U_k) = dim U_k + 2) not spanned by monomials, are impossible; with `grH_zero_stage`,
  `grH_Q1_low`, `grH_low_of_mul`, `grH_lowest`). `#print axioms` for `grH_L4i`, `grH_L1iii`, `exists_gsit_hat`,
  `gr_dim_identity`: only `propext`, `Classical.choice`, `Quot.sound`.
* `Count`: the instances `IsMinimal.exists_gsit`, `IsMinimal.exists_gsit_hat` (situations (i), (ii), (iii), with
  `sep` from `colPoly_unique` / `rowPoly_unique`), and the count `growth_even` / `growth_odd` (and `HasOrder.*`,
  `classical_*`) **from `GSit.growth_five`**. So the bounds 6q-21 / 6q-18+(q mod 2) depend only on [G10]
  Theorem 1.

**Open (8 `sorry`s: Seven 3, Tail4 3, Tail5 1, Thm 1):**
1. `Seven.lean`: `grE_e0_zero` (the case e0 = 0 of [G10] Lemma 6: with no row of R_(k+2) up to the last special
   stage M, dim R_(k+2)(s) <= 3). `gr_L6` is proved from it. Also open: `gr_L6_form`, `gr_L6'`, which need the same
   internals ((4.1)-(4.3)). Available: `grE_A_sq_zero`, `grE_quot_dim`, `grE_AD_comm` (A^2 = 0 and AD = DA on
   Q = R_(k+1)(s)/G), `grE_e0_one` (case e0 = 1), `grE_rho_three`. Resume: D-eigenbasis f1, f2 of K1 modulo G
   (`sl_eigen_decomp` on the subspace P of `grE_A_sq_zero`), then (4.1), (4.2), then the entries at the last stages
   of the two G rows.
2. `Tail4.lean` (`gr_L4`, [G10] Lemma 4 (ii)): proved from three helpers, all for a block [s,t) without alpha or
   down stages with b(s) = 2:
   `grG_L3_gap_two` (two new stages of node 0 between two new stages with nonzero nodes d_i, d_j; conclusion
   d_j = d_i; needs Lemma 4 (i) and [C10] 2.1), `grG_L3_gap_sigma0` (one node-0 stage between, d_i ∉ Σ(U_k(i+1));
   the "Sigma(W) = {0}" case of [G10] Lemma 3), and `grG_L4i_nodown` ([G10] Lemma 4 (i) with [C10] 2.1:
   C(0) + C(X0) <= 3 or all new nodes in {0, X0}). Proved helpers include the refined block count
   `grG_block_count` (the direction of (Q5) (c) that Lemma 4 (ii) needs: the number of new stages with a node is
   bounded by a dimension; `gr_block_mult` gives the other direction), the bridge `grG_bridge`, `grG_next_node`
   (via `gr_L2`).
3. `Tail5.lean`: `gr_L5` ([G10] Lemma 5) is proved from one helper, `grF_core` (`sorry`): dim W <= 2 from four
   relations of the lift L (L(Xw) = diag(c) Lw, L(Jw) = A Lw, row i of Z y = 0, L injective on Q1(W)). Proved:
   `grF_resid`, `grF_Z`, `grF_lift` and the glue. Resume: intersect W and Q1(W) with the kernels of the first i
   functionals (b stays 2 while W != 0, by (Q4) and no monomials), then the coefficient comparison of [C10] 1.2.
4. `Thm.lean`: `GSit.growth_five` (the case table of Section 5.5). Not started. Tools available: `gr_dim_identity_X`
   (k = dim R_k(s_X) + x(s_X) while X = 0), `gr_first_X` (s_X is old alpha or down), `gr_exh_of_beta`, `gr_one_beta`,
   `gr_one_alpha(_eval)`, `gr_block_one_new`, `gr_L4`, `gr_L5`, `gr_L6`, `gr_L6'`, `GSit.gr_U_end`, `Sit.two`.
   Also needed: the number of alpha (beta) stages equals d_(k+1) - d_k (d_(k+2) - d_(k+1)); Seven.lean has it
   (`grE_rows_count`, `grE_rows_diff`, `grE_rows_diff_n`).
   For the Tail4 helpers `grG_L3_gap_two` and `grG_L4i_nodown`: [G10] Lemma 4 (i) itself is now proved
   (`grH_L4i`, file `L4i.lean`); what is missing is the [C10] 2.1 argument (after a state spanned by monomials, all
   later nodes at states with x >= 2 are 0; `grH_L1iii` gives the monomial alternative) and the counting that turns
   these into the two helper statements.

**How to resume:** copy `~/rk_short_gr` on the workstation (it has every module built, including
`RKShort.Superlinear.Pivot` and `.Nilp`; sync the local `lean/RKShort/Growth/` first), build with
`~/dh_lean/bin/check.sh <copy> RKShort.Growth.Count <cores>`. Suggested order: `grE_e0_zero` (then `gr_L6_form`,
`gr_L6'`), `gr_L5`, the three Tail4 helpers, then `growth_five`. Helper prefixes used so far: `grA_` (Poly),
`grB_` (Basic), `grC_` (Rows), `grD_` (Block), `grE_` (Seven), `grF_` (Tail5), `grG_` (Tail4), `grH_` (Mono), `gr_` (Assemble).
The statements of the open helpers are not checked by the independent checker; they are internal.
