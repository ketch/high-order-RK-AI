# Blueprint, part joinbp: the joined linear theorem (RKGen round 3, phase 1)

Date: 2026-12-17. Helper prefix for phase 2: `gJ_`. Sources (read-only): CONSTRUCT =
`realization/quadratic/construct/NOTES.md` (Theorem 2, lines 71–82), ORDINARY = `realization/quadratic/construct/ORDINARY.md`
("No unit column in F_k", line 21; "Joining", lines 23–24), CHECKQ = `realization/checks/quadratic_construct/CHECK.md`
("Joining", lines 56–58), LOWER = `realization/quadratic/lower/NOTES.md`. Lean: `lean/RKGen/Join.lean` (frozen statements
`gL_rescale`, `gL_join`, `gL_join_ordinary`, `gL_linear_joined`; nothing edited in this phase). Tests:
`lean/notes/gen/join/` (Section 3).

Labels: [P] proved here by hand; [X] exact computation; [H] estimate or judgment.

## 0. Summary

* **The four frozen statements are true as written [P]; no gap, no extra hypothesis.** ORDINARY's limit h1 → 0 has an
  exact algebraic form (Section 2): for every h1 ≠ 0 with no common node,
  `X^(e+1) η_s = y_s(t^(e+1)) + Σ_{d≤e} h1^(e+1-d) y_s((t-X)t^d) Σ_v B_d[v] c_v^(e+1)/(X - h1 c_v)`,
  so `P_s(h1) := X^(e+1) ∏_v (X - h1 c_v) η_s` is a polynomial in h1 with `P_s(0) = X^(N1) y_s(t^(e+1))`. FrontB of the
  second system (with the null-row choice of Section 2.4) makes `y_s(t^(e+1))` a nonzero polynomial in `μ = 1/h2`.
  Every genericity step avoids a finite set of one variable.
* Tested exactly [X] (Section 3): the literal construction of CONSTRUCT Theorem 2 has order exactly `e+e'+2`; the closed
  form, the polynomial `P_s` and `P_s(0)` hold symbolically in (h1, μ); all `η_s ≢ 0` in the positive cases; both negative
  controls give `η_s ≡ 0` where they should.
* One clarification (not a gap): the clause of ORDINARY line 23 "the rows B_d can be chosen, by adding null rows" is
  needed: with admissible coefficient rows that all vanish at a stage s whose unit column is not in F_{e'}, η_s ≡ 0
  (negative control (ii)). The blueprint fixes an explicit choice (Section 2.4).
* One extra lemma not in the sources: `κ_d := ⟨t^(e+1)(1-t)^d⟩ ≠ 0` in characteristic 0 (Beta integral; CHECKQ line 58
  says "nonzero number"). Proof in Section 2.5.
* Estimate for phase 2: about 1,300–1,900 Lean lines (Section 5), in line with GENERAL_PLAN §7.

## 1. Notation

`a1`, `a2`: normalized tableaux (`RK.Tab K`, `c = A𝟙`) with `N1`, `N2` stages; `c_v = RK.nodes a1 v`, `ct_s = RK.nodes a2 s`.
Words act letter-first: `w = Z1 ⋯ Zk` acts as `Z1(Z2(⋯))` (`RKShort.GTab.word`, `RK.act`, `RK.wpoly`). `⟨f⟩ = RKShort.ang f`.
Coefficient rows of `a` at `j` on `range N`: rows `B_d` (`d ≤ j`) with support in `range N` and
`gL_pair (B d) (RK.act a w 𝟙) = (RK.wpoly w 1).coeff d` for `|w| ≤ j` (`gL_coeffRows` gives them from FrontA). Since
`RK.wpoly w 1 = κ_w t^|w|` (`gQ_wpoly_one`), `B_d (c^j) = δ_{dj}` for `j ≤ e` (word `C^j`) and `B_d 𝟙 = δ_{d0}`.
`h•a := fun i j => h * a i j`. Then `RK.nodes (h•a) = h • RK.nodes a`, `RK.act (h•a) w v = h^|w| • RK.act a w v`, so
`h^{-d} • B_d` are coefficient rows of `h•a` (h ≠ 0), and null rows of `a` are null rows of `h•a`.

The join of `(a1s, a2s) := (h1•a1, h2•a2)` (CONSTRUCT 71–82, scaling built into the tableaux):
* first block: `A1 = RK.ofTab N1 a1s`, `C1 = diag(h1 c_v)`;
* second block (reflection, stage `σ < N2` is stage `s = N2-1-σ` of `a2`): `A2 σ σ' = h2 a2(N2-1-σ')(N2-1-σ)` for
  `σ' < σ` (`RKShort.refl_tr`, or Endpoint's `gN_act2 a2s N2`), `C2 = diag(X_σ)`, `X_σ := 1 - h2 ct_{N2-1-σ}`;
* `φ(x) = Σ_{d≤e} (Bs_d · x) t^d` with `Bs_d = h1^{-d} B_d` (so `φ(word1 v 𝟙) = v^` for `|v| ≤ e`, `φ(𝟙) = 1`);
* `y(q)_σ = Σ_{d≤e'} ⟨(1-t)^d q⟩ Bt_d[N2-1-σ]` (same form as `EndData.ycol`), `Bt_d` coefficient rows of `a2s` at `e'`;
  then (1) of CONSTRUCT: `b2 · word2(u) y(q) = ⟨u(J,t) q⟩` for `|u| ≤ e'` (Endpoint `gN_refl_row` + `gN_adj_ang`);
* `R_L` (`L = A, C`): the matrix of `x ↦ y(L^ φ(x) - φ(L1 x))` (`LinearMap.toMatrix'`); `A' = [[A1,0],[R_A,A2]]`,
  `C' = [[C1,0],[R_C,C2]]`, `z' = (𝟙,0)`, `b'(x,s) = ⟨φ(x)⟩ + Σ s`;
* Sylvester: `W σ v = R_C σ v / (X_σ - h1 c_v)`, `T = [[1,0],[W,1]]`, `T⁻¹ = [[1,0],[-W,1]]`; the GTab is
  `A = T A' T⁻¹`, `C = T C' T⁻¹ = diag(h1 c, X)`, `η = T z' = (𝟙, W𝟙)`, `b = b' T⁻¹`.
So the second-part entries of η are
  `η_σ = Σ_{v<N1} y_σ((t - h1 c_v) φ(e_v)) / (X_σ - h1 c_v)`,   (E)
because `R_C σ v = y_σ(t φ(e_v) - φ(C1 e_v)) = y_σ((t - h1 c_v) φ(e_v))`. The first-part entries are 1.

## 2. Algebraic ORDINARY (task 1)

Fix the second-system data (h2 and the rows `Bt_d`), a stage σ, and write `X = X_σ`, `Y(q) = y_σ(q)` (a linear functional
on `K[X]`), `h = h1`. Assume `X ≠ 0`, `h ≠ 0`, `X ≠ h c_v` for all `v < N1` (no common node; note `c_0 = 0`, so `X ≠ 0`
is part of this condition).

### 2.1 η_σ as a function of h [P]

By (E), linearity of `Y` and `φ(e_v) = Σ_d h^{-d} B_d[v] t^d`:
  `η_σ = Y( Σ_v (t - hc_v)/(X - hc_v) · φ(e_v) )`.
It is a rational function of h: the only denominators are `X - h c_v` and the powers `h^d` (d ≤ e) of `φ`. The closed
form below removes the powers of h.

### 2.2 Closed form [P]

Steps (each a field or polynomial identity; `K[X]` coefficients):
1. `(t - hc)/(X - hc) = 1 + (t - X)/(X - hc)`.
2. `Σ_v φ(e_v) = φ(𝟙) = Σ_d h^{-d} (B_d 𝟙) t^d = 1` (`B_d 𝟙 = δ_{d0}`).
3. Geometric identity, for `X ≠ 0`, `X ≠ hc`: `1/(X - hc) = Σ_{j≤e} h^j c^j / X^(j+1) + (hc/X)^(e+1) / (X - hc)`
   (multiply by `X - hc`: telescoping; Mathlib `geom_sum₂_mul`, `Algebra/Ring/GeomSum.lean:307`).
4. Multiply 3 by `B_d[v]`, sum over v, use `Σ_v B_d[v] c_v^j = δ_{dj}` (j ≤ e):
   `Σ_v B_d[v]/(X - hc_v) = h^d/X^(d+1) + (h/X)^(e+1) β_d`, `β_d := Σ_v B_d[v] c_v^(e+1)/(X - hc_v)`.
5. Hence `Σ_v φ(e_v)/(X - hc_v) = Σ_{d≤e} t^d/X^(d+1) + X^{-(e+1)} Σ_{d≤e} h^(e+1-d) β_d t^d`.
6. `1 + (t - X) Σ_{d≤e} t^d/X^(d+1) = (t/X)^(e+1)` (again `geom_sum₂_mul`, `n = e+1`, after multiplying by `X^(e+1)`).
7. With 1, 2, 5, 6 and linearity of Y:
   **`X^(e+1) η_σ = Y(t^(e+1)) + Σ_{d≤e} h^(e+1-d) · Y((t - X) t^d) · β_d(h)`.**   (CF)
   Every term of the sum has the factor h (`e+1-d ≥ 1`). This is CHECKQ's limit `η_σ → X^{-e-1} Y(t^(e+1))` in exact form.

### 2.3 The polynomial [P]

Let `Q(h) = ∏_{v<N1} (X - h c_v)`, `Q_v(h) = ∏_{u<N1, u≠v} (X - h c_u)`, both in `K[h]`. Define
  `P_σ := C(Y(t^(e+1))) · Q + Σ_{d≤e} Σ_{v<N1} C(Y((t-X)t^d) B_d[v] c_v^(e+1)) · h^(e+1-d) · Q_v`.
* `P_σ.eval h = X^(e+1) Q(h) η_σ(h)` for every admissible h (CF times `Q(h)`; `Q(h)/(X - hc_v) = Q_v(h)`,
  `Finset.mul_prod_erase`).
* `P_σ.eval 0 = X^(N1) · Y(t^(e+1))` (`Q(0) = X^N1`, the double sum vanishes at 0; `eval_finsetSum`, `eval_prod`).
* So if `Y(t^(e+1)) ≠ 0` and `X ≠ 0`, then `P_σ ≠ 0`, and for all h outside the finite set
  `{0} ∪ P_σ.roots.toFinset ∪ {X/c_v : c_v ≠ 0}` we have `η_σ(h) ≠ 0` (`Polynomial.mem_roots'`,
  `Infinite.exists_notMem_finset`, `Data/Fintype/EquivFin.lean:449`). One h for all σ < N2: union of the finite sets.
  (The denominator `X^(e+1)` and the h-dependence of the bad set are harmless: h2 and all `X_σ` are fixed first.)

### 2.4 `Y(t^(e+1)) ≠ 0` from FrontB [P]

Let `B''_d` (d ≤ e') be coefficient rows of `a2` at `e'` on `range N2` (`gL_coeffRows`). FrontB at `e'` gives, for each
`s < N2`, a row `r^(s)` of order `e'` (functional `ν^(s)`) on `range N2` with `r^(s)_s ≠ 0`. Put
  `ε^(s) := r^(s) - Σ_{d≤e'} ν^(s)(t^d) • B''_d`,
a null row of order `e'` (its functional `ν^(s) - Σ_d ν^(s)(t^d) lcoeff_d` vanishes on `P_{e'}`; `RowNotion.congr_fn`,
`gE_fnl_expand`). With `μ = 1/h2`, the coefficient rows of `a2s = h2•a2` are taken to be
  `Bt_d := μ^d • B''_d` for `d ≥ 1`,   `Bt_0 := B''_0 + Σ_{s'<N2} μ^(e'+1+s') • ε^(s')`
(null rows of `a2` are null rows of `a2s`). Then, for `s = N2-1-σ` and `κ_d := ⟨(1-t)^d t^(e+1)⟩`,
  `Y(t^(e+1)) = G_s(μ)`,  `G_s := Σ_{d≤e'} C(κ_d B''_d[s]) μ^d + Σ_{s'<N2} C(κ_0 ε^(s')[s]) μ^(e'+1+s')`.
`G_s ≠ 0` as a polynomial in μ: if some `B''_d[s] ≠ 0` (d ≤ e'), its coefficient at `μ^d` is `κ_d B''_d[s] ≠ 0` (the
exponents of the second sum exceed e'); otherwise `ε^(s)[s] = r^(s)_s ≠ 0` and the coefficient at `μ^(e'+1+s)` is
`κ_0 ε^(s)[s] ≠ 0` (`Polynomial.finset_sum_coeff`, `coeff_C_mul_X_pow`). This is exactly "if e_s ∉ F_{e'} the B_d can be
chosen, by adding null rows, such that not all (B_d)_s vanish" (ORDINARY 23), with one choice for all s at once.
Choose μ outside `{0} ∪ ⋃_s G_s.roots ∪ {ct_s : s < N2}`; then `h2 = μ⁻¹ ≠ 0`, every `X_σ = 1 - ct/μ ≠ 0`, and every
`Y_σ(t^(e+1)) ≠ 0`.
Without FrontB at s the conclusion fails: then every row of order e' vanishes at s, so `y_σ(q) = 0` for all q and
`η_σ = 0` by (E) (ORDINARY line 21, CONSTRUCT line 86). FrontB is exactly the hypothesis `hB2` of
`gL_join_ordinary`; no other hypothesis is needed.

### 2.5 `κ_d ≠ 0` [P]

`B(m,d) := ⟨t^m (1-t)^d⟩`. `B(m,0) = 1/(m+1) ≠ 0`. With `p = t^(m+1)(1-t)^(d+1)`, `p(0) = p(1) = 0` and
`p' = (m+1) t^m (1-t)^(d+1) - (d+1) t^(m+1)(1-t)^d`, so `(m+1) B(m,d+1) = (d+1) B(m+1,d)` (`⟨p'⟩ = p(1) - p(0)`:
`RKShort.refl_eval_one_polyJ` with `polyJ (derivative p) = p - C (p.eval 0)`, or `RKShort.ang_mul_polyJ`). Induction on
d (generalizing m) gives `B(m,d) ≠ 0` in characteristic 0. (Alternative: `(1-t)^d = d! J*^d 1` and
`ang_mul_polyJ` d times: `B(m,d) = d! m!/(m+d+1)!`.) About 40–60 lines.

### 2.6 Order of choices in `gL_join_ordinary`

1. `B_d` for `a1` at e (`gL_coeffRows h1`), `B''_d` for `a2` at e' (`gL_coeffRows h2`), FrontB rows `r^(s)`, `ε^(s)`.
2. μ (Section 2.4); `h2 = μ⁻¹`; the rows `Bt_d`; `X_σ ≠ 0`, `Y_σ(t^(e+1)) ≠ 0`.
3. h1 ∉ `{0} ∪ ⋃_σ P_σ.roots ∪ {X_σ/c_v : c_v ≠ 0}` (Section 2.3). Then no node is shared (`X_σ ≠ h1 c_v`, including
   `v = 0`), and all `η_σ ≠ 0`; first-part `η_v = 1`.
4. `gJ_core` (Section 4.2) for `(h1•a1, h2•a2, h1^{-d}B_d, Bt_d)`.

The proof never needs distinct nodes inside a part, `a2`'s `c = A𝟙` beyond its normalization, or `N1 ≥ e+1`
(the identity (CF) holds as stated; `X^(N1)` in `P_σ(0)` is `Q(0)`).

## 3. Tests [X] (`lean/notes/gen/join/`)

`jlib.py` (exact rationals: words, rows of an order by exact linear algebra, LOWER Lemma 1 = `gL_stepTab`, the
pipeline of CONSTRUCT Theorem 1 with free stages as in `gL_pipeline_tri` / `gL_pipeline_all`, Euler extrapolation,
FrontA and unit columns in F by ranks) and `test_join.py` (the join built literally from CONSTRUCT Theorem 2 with
symbolic h1 and μ = 1/h2 in sympy). Run: `python3 test_join.py SEED` (a few minutes on one core; run on the
workstation). The Python pipeline's stage counts are N1(k) = 2, 5, 7, 12 (k = 1..4, CONSTRUCT's table) without free
stages, N1(k)+k = 3, 7, 10, 16 (ORDINARY) with a free stage at every front, and 2, 6, 8, 14 with free stages at the
triangular fronts f < k (my hand evaluation of `1 + Δ(0,k) + τ(0,k)` gives the same for k = 2; not checked against the
Lean definitions by script).

Per case, asserted:
* at two random rational points (h1, h2), exactly: (1) of CONSTRUCT for q = t^k, k ≤ e+1, |u| ≤ e'; `T C' T⁻¹` diagonal
  with the expected nodes; `T A' T⁻¹` strictly lower triangular; `A η = C η`; `b w η = ⟨w^⟩` for all |w| ≤ e+e'+1; the
  literal η equals formula (E); (information: every word of length e+e'+2 fails);
* symbolically in (h1, μ): (CF) at every second-part stage; `X^(e+1) Q η_σ` has no h1 in its denominator and its value
  at h1 = 0 is `X^N1 Y(t^(e+1))`; `η_σ ≡ 0` iff `Y_σ(t^(e+1)) ≡ 0`.

Results (seeds 1 and 2, identical outcome):

| case | N1, N2 | order | η_σ ≡ 0 at | unit columns in F_{e'} |
|---|---|---|---|---|
| pipelines (e,e') = (1,1), (1,2), (2,1), (2,2), (2,3), (3,2), (3,3), (4,2) | 2..14, 3..10 | e+e'+2 exactly | none | none |
| Euler extrapolation (2,2), (3,3) | 4, 4; 7, 7 | e+e'+2 exactly | none | none |
| neg. control (i): one random stage appended to Euler (e'=3, e = 1, 2) and to a pipeline (e'=4, e = 1) | 2..6, 8; 13 | e+e'+2 exactly | exactly the unit columns in F | the added stage (and any others, computed) |
| neg. control (ii): B''_d all zero at a stage not in F, no null-row term, (2,2), (2,3) | | e+e'+2 | that stage | none (forced) |

In control (ii) the forced stage was stage 0 of the second system (a null row is nonzero there). Both runs end with
"ALL ASSERTIONS PASSED".

### 3.1 Run log

`python3 test_join.py 1` and `python3 test_join.py 2` on the workstation, one core each: about 8 minutes each, peak
resident memory about 165 MB (the symbolic cancellation for (e,e') = (4,2), N1 = 14, takes most of it). Output:
`join/test_join_seed1.out`, `join/test_join_seed2.out`. A first version of control (i) (a random stage appended to
pipelines with e' = 2, 3) was wrong as a control: there the old columns w(A,C)1, |w| <= e', are independent, so the new
unit column is not in F_{e'}, and indeed η had no zero there; the control now uses systems with more distinct words
(2^{e'}) than stages, where the script's rank computation confirms the unit column is in F.

## 4. Blueprint of the four lemmas

Recommended file layout: a new `RKGen/JoinAux.lean` (imports `RKGen.Endpoint` for `gN_act2`, `gN_refl_row`,
`gN_adj_ang`, `gN_psi`, `gE_fnl_expand`, and `RKGen.Join`'s current content is unaffected) holding the construction
and Sections 2.2–2.5; `Join.lean` then imports it (or the proofs move into `Join.lean` with `import RKGen.Endpoint`).
No cycle: nothing imports `RKGen.Join` except the root.

### 4.1 `gL_rescale` (LOWER line 32: `A ↦ D A D⁻¹`, `D = diag(1/z)`)

```lean
theorem gL_rescale {n : ℕ} (T : RKShort.GTab K n) (hη : ∀ s, T.η s ≠ 0) (p : ℕ) (hT : T.HasOrder p) :
    ∃ (M : Matrix (Fin n) (Fin n) K) (b : Fin n → K), RK.StrictLower M ∧ RK.MCaterpillarOrder M b p
```
Steps: `M i j = (T.η i)⁻¹ * T.A i j * T.η j`, `b i = T.b i * T.η i`.
1. `RK.StrictLower M`: entries vanish where `T.A` does (`T.strictLower`).
2. `M *ᵥ 𝟙 = T.c`: `(M𝟙)_i = η_i⁻¹ (A η)_i = η_i⁻¹ c_i η_i` (`T.eta`, `mulVec_diagonal`).
3. With `S := RKShort.classicalTab M h1 b` (so `S.c = M𝟙 = T.c`): `S.word w *ᵥ 𝟙 = fun i => (T.η i)⁻¹ * (T.word w *ᵥ T.η) i`,
   induction on `w` (letter A: `Matrix.mulVec` sum with `η_j⁻¹ η_j = 1`; letter C: diagonal, unchanged).
4. `b ⬝ᵥ (S.word w *ᵥ 𝟙) = T.b ⬝ᵥ (T.word w *ᵥ T.η)`; so `S.HasOrder p`; conclude with
   `RKShort.hasOrder_classicalTab_iff`.
Mathlib: `Matrix.mulVec`, `dotProduct`, `Finset.sum_congr`, `inv_mul_cancel₀`. Estimate 100–150 lines. Risk: low.

### 4.2 `gL_join` (CONSTRUCT Theorem 2)

```lean
theorem gL_join [CharZero K] {N1 N2 e e' : ℕ} {a1 a2 : RK.Tab K} (hN1 : 1 ≤ N1) (hN2 : 1 ≤ N2)
    (h1 : FrontA gL_linNotion a1 (range N1) e) (h2 : FrontA gL_linNotion a2 (range N2) e') :
    ∃ T : RKShort.GTab K (N1 + N2), T.HasOrder (e + e' + 2)
```
Core lemma (new, used by both `gL_join` and `gL_join_ordinary`): for tableaux `b1`, `b2` (already scaled), coefficient rows
`B` of `b1` at e on `range N1` and `Bt` of `b2` at e' on `range N2`, and `hnode : ∀ v < N1, ∀ σ < N2, RK.nodes b1 v ≠
1 - RK.nodes b2 (N2-1-σ)`:
```lean
theorem gJ_core ... : ∃ T : RKShort.GTab K (N1 + N2), T.HasOrder (e + e' + 2) ∧
    (∀ v : Fin N1, T.η (Fin.castAdd N2 v) = 1) ∧
    ∀ σ : Fin N2, T.η (Fin.natAdd N1 σ) =
      ∑ v : Fin N1, gJ_y b2 Bt N2 e' ((X - C (RK.nodes b1 v)) * gJ_phi B N1 e (Pi.single v 1)) σ /
        (1 - RK.nodes b2 (N2 - 1 - σ) - RK.nodes b1 v)
```
(Here Lean's `X` is the polynomial variable t; `X_σ` of Section 2 is `1 - RK.nodes b2 (N2-1-σ)`.)
Definitions: `gJ_phi B N1 e x = Σ_{d∈range(e+1)} C (Σ_v B d v * x v) * X^d`; `gJ_y b2 Bt N2 e' q σ = Σ_{d∈range(e'+1)}
ang((1-X)^d * q) * Bt d (N2-1-σ)`; blocks over `Fin N1 ⊕ Fin N2` with `Matrix.fromBlocks`; `R_L := LinearMap.toMatrix' F_L`
for the linear maps `F_A x = gJ_y (polyJ (φ x) - φ (A1 *ᵥ x))`, `F_C x = gJ_y (X * φ x - φ (C1 *ᵥ x))`
(`LinearMap.toMatrix'_mulVec`, `Mathlib/LinearAlgebra/Matrix/ToLin.lean:421`); the GTab by `Matrix.reindex finSumFinEquiv`.
Steps (CONSTRUCT line numbers):
1. Bridges (line 72 sets h1 = h2 = 1 after scaling): `(word1 v *ᵥ 𝟙) i = RK.act b1 v 𝟙 i` (`RK.mAct_eq`, as in `gL_mEw_ofTab`); `(word2 u *ᵥ y) σ =
   gN_act2 b2 N2 u y σ` (induction on u; `A2 σ σ' = if σ' < σ then b2 (N2-1-σ') (N2-1-σ) else 0`, `Fin.sum_univ_eq_sum_range`).
   40–80 lines.
2. `φ(word1 v 𝟙) = RK.wpoly v 1` for |v| ≤ e (coefficient rows; `as_sum_range_C_mul_X_pow`, `gL_natDegree_wpoly_le`, as in
   `gL_coeffRows`), `φ 𝟙 = 1`. 40 lines.
3. (1) (line 74): `Σ_σ (word2 u *ᵥ gJ_y q) σ = ang (wpoly u q)` for |u| ≤ e': the row `Σ_d ang((1-X)^d q) • Bt d` is a
   `gL_LinRow` of order e' with functional `gN_psi q` (sum of rows, `gL_lin_add/smul`, `congr_fn` with `gE_fnl_expand`);
   then `gN_refl_row` and `gN_adj_ang`. 60 lines.
4. (a) (line 77): `word'(v) z' = (word1 v 𝟙, 0)` for |v| ≤ e; induction on v (`fromBlocks_mulVec`); the second component
   is `y(L^ φ(x) - φ(L1 x)) = y(0) = 0` by step 2 for `x = word1 v' 𝟙`. 60 lines.
5. (b) (lines 78–79): `b' ⬝ᵥ word'(u) (x,s) = ang(wpoly u (φ x)) + Σ (word2 u s)` for |u| ≤ e'+1; `List.reverseRecOn`
   (as `gN_refl_row`), step 3, `RK.wpoly_append` (`RKBound/P2/Calc.lean:169`). 80 lines.
6. Total (line 80): `w = u ++ v`, `|v| = min(|w|, e)`, `List.take/drop`; `b' word'(w) z' = ang(wpoly w 1) = 1/γ(τ_w)`
   (`gL_ang_wpoly`). 40 lines.
7. `A' z' = C' z'` (line 81): first block `b1`'s `A1 𝟙 = C1 𝟙`; second: `y(J1 - φ(c1)) - y(t - φ(c1)) = y(J1 - t) = 0`
   (`φ(A1𝟙) = φ(C1𝟙)` as vectors). 30 lines.
8. Sylvester (line 82): `W σ v = R_C σ v / (X_σ - c1_v)`; `T * Ti = 1`, `Ti * T = 1` (`fromBlocks_multiply`,
   `Data/Matrix/Block.lean:221`); `T C' Ti = fromBlocks C1 0 0 C2` (entrywise, `hnode`); `T A' Ti` has blocks
   `A1, 0, W A1 + R_A - A2 W, A2`. `word(T M Ti) = T word(M) Ti` by induction. 120 lines.
9. GTab via `reindex finSumFinEquiv`: `StrictLower` (cases on `finSumFinEquiv.symm i`; `castAdd`/`natAdd` order),
   `eta` field from step 7 and step 8, `HasOrder` from step 6 (`Matrix.submatrix_mul`, `Equiv.sum_comp`), the η values
   (`T z' = (𝟙, W𝟙)`). 150–250 lines.
`gL_join` itself: choose `h2 ∉ {0} ∪ {ct_s⁻¹}`, then `h1 ∉ {0} ∪ {X_σ/c_v}` (`Infinite.exists_notMem_finset`); scaling lemmas
(`RK.act (h•a) w v = h^|w| • …`, rows `h^{-d} • B d`; 60–80 lines); `gL_coeffRows` for both; `gJ_core`.
Estimate `gJ_core` + `gL_join`: 650–950 lines. Risks: index bookkeeping of the reflection (mitigated by reusing
Endpoint's `gN_act2` lemmas), reindexing between `Fin N1 ⊕ Fin N2` and `Fin (N1+N2)`.

### 4.3 `gL_join_ordinary` (ORDINARY 23; CHECKQ 56–58; Section 2)

```lean
theorem gL_join_ordinary [CharZero K] {N1 N2 e e' : ℕ} {a1 a2 : RK.Tab K} (hN1 : 1 ≤ N1) (hN2 : 1 ≤ N2)
    (h1 : FrontA gL_linNotion a1 (range N1) e) (h2 : FrontA gL_linNotion a2 (range N2) e')
    (hB2 : FrontB gL_linNotion a2 (range N2) e') :
    ∃ T : RKShort.GTab K (N1 + N2), T.HasOrder (e + e' + 2) ∧ ∀ s, T.η s ≠ 0
```
Steps: Section 2.6, with lemmas
* `gJ_beta_ne_zero : ang (X^m * (1-X)^d) ≠ 0` (2.5; 40–60 lines);
* `gJ_nullRows` (2.4: `ε^(s)` null of order e' on `range N2`, `ε^(s)_s = r^(s)_s` when all `B''_d[s] = 0`; 60 lines);
* `gJ_G_ne_zero` (2.4: `G_s ≠ 0`; `finset_sum_coeff`, `coeff_C_mul_X_pow`, distinct exponents; 60–80 lines);
* `gJ_Y_top` (`Y_σ(t^(e+1)) = G_s.eval μ` for the rows `Bt_d`; 30 lines);
* `gJ_closed_form` (2.2, (CF); field identities, `geom_sum₂_mul`, `Finset.sum_comm`, `B_d(c^j) = δ_{dj}`; 120–180 lines);
* `gJ_P_eval`, `gJ_P_eval_zero`, `gJ_P_ne_zero` (2.3; `eval_finsetSum`, `eval_prod`, `Finset.mul_prod_erase`; 80–120 lines);
* assembly (choices 2.6, `Infinite.exists_notMem_finset`, finite unions over `range N2`; 80–120 lines).
Estimate 500–700 lines. Risk: medium (the closed form is a long but elementary field computation; do it with all terms
multiplied by `X^(e+1)` and `∏(X - hc_v)` to stay polynomial, and test it with `linear_combination` on small pieces).

### 4.4 `gL_linear_joined`

```lean
theorem gL_linear_joined [CharZero K] (e e' : ℕ) (he : 1 ≤ e) (he' : 1 ≤ e') :
    ∃ (M : Matrix (Fin ((1 + (Delta 0 e + tauCnt 0 e)) + (1 + (Delta 0 e' + e')))) …) (b : …),
      RK.StrictLower M ∧ RK.MCaterpillarOrder M b (e + e' + 2)
```
Steps: first system as in `gL_linear_single` (`gL_pipeline_tri`, `q = 0`, `S = {0}`, `N = 1`, `K' = e`; FrontA on
`{0} ∪ Ico 1 (1 + Δ(0,e) + τ(0,e))`, enlarged to `range (1 + (Delta 0 e + tauCnt 0 e))` — FrontA is monotone in S);
second system `gL_linear_system e' he' ∅` (FrontA and FrontB on `range (1 + (Delta 0 e' + e'))`, exactly the frozen
count); `gL_join_ordinary`; `gL_rescale`. The counts are those of the frozen statement: `1 + Δ(0,e) + τ(0,e)` from
`gL_pipeline_tri` and `1 + Δ(0,e') + e'` from `gL_linear_system`, whose FrontB is (b) of `gL_pipeline_all` (ORDINARY (U),
a free stage at every front) [checked against the Lean statements; counts reproduced in Section 3]. Estimate 50–80 lines.

## 5. Estimates and risks

| part | Lean lines [H] |
|---|---|
| scaling of tableaux and rows | 60–80 |
| `gJ_core` (construction, (1), (a), (b), Sylvester, GTab) | 600–850 |
| `gL_join` | 50–80 |
| `gL_join_ordinary` with 2.2–2.5 | 500–700 |
| `gL_rescale` | 100–150 |
| `gL_linear_joined` | 50–80 |
| **total** | **1,350–1,950** |

Risks: (i) the change of coordinates and reindexing (`Fin N1 ⊕ Fin N2` vs `Fin (N1+N2)`) is verbose; an alternative is
to define the joined matrices directly on `Fin (N1+N2)` by `if i < N1` cases and prove the word identity
`word(w) η = (word1 w 𝟙, W word1 w 𝟙 + …)` without T; (ii) (CF) is the longest single computation; (iii) none of the four
statements needs a change.
