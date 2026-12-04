# Phase II blueprint, part (a): formal calculus, reductions, and stage-cut tools

Source: `writeup/proof/proof.tex` (revised), Sections 2, 4, 5.1–5.3. Brief: `lean/notes/phase2_brief.md`.
Scope: `lem:calc`, `def:spine`, `eq:delta`/`eq:deltazero`, `lem:trunc`, `lem:peel`, `cor:iter`,
`cor:suffices`, `cor:911`, `prop:final`, `lem:hankel`, `cor:hankel` (with the Gaussian-node paragraph),
`lem:irr`, `lem:red`, `eq:leftid`, `lem:Rk`, `lem:rank`, `lem:orbit`, `cor:leftcut`, `lem:W`, `cor:Wdim`,
`lem:rightcut`. `thm:linear` (Section 3) is outside the Lean scope and skipped.

Checks: `lean/scripts/p2a_checks.py` (log `p2a_checks.log`, 0 failures, 8 s) and the interface prototype
`lean/scripts/p2a_proto.lean` (log `p2a_proto.log`: compiles without errors or `sorry` against the pinned
Mathlib; it contains `Jp`, `pair`, `adjA/adjC/adjW`, `wpoly`, lem:calc (i) for letters and words, the exact
images, `isG_iff_pair`, lem:calc (iii)/(iv) in moment form, `Irred`, `defect`, `peelB_last`).

Notation used below. 0-based stage indices as in Lean: proof.tex stage `i` is Lean index `i-1`; `c_s` is
`nodes a (s-1)`; `a_{12,11}` is `a 11 10`. "Pu = 0" on `r` stages means `∀ i, 1 ≤ i → i < r → u i = 0`.
`|w|` is `w.length`. `K` is a field; `[CharZero K]` is added wherever an integer is inverted.

---------------------------------------------------------------------------------------------------

## 0. Design decisions (please fix these before implementation)

**D1. Weights are moment sequences, right-hand sides are polynomials.** `IsG m p s a b` (Defs.lean)
already stores the weight `ω` only through `m k = ∫₀¹ ω t^k`. We keep that: a weight is `m : ℕ → K`. The
polynomials that words act on (exact images `w·t`, right polynomials `h_y`) are Mathlib polynomials
`K[X]`. The pairing `∫₀¹ ω f` is the linear map `pair m : K[X] →ₗ[K] K`, `pair m (X^k) = m k`. The adjoint
letters act on moment sequences: `(A^* m) k = m (k+1)/(k+1)`, `(C^* m) k = m (k+1)`. This makes `lem:calc`
(iii) literally the existing `catMom_succ_div` and `catMom_sub` (Peel.lean), and `ω` never needs to be a
polynomial. (Checked: `p2a_checks.py` "adjoint action on moment sequences"; prototype `pair_Jp`, `pair_X`,
`pair_wpoly` compile.)

**D2. Polynomial weights.** "`r = (1-t)^ν q`" is represented by `polyMom ν q : ℕ → K`,
`polyMom ν q k := pair (catMom ν) (X^k * q)` (= moments of `(1-t)^ν q / ν!`; the factor `1/ν!` is harmless
because every use is homogeneous in the weight). `cor:hankel` is then exactly `Gen/Hankel.lean`
(`hank_mulVec_injective`), since `polyMom ν q (a+i) = ∑_j q_j · catMom ν (i+j+a)`.

**D3. Formal integration** has no Mathlib counterpart (checked: no polynomial antiderivative in the pinned
Mathlib). Define `Jp := Polynomial.lsum (fun k => ((k:K)+1)⁻¹ • monomial (k+1))`; identities are proved
on monomials with `Polynomial.lhom_ext'` (prototype compiles).

**D4. Combinations of words.** `wordsLe k : Finset Word` (words of length `≤ k`, recursively:
`{[]} ∪ image (A :: ·) (wordsLe k) ∪ image (C :: ·) (wordsLe k)` for `k+1`), and coefficient vectors
`LComb k := wordsLe k → K` (finite-dimensional, so `finrank` and rank–nullity apply). The cardinality
`2^{k+1}-1` is never needed (it cancels in `lem:rank`).

**D5. Irreducibility in dual form.** `Irred a s : Prop := ∀ x : Fin (s-1) → K,
(∀ w, ∑ i, x i * wvec a w (i+1) = 0) → x = 0` (prototype compiles). This is what every use needs
(`lem:orbit`(a), `lem:red`, `lem:irr`(c),(d)); `lem:irr`(b) becomes trivial. The span form
(`Mspan a s = ⊤`) is proved equivalent but only used inside `lem:irr`(a).

**D6. Stage-local truncation is free.** Lean tableaux are global functions `ℕ → ℕ → K`; `A_{1:r}` is the
same `a` with `s := r`. `lem:trunc` reduces to "`dot s u v = dot r u v` when `u` vanishes on `r..s-1`".

**D7. Interfaces "has right length" / "has left length".** Sections 5.6–7 manipulate vectors
`v, Av, Cv, (C-γ)v` together with their polynomials, and left vectors `u, A^Tu, (C-y)u` with their
weights. Provide two predicates (closed under the letters and under linear combinations):

```lean
def HasRight (a : Tab K) (k : ℕ) (v : Vec K) (h : K[X]) : Prop :=
  ∃ y : LComb k, (∑ w, y w • wvec a w.1) = v ∧ (∑ w, y w • wpoly w.1 X) = h
def HasLeft (a : Tab K) (s : ℕ) (b : Vec K) (m : ℕ → K) (k : ℕ) (u : Vec K) (r : ℕ → K) : Prop :=
  ∃ x : LComb k, (∑ w, x w • lactG a (nodes a) s w.1 b) = u ∧ (∑ w, x w • adjW w.1 m) = r
```

`lactG` (Gen/Defs.lean) is the row action `b^T w`; `dot_lactG` (Gen/Pairing.lean) is the transpose
identity. The single pairing theorem `leftid` (eq:leftid) then serves `thm:B` Step 2, `thm:A` Steps 1–3
and the tails.

---------------------------------------------------------------------------------------------------

## 1. What already exists (reuse, do not reprove)

| proof.tex | Lean (existing) | file | remark |
|---|---|---|---|
| tableau, `c = A1`, words, `w c` | `Tab`, `Vec`, `nodes`, `mulA`, `mulC`, `act`, `wvec` | Defs | 0-based, global |
| `λ_w`, eq:lambda | `lam` | Defs | recursion is eq:lambda verbatim |
| def:spine `G(ω;p,s)`, `Cat_n(p,s)`, `F(n,p,s)` | `IsG m p s a b`, `Cat n p s`, `F K n p s` | Defs | moment form; `catMom n k = k!/(n+k+1)!` |
| `L_n(t^k)` (lem:calc iv, 2nd half) | `catMom` | Defs | |
| lem:calc (iii) | `catMom_succ_div`, `catMom_sub` | Peel | moment form of `J^*ω_n=ω_{n+1}`, `(1-t)ω_n=(n+1)ω_{n+1}` |
| lem:peel (γ = 0 part) | `peelB`, `dot_mulA`, `peel` | Peel | `peelB a s b` = `(A^T b)` |
| lem:peel (γ = 1 part, 12 stages) | `oneSubCB`, `two_ends` | Main | only `Cat1`, only `s = 12` |
| padding (cor:suffices proof) | `cut`, `dot_cut`, `IsG.pad` | Peel | |
| cor:iter | `cat_peel_iter` | Release | word-only; no side condition needed |
| cor:911 | `cat_stage_bound_85_weighted` (`8 ≤ p → p+3 ≤ s`) at `p = 9` | Release | gives `12 ≤ s` |
| thm:butcher85 | `B85.not_cat_8_10`, `butcher1985_holds` | B85/Main | |
| prop:final | `not_cat1_9_12` (Cat1 form), `stage_bound` | Main | conditional on `StatementA/B` |
| lem:hankel, cor:hankel (a),(b) | `gram_posDef`, `gramQ_det_ne_zero`, `hank_mulVec_injective`, `hank_vecMul_injective`, `gram_quad_pos` | Gen/Hankel | weight `x^a(1-x)^b/b!` |
| `b^T w` (row action), transpose | `lactG`, `dot_lactG`, `lactG_append`, `actG_append`, `act_eq_actG` | Gen/Defs, Gen/Pairing, Gen/Basic | `lactG a (nodes a) s w b = (w^T b)` |
| linearity of `actG`, `lactG`, `peelB` | `actG_add/smul/sub/sum`, `lactG_sub/smul`, `peelB_sub'`, `peelB_smul'`, `mulA_add'` | Gen/Basic | |
| `lam` ≠ 0, `catMom` ≠ 0 | `lamG_one` + `lamG_ne_zero`, `catMom_ne_zero` | Gen/Basic | `lam w = lamG 1 w` |
| right vectors vanish at stage 1 | `act_zero` (`w ≠ []`); `nodes a 0 = 0` by `simp` | Caterpillar | |
| `C^j` word | `wC` | Gen/Defs | |
| locality of `actG` | `actG_congr`, `actG_vanish` | Gen/Basic | |

Not reusable: `Gen/Reduce.lean` (Butcher-1975 shifts `shT/shV` that delete the *first* stages; `lem:red`
deletes an interior stage and redistributes its coefficients), `Gen/Rank.lean` (`rank_dichotomy`,
`staircase`: block-matrix statements for Butcher's Theorem 4.3; the rank arguments here are plain
rank–nullity on `LComb k`), `Gen/Degen`, `Gen/Pivot`.

---------------------------------------------------------------------------------------------------

## 2. Nodes

Each node: Lean name, statement, proof steps, dependencies (proof.tex labels in brackets), nonvanishing
obligations (NZ) and case splits (CS). "new" = not in the project.

### File P2/Calc.lean — formal calculus (`lem:calc`, eq:lambda, eq:G in pairing form, `lem:Rk`)

Definitions (new): `Jp`, `pair`, `adjA`, `adjC`, `wpoly`, `adjW`, `polyMom` as in D1–D3 (exact code in
`p2a_proto.lean`), and `Lmom n := pair (catMom n)` (= `L_n`).

1. `Jp_monomial` — `Jp (monomial k c) = monomial (k+1) (((k:K)+1)⁻¹ * c)`. **done in prototype.**
2. `pair_monomial` — `pair m (monomial k c) = m k * c`. **done.**
3. `pair_Jp` [lem:calc (i), A] — `pair m (Jp f) = pair (adjA m) f`. Linear maps agree on monomials:
   `m(k+1)·((k+1)⁻¹c) = m(k+1)/(k+1)·c`. No NZ needed (identity holds in any field). **done.**
4. `pair_X` [lem:calc (i), C] — `pair m (X * f) = pair (adjC m) f`. **done.**
5. `pair_wpoly` [lem:calc (i), words] — `pair m (wpoly w f) = pair (adjW w m) f`; induction on `w`. **done.**
6. `wpoly_append` — `wpoly (w ++ v) f = wpoly w (wpoly v f)`; `adjW_append` —
   `adjW (w ++ v) m = adjW v (adjW w m)`. Induction on `w`.
7. `wpoly_X` [eq:lambda, exact images] — `wpoly w X = monomial (|w|+1) (lam w)`. Induction; the A-step is
   `lam w / (|w|+2) = ((|w|+1 : K)+1)⁻¹ * lam w`. **done.**
8. `isG_iff_pair` [eq:G] — `IsG m p s a b ↔ ∀ w, |w|+2 ≤ p → dot s b (wvec a w) = pair m (wpoly w X)`. **done.**
9. `Jp_X_mul` [lem:calc (ii)] — `Jp (X * f) = X * Jp f - Jp (Jp f)`. On monomials:
   `t^{k+2}/(k+2) = t^{k+2}/(k+1) - t^{k+2}/((k+1)(k+2))`. NZ: `(k:K)+1 ≠ 0`, `(k:K)+2 ≠ 0` (CharZero).
   Iterate: `Jp^[j] (X * f) = X * Jp^[j] f - (j:K) • Jp^[j+1] f` by induction on `j` (uses `Jp_X_mul` and
   linearity). Used by `thm:A` Step 2(d) (commutator `tJ - Jt = J²`).
10. `adjA_catMom` [lem:calc (iii)] — `adjA (catMom n) = catMom (n+1)` = `catMom_succ_div`. **done.**
    `adjC_catMom` — `adjC (catMom n) = catMom n - ((n:K)+1) • catMom (n+1)` = `catMom_sub`.
11. `pair_Jp_iter` [lem:calc (iv)] — `pair (catMom n) (Jp^[j] f) = pair (catMom (n+j)) f`. **done.**
    `Lmom_X_pow` — `Lmom n (X^k) = catMom n k` (from `pair_monomial`).
12. `Lmom_Jp_X` [lem:calc (v)] — `Lmom n (Jp^[j] (X * f)) = Lmom n (Jp^[j] f) - ((n:K)+j+1) * Lmom n (Jp^[j+1] f)`.
    Proof in moment form (does not need (ii)): left = `pair (catMom (n+j)) (X*f)` (11) `= pair (adjC (catMom (n+j))) f`
    (4) `= pair (catMom (n+j)) f - (n+j+1) pair (catMom (n+j+1)) f` (10, `pair` linear in `m`: lemma
    `pair_sub_left`, `pair_smul_left`, proved by `Polynomial.induction_on'`), then (11) backwards. Checked
    for n ≤ 4, k ≤ 4, j ≤ 3 (`calc(v)`).
13. `adjW_linear` — `adjW w (m + m') = …`, `adjW w (c • m) = c • adjW w m` (each letter is linear).
14. `polyMom_X_mul` — `polyMom ν (X * q) k = polyMom ν q (k+1)`;
    `polyMom_one_sub` — `polyMom ν ((1 - X) * q) = ((ν:K)+1) • polyMom (ν+1) q` (from `catMom_sub`, linear in `q`);
    `catMom_eq_polyMom` — `catMom (n+j) = polyMom n (C (n!/(n+j)! : K) * (1 - X)^j)` (iterate the previous).
    `pair_polyMom` — `pair (polyMom ν q) h = pair (catMom ν) (q * h)` (= `∫ r h`).
15. `Rspace n k := Submodule.span K {m | ∃ w, |w| ≤ k ∧ m = adjW w (catMom n)}` (`R_k` of proof.tex).
16. `Rspace_le` [lem:Rk ⊆] — every `adjW w (catMom n)` with `|w| ≤ k` lies in
    `span {catMom (n+j) | j ≤ k}`. Induction on `w` generalizing the degree bound `d`: if
    `m ∈ span{catMom(n+j) : j ≤ d}` then `adjA m, adjC m ∈ span{catMom(n+j) : j ≤ d+1}` by (10)
    (`adjC (catMom ν) = catMom ν - (ν+1) catMom (ν+1)`). Checked n ≤ 3, k ≤ 4 (`lem:Rk`).
17. `Rspace_eq` [lem:Rk] — `Rspace n k = span{catMom (n+j) | j ≤ k}` (⊇: `catMom (n+j) = adjW (wA j) (catMom n)`).
18. `Rspace_eq_polyMom` [lem:Rk] — `m ∈ Rspace n k ↔ ∃ q : K[X], q.natDegree ≤ k ∧ m = polyMom n q`
    (14: the `(1-X)^j`, `j ≤ k`, span `degreeLE k`).
19. `Rspace_finrank` [lem:Rk] — `finrank K (Rspace n k) = k + 1`. Linear independence of `catMom (n+j)`,
    `j ≤ k`: if `∑ α_j catMom(n+j) = 0` then `polyMom n q = 0` with `q = ∑ α_j (n!/(n+j)!)(1-X)^j`,
    so `q = 0` by `hankel_a` (a = 0, k+1 moments; P2/Hankel), and the `(1-X)^j` are independent (distinct
    degrees). NZ: `(n+j)! ≠ 0` (CharZero). Depends on [cor:hankel (a)].

### File P2/Reductions.lean — `lem:trunc`, `lem:peel`, `eq:delta`, `cor:iter`, `cor:suffices`, `cor:911`, `prop:final`

20. `dot_trunc` [lem:trunc] — `r ≤ s → (∀ i, r ≤ i → i < s → u i = 0) → dot s u v = dot r u v`.
    `IsG.trunc` — the same hypotheses turn `IsG m q s a u` into `IsG m q r a u`. (Locality of `wvec` is
    automatic in Lean, D6.) `IsG.dropLast` (`u (s-1) = 0`) is the case `r = s-1`.
21. `peelB_last` — `peelB a s b (s-1) = 0` **(done in prototype)**; `dot_peelB` —
    `dot s (peelB a s b) v = dot s b (mulA a v)` (`dot_mulA` + `peelB_last`).
22. `peel_gamma` [lem:peel] — for `IsG m p s a b`, `|w|+3 ≤ p`, `γ : K`:
    `dot s (fun i => (γ - nodes a i) * b i) (wvec a w) = lam w * (γ * m (|w|+1) - m (|w|+2))`
    (conditions for `w` and `C::w`). With `m = catMom n`, `γ = 1`: right side `= (n+1) lam w catMom (n+1) (|w|+1)`
    (`catMom_sub`). Generalizes `dot_oneSubCB`/`two_ends` (Main) to any `s` and the word-only system;
    used by `thm:A` Step 1 (third bullet, "lem:peel twice") and (R4), and by the word-only `prop:final`.
    `peel` (existing) is the `A^T b` half.
23. `defect a s n b i := peelB a s b i - (1 - nodes a i) * b i / ((n:K)+1)` [eq:delta] **(def in prototype)**.
    `defect_last` — `1 ≤ s → defect a s n b (s-1) = -(1 - nodes a (s-1)) * b (s-1) / ((n:K)+1)`
    (`peelB_last`). `defect_last_ne` — `b (s-1) ≠ 0 → nodes a (s-1) ≠ 1 → defect a s n b (s-1) ≠ 0`
    (NZ: `(n:K)+1 ≠ 0`).
24. `defect_zero` [eq:deltazero] — `Cat n p s a b → |w|+3 ≤ p → dot s (defect a s n b) (wvec a w) = 0`.
    Steps: split the dot (linearity); `dot_peelB`; the conditions for `A::w`, `w`, `C::w`; the scalar
    identity `lam w/(|w|+2)·M_{k+1} - (lam w M_k - lam w M_{k+1})/(n+1) = 0` with `M = catMom n`,
    `k = |w|+1`, which is `catMom_succ_div` and `catMom_sub`. Checked n ≤ 5, |w| ≤ 6.
25. `defect_hasLeft` — `HasLeft a s b (catMom n) 1 (defect a s n b) 0`: the combination
    `x_δ = e_[A] - (n+1)⁻¹ e_[] + (n+1)⁻¹ e_[C]` has `u_x = δ` and `r_x = adjA M - M/(n+1) + adjC M/(n+1) = 0`
    (checked, "delta = u_x with r_x = 0"). Gives `defect_zero` again via `leftid`; needed for `cor:leftcut`.
26. `cat_peel_iter` [cor:iter] — **exists** (Release.lean).
27. `noCat9_le11` [cor:911] — `s ≤ 11 → ¬ Cat n 9 s a b`: `cat_stage_bound_85_weighted (p := 9)` gives
    `12 ≤ s`. One line.
28. `two_ends_word` [prop:final, word-only] — `Cat n 9 12 a b → nodes a 10 = 1 → nodes a 11 = 1 →
    Cat (n+1) 8 10 a (oneSubCB a n b)`. Copy of the first component of `two_ends` (or from `peel_gamma` +
    `dot_trunc`). `noCat912` [prop:final] — `StatementA K → StatementB K → ∀ n a b, ¬ Cat n 9 12 a b`
    (`hB n`; `peel` gives `Cat (n+1) 8 11 a (peelB a 12 b)`, `hA (n+1)` gives `nodes a 10 = 1`;
    `two_ends_word`; `B85.not_cat_8_10`).
29. `stage_bound_word` [cor:suffices] — `(∀ m a b, ¬ Cat m 9 12 a b) → Cat n p s a b → 9 ≤ p → p + 4 ≤ s`;
    copy of `cat_stage_bound_of` (pad to `p+3`, peel `p-9` times). The existing `stage_bound` already
    gives the theorem for `HasOrder` once `StatementA/B` are proved; this node is only needed for the
    planned export `noCat912` + word-only bound.

### File P2/Hankel.lean — `lem:hankel`, `cor:hankel`, Gaussian nodes

30. `lem:hankel` — **exists**: `hankQ_det_ne_zero`, `gram_det_ne_zero` (proof via `gram_posDef` over ℝ and
    base change; no ordering on `K`).
31. `hankel_a` [cor:hankel (a)] — `q.natDegree < k ∨ q = 0 → (∀ i < k, polyMom ν q (a+i) = 0) → q = 0`.
    Expand `polyMom ν q (a+i) = ∑_{j<k} q.coeff j * catMom ν (i+j+a)` and apply `hank_mulVec_injective a ν k`
    to `α j = q.coeff j`; then `Polynomial.ext`. (Use `q ∈ degreeLT K k` as the hypothesis form.)
32. `hankel_b` [cor:hankel (b)] — `q, q' ∈ degreeLE K d → (∀ i ≤ d, polyMom ν q (a+i) = polyMom ν q' (a+i)) → q = q'`
    (apply 31 to `q - q'`, `k = d+1`). Corollary `hankel_b_ne` — `q ∈ degreeLE K d → q ≠ 0 →
    ∃ i ≤ d, polyMom ν q (1+i) ≠ 0` (`a = 1`: "r ≠ 0 implies (m_1,…,m_{d+1}) ≠ 0").
33. `hankel_c` [cor:hankel (c)] — `∃ π : ℚ[X], π.Monic ∧ π.natDegree = k ∧
    (∀ i < k, polyMom ν (π.map (algebraMap ℚ K)) (a+i) = 0) ∧
    ∀ q ∈ degreeLE K k, (∀ i < k, polyMom ν q (a+i) = 0) → q = C (q.coeff k) * π.map (algebraMap ℚ K)`.
    Steps: over ℚ solve `H α = -col_k` with `H = hankQ a ν k` invertible (`hankQ_det_ne_zero`), put
    `π = X^k + ∑ α_j X^j`; orthogonality over `K` by casting (`polyMom` commutes with `map` since `catMom`
    is a cast of a rational, `gram_map`); uniqueness: `q - q_k π ∈ degreeLT K k`, apply 31.
    Used by `thm:A` (eq:quad, the sparse cubic, R1).
34. `Pcub ν : ℚ[X] := (ν+5)(ν+6)(ν+7) X^3 - 12(ν+5)(ν+6) X^2 + 36(ν+5) X - 24` (proof.tex `P_ν`,
    Section 5.5; it is the only cubic whose roots the proof places in a real embedding).
    `Pcub_orth` — `∀ i < 3, polyMom ν (Pcub ν) (1+i) = 0` (checked with ν symbolic). Exact identity in
    `catMom`; prove by `field_simp; ring` after unfolding `catMom ν (k)` for k ≤ 5 into
    `1/((ν+1)⋯(ν+k+1))·k!/ν!`.
35. `Pcub_three_roots` [Gaussian nodes for P_ν] — over ℝ there are `ξ₁ < ξ₂ < ξ₃` in `(0,1)` with
    `eval ξᵢ (Pcub ν) = 0`, hence `(Pcub ν).map (algebraMap ℚ ℝ)` splits. Proof by the intermediate value
    theorem with the exact sign certificate (checked, `hankel` section of the log):
    with `t = z/(ν+5)`,
    `(ν+5)² P_ν(0) = -24(ν+5)²`, `(ν+5)² P_ν(2/(ν+5)) = 8(ν+3)(ν+4)`, `(ν+5)² P_ν(4/(ν+5)) = -8(ν+1)(ν+9)`,
    `P_ν(1) = (ν+1)(ν+2)(ν+3)`; signs `-,+,-,+` for every real `ν ≥ 0`, and `4/(ν+5) < 1`. Three sign changes
    of a cubic give three distinct real roots, so it splits over ℝ. This replaces the general
    "orthogonal polynomial has k simple roots in (0,1)" argument of proof.tex (which is correct but
    needs sign-change bookkeeping in Lean).
36. `root_transfer` [real embedding of ℚ(x)] — for `π G : ℚ[X]`, `π ≠ 0`, `(π.map (algebraMap ℚ ℝ))`
    splits, `x : K` with `aeval x π = 0`, and `∀ ξ : ℝ, aeval ξ π = 0 → aeval ξ G ≠ 0`: `aeval x G ≠ 0`.
    Proof: `μ := minpoly ℚ x` (x is algebraic: `π ≠ 0`), `μ ∣ π`; if `aeval x G = 0` then `μ ∣ G`;
    `μ` divides a polynomial that splits over ℝ and has positive degree, so it has a real root `ξ`
    (`Splits.of_dvd`, `Splits.exists_eval_eq_zero`), and then `π(ξ) = G(ξ) = 0`. No ordering on `K`.
    Remark: the uses in `thm:A` (Step 2(e): `H'_2, H'_3, Γ > 0` for `Jh = t²(t-x)²/4`; Step 5 (R4):
    `∫(1-t)^{n+4}h > 0`) need positivity at *every real root* `ξ`, which holds for every real `ξ`
    (the integrands are squares times `t^a(1-t)^b`); the location `ξ ∈ (0,1)` is not needed. The real
    positivity itself is `gram_quad_pos`-style (Gen/Hankel) and belongs to the `thm:A` part; the
    alternative is an exact coprimality certificate `U π + V G = R(ν)` per quantity (plan,
    "Reality and positivity").

### File P2/Irred.lean — `lem:irr`, `lem:red`

Definitions (new): `projP s : Vec K →ₗ[K] (Fin (s-1) → K)`, `projP s v i = v (i+1)` (proof.tex `P`);
`hatA a s`, `hatC a s`, `hatAT a s : (Fin (s-1) → K) →ₗ[K] (Fin (s-1) → K)`
(`(hatA y) i = ∑ j < i, a (i+1) (j+1) * y j`, `(hatC y) i = nodes a (i+1) * y i`,
`(hatAT y) j = ∑_{j < i < s-1} a (i+1) (j+1) * y i`); `Irred` (D5);
`Vk a s k := span {projP s (wvec a w) | |w| ≤ k}`, `Mspan a s := span (range fun w => projP s (wvec a w))`.

37. `wvec_zero` — `wvec a w 0 = 0` (`act_zero`, `nodes a 0 = 0`).
38. `projP_mulA`, `projP_mulC`, `projP_peelB` — `v 0 = 0 → projP s (mulA a v) = hatA a s (projP s v)`;
    `projP s (mulC a v) = hatC a s (projP s v)`; `projP s (peelB a s x) = hatAT a s (projP s x)`;
    and the adjunction `∑ y_i (hatA z)_i = ∑ (hatAT y)_i z_i`.
39. `Vk_succ` [lem:irr (a), recursion] — `Vk a s (k+1) = span{projP s (nodes a)} ⊔ (Vk a s k).map (hatA a s) ⊔ (Vk a s k).map (hatC a s)`.
    From `wvec a (Z::w) = Z (wvec a w)`, 37, 38.
40. `Vk_stable` [lem:irr (a)] — `Vk a s (k+1) = Vk a s k → ∀ j ≥ k, Vk a s j = Vk a s k`; then
    `Vk_eq_M_of_stable`.
41. `Vk_finrank` [lem:irr (a), strong form] — `k₀ ≤ k → min (finrank (Vk a s k₀) + (k - k₀)) (finrank (Mspan a s)) ≤ finrank (Vk a s k)`.
    CS: stable at some `k' ≤ k` (then `Vk = Mspan`) or strictly increasing on `[k₀, k]`.
    The paper's statement `dim V_k ≥ min(k+1, dim M)` is the case `k₀ = 0` (`dim V_0 = 1` if `Pc ≠ 0`;
    CS `Pc = 0` ⇒ `Mspan = ⊥`). The strong form is what `thm:A` Step 2(c) uses ("dim V_1 = 3 … reaches
    K^6 at length 4"); see §4, item 1.
42. `Vk_eq_M` [lem:irr (a)] — `2 ≤ s → Vk a s (s-2) = Mspan a s` (41 with `finrank Mspan ≤ s-1`).
43. `irred_iff_span` — `Irred a s ↔ Mspan a s = ⊤` (orthogonal complement in `Fin (s-1) → K` via
    `Module.Dual`/dot product; or skip and use only the dual form plus 42 in the form
    "x ⟂ Vk (s-2) → x ⟂ every projP (wvec a w)").
44. `irred_mono` [lem:irr (b)] — `Irred a s → r ≤ s → Irred a r` (extend `x` by zeros; immediate in the
    dual form).
45. `irr_c` [lem:irr (c)] — `Irred a s → 2 ≤ r → r ≤ s → (∀ w, |w|+2 ≤ r → dot r u (wvec a w) = 0) →
    ∀ i, 1 ≤ i → i < r → u i = 0`. Steps: `Irred a r` (44); `dot r u (wvec a w) = ∑_{i<r-1} u(i+1) wvec a w (i+1)`
    (37); orthogonality to `Vk a r (r-2) = Mspan a r` (42) gives orthogonality to all words; `Irred a r`.
    For `r = 1` the conclusion is vacuous (state a wrapper `irr_c'` with `1 ≤ r`, needed by `lem:rank`
    when `s - j = 1`; never happens in the instantiations).
46. `irr_d` [lem:irr (d)] — `Irred a s → 2 ≤ s → nodes a 1 ≠ 0`. If `nodes a 1 = 0` then `wvec a w 1 = 0`
    for all `w` (induction: `(mulA a v) 1 = a 1 0 * v 0 = 0`, `(mulC a v) 1 = 0`), so `x = e_0` (index for
    stage 2) contradicts `Irred`.
47. `lem_red` [lem:red] — `IsG m p s a b → ¬ Irred a s → ∃ a' b', IsG m p (s-1) a' b'`.
    Construction (0-based). From `¬Irred`: `x ≠ 0` orthogonal to all `projP s (wvec a w)`. Let `M` be the
    largest index with `x (M-1) ≠ 0` (so `1 ≤ M < s` is the deleted index, proof.tex `m = M+1`) and
    `κ l := -x (l-1) / x (M-1)` for `1 ≤ l < M`; then (`rel`) `wvec a w M = ∑_{1≤l<M} κ l * wvec a w l` for
    every `w`. Reindex `σ i := if i < M then i else i+1`. Define for `i < s-1`
    `a' i j := a (σ i) (σ j) + (if M < σ i ∧ 1 ≤ j ∧ j < M then a (σ i) M * κ j else 0)` for `1 ≤ j < i`,
    `a' i 0 := nodes a (σ i) - ∑_{1 ≤ j < i} a' i j`, and
    `b' j := b (σ j) + (if 1 ≤ j ∧ j < M then b M * κ j else 0)`.
    Lemmas: (i) `nodes a' i = nodes a (σ i)` (`i < s-1`); (ii) `wvec a' w i = wvec a w (σ i)` for
    `i < s-1`, by induction on `w`: for the letter A and `σ i > M`,
    `∑_{1≤j<i} a' i j x(σ j) = ∑_{1≤l<σ i, l≠M} a (σ i) l x l + a (σ i) M ∑_{1≤l<M} κ l x l = (mulA a x)(σ i)`
    using `x 0 = 0` (37) and `rel`; for `σ i < M` the row is unchanged; C is diagonal;
    (iii) `dot (s-1) b' (wvec a' w) = dot s b (wvec a w)` (split the sum at `M`, use `rel`).
    NZ: `x (M-1) ≠ 0` (choice of `M`). Checked numerically (duplicated stage, |w| ≤ 6) with exactly these
    formulas (`lem:red` in the log). This is the hardest node of the file (finite-sum reindexing).

### File P2/LeftCut.lean — eq:leftid, `lem:rank`, `lem:orbit`, `cor:leftcut`

Definitions (new): `wordsLe`, `LComb k` (D4); `lvec a s b (x : LComb k) := ∑ w, x w • lactG a (nodes a) s w.1 b`
(proof.tex `u_x`); `lmom m (x : LComb k) := ∑ w, x w • adjW w.1 m` (`r_x`); `rvec a y`, `rpoly y` (right
combinations); `HasLeft`, `HasRight` (D7).

48. `leftid` [eq:leftid] — `IsG m p s a b → (x : LComb k) → |v| + k + 2 ≤ p →
    dot s (lvec a s b x) (wvec a v) = pair (lmom m x) (wpoly v X)`.
    Steps: linearity; `dot_lactG` (`dot s (lactG … w b) (wvec a v) = dot s b (actG … w (wvec a v))`);
    `act_eq_actG`, `actG_append` give `wvec a (w ++ v)`; `IsG` at `w ++ v` (length budget); `wpoly_append`,
    `pair_wpoly`. Checked indirectly (`calc(i) words`).
49. `leftid_isG` — same hypotheses with `k + 2 ≤ p`: `IsG (lmom m x) (p - k) s a (lvec a s b x)`
    (48 + `isG_iff_pair`).
50. `leftid_right` [eq:leftid, general] — `IsG m p s a b → HasLeft a s b m k u r → HasRight a k' v h →
    k + k' + 2 ≤ p → dot s u v = pair r h`. Bilinear extension of 48. This is the form used in
    `thm:B` Step 2 (`k = 3`, `k' ≤ 4`, `p = 9`) and `thm:A` Steps 1–3.
51. `HasRight` closure — `HasRight a k v h → HasRight a (k+1) (mulA a v) (Jp h)`,
    `… (mulC a v) (X * h)`, `HasRight.mono (k ≤ k')`, `.add`, `.smul`, `.sub`; `hasRight_word` —
    `HasRight a |w| (wvec a w) (wpoly w X)`; `HasRight.zero_at` — `v 0 = 0`; `rpoly ∈ span{X^(i+1) | i ≤ k}`.
    (Proof.tex paragraph "Right combinations".) Reindexing `LComb k → LComb (k+1)` along `w ↦ Z :: w`.
52. `HasLeft` closure — `HasLeft … k u r → HasLeft … (k+1) (peelB a s u) (adjA r)`,
    `(mulCv (nodes a) u) (adjC r)`, `.mono`, `.add`, `.smul`; `hasLeft_b` — `HasLeft … 0 b m`.
    (Needed for `A^T u`, `(C - y)u` in `thm:A`; reindex along `w ↦ w ++ [Z]` and `lactG_append`.)
53. `rho`, `tau`, `piP` (linear maps on `LComb k`): `rho x := lmom m x`, `tau x := fun i : Fin j => lvec a s b x (s - j + i)`,
    `piP x := projP s (lvec a s b x)`; `Dk := (ker rho).map piP` (`D_k`). `range rho = Rspace n k` for
    `m = catMom n` (by definition, 15).
54. `rank_a` [lem:rank (a)] — `IsG m p s a b → Irred a s → k + 2 ≤ p → j < s → s - j + k ≤ p →
    x ∈ ker tau → IsG (lmom m x) (p - k) (s - j) a (lvec a s b x) ∧ Irred a (s - j)` (49, 20, 44).
55. `rank_b` [lem:rank (b)] — same hypotheses: `finrank Dk + finrank (range rho) ≤ j + finrank ((ker tau).map rho)`.
    Steps (rank–nullity on `LComb k`): (i) `piP` vanishes on `ker tau ⊓ ker rho` (for such `x`, `lvec`
    is supported on `0..s-j-1` and pairs to 0 with every `wvec a v`, `|v| + 2 ≤ s - j`, by 48 and
    `s - j + k ≤ p`; then `irr_c'` with `r = s - j`); (ii) hence
    `finrank Dk ≤ finrank (ker rho) - finrank (ker rho ⊓ ker tau)`; (iii) `finrank (ker tau) ≥ dim - j`,
    `finrank (ker rho) = dim - finrank (range rho)`, and
    `finrank (ker rho ⊓ ker tau) = finrank (ker tau) - finrank ((ker tau).map rho)`.
56. `orbit_a` [lem:orbit (a)] — `Irred a s → U.map (hatAT a s) ≤ U → U.map (hatC a s) ≤ U →
    (∀ y ∈ U, ∑ i, y i * nodes a (i+1) = 0) → U = ⊥`. For `y ∈ U` and a word `w`,
    `∑ y_i (projP s (wvec a w))_i = ∑ (ŵ^T y)_i (projP s (nodes a))_i = 0` (38, induction on `w`);
    `Irred` gives `y = 0`.
57. `Uk a s d k := span {projP s (lactG a (nodes a) s w d) | |w| + 1 ≤ k}` (`U_k(d)`);
    `Uk_succ` — `Uk a s d (k+1) = Uk a s d 1 ⊔ (Uk a s d k).map (hatAT a s) ⊔ (Uk a s d k).map (hatC a s)`
    (`lactG_append` with a one-letter suffix, 38).
58. `orbit_b` [lem:orbit (b)] — `Irred a s → projP s d ≠ 0 → (∀ w, |w| + 2 + k₀ ≤ p → dot s d (wvec a w) = 0) →
    1 ≤ k → k + 1 + k₀ ≤ p → k ≤ finrank (Uk a s d k)`. Induction on `k`: `finrank (Uk 1) = 1`
    (`projP s d ≠ 0`); if `Uk (k+1) = Uk k` with `k + 2 + k₀ ≤ p`, then `Uk k` is invariant (57) and its
    generators satisfy `∑ y_i c_{i+1} = dot s (lactG … w d) (nodes a) = dot s d (wvec a w) = 0`
    (`dot_lactG`, `wvec_zero`; `|w| ≤ k - 1 ≤ p - 2 - k₀`), so `Uk k = ⊥` (56), contradicting
    `projP s d ∈ Uk k`. Checked on random examples (`lem:orbit(b)`).
59. `Uk_delta_le_Dk` — for `d = defect a s n b`, `m = catMom n`: `Uk a s d k ≤ Dk` (with `LComb k`):
    `lactG … w δ = lvec` of the combination `x_δ` shifted by `w` (`lactG_append`, 25), whose `lmom` is
    `adjW w 0 = 0` (13). Needs `|w| + 1 ≤ k`.
60. `leftcut` [cor:leftcut] — `Cat n p s a b → Irred a s → defect a s n b (s-1) ≠ 0 → 2 ≤ s → 1 ≤ k →
    k + 2 ≤ p → j < s → j ≤ 2*k → s - j + k ≤ p →
    ∃ x : LComb k, (∀ i, s - j ≤ i → i < s → lvec a s b x i = 0) ∧ ∃ q : K[X], q ≠ 0 ∧ q.natDegree ≤ k ∧
    lmom (catMom n) x = polyMom n q ∧ IsG (polyMom n q) (p - k) (s - j) a (lvec a s b x) ∧ Irred a (s - j)`.
    Steps: `projP s δ ≠ 0` (index `s-2` of `projP` is `δ (s-1)`; uses `2 ≤ s`); `defect_zero` gives the
    hypothesis of 58 with `k₀ = 1`, so `k ≤ finrank (Uk δ k) ≤ finrank Dk` (59). CS: if
    `(ker tau).map rho = ⊥`, 55 and `Rspace_finrank` give `finrank Dk + (k+1) ≤ j ≤ 2k`, contradiction.
    Otherwise pick `x ∈ ker tau` with `rho x ≠ 0`; 18 gives `q` with `rho x = polyMom n q`, `q ≠ 0` since
    `polyMom n 0 = 0`; 54 gives the rest. Note: `lmom … x` is exposed so that `leftid`/`leftid_right` can be
    applied to the same `x` downstream.
61. Instantiations (exact statements, §3): `leftcut_B`, `leftcut_A`, `rank_A2b`, `rank_66b`.

### File P2/RightCut.lean — `lem:W`, `cor:Wdim`, `lem:rightcut`

Definitions (new): `InW a r q u : Prop := ∀ w, |w| + 2 ≤ q → dot r u (wvec a w) = lam w * dot r u (wvec a (wC |w|))`
(proof.tex `u ∈ W_q(A_{1:r})`, with `m_{|w|+1}(u) = u^T C^{|w|} c`);
`PW a r q : Submodule K (Fin (r-1) → K) := {projP r u | InW a r q u}` (a submodule: `InW` is linear in `u`).

62. `InW_of_isG` — `IsG m q r a u → InW a r q u` (both sides equal `lam w * m(|w|+1)`, `lam (wC j) = 1`).
    `InW.mono` (`q ≤ q'`), `InW` linear, `InW e_0` (`e_0 ∈ W_q`: `wvec a w 0 = 0`, `nodes a 0 = 0`).
63. `InW_peel` — `InW a r (q+1) u → InW a r q (peelB a r u)` (words `A::w` and `A::wC |w|`; `lam (A::w) = lam w/(|w|+2)`).
    `InW_C` — `InW a r (q+1) u → InW a r q (mulCv (nodes a) u)` (words `C::w`, `C::wC |w|`).
    Hence `InW a r q (fun i => (nodes a (r-1) - nodes a i) * u i)` (with `InW.mono`).
64. `lemW` [lem:W] — `Irred a r → 2 ≤ r → r + 1 ≤ q → InW a r q u → ∀ i, 1 ≤ i → i < r → u i = 0`.
    Induction on `r` (reduce to `q = r + 1`). Base `r = 2`: word `[A]`:
    `0 = dot 2 u (mulA a (nodes a)) = lam [A] * u 1 * (nodes a 1)^2`, NZ `lam [A] = 1/2 ≠ 0`,
    `nodes a 1 ≠ 0` (`irr_d`). Step `r ≥ 3`: by 63 the vectors `peelB a r u` and `(c_{r-1} - c_i) u_i`
    satisfy `InW a r r`, vanish at index `r-1` (`peelB_last`), so `InW a (r-1) r` (`dot_trunc`); IH
    (`Irred a (r-1)`, `2 ≤ r-1`) gives `peelB a r u i = 0` and `(c_{r-1} - c_i) u_i = 0` for `1 ≤ i < r-1`.
    Then `u_i c_i^k = u_i γ^k` (`γ = nodes a (r-1)`), so `dot r u (wvec a (wC (k-1))) = σ γ^k` with
    `σ = ∑_{1≤i<r} u_i`. Words `A :: wC (k-2)`, `2 ≤ k ≤ r`: `dot r u (mulA a v) = dot r (peelB a r u) v
    = peelB a r u 0 * v 0 = 0` (`v 0 = 0`), and `lam ≠ 0`, so `σ γ^k = 0` for `2 ≤ k ≤ r`.
    CS on `γ = 0`: then `σγ = 0` trivially; else `σ = 0` from `σγ² = 0`. So all moments `m_1..m_{r-1}`
    vanish, `dot r u (wvec a w) = 0` for `|w| + 2 ≤ r`, and `irr_c` gives the claim.
    Checked: 21 random irreducible tableaux (r ≤ 7); the hypothesis `Irred` is necessary (3 of 3 reducible
    random tableaux violate the conclusion).
65. `Wdim_inj` [cor:Wdim] — `Irred a r → 2 ≤ q → q ≤ r → InW a r q u →
    (∀ i, q - 1 ≤ i → i < r → u i = 0) → ∀ i, 1 ≤ i → i < r → u i = 0`.
    CS `q = 2`: the hypothesis already covers indices `1..r-1`. `q ≥ 3`: `InW a (q-1) q u` (`dot_trunc`),
    `Irred a (q-1)` (44), 64 with `r := q-1`.
66. `Wdim` [cor:Wdim] — `Irred a r → 2 ≤ q → q ≤ r → finrank K (PW a r q) ≤ r - q + 1`
    (the linear map `PW a r q → (Fin (r - q + 1) → K)`, `y ↦ (y (q-2+i))_i`, is injective by 65).
67. `Tsp k := span {X^(i+1) | i ≤ k}` (`T_{k'}`), `finrank = k+1`;
    `Esp a r k := {h | ∃ v, HasRight a k v h ∧ ∀ i, 1 ≤ i → i < r → v i = 0}` (`E`; a submodule of `Tsp k`).
68. `rightcut` [lem:rightcut] — `Irred a r → k + 2 ≤ r → finrank (Tsp k) ≤ finrank (Esp a r k) + finrank (PW a r (k+2))`,
    and with 66: `k + 1 ≤ finrank (Esp a r k) + (r - k - 1)`.
    Steps: work in `Tsp k` (finite-dim). (i) For `y ∈ PW a r (k+2)` with lift `u`, define
    `φ_u ∈ Module.Dual K (Tsp k)` by `φ_u (X^(i+1)) = dot r u (wvec a (wC i))`; then
    `φ_u (rpoly y') = dot r u (rvec a y')` for every `y' : LComb k` (definition of `InW`, `wpoly_X`), so
    `φ_u` annihilates `Esp`. (ii) Conversely, if `φ` annihilates `Esp`, the functional
    `y' ↦ φ (rpoly y')` on `LComb k` vanishes on the kernel of `y' ↦ (rvec a y' (i+1))_{i < r-1}`, hence
    factors through its range and extends to all of `Fin (r-1) → K` (`LinearMap.exists_extend`): there is
    `u` (stages `1..r-1`, `u 0 = 0`) with `φ (rpoly y') = dot r u (rvec a y')`; single words give `InW a r (k+2) u`,
    so `φ = φ_u`. (iii) `dualAnnihilator Esp ≤ range (u ↦ φ_u)`, and
    `Subspace.finrank_add_finrank_dualAnnihilator_eq`. NZ: none beyond `lam` (exact images).
    Checked (random tableaux): (k',r) = (3,6): dim E = 4, dim PW ∈ {0,1}; (2,5): dim E = 3.
69. Instantiations `rightcut_B`, `rightcut_A` (§3).

---------------------------------------------------------------------------------------------------

## 3. Exact instantiations used in Sections 6–7 (for parts b/c)

All side conditions checked in `p2a_checks.py` (section `inst`). `p`, `s` as in proof.tex; in Lean the
point is `Cat n p s a b`; "vanishes on stages `s-j+1..s`" is `∀ i, s - j ≤ i → i < s → u i = 0`.

**cor:leftcut** (`leftcut`, node 60):

| use | p | s | k | j | block `s-j` | order `p-k` | weight | Lean conclusion |
|---|---|---|---|---|---|---|---|---|
| thm:B Step 1 | 9 | 12 | 3 | 6 | 6 | 6 | `(1-t)^n P_3` | `∃ x : LComb 3`, `lvec` vanishes on indices 6..11, `q ≠ 0`, `natDegree q ≤ 3`, `IsG (polyMom n q) 6 6 a (lvec …)`, `Irred a 6` |
| thm:A Step 1 | 8 | 11 | 3 | 6 | 5 | 5 | `(1-t)^n P_3` | `∃ x : LComb 3`, vanishes on indices 5..10, `IsG (polyMom n q) 5 5 a (lvec …)`, `Irred a 5` |
| rem:79 (outside main graph) | 7 | 9 | 2 | 4 | 5 | 5 | `(1-t)^n P_2` | — |

Hypotheses to discharge at each use: `Irred a s` (via `lem_red` + `noCat9_le11` / `B85.not_cat_8_10`),
`defect a s n b (s-1) ≠ 0` (`defect_last_ne`: `b (s-1) ≠ 0`, `nodes a (s-1) ≠ 1`).

**lem:rank used directly** (`rank_a`, `rank_b`):

| use | p | s | k | j | block | order | what is used |
|---|---|---|---|---|---|---|---|
| thm:A Step 2(b), injectivity | 8 | 11 | 2 | 5 | 6 | 6 | `rank_a`: `x ∈ ker tau` ⇒ `IsG (lmom x) 6 6`, `Irred a 6`; weight in `(1-t)^n P_2` (`Rspace_eq_polyMom`) |
| thm:A Step 2(b), `dim S_2 ≥ 5` | 8 | 11 | 2 | — | — | — | `range rho = Rspace n 2` (dim 3), `orbit_b` with `d = δ`, `k₀ = 1`, `k = 2`: `finrank Dk ≥ 2` (via `Uk_delta_le_Dk`) |
| lem:66(b) | 6 | 7 | 1 | 2 | 5 | 5 | `rank_a` + `rank_b`: `finrank D_1 ≤ 2 + 0 - 2 = 0`, so `projP 7 δ = 0` (δ ∈ D_1 via 59 with `k = 1`) |

**lem:rightcut** (`rightcut`, node 68), `k'` = right length, `r` = number of leading stages killed:

| use | s | k' | r | bound | Lean conclusion |
|---|---|---|---|---|---|
| thm:B Step 2 | 12 | 3 | 6 | `dim E ≥ 4 - 2 = 2` | `2 ≤ finrank (Esp a 6 3)` from `Irred a 6` |
| thm:A Step 2(a) | 11 | 2 | 5 | `dim E ≥ 3 - 2 = 1` | `∃ v h, HasRight a 2 v h ∧ (∀ i, 1 ≤ i → i < 5 → v i = 0) ∧ h ≠ 0`, from `Irred a 5` |
| rem:79 | 9 | 2 | 5 | `dim E ≥ 1` | (outside main graph) |

**Other tool uses downstream** (so the interfaces above suffice):
`lem:irr`(c) with `r = 6` (thm:A Step 2(b)); `Vk_finrank` with `k₀ = 1`, `finrank (Vk a 7 1) = 3`,
giving `Vk a 7 4 = ⊤` (thm:A Step 2(c)); `irr_d` (thm:A Step 2(c)); `lemW` with `q = 6`, `2 ≤ r ≤ 5`
(lem:66(a)); `Wdim`/`Wdim_inj` with `q = r` (prop:cut(a)); `lem_red` (thm:B Step 0, thm:A, lem:66);
`peel_gamma` with `γ = 1` (thm:A Step 1 third bullet, R4; uses `peel` then `peel_gamma` on the peeled
point, then `dot_trunc`); `dot_trunc` after `peel` when `a 11 10 = 0` (thm:B Step 0: `peelB a 12 b` vanishes
at indices 10, 11); `leftid_right` with `(k, k') = (3, ≤4)` at `p = 9` and `(3, ≤3)` at `p = 8`;
`Jp_X_mul` (thm:A Step 2(d)); `Lmom_Jp_X`, `pair_Jp_iter` (eq:pairC, thm:B Step 3); `hankel_a/b/c`;
`Pcub_three_roots` + `root_transfer` (thm:A Step 2(e), Step 5 R4, with ν = n+1).

Length budgets (checked): thm:B Step 2 pairs left length 3 with `v, Cv, Av` of right length ≤ 4:
3 + 4 ≤ 7 = p - 2. thm:A Step 1 pairs left length 3 with right length ≤ 3: 3 + 3 ≤ 6.

---------------------------------------------------------------------------------------------------

## 4. Errors, gaps and imprecisions found in proof.tex (Sections 2, 4, 5.1–5.3)

No mathematical error was found in these sections. Every displayed identity I rely on was checked
exactly (`p2a_checks.log`, 0 failures): lem:calc (i)–(v), eq:lambda (|w| ≤ 7), eq:deltazero (n ≤ 5,
|w| ≤ 6), `x_δ ∈ ker ρ`, lem:Rk (n ≤ 3, k ≤ 4), Gram determinants, P_ν orthogonality (ν symbolic),
lem:irr (a),(d), the lem:red deletion formulas, lem:W/cor:Wdim, lem:rightcut, lem:orbit(b), and all
instantiation inequalities. Imprecisions (none affects correctness):

1. **lem:irr (a) is stated more weakly than it is used.** The statement gives `dim V_k ≥ min(k+1, dim M(A))`;
   thm:A Step 2(c) needs "dim V_1 = 3 ⇒ V_4 = K^6" on a 7-stage block, which does not follow from that
   inequality (it gives only `dim V_4 ≥ 5`). It does follow from the second sentence of (a) (once
   `V_{k+1} = V_k` the chain is constant), i.e. from strict increase until stabilization. Lean node 41
   states the strong form `dim V_k ≥ min(dim V_{k₀} + (k-k₀), dim M)`. Suggested fix in proof.tex: state
   (a) as "the dimensions increase strictly until the chain stabilizes at M(A)".
2. **lem:rank (b) applies lem:irr (c) with r = s - j**, which requires `r ≥ 2`; the statement allows
   `j = s - 1` (`r = 1`). For `r = 1` the conclusion `Pu_x = 0` is trivial (u supported on stage 1), so
   nothing breaks, but the Lean statement needs the case split (node 45, `irr_c'`). No instantiation has
   `r = 1`.
3. **The Gaussian-node paragraph (after cor:hankel) proves more than the uses need, and its Lean
   translation is easier in a restricted form.** All uses with a real embedding (thm:A Step 2(e), Step 5
   R4; rem:79) concern a root `x` of `P_{n+1}` and need positivity of integrals whose integrands are
   squares times `t^a(1-t)^b`; these are positive for every real `x`, so "a real embedding of `ℚ(x)`" is
   enough and "taking x into (0,1)" is not used there. For `P_ν` the three real roots follow from the
   explicit sign certificate of node 35 (no general orthogonal-polynomial argument). Step 4's
   "y ≠ 0, 1" for the sparse cubics is a separate fact (nonvanishing of the orthogonal cubic at 0 and 1),
   belonging to the `thm:A` blueprint.
4. **eq:leftid / lem:rank / cor:leftcut implicitly use that ρ is defined on all of `K^{L_k}`** and that
   `D_k` is a subspace; both hold. In `cor:leftcut` the inclusion `U_k(δ) ⊆ D_k` needs words of length
   `|w| + 1 ≤ k` (the generator `w^T δ` uses `Aw`, `w`, `Cw`); this is what the proof says, recorded here
   because the Lean statement must carry `|w| + 1 ≤ k` (node 59).
5. **Hypothesis "A irreducible" in lem:rightcut** is used only for the block `A_{1:r}`; the Lean node takes
   `Irred a r` directly (obtainable from `Irred a s` by lem:irr (b)).
6. **lem:W / cor:Wdim require irreducibility** (stated; computed counterexamples for reducible tableaux,
   e.g. the 5-stage tableau with equal rows 3 and 4 in the log has `dim P W_6 = 1`).
7. Section 2, "Moments": `m_k(u) := u^T C^{k-1} c` is defined only for `k ≥ 1`; the Lean `InW` uses
   `dot r u (wvec a (wC |w|))`, which is the same. No issue.

Nothing in these sections uses an ordering of `K`. All nonvanishing obligations are: casts `(k:K)+1`,
`(n:K)+1`, `(n+j)!` (CharZero); `lam w ≠ 0` (`lamG_ne_zero`); `catMom n k ≠ 0` (`catMom_ne_zero`); Gram
determinants (Gen/Hankel); `x (M-1) ≠ 0` in lem:red (choice of M); `nodes a 1 ≠ 0` (irr_d);
`defect … (s-1) ≠ 0` (hypothesis of cor:leftcut, from `b_s ≠ 0`, `c_s ≠ 1`).

---------------------------------------------------------------------------------------------------

## 5. Size estimate and file split

| file | nodes (above) | lemmas (est.) | hard ones |
|---|---|---|---|
| `RKBound/P2/Calc.lean` | 1–19 | 25 | `Rspace_finrank`, `Rspace_eq_polyMom` (polynomial bookkeeping), medium |
| `RKBound/P2/Reductions.lean` | 20–29 | 12 | none (all short) |
| `RKBound/P2/Hankel.lean` | 30–36 | 12 | `hankel_c` (solve over ℚ, cast), `Pcub_three_roots` (IVT), `root_transfer` (minpoly/splits API of the pinned Mathlib) — medium |
| `RKBound/P2/Irred.lean` | 37–47 | 22 | `Vk_finrank` (chain argument), **`lem_red`** (index reindexing, ~300 lines) — hard |
| `RKBound/P2/LeftCut.lean` | 48–61 | 24 | `rank_b` (rank–nullity bookkeeping), `orbit_b`, `HasLeft/HasRight` reindexing of `LComb` — medium-hard |
| `RKBound/P2/RightCut.lean` | 62–69 | 16 | **`lemW`** (induction with moment collapse), **`rightcut`** (dual annihilator, extension of functionals) — hard |

Total ≈ 110 lemmas, roughly 2000–2600 lines. Import order: Calc → Reductions → Hankel → Irred → LeftCut →
RightCut (RightCut needs `HasRight` from LeftCut; alternatively move `HasRight` into Calc). Parallelizable:
{Calc, Reductions, Hankel} first; then Irred; then LeftCut ∥ RightCut. Helper-lemma name prefixes for
parallel workers: `p2c_`, `p2r_`, `p2h_`, `p2i_`, `p2l_`, `p2w_`.

## 6. Open questions

1. Placement of `HasRight`/`HasLeft` (D7) and of the tail pairing `b^T w v = L(w·h)` (eq:pair): I put the
   general `leftid_right` here; the tail part (Section 5.6) can use it with `u = b` (`hasLeft_b`, k = 0).
   The parts b/c should confirm this interface.
2. `irred_iff_span` (node 43) may be unnecessary if every use goes through the dual form; decide when
   implementing `Vk_eq_M`.
3. Whether `thm:A` uses `root_transfer` (real positivity) or exact coprimality certificates is for the
   `thm:A` blueprint; node 36 supports the first, node 35 gives the needed real-rootedness of `P_ν`.
