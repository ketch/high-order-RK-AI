# Phase II blueprint, part b: diagonal blocks, polynomial weights, tails

Scope: `writeup/proof/proof.tex` Sections 5.4–5.6: `prop:cut` (`eq:cut`), `prop:geom`, `prop:supp`,
`prop:weights`, `lem:hforms`, `lem:66`, the tail setting (`eq:pair`, `eq:pairC`), `lem:T4` (`eq:rec4`),
`lem:T5` (`eq:rec5`). Author: Phase II blueprint agent "b", 2026-12-04. Brief:
`lean/notes/phase2_brief.md`.

Exact checks: `lean/scripts/p2b_diag.py`, `p2b_weights.py`, `p2b_tails.py` (logs `*.log` next to them;
see §6). All checks pass; no error in the mathematics of these sections was found. Two small
presentation gaps are listed in §5.

Conventions. Lean is 0-based: proof.tex stage `i` is Lean index `i-1`; the last stage of an
`r`-stage block is index `r-1`; "stages 2..r" is `1 ≤ i < r`. A leading block `A_{1:r}` needs no new
object: it is the same `a : Tab K` used with `r` stages (`dot r`, `range r`); nodes and word vectors at
indices `< r` depend only on `a i j` with `j < i < r`. "`u` is supported on stages i..j" is stated only
through the indices that `dot s` sees.

## 0. Interface needed from other parts (refer by proof.tex label)

From part a (Sections 2, 5.1–5.3) I need the following, in this form or an equivalent one. Names are
proposals; adjust to part a's.

| id | proof.tex | statement needed (Lean, 0-based) |
|---|---|---|
| I0 | §2 Moments, §5.3 def. of `\Wt` | `mom a r u k := dot r u (fun i => nodes a i ^ k)`; `Wt a r q u := IsG (mom a r u) q r a u`. Lemmas: `wvec_wC : wvec a (wC j) i = nodes a i ^ (j+1)` (from `actG_wC_apply`); `Wt` is a subspace (`Wt.add`, `Wt.smul`, `Wt.sub`); `cat_wt : Cat n p r a b → Wt a r p b ∧ ∀ k, 1 ≤ k → k + 1 ≤ p → mom a r b k = catMom n k`; more generally `IsG m p r a b → Wt a r p b ∧ (mom a r b k = m k for 1 ≤ k ≤ p-1)`. |
| I1 | def. irreducible | `Irred a r : Prop`, with `Irred.mono : Irred a r → 1 ≤ r' → r' ≤ r → Irred a r'` (`lem:irr`(b)). |
| I2 | `lem:irr`(c) | `Irred a r → 2 ≤ r → (∀ w, w.length + 2 ≤ r → dot r u (wvec a w) = 0) → ∀ i, 1 ≤ i → i < r → u i = 0`. |
| I3 | `cor:Wdim` at `q = r` | `Irred a r → 2 ≤ r → Wt a r r u → u (r-1) = 0 → ∀ i, 1 ≤ i → i < r → u i = 0`. (For `r = 2` this is trivial.) |
| I4 | `lem:W` | `Irred a r → 2 ≤ r → r + 1 ≤ q → Wt a r q u → ∀ i, 1 ≤ i → i < r → u i = 0`. |
| I5 | `lem:red` | `¬ Irred a s → 2 ≤ s → IsG m p s a b → ∃ a' b', IsG m p (s-1) a' b'`. |
| I6 | `eq:delta`, `eq:deltazero` | `deltaVec a s n b i := peelB a s b i - (1 - nodes a i) * b i / (n+1)`; `deltaVec_last : deltaVec a s n b (s-1) = -(1 - nodes a (s-1)) * b (s-1) / (n+1)` (from `peelB` vanishing at `s-1`); `delta_zero : Cat n p s a b → w.length + 3 ≤ p → dot s (deltaVec a s n b) (wvec a w) = 0`. Check: `p2b_weights.py` ("eq:deltazero", "eq:delta"). |
| I7 | `lem:calc` (iv),(v) | A polynomial model: `Lpoly n : K[X] →ₗ[K] K`, `Lpoly n (X^k) = catMom n k`; `Jop : K[X] →ₗ[K] K[X]`, `Jop (X^k) = X^(k+1)/(k+1)`; `polyAct : Word → K[X] → K[X]` (`A ↦ Jop`, `C ↦ X * ·`); exact image `polyAct w X = lam w • X^(w.length+1)` (`eq:lambda`); (v): `Lpoly n (Jop^[j] (X * f)) = Lpoly n (Jop^[j] f) - (n+j+1) * Lpoly n (Jop^[j+1] f)`. |
| I8 | §5.3 right combinations | `y : Word →₀ K` with `∀ w ∈ y.support, w.length ≤ k'`; `rvec a y := ∑ w ∈ y.support, y w • wvec a w`; `rpoly y := ∑ w ∈ y.support, y w • polyAct w X`. |
| I9 | `eq:leftid`, `lem:trunc`, `lem:rank`(a) | Used only in my Lean route for `lem:66`(b), instance `k = 1` (see N-66b). |
| H | `cor:hankel`(a) | Already in Lean: `hank_mulVec_injective (a b q) α : (∀ i : Fin q, ∑ j, catMom b (i+j+a) * α j = 0) → α = 0`. |

Polynomial weights are represented by their moments (no integrals). For `q : ℕ → K` and degree bound `d`:

```
def momP (ν d : ℕ) (q : ℕ → K) (k : ℕ) : K := ∑ i ∈ range (d+1), q i * catMom ν (k + i)
```

`momP ν d q k` is the moment `m_k` of `(1-t)^ν q / ν!`; the factor `1/ν!` relative to proof.tex is
irrelevant (all statements are homogeneous). "`r ≠ 0`" is `∃ i ≤ d, q i ≠ 0`. "The block carries `r`"
(`sec:weights`) is `Irred a r0 ∧ IsG (momP ν d q) r0 r0 a u`.

## 1. Diagonal blocks (`sec:diag`) — file `P2/Diag.lean`

New definitions:

```
def cshift (a : Tab K) (r : ℕ) (b : Vec K) : Vec K := fun i => (nodes a i - nodes a (r-1)) * b i
def cutLam (a : Tab K) (r : ℕ) (b : Vec K) : K :=
  (nodes a (r-2) - nodes a (r-1)) * b (r-2) / peelB a r b (r-2)          -- λ of eq:cut
def resid (a : Tab K) (r : ℕ) (u : Vec K) (w : Word) : K :=
  dot r u (wvec a w) - lam w * mom a r u (w.length + 1)                  -- R_w(u)
```

`Wt a r q u ↔ ∀ w, w.length + 2 ≤ q → resid a r u w = 0` (definitional unfolding).

**D1 `resid_peel`.** `resid a (r-1) (peelB a r b) w = resid a r b (A :: w) - lam w * resid a r b (A :: wC w.length)` (for `1 ≤ r`).
Proof: `dot (r-1) (peelB a r b) x = dot r b (mulA a x)` (`dot_mulA`); `mom a (r-1) (peelB a r b) k = dot r b (mulA a (nodes^k))`, and `nodes^k = wvec a (wC (k-1))` for `k ≥ 1`; `lam (A :: w) = lam w / (|w|+2)`, `lam (A :: wC j) = 1/(j+2)`; ring. Exact check: `p2b_diag.py` part 1 (generic r = 4, 5, 6, all words of length ≤ r-3).

**D2 `resid_cshift`.** For `g : K`, with `u := fun i => (nodes a i - g) * b i`: `resid a r u w = resid a r b (C :: w) - g * resid a r b w`. Proof: unfold; `mom u k = mom b (k+1) - g mom b k`; `lam (C :: w) = lam w`; ring. Check: `p2b_diag.py` part 1.

**D3 `dot_pred_of_last`.** If `x (r-1) = 0` then `dot r x v = dot (r-1) x v` (both for `peelB a r b`, by `peelB_high_vanish`, and for `cshift a r b`, by `sub_self`).

**D4 `wt_peel` (prop:cut(b), first half).** `Wt a r q b → 2 ≤ q → Wt a (r-1) (q-1) (peelB a r b)`, and `mom a (r-1) (peelB a r b) j = mom a r b (j+1) / (j+1)` for `1 ≤ j`, `j + 2 ≤ q`. Proof: D1, both residuals on the right have word length ≤ q-2. Moment formula: word `A :: wC (j-1)` (length `j ≤ q-2`) and D1-type computation. Use at `q = r`.

**D5 `wt_cshift` (prop:cut(b), second half).** `Wt a r q b → Wt a (r-1) (q-1) (cshift a r b)` with `mom (cshift) j = mom b (j+1) - nodes a (r-1) * mom b j`. Proof: D2 with `g = nodes a (r-1)`, D3.

**D6 `mom_eq_zero_of_PZ`.** If `u i = 0` for `1 ≤ i < r`, then `mom a r u k = 0` for `k ≥ 1` (`nodes a 0 = 0`: `nodes` at 0 is an empty sum).

**D7 `peel_last_ne` (prop:cut(c), first claim).** `Irred a r → 3 ≤ r → Wt a r r b → 2 ≤ j → j ≤ r-1 → mom a r b j ≠ 0 → peelB a r b (r-2) ≠ 0`.
Proof: D4 gives `Wt a (r-1) (r-1) (peelB a r b)` with moment `mom b j / j ≠ 0` at index `j-1 ≥ 1`. If `peelB a r b (r-2) = 0`, I3 on the irreducible block (`Irred.mono`, `r-1 ≥ 2`) gives P-vanishing, so D6 gives moment 0. Nonvanishing obligation: `(j : K) ≠ 0` (CharZero).

**D8 `cut_vec` (eq:cut, vector part).** Under the hypotheses of D7, with `λ := cutLam a r b`: `∀ i, 1 ≤ i → i < r → (nodes a i - nodes a (r-1)) * b i = λ * peelB a r b i`.
Proof: `z := peelB(r-2) • cshift - cshift(r-2) • peelB` is in `Wt a (r-1) (r-1)` (D4, D5, subspace) and `z (r-2) = 0`; I3 on the block `r-1` gives `z i = 0` for `1 ≤ i < r-1`; at `i = r-1` both `cshift` and `peelB` vanish. Divide by `peelB(r-2) ≠ 0` (D7).

**D9 `cut_mom` (eq:cut, moment part).** Under the hypotheses of D7: for `1 ≤ j ≤ r-2`, `(j+1) * nodes a (r-1) * mom b j = (j+1 - cutLam a r b) * mom b (j+1)`.
Proof: pair D8 with `nodes^j` (stage 0 contributes `0` since `nodes a 0 = 0`, `j ≥ 1`): left `mom b (j+1) - x mom b j` (D5), right `λ mom b (j+1)/(j+1)` (D4, `j + 2 ≤ r`); multiply by `j+1`.

Remark (gap E1, §5): proof.tex's `prop:cut` is stated for `r ≥ 3`, and its proof of (c) applies (a) to the `r-1`-stage block. For `r = 3` that block has 2 stages, outside (a)'s hypothesis; the claim holds there (it is I3 at `r = 2`, trivial). In Lean state I3 for `r ≥ 2`; then D7–D9 hold for `r ≥ 3`. Only `r ≥ 4` is used downstream.

**D10 `Apow_lead`.** For `r ≥ 3`: `dot r b (wvec a (wA (r-2))) = b (r-1) * (∏ u ∈ range (r-2), a (u+2) (u+1)) * nodes a 1`, and `lam (wA k) = 1/(k+1)!`. Proof: `actG_wA`, `mulA_iter_vanish` (`nodes` vanishes below 1), `mulA_iter_lead` with `k = 1`; only index `r-1 < r` survives in `dot r`. Check: `p2b_diag.py` part 2 (r = 4..7). Consequence: if `mom b (r-1) ≠ 0` and `Wt a r r b`, then `b (r-1) * a (r-1) (r-2) ≠ 0`, i.e. `peelB a r b (r-2) ≠ 0` (`peelB a r b (r-2) = b (r-1) * a (r-1) (r-2)`).

**D11 `geom_step` (the core of prop:geom).** `Irred a r → 5 ≤ r → Wt a r r b → (∀ j, 1 ≤ j → j ≤ r-1 → mom b j ≠ 0) →`
`cutLam a r b = 0 ∧ nodes a (r-1) ≠ 0 ∧ nodes a (r-2) = nodes a (r-1) ∧ cutLam a (r-1) (peelB a r b) = cutLam a r b - 1`.
Proof (proof.tex `prop:geom`, all steps scalar after D9):
1. D9 for `b` at `j = 1, 2, 3` (`F_j := (j+1) m_j / m_{j+1}`): `x F_j = j+1-λ`; two of them give `x (F_2 - F_1) = 1`, so `x ≠ 0` and `F_{j+1} - F_j = 1/x`.
2. `u := peelB a r b` on `r-1 ≥ 4` stages: `Wt` (D4), moments `m_{j+1}/(j+1)`, all nonzero (CharZero), `F~_j = F_{j+1}`. D9 for `u` at `j = 1, 2`: `c_{r-1} F_{j+1} = j+1-λ~`. Compare with `x F_{j+1} = j+2-λ` (`j = 1, 2`, needs `j+1 ≤ r-2`, i.e. `r ≥ 5`): `c_{r-1} = x`, `λ~ = λ - 1`. (Division: by `F_3 - F_2 = 1/x ≠ 0`.)
3. D8 at index `r-2`: `(c_{r-1} - c_r) b_{r-1} = λ peelB(r-2)`, so `λ · peelB(r-2) = 0`; D10 gives `peelB(r-2) ≠ 0`, so `λ = 0`.
Nonzero obligations: all `m_j` (hypothesis), `j+1` (CharZero), `peelB(r-2)` (D10). Exact check of the whole scalar deduction: `p2b_diag.py` part 3 (pattern `S = {1,..,r-1}` for r = 5, 6, 7).

**D12 `geom` (prop:geom).** Same hypotheses ⇒ `r = 5 ∧ nodes a 4 ≠ 0 ∧ ∀ j, 1 ≤ j → j ≤ 3 → mom b (j+1) = nodes a 4 * mom b j`.
Proof: D11; `λ = 0` in D9 gives `m_{j+1} = x m_j`. If `r ≥ 6`, apply D11 to `u` (irreducible block `r-1 ≥ 5`, all moments nonzero): `cutLam a (r-1) u = 0`, contradicting `= λ - 1 = -1`.

**D13 `supp` (prop:supp).** `Irred a r → 5 ≤ r → Wt a r r b →`
`(∀ j, 3 ≤ j → j ≤ r-1 → mom b j = 0)` (i)
`∨ (∀ j, 2 ≤ j → j ≤ r-2 → mom b j = 0)` (ii)
`∨ (r = 5 ∧ nodes a 4 ≠ 0 ∧ mom b 1 ≠ 0 ∧ ∀ j, 1 ≤ j → j ≤ 3 → mom b (j+1) = nodes a 4 * mom b j)` (iii).
Proof, case split exactly as proof.tex (each branch explicit):
* If `∀ j ∈ [2, r-1], m_j = 0`: (i). Else pick `j0 ∈ [2, r-1]` with `m_{j0} ≠ 0`; D8, D9 hold; `x := nodes a (r-1)`, `λ := cutLam a r b`, `u := peelB a r b`.
* `x = 0`: D9 gives `(k - λ) m_k = 0` for `k ∈ [2, r-1]`, so every nonzero `m_k` there has `λ = k` (at most one such `k`). If that `k ∈ [3, r-2]`: `u`'s moments `m~_{k-1} ≠ 0`, `m~_k = 0`; D9 for `u` (block `r-1 ≥ 4`, hypothesis `m~_{k-1} ≠ 0` with `k-1 ≥ 2`) at `j = k-1 ≤ r-3` gives `k c_{r-1} m~_{k-1} = 0`, so `c_{r-1} = 0`; D8 at index `r-2` gives `0 = k · u(r-2)`, so `u(r-2) = 0` (`(k:K) ≠ 0`); I3 on block `r-1` and D6 give `m~_{k-1} = 0`, contradiction. So `k = 2` ((i)) or `k = r-1` ((ii)).
* `x ≠ 0`: D9 gives `m_{j+1} = 0 → m_j = 0` (`(j+1) x ≠ 0`). If `m_{r-2} = 0` then `m_j = 0` for all `j ≤ r-2` ((ii)). Else `m_{r-2} m_{r-1} ≠ 0`: put `ρ = (r-1) m_{r-2}/m_{r-1}`, `σ = (r-2) m_{r-3}/m_{r-2}`; D9 for `b` at `j = r-3, r-2` and for `u` at `j = r-4, r-3` (needs `r-4 ≥ 1`; `u`'s hypothesis: `m~_{r-2} ≠ 0`) give `xρ = r-1-λ`, `xσ = r-2-λ`, `c_{r-1}ρ = r-2-λ~`, `c_{r-1}σ = r-3-λ~`; hence `c_{r-1} = x` (divide by `ρ - σ`, which is `1/x ≠ 0`) and `λ~ = λ-1`. D8 at index `r-2`: `λ u(r-2) = 0`; `u(r-2) ≠ 0` by D7 applied to `u`... more simply by I3 + D6 (as `m~_{r-2} ≠ 0`). So `λ = 0`, `m_{j+1} = x m_j` for all `j`, all moments nonzero; D12 gives `r = 5` and (iii).
Exact check: `p2b_diag.py` part 3 tests all `2^(r-1)` support patterns for r = 5, 6, 7 against the encoded relations (D8/D9 for `b`, for `u`, for `A^T u`; I3 as "moment = last entry × constant"; D10): every pattern outside (i)–(iii) is inconsistent, and for r = 5, `S = {1,2,3,4}` forces geometric moments and `x ≠ 0`. (Log: §6.)

Downstream only `r ∈ {5, 6}` are used (prop:weights, lem:66). I recommend proving D11–D13 for general `r ≥ 5`; the indices are uniform and the proofs are no longer than the specialized ones.

## 2. Polynomial weights (`sec:weights`) — file `P2/Weights.lean`

```
def Pnu (ν : ℕ) (x : K) : K := (ν+5)*(ν+6)*(ν+7)*x^3 - 12*(ν+5)*(ν+6)*x^2 + 36*(ν+5)*x - 24
def Pc (ν : ℕ) : ℕ → K  -- its coefficients: -24, 36(ν+5), -12(ν+5)(ν+6), (ν+5)(ν+6)(ν+7)
```

**W1 `carries_mom`.** `IsG (momP ν d q) r0 r0 a u → Wt a r0 r0 u ∧ ∀ k, 1 ≤ k → k ≤ r0-1 → mom a r0 u k = momP ν d q k` (I0). So D13 applies to `u` with `m_k = momP ν d q k`.

**W2 `hank_zero`.** If `momP ν d q (a+i) = 0` for all `i ≤ d`, then `q i = 0` for all `i ≤ d`. Proof: `hank_mulVec_injective a ν (d+1)` (indices `catMom ν (i + j + a)`). This is `cor:hankel`(a) with weight `t^a(1-t)^ν`; Hankel determinants for the instances used, symbolic ν: `p2b_weights.py`.

**W3 `Pnu_orth`.** `∑ k ∈ range 4, Pc ν k * catMom ν (k + 1 + i) = 0` for `i = 0, 1, 2` (three lemmas or one with `i < 3`). Proof: rewrite `catMom ν (m+1) = catMom ν m * (m+1)/(ν+m+2)` (`catMom_succ'`, Pairing.lean) down to `catMom ν 1`, `field_simp`, `ring`. Check: `p2b_weights.py` (symbolic ν).

**W4 `weights_a`** (`prop:weights`(a)). `Irred a 6 → IsG (momP ν 2 q) 6 6 a u → ∀ i ≤ 2, q i = 0`. Proof: W1, D13 (r = 6): (i) `m_3 = m_4 = m_5 = 0` → W2 with `a = 3`; (ii) `m_2 = m_3 = m_4 = 0` → W2 with `a = 2`; (iii) impossible (`r ≠ 5`).

**W5 `weights_b`.** `Irred a 6 → IsG (momP ν 3 q) 6 6 a u → (∃ i ≤ 3, q i ≠ 0) → (m3 = 0 ∧ m4 = 0 ∧ m5 = 0 ∧ m2 ≠ 0) ∨ (m2 = 0 ∧ m3 = 0 ∧ m4 = 0 ∧ m1 ≠ 0 ∧ m5 ≠ 0)` (`m_k := momP ν 3 q k`). Proof: D13; in (i) `m_2 = 0` gives four zeros `m_2..m_5` (W2, `a = 2`); in (ii) `m_1 = 0` gives `m_1..m_4 = 0` (`a = 1`), `m_5 = 0` gives `m_2..m_5 = 0` (`a = 2`).

**W6 `weights_c`.** `Irred a 5 → IsG (momP ν 1 q) 5 5 a u → q 0 = 0 ∧ q 1 = 0`. Proof: D13 (r = 5). (i) `m_3 = m_4 = 0` → W2 `a = 3`; (ii) `m_2 = m_3 = 0` → `a = 2`; (iii) `m_{k+1} = x m_k`: with `g := (-x q0, q0 - x q1, q1)`, `∑_j g_j catMom ν (1+i+j) = m_{i+2} - x m_{i+1} = 0` for `i = 0,1,2` (identity checked in `p2b_weights.py`), so `g = 0` by `hank_mulVec_injective 1 ν 3`, so `q1 = 0` (from `g_2`), then `q0 = 0` (from `g_1`). No division by `x`.

**W7 `weights_d`.** `Irred a 5 → IsG (momP ν 2 q) 5 5 a u → (∃ i ≤ 2, q i ≠ 0) →`
`(m3 = 0 ∧ m4 = 0 ∧ m2 ≠ 0) ∨ (m2 = 0 ∧ m3 = 0 ∧ m1 ≠ 0 ∧ m4 ≠ 0) ∨ (∃ x, x ≠ 0 ∧ m1 ≠ 0 ∧ (∀ j ∈ [1,3], m(j+1) = x * m j) ∧ Pnu ν x = 0)`.
(Also return `x = nodes a 4` in the last case; it costs nothing and may help part A.) Proof: D13; (i)/(ii) as in W5 with three consecutive zeros (W2). (iii): **shortcut replacing `cor:hankel`(c)**: `m1 * Pnu ν x = ∑_k Pc_k m1 x^k = ∑_k Pc_k m_{k+1} = ∑_i q_i ∑_k Pc_k catMom ν (k+1+i) = 0` (W3, `deg q ≤ 2`), and `m1 ≠ 0`. Checked: `p2b_weights.py` ("(d)(iii)"; also the 4×4 determinant equals a nonzero constant times `Pnu ν x`).

**W8 `hforms`** (`lem:hforms`). A scalar lemma. Hypotheses: `m1 m2 m3 m4 α β γ : K`; one of the alternatives of D13 at `r = 5` (as a hypothesis, i.e. `(m3 = 0 ∧ m4 = 0) ∨ (m2 = 0 ∧ m3 = 0) ∨ (∃ x ≠ 0, m2 = x m1 ∧ m3 = x m2 ∧ m4 = x m3)`), `(m1, m2, m3, m4) ≠ 0`, and
`α m1 + β m2 + γ m3 = 0`, `α m2 + β m3 + γ m4 = 0`, `α m2/2 + β m3/3 + γ m4/4 = 0`. Conclusions, as five separate lemmas (each a two-line `linear_combination`/`field_simp`):
* `m3 = m4 = 0, m2 ≠ 0` ⇒ `α = 0 ∧ β = 0`;
* `m2 = m3 = m4 = 0` (so `m1 ≠ 0`) ⇒ `α = 0`;
* `m2 = m3 = 0, m1 ≠ 0, m4 ≠ 0` ⇒ `α = 0 ∧ γ = 0`;
* `m1 = m2 = m3 = 0` (so `m4 ≠ 0`) ⇒ `γ = 0`;
* geometric, `x ≠ 0`, `m1 ≠ 0` ⇒ `α = γ x²/2 ∧ β = -3γx/2`, i.e. `h = γ t(t-x)(t-x/2)`.
Proof of the last: the equations are `m1 (α + βx + γx²) = 0` and `m1 x (α/2 + βx/3 + γx²/4) = 0`; solve. Checked: `p2b_weights.py` (all five cases solved by sympy; rank-2 minor `-x⁴/6`).
Note: the three conditions are how `∫ r h`, `∫ r t h`, `∫ r Jh` read in moments; producing them from `u^T v = 0` etc. is the caller's job (Thm A Step 1, Step 2(e), Step 3; `rem:79`), via `eq:leftid`.

## 3. `lem:66` — file `P2/Six.lean`

**S1 `cat66_empty`** (`lem:66`(a)). `∀ N r (a : Tab K) b, r ≤ 6 → ¬ Cat N 6 r a b`.
Proof: strong induction on `r`. `r = 0`: word `[]` gives `0 = catMom N 1 ≠ 0` (`catMom_ne_zero`). `r = 1`: `dot 1 b (nodes a) = b 0 * nodes a 0 = 0`. `r ≥ 2`, `¬ Irred a r`: I5 gives a point with `r-1` stages, induction. `Irred a r`, `2 ≤ r ≤ 5`: `cat_wt` + I4 (`q = 6 ≥ r+1`) give P-vanishing, D6 gives `mom b 1 = 0 ≠ catMom N 1`. `r = 6`: `cat_wt` gives `mom b j = catMom N j ≠ 0` (j = 1..5); D13: (i) fails at `j = 3`, (ii) at `j = 2`, (iii) needs `r = 5`.
Nonzero obligations: `catMom N k ≠ 0` (exists).

**S2 `F_6_7`** (`lem:66`(b)). `∀ N, F K N 6 7`. Proof (Lean route; equivalent to proof.tex's use of `lem:rank` with `k = 1`, `j = 2`, but needs no defect-space dimension count):
1. Let `Cat N 6 7 a b`. If `¬ Irred a 7`: I5 gives `Cat N 6 6`, contradicting S1. If `b 6 = 0`: `Cat N 6 6 a b` (drop the last term of `dot 7`), contradiction. So `Irred a 7`, `b 6 ≠ 0`.
2. Left combinations of length ≤ 1: `ux := x0 • b + xA • peelB a 7 b + xC • (fun i => nodes a i * b i)`. Its entries at indices 5, 6 are two linear forms in `(x0, xA, xC)`; choose `(x0, xA, xC) ≠ 0` with both zero (rank–nullity for a `2 × 3` matrix; Mathlib `Matrix.exists_mulVec_eq_zero_iff` or `LinearMap.exists_ne_zero_mem_ker_of_finrank_lt`).
3. `ux` vanishes at 5, 6, so `dot 5 ux (wvec a w) = dot 7 ux (wvec a w)`, and for `|w| ≤ 3` (so `|A w|, |C w| ≤ 4 = p-2`) this equals `lam w * momP N 1 qx (|w|+1)` with `qx = (x0 + xA/(N+1), xC - xA/(N+1))` (moment identity checked in `p2b_weights.py`; uses `catMom_succ_div`, `catMom_sub`). This is `eq:leftid` + `lem:trunc` at `k = 1` (I9). So `IsG (momP N 1 qx) 5 5 a ux`.
4. `Irred a 5` (`Irred.mono`); W6 gives `qx = 0`, i.e. `x0 = -xA/(N+1)`, `xC = xA/(N+1)`. Since `x ≠ 0`, `xA ≠ 0`, and `ux = xA • deltaVec a 7 N b`. So `deltaVec a 7 N b 6 = 0`, i.e. `(1 - nodes a 6) * b 6 = 0` (I6, `deltaVec_last`), so `nodes a 6 = 1`.
Nonzero obligations: `(N:K)+1 ≠ 0`; `b 6 ≠ 0` (step 1).

## 4. Tails (`sec:tails`) — files `P2/TailSetup.lean`, `P2/Tail4.lean`, `P2/Tail5.lean`

### 4.1 The scalar tail interface (proposal)

The tail lemmas use only finitely many pairings. I recommend separating them from the polynomial
calculus by a structure (the plan's "single lemma for pairing a tail against a left word"):

```
structure TailData (a : Tab K) (b d v : Vec K) (n s J : ℕ) (H : ℕ → K) : Prop where
  hb : ∀ j ≤ J, dot s b ((mulA a)^[j] v) = H j
  hC : ∀ i j, i + j + 1 ≤ J →
         dot s b ((mulA a)^[j] (mulC a ((mulA a)^[i] v))) = H (i+j) - ((n:K) + j + 1) * H (i+j+1)
  hd : ∀ w : Word, w.length + 1 ≤ J → dot s d (act a w v) = 0
```

`J` plays the role of `p - 2 - k'`. `lem:T4` needs `3 ≤ J` (`k' ≤ p-5`), `lem:T5` needs `4 ≤ J` (`k' ≤ p-6`).

**T0 `tail_pairing`** (`eq:pair`, `eq:pairC`). `Cat n p s a b`, `y` a right combination with `∀ w ∈ y.support, w.length ≤ k'` (I8), `k' + 2 ≤ p`; `v := rvec a y`, `h := rpoly y`, `H j := Lpoly n (Jop^[j] h)` ⇒ `TailData a b (deltaVec a s n b) v n s (p - 2 - k') H`.
Proof: for a word `u` with `|u| + k' ≤ p-2`: `dot s b (act a u v) = ∑ y_w dot s b (wvec a (u ++ w))` (`act_eq_actG`, `actG_append`, `actG_sum/smul`) `= ∑ y_w lam (u++w) catMom n (|u|+|w|+1) = Lpoly n (polyAct u h)` (I7: `polyAct u (polyAct w X) = polyAct (u++w) X`, exact image). `hb`: `u = wA j`. `hC`: `u = wA j ++ [C] ++ wA i` and I7(v) with `f = Jop^[i] h`. `hd`: I6 `delta_zero` termwise (`|u| + |w| + 3 ≤ p`). Checked: `eq:pairC` for generic `h` of degree ≤ 6 and `i+j ≤ 4`, symbolic `n` (`p2b_tails.py pairc`); `lem:calc`(iv) likewise.

Budget table (every word used in the proofs; `p2b_tails.py budget`, 58 checks): `lem:T4` uses `b`-words of length ≤ 3 and `δ`-words of length ≤ 2 (`∅, A, A², C, AC, CA`); `lem:T5` uses `b`-words of length ≤ 4 and `δ`-words of length ≤ 3 (`A^l`, `l ≤ 3`; `A^r C A^i`, `r+i ≤ 2`); `eq:pairC` with `i+j ≤ 2` (T4) and `i+j ≤ 3` (T5). All within `p-2-k'` resp. `p-3-k'` at `k' = p-5` resp. `p-6`. The remark after `lem:T4` in proof.tex ("All word lengths … at most 3+k' ≤ p-2 for b and 2+k' ≤ p-3 for δ") is correct.

### 4.2 Support lemmas (TailSetup)

Let `v` vanish below `e` (`hv : ∀ i < e, v i = 0`); the tail is `e, …, e+m-1`, `s = e+m`, `m ∈ {4, 5}`.

* **TS1** `(mulA a)^[i] v` vanishes below `e+i`, with lead `(∏_{u<i} a (e+u+1) (e+u)) * v e` (existing: `mulA_iter_vanish`, `mulA_iter_lead`). `mulC` preserves vanishing below `k`.
* **TS2** `dot (e+m) x y = x (e+m-1) * y (e+m-1)` if `y` vanishes below `e+m-1`. Hence `H (m-1) = b(e+m-1) * (∏ a) * v e` and `dot s d ((mulA a)^[m-1] v) = d(e+m-1) * (∏ a) * v e`. Check: `p2b_tails.py paths`.
* **TS3 `tri_expand`**: if every lead `ℓ_i := ((mulA a)^[i] v)(e+i)` (`i < m`) is nonzero and `x` vanishes below `e+k`, then there are `κ_k, …, κ_{m-1}` with `x i = ∑_{l=k}^{m-1} κ_l ((mulA a)^[l] v) i` for all `i < e+m`, and `κ_k = x(e+k)/ℓ_k`. Proof: induction on `m - k` (subtract `κ_k • A^k v`).
* **TS4 `dot_d_expand`**: under TailData (`hd`) and TS3: if `x = ∑_{l≥k} κ_l A^l v` on stages `< e+m`, then `dot s d ((mulA a)^[r] x) = κ_{m-1-r} * dot s d ((mulA a)^[m-1] v)` for `r ≤ m-1-k` (terms `l + r < m-1` die by `hd`, terms `l + r ≥ m` die because `A^{l+r} v` vanishes below `e+m`; `mulA` at an index `< e+m` uses only indices `< e+m`). Check: the identities `δ^T A^r C A^i v = Σ_l κ_l δ^T A^{l+r} v` and `κ^{(i)}_i = c_{e+i}` on generic tails, `p2b_tails.py decomp`.
* **TS5** For `a (e+m-1) (e+m-2)` cases: `H (m-1) = b(e+m-1) * a (e+m-1)(e+m-2) * ((mulA a)^[m-2] v)(e+m-2)` and `b^T C A^{m-2} v - c_s H_{m-2} = b_{s-1}(c_{s-1}-c_s) (A^{m-2}v)_{s-1}`; if `a (e+m-1) (e+m-2) = 0` then `b^T A^{m-2-i} C A^i v = c_{e+i} H_{m-2}` for `i ≤ m-3` (paths through the last edge vanish). Check: `p2b_tails.py paths`.

### 4.3 `lem:T4` (Tail4), `s = e+4`, `TailData a b d v n (e+4) J H`, `3 ≤ J`, `hv`, `hds : d (e+3) ≠ 0`, `hbs : b (e+3) ≠ 0`, `hcs : nodes a (e+3) ≠ 1`

Write `c_k := nodes a k`, `e_i := (mulA a)^[i] v`.

* **T4a** `H 3 ≠ 0 → a(e+3)(e+2) * a(e+2)(e+1) * a(e+1)e * v e ≠ 0 ∧ ∃ θ, (∀ i < e+4, mulC a v i = c_e * v i + θ * mulA a v i) ∧ ∀ j ≤ 2, (1 - c_e) * H j = (θ + n + j + 1) * H (j+1)`.
  Proof: TS2 (lead product ≠ 0, so all leads `ℓ_0..ℓ_3 ≠ 0` and `δ^T e_3 ≠ 0`); TS3 on `Cv` (`k = 0`, `κ_0 = c_e`); TS4 with `r = 0, 1` (`hd` on `C`, `AC`) kills `κ_3, κ_2`; θ := κ_1. Recurrence: apply `b^T A^j` (`hb`, `hC` with `i = 0`, `j ≤ 2`).
* **T4b** `H 2 ≠ 0 → H 3 ≠ 0 → c_e = c_(e+1) ∧ (∀ i < e+4, mulC a v i = c_e * v i) ∧ ∀ j ≤ 2, (1 - c_e) * H j = (n + j + 1) * H (j+1)`.
  Proof: TS3 on `C A v` (`k = 1`, `κ_1 = c_{e+1}`), TS4 (`hd` on `CA`) kills `κ_3`; μ := κ_2; `hC` (`i = 1`, `j = 0, 1`) gives `(1-c_{e+1}) H_{j+1} = (μ+n+j+1) H_{j+2}`. Scalar step (rec4 at `j = 1, 2` and the second recurrence, divided by `H_2, H_3`): `(1 - c_e)Δ = 1 = (1 - c_{e+1})Δ`; stage `e+1` of T4a: `(c_{e+1} - c_e) v(e+1) = θ ℓ_1`, so `θ = 0`. Checked: `p2b_tails.py scalar`.
  Polynomial corollary (for Thm A / `rem:79`, owner: whoever blueprints Thm A): if `H j = Lpoly n (Jop^[j] h)`, then `Lpoly n (Jop^[j] ((X - C c_e) * h)) = 0` for `j ≤ 2` (I7(v)), and by I7(iv) `∫ (1-t)^{n+j} (t - c_e) h = 0`, `j = 0,1,2`.
* **T4c** `H 3 ≠ 0 → H 2 = 0 → H 1 = 0`. Scalar from T4a: rec4 `j = 2` gives `θ = -n-3`; `j = 1`: `(1-c_e) H_1 = 0`; if `H_1 ≠ 0` then `c_e = 1` and `j = 0` gives `-2 H_1 = 0`. (`(2:K) ≠ 0`.)
* **T4d** `H 3 = 0 → a (e+3) (e+2) ≠ 0 → H 2 = 0`. TS5: `(A²v)(e+2) = 0` (from `H_3 = 0`, `b_s a_{s,s-1} ≠ 0`); then `b^T C A² v = c_s H_2`, while `hC` (`i = 2, j = 0`) gives `H_2 - (n+1) H_3 = H_2`; `c_s ≠ 1`.
* **T4e** `H 3 = 0 → a (e+3) (e+2) = 0 → H 2 ≠ 0 → c_e = 1 ∧ c_(e+1) = 1`. TS5 (`i = 0, 1`) and `hC` (`(i,j) = (0,2), (1,1)`).
* Exhaustiveness (used in Thm A Step 3, rows R1–R4): `H_3 ≠ 0` → (b) or (c); `H_3 = 0` → (d) or [(e) or `H_2 = 0`]. Pure logic.

### 4.4 `lem:T5` (Tail5), `s = e+5`, `TailData … (e+5) J H`, `4 ≤ J`, same nonvanishing hypotheses at index `e+4`

* **T5a** `H 4 ≠ 0 → H 1 = 0 ∧ H 2 = 0 ∧ H 3 = 0`. Proof: TS2 (leads `ℓ_0..ℓ_4 ≠ 0`); for `i = 0,1,2`, TS3 on `C e_i` (`k = i`) and TS4 with `r ≤ 2-i` (`hd` on `A^r C A^i`, length `r+1+i ≤ 3`) give `C e_i = c_{e+i} e_i + θ_i e_{i+1}` on stages `< e+5`; `hb`/`hC` (`i+j ≤ 3`) give `eq:rec5` `(1-c_{e+i}) H_{i+j} = (θ_i + n+j+1) H_{i+j+1}`, `0 ≤ j ≤ 3-i`; stage relations `(c_{e+1}-c_e) v(e+1) = θ_0 ℓ_1`, `(c_{e+2}-c_{e+1}) e_1(e+2) = θ_1 ℓ_2`. Scalar step exactly as proof.tex (suppose `H_3 ≠ 0` → `c_e = c_{e+1} = c_{e+2}`, `θ_0 = θ_1 = 0`, but `θ_1 = θ_0 + 1`; then `H_3 = 0`, `θ_0 = -n-4`, `(1-c_e)H_2 = 0`, `(1-c_e)H_1 = -2H_2`, `(1-c_e)H_0 = -3H_1`; both branches of `c_e = 1` give `H_2 = H_1 = 0`). Checked: `p2b_tails.py scalar`, `decomp`.
* **T5b** `H 4 = 0 → a (e+4) (e+3) ≠ 0 → H 3 = 0`. As T4d (TS5, `hC` with `i = 3`, `j = 0`).
* **T5c** `H 4 = 0 → a (e+4) (e+3) = 0 → H 3 ≠ 0 → c_e = 1 ∧ c_(e+1) = 1 ∧ c_(e+2) = 1`. TS5 (`i = 0,1,2`), `hC` with `(i,j) = (0,3),(1,2),(2,1)`.

A whole-branch Gröbner check on generic tails (`p2b_tails.py T4|T5`) exists, but it did not finish under sympy (§6).

### 4.5 Nonvanishing obligations in the tails (none uses an ordering)

`d (s-1) ≠ 0` (from `b_s ≠ 0`, `c_s ≠ 1`, `n+1 ≠ 0`, I6); the leads `ℓ_i ≠ 0` (from `H_{m-1} ≠ 0` by TS2); `H_2, H_3, H_4` (branch hypotheses); `(2:K), (3:K) ≠ 0` (T4c, T5a); `Δ`, `H_3/H_4 - H_2/H_3`: never assumed, derived (`(1-c)Δ = 1`).

## 5. Errors, gaps, misprints found

No mathematical error was found in Sections 5.4–5.6; every displayed formula and index used here was checked (§6).

* **E1 (gap, harmless).** `prop:cut`: (a) is stated for `r ≥ 3`, but the proof of (c) applies (a) to the `r-1`-stage block, which has 2 stages when `r = 3`. The needed statement holds for 2-stage blocks (`cor:Wdim` with `q = r = 2`; `P\Wt_2` is all of `K^1`). Correction: state (a) for `r ≥ 2`. Not used at `r = 3` anywhere.
* **E2 (notation).** In the proof of `lem:T5`(a), `Ce_i = Σ_{l ≥ i} γ_l e_l`: the coefficients depend on `i` (should be `γ^{(i)}_l`).
* **E3 (presentation, not an error).** `prop:weights`(d)(iii) goes through `cor:hankel`(c) ("a multiple of the orthogonal cubic"). The identity `m_1 P_ν(x) = Σ_i q_i Σ_k P_k ∫ t^{k+i} dμ = 0` gives `P_ν(x) = 0` directly and needs only the orthogonality of `P_ν` (W7). The same applies to `rem:79`.
* **E4 (presentation).** `lem:66`(b) passes through `lem:rank` and `dim D_1`; the direct argument S2 (a nonzero `x ∈ Kc` must be proportional to the coefficients of `δ`) avoids `lem:irr`(c) and the defect space.

## 6. Exact checks run (all PASS)

| script / mode | what | where run | result |
|---|---|---|---|
| `p2b_diag.py` part 1 | residual identities D1, D2; moments of `A^Tb`; generic r = 4, 5, 6 | workstation CPU 4 | 15 PASS |
| `p2b_diag.py` part 2 | `b^T A^{r-2} c` path product, `lam(A^{r-2}) = 1/(r-1)!`, r = 4..7 | workstation | 8 PASS |
| `p2b_diag.py` part 3 | prop:geom/prop:supp scalar deductions, all support patterns, r = 5, 6, 7 | workstation CPU 4, about 12 min | 4 PASS |
| `p2b_diag.py` part 4 | RK4 sanity check of `eq:cut` (λ = -1) | workstation | 2 PASS |
| `p2b_weights.py` | `P_ν` orthogonality (catMom form), (d)(iii) identity and determinant, (c) identity, Hankel determinants, lem:hforms cases, lem:66(b) weights and `δ` | laptop, 3 s | 37 PASS |
| `p2b_tails.py budget` | word-length budgets of T4, T5 | laptop | 58 PASS |
| `p2b_tails.py pairc` | `eq:pairC`, `lem:calc`(iv) for generic `h`, symbolic `n` | laptop | 19 PASS |
| `p2b_tails.py paths` | supports, leads, path sums (TS1, TS2, TS5), m = 4, 5 | laptop | 22 PASS |
| `p2b_tails.py decomp` | triangular decomposition identities (TS3, TS4), stage relations | laptop | 29 PASS |
| `p2b_tails.py scalar` | scalar deductions of T4(b), T4(c), T5(a) (Gröbner) | laptop | 3 PASS |
| `p2b_tails.py T4`, `T5` | whole branches on generic tails (Gröbner, 21 resp. 29 unknowns) | workstation CPUs 5, 6 | **not completed**: stopped after 38 min with no branch finished (sympy) |

Log of the diagonal-block run: `lean/scripts/p2b_diag.log` (28 PASS, 0 FAIL). The other logs are
`p2b_weights.log`, `p2b_tails_{budget,pairc,paths,decomp,scalar}.log`.

Note on the tails. The whole-branch Gröbner checks (`T4`, `T5` modes) were too slow for sympy: after 38
minutes neither had finished its first branch, so I stopped them. That means each tail lemma is checked
layer by layer, not as a single implication:
- `paths` checks the supports, leading entries and path sums.
- `decomp` checks the triangular decomposition and the δ-pairing identities.
- `scalar` checks the scalar deductions of T4(b), T4(c) and T5(a).
- T4(a), T4(d), T4(e), T5(b), T5(c) are one or two lines on top of the `paths`/`decomp` identities; I checked those lines by hand.

A certified Gröbner engine (Singular/Macaulay2) would be needed for the whole-branch version. Neither
is installed on the laptop or the workstation. msolve is not certified in characteristic 0 (see
CLAUDE.md).

## 7. Size estimate and file split

| file | nodes | count | hard ones |
|---|---|---|---|
| `P2/Diag.lean` | `cshift`, `cutLam`, `resid`, D1–D13 | ~16 | D13 `supp` (case analysis, ~150 lines); D11 (scalar elimination); D8 (subspace argument) |
| `P2/Weights.lean` | `momP`, `Pnu`, W1–W8 (W8 as 5 lemmas) | ~14 | W3 (factorial identities, symbolic ν); W7 |
| `P2/Six.lean` | S1, S2 + 3 helpers (`ux` entries, `qx` moments, kernel ∝ δ) | ~6 | S1 induction with I5; S2 step 3 (needs I9) |
| `P2/TailSetup.lean` | `TailData`, T0, TS1–TS5 | ~10 | T0 (needs I7, I8); TS3/TS4 (index bookkeeping) |
| `P2/Tail4.lean` | T4a–T4e + 2 helpers | ~7 | T4a, T4b |
| `P2/Tail5.lean` | T5a–T5c + 2 helpers | ~5 | T5a |

Total about 55–60 lemmas, roughly 1500–2000 lines. Dependencies: Diag needs I0–I3; Weights needs Diag + H;
Six needs Diag, Weights, I4–I6, I9; TailSetup needs I6–I8; Tail4/Tail5 need only TailSetup and
`Gen/Basic` (no polynomial calculus), so they can start immediately once `TailData` is fixed.
Helper lemma names should carry a prefix (e.g. `p2b_`) to avoid clashes with other parts.

## 8. Open questions

* Representation of weights: I use moment sequences `momP ν d q`; part a's `r_x` (left combinations,
  `lem:Rk`) must produce this form (or provide a bridge lemma). Needs agreement with part a.
* Whether part a defines `Wt`/`mom`/`Irred` as in I0–I1; my statements only need the listed lemmas.
* Thm A Step 2(e) and `rem:79` use `lem:T4`(b) through the polynomial corollary in 4.3; the owner of
  Thm A should take that corollary from here.
