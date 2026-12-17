# Phase II, part c: blueprint of thm:B (proof.tex Section 6), `StatementB K : ∀ n, F K n 9 12`

Source: `writeup/proof/proof.tex`, `\label{thm:B}` (Steps 0-4), as of 2026-12-04. Exact checks:
`lean/scripts/p2c_thmB_checks.py`, output `lean/scripts/p2c_thmB_checks.log` (62 checks, all PASS, ~14 s).

Conventions. proof.tex is 1-based, Lean 0-based: c_12 = `nodes a 11`, b_12 = `b 11`,
a_{12,11} = `a 11 10`, "stages 2..6" = indices 1..5, "stage 7" = index 6, "stages 8..12" = indices 7..11,
"stages 1..6" = indices 0..5. p = 9, s = 12, L = L_n throughout. `m_j` below always means
`m_j(r) = ∫ r t^j` for the left weight r of Step 1.

## 0. Summary

- The proof of thm:B is correct as written. I found no error. Every displayed formula and index that
  the proof uses checks out by exact computation (§4).
- Two simplifications for Lean (both checked, §3):
  1. Step 0: the cases `b_12 = 0` and `a_{12,11} = 0` merge into one case, `b_12 a_{12,11} = 0`. Both
     make `(A^T b)_11 = b_12 a_{12,11}` vanish, so the peeled point drops to `Cat (n+1) 8 10`. No `lem:red`
     and no stage deletion are needed for `b_12 = 0`.
  2. Steps 2-3: apply `lem:rightcut` with r = 7 (instead of r = 6) to get directly a combination v
     that vanishes on stages 2..7 and has a nonzero polynomial h (dim E_7 ≥ 4 − 3 = 1). Then E_7 ⊆ E_6 ⊆
     span{t^d, t^{d+1}}. This avoids proving `E = span{t^d,t^{d+1}}` (a finrank equality) and the extra
     "combine two vectors to vanish at stage 7" step. Also, the condition `∫ r Jh = 0` (from `Av`) is never
     used: `∫ r h = ∫ r t h = 0` already give both spans (checked symbolically).
- Size: about 17 Lean lemmas of my own, all easy or medium, in 2 files (§5). All the depth is in the
  Section 5 tools (other parts): `lem:irr`/`Irred`, `lem:red`, `cor:leftcut`, `prop:weights`(b),
  `lem:rightcut`, `lem:T5`, and the `eq:pair` bridge.

## 1. Interfaces I assume (names provisional; to be fixed with the parts that own them)

Existing Lean (reused as is): `Tab`, `Vec`, `Word`, `Letter`, `mulA`, `mulC`, `nodes`, `wvec`, `lam`,
`dot`, `IsG`, `catMom`, `Cat`, `F`, `StatementB` (`RKBound/Defs.lean`, `Main.lean`); `peelB`, `peel`,
`dot_mulA`, `catMom_succ_div` (`Peel.lean`); `B85.not_cat_8_10`, `B85.butcher1985_holds`
(`RKBound/B85/Main.lean`); `catMom_ne_zero` (`Gen/Basic.lean`).

New shared definitions (owned by the parts that blueprint Sections 2 and 5; I only need them in this form):

| name (provisional) | meaning | proof.tex |
|---|---|---|
| `Irred (a : Tab K) (s : ℕ) : Prop` | span of `fun i : Fin (s-1) => wvec a w (i+1)` over all words is ⊤ | Def. "irreducible", `lem:irr` |
| `wordsLe (k : ℕ) : Finset Word` | words of length ≤ k (15 words for k = 3) | Λ_k |
| `rcomb a (y : Word → K) (k) : Vec K` | `∑ w ∈ wordsLe k, y w • wvec a w` | v_y |
| `rpoly (y : Word → K) (k) : K[X]` | `∑ w ∈ wordsLe k, C (y w * lam w) * X^(w.length+1)` | h_y ∈ T_k |
| `Lmom (N : ℕ) (f : K[X]) : K` | `f.sum fun i c => c * catMom N i` (= L_N f; L_n(J^j f) = `Lmom (n+j) f` by lem:calc(iv)) | L_N |
| `momR (n) (q : K[X]) : ℕ → K` | `fun k => Lmom n (q * X^k)` = moments of r = q·ω_n | m_k(r) |

Normalization: proof.tex writes r = (1−t)^n q; here r = q·ω_n = q(1−t)^n/n!. The two differ by the
nonzero constant n!, which changes no vanishing statement. With `momR`, `IsG (momR n q) p s a u` is the
statement "(A_{1:s}, u) is a point of G(r; p, s)".

Instances of the Section 5 tools that thm:B uses (all parameters; hypotheses checked in §2):

- **T-red** (`lem:red`, ω = ω_n, p = 9, s = 12):
  `Cat n 9 12 a b → ¬ Irred a 12 → ∃ a' b', Cat n 9 11 a' b'`.
- **T-left** (`cor:leftcut` with p = 9, s = 12, k = 3, j = 6, using `lem:rank`, `lem:Rk`, `lem:orbit`,
  `eq:deltazero`; plus `lem:irr`(b) for the block):
  `Cat n 9 12 a b → Irred a 12 → b 11 ≠ 0 → nodes a 11 ≠ 1 →`
  `∃ (u : Vec K) (q : K[X]), q.natDegree ≤ 3 ∧ q ≠ 0 ∧ Irred a 6 ∧ IsG (momR n q) 6 6 a u`.
  (If the owner states cor:leftcut with the hypothesis δ_s ≠ 0, node B0f below supplies it.)
  Remark: `IsG (momR n q) 6 6 a u` is exactly eq:leftid for words of length ≤ 4 = p−2−k restricted to
  stages 1..6, which is all Step 2 uses; u beyond index 5 is never read.
- **T-wts** (`prop:weights`(b) with ν = n, r_0 = 6; uses `prop:supp` (r = 6), `cor:hankel`(a)):
  `Irred a 6 → q.natDegree ≤ 3 → q ≠ 0 → IsG (momR n q) 6 6 a u →`
  `(m 3 = 0 ∧ m 4 = 0 ∧ m 5 = 0 ∧ m 2 ≠ 0) ∨ (m 2 = 0 ∧ m 3 = 0 ∧ m 4 = 0 ∧ m 1 ≠ 0 ∧ m 5 ≠ 0)`
  with `m := momR n q`. This is eq:Bsupp verbatim.
- **T-right** (`lem:rightcut` with s = 12, k' = 3, **r = 7**; uses `cor:Wdim` with q = 5 on A_{1:7}):
  in the form I need, `Irred a 12 → ∃ y : Word → K, (∀ i, i ≤ 6 → rcomb a y 3 i = 0) ∧ rpoly y 3 ≠ 0`.
  (From the general statement "dim T_3 − dim E_7 ≤ dim P Wt_5(A_{1:7}) ≤ 7−3−1 = 3", so dim E_7 ≥ 1;
  index 0 vanishes for every right vector, node B2a.) If the owner states it as a `finrank` inequality,
  node B2e extracts the element. Only `Irred a 7` is really used by lem:rightcut's proof.
  With r = 6 (proof.tex's choice) the same statement holds with `i ≤ 5`, dim E_6 ≥ 2.
- **T-T5** (`lem:T5` with p = 9, s = 12, k' = 3, v = `rcomb a y 3`, h = `rpoly y 3`; parts (a), (b) only):
  `Cat n 9 12 a b → b 11 ≠ 0 → nodes a 11 ≠ 1 → a 11 10 ≠ 0 → (∀ i, i ≤ 6 → rcomb a y 3 i = 0) →`
  `(H 4 ≠ 0 → H 1 = 0 ∧ H 2 = 0 ∧ H 3 = 0) ∧ (H 4 = 0 → H 3 = 0)` where `H j := Lmom (n+j) (rpoly y 3)`.
  The T5 owner needs the **eq:pair bridge** `dot 12 b ((mulA a)^[j] (rcomb a y k')) = Lmom (n+j) (rpoly y k')`
  for j + k' ≤ p − 2 (here j ≤ 4): it is the identity `lam(A^j w)·catMom n (|w|+j+1) = lam w·catMom (n+j) (|w|+1)`
  (checked, §4.5; iterate `catMom_succ_div`). If T5 is instead stated with `H j := dot 12 b (A^j v)`,
  thm:B needs the bridge itself (then it is node B3e below).

## 2. Hypothesis checks for each instance (script §1, all PASS)

| instance | hypothesis | value |
|---|---|---|
| cor:leftcut | 1 ≤ k ≤ p−2 | 1 ≤ 3 ≤ 7 |
| | 0 ≤ j < s | 6 < 12 |
| | j ≤ 2k | 6 ≤ 6 (tight) |
| | s − j ≤ p − k | 6 ≤ 6 (tight) |
| | A irreducible, δ_s ≠ 0 | Step 0 |
| | (inside: lem:orbit range k ≤ p−1−k_0, k_0 = 1) | 3 ≤ 7 |
| | (inside: dim D_k ≤ j−(k+1) = 2 < k = 3) | contradiction works |
| | output: block A_{1:6}, order p−k = 6, r ∈ (1−t)^n P_3 | |
| prop:weights(b) | r_0 = 6, deg q ≤ 3, r ≠ 0, carried by irreducible 6-stage block | from T-left |
| eq:leftid | words of length ≤ p−2−k = 4 | v: ≤ 3, Cv: ≤ 4 (Av: ≤ 4, unused) |
| lem:rightcut (r=6) | 2 ≤ r ≤ s, k'+2 ≤ r | 5 ≤ 6; bound r−k'−1 = 2, dim E_6 ≥ 2 |
| lem:rightcut (r=7) | 2 ≤ r ≤ s, k'+2 ≤ r | 5 ≤ 7; bound r−k'−1 = 3, dim E_7 ≥ 1 |
| lem:T5 | setting: b_s ≠ 0, c_s ≠ 1 | Step 0, hypothesis |
| | k' ≤ p − 6 | 3 ≤ 3 (tight) |
| | v supported on s−4..s = 8..12 | v vanishes on 1..7 |
| | (b) needs a_{s,s−1} ≠ 0 | Step 0 |
| | (inside: word budgets 4+k' ≤ p−2, 3+k' ≤ p−3) | 7 ≤ 7, 6 ≤ 6 |
| Step 0 peel | Sp_n(9,11) → Sp_{n+1}(8,10); Sp_n(9,12) → Sp_{n+1}(8,11) | `peel` |

## 3. Lean nodes (namespace `RK.ThmB`, `[Field K] [CharZero K]`)

### File `RKBound/ThmB/Step0.lean` (needs only existing Lean + T-red + `Irred`)

**B0a `IsG.dropLast`.** `b (s-1) = 0 → IsG m p s a b → IsG m p (s-1) a b`.
Proof: for s ≥ 1, `dot s b v = dot (s-1) b v + b (s-1) * v (s-1)` (`Finset.sum_range_succ`); s = 0 trivial.
Easy. (Analogue of `GOrd.dropLast` for `IsG`; check whether part a/b already adds it.)

**B0b `peelB_12_10`.** `peelB a 12 b 10 = b 11 * a 11 10`.
Proof: `(range 12).filter (10 < ·) = {11}` (`decide`), `sum_singleton`. Easy.

**B0c `not_cat_9_11`** (cor:911 at s = 11). `¬ Cat n 9 11 a b`.
Proof: `peel h : Cat (n+1) 8 10 a (peelB a 11 b)`; `B85.not_cat_8_10`. Easy.

**B0d `irred_of_cat_9_12`** (Step 0, first sentence). `Cat n 9 12 a b → Irred a 12`.
Proof: `by_contra`, T-red gives `Cat n 9 11 a' b'`, B0c. Easy. Deps: T-red (lem:red), B0c.

**B0e `ba_ne_zero`** (Step 0, merged cases). `Cat n 9 12 a b → b 11 * a 11 10 ≠ 0`.
Proof: `peel h : Cat (n+1) 8 11 a (peelB a 12 b)`. If the product is 0 then `peelB a 12 b 10 = 0` (B0b), so
B0a gives `Cat (n+1) 8 10 a (peelB a 12 b)`, contradicting `B85.not_cat_8_10`. Easy.
Consequences used later: `b 11 ≠ 0`, `a 11 10 ≠ 0` (`mul_ne_zero_iff`).
Note: proof.tex treats `b_12 = 0` by deleting stage 12 and cor:911; the merged argument is shorter and
needs neither.

**B0f `delta_last_ne_zero`** (only if cor:leftcut is stated with δ). With
`δ := peelB a 12 b − (1/(n+1)) • ((1 − c) ∘ b)` (eq:delta), `δ 11 = −(1 − nodes a 11) * b 11 / (n+1) ≠ 0`.
Proof: `peelB a 12 b 11 = 0` (empty filter); nonvanishing from `b 11 ≠ 0`, `1 − nodes a 11 ≠ 0`,
`(n:K)+1 ≠ 0` (`Nat.cast_add_one_ne_zero`). Easy. (Checked symbolically, script §6.)

### File `RKBound/ThmB/Main.lean`

**B1 `left_cut_B`** (Step 1). Under `Cat n 9 12 a b`, `nodes a 11 ≠ 1`:
`∃ u q, q.natDegree ≤ 3 ∧ q ≠ 0 ∧ IsG (momR n q) 6 6 a u ∧ Bsupp (momR n q)`, where
`Bsupp m := (m 3 = 0 ∧ m 4 = 0 ∧ m 5 = 0 ∧ m 2 ≠ 0) ∨ (m 2 = 0 ∧ m 3 = 0 ∧ m 4 = 0 ∧ m 1 ≠ 0 ∧ m 5 ≠ 0)`.
Proof: B0d, B0e, T-left, then T-wts. Easy given the tools.

**B2a `wvec_zero`, `rcomb_zero`.** `wvec a w 0 = 0`; `rcomb a y k 0 = 0`.
Proof: induction on w (`nodes a 0 = 0`: empty sum; `mulA a v 0 = 0`; `mulC a v 0 = nodes a 0 * v 0`).
Easy. (May already exist in another part; `pv_mulA_zero` in `Gen/Pivot.lean` is the A-step.)

**B2b `dot_rcomb`, `dot_mulC_rcomb`** (eq:leftid for combinations). If `IsG m p s' a u` and k + 2 ≤ p then
`dot s' u (rcomb a y k) = pairM m (rpoly y k)`; if k + 3 ≤ p then
`dot s' u (mulC a (rcomb a y k)) = pairM (fun i => m (i+1)) (rpoly y k)`,
where `pairM m f := f.sum fun i c => c * m i`.
Proof: linearity of `dot` and `mulC` over the finite sum (`Finset.mul_sum`, `sum_comm`); per word,
`IsG` at `w` and at `Letter.C :: w` (`lam (C::w) = lam w` by `rfl`, `wvec_cons_C`); coefficients of
`rpoly`: `pairM m (C c * X^(l+1)) = c * m (l+1)` (`Polynomial.sum_monomial_index`-type lemmas).
Medium (sum/polynomial bookkeeping). Instance: s' = 6, p = 6, k = 3 (budgets 5 ≤ 6, 6 ≤ 6).

**B2c `moment_conditions`** (Step 2, first display, without `∫ r Jh`). If `IsG (momR n q) 6 6 a u` and
`∀ i ≤ 5, rcomb a y 3 i = 0` then, with `h := rpoly y 3`, `m := momR n q`:
`∑_{i=1}^{4} h.coeff i * m i = 0` and `∑_{i=1}^{4} h.coeff i * m (i+1) = 0`.
Proof: `dot 6 u v = ∑_{i<6} u i * v i = 0` since `v i = 0` for i ≤ 5 (the support of u is irrelevant:
`dot 6` reads only indices 0..5); same for `mulC a v` (`(mulC a v) i = nodes a i * v i`); B2b;
`rpoly y 3` has coefficients only in degrees 1..4 (B2d). Easy.

**B2d `rpoly_support`.** `(rpoly y k).coeff 0 = 0` and `(rpoly y k).coeff i = 0` for i > k+1. Easy.

**B2e `exists_right_comb`** (Step 2 dimension count, r = 7). `Irred a 12 → ∃ y, (∀ i ≤ 6, rcomb a y 3 i = 0) ∧ rpoly y 3 ≠ 0`.
Proof: T-right gives `1 ≤ finrank E_7` (E_7 := image of {y : rcomb vanishes on 1..6} under `rpoly · 3`);
`Submodule.one_le_finrank_iff`/`exists_mem_ne_zero_of_ne_bot`; B2a for index 0. Easy–medium, depending
on how lem:rightcut is phrased.

**B2f `two_monomials`** (Step 2, the two consecutive-monomial spans). With `h` as in B2c, `h ≠ 0`:
- case (i) of Bsupp ⇒ `h.coeff 1 = 0 ∧ h.coeff 2 = 0` (so `h = α X^3 + β X^4`, d = 3);
- case (ii) ⇒ `h.coeff 1 = 0 ∧ h.coeff 4 = 0` (so `h = α X^2 + β X^3`, d = 2).
Proof (exact, script §3): case (i): second condition reduces to `h₁ m₂ = 0` ⇒ `h₁ = 0`; then the first
reduces to `h₂ m₂ = 0` ⇒ `h₂ = 0` (uses `m₂ ≠ 0`). Case (ii): first reduces to `h₁ m₁ = 0`, second to
`h₄ m₅ = 0` (uses `m₁ ≠ 0`, `m₅ ≠ 0`). `linear_combination`/`simp` after substituting the zero moments.
Easy. Then `(α, β) := (h.coeff d, h.coeff (d+1)) ≠ (0,0)` because `h ≠ 0` and all other coefficients vanish (B2d).

**B3a `Lmom_two`.** If `h.coeff i = 0` for i ∉ {d, d+1} then `Lmom N h = α * catMom N d + β * catMom N (d+1)`.
Easy (`Polynomial.sum` over support ⊆ {d, d+1}; or write h = C α X^d + C β X^(d+1) via `Polynomial.ext`).

**B3b `catMom_succ_right`.** `catMom N (d+1) * ((N:K) + d + 2) = catMom N d * ((d:K) + 1)`.
Proof: unfold, `Nat.factorial_succ` twice, `field_simp`, `push_cast`, `ring`. Easy. (Checked d ≤ 5 symbolically.)

**B3c `two_H_not_zero`** (Step 3, last sentence). For j ≠ k, `(α, β) ≠ 0`, `H i := α * catMom (n+i) d + β * catMom (n+i) (d+1)`:
`¬ (H j = 0 ∧ H k = 0)`.
Proof (certificate, script §4(d)): put `G i := α * (n+d+i+2) + β * (d+1)`. By B3b with N = n+i,
`H i * (n+d+i+2) = catMom (n+i) d * G i`; `catMom (n+i) d ≠ 0` (`catMom_ne_zero`) so `H i = 0 → G i = 0`.
`G j − G k = α * (j − k)` and `(j:K) ≠ k` (CharZero), so α = 0; then `β * (d+1) = 0`, `(d:K)+1 ≠ 0`, β = 0.
Easy. Only (j,k) ∈ {(1,2), (3,4)} are used; the 2×2 determinants are −12/((n+5)!(n+6)!) etc. (§4).

**B3d `H_pattern`** (Step 3 assembled). For `h = rpoly y 3 ≠ 0` from B2e/B2f: no two of
`Lmom (n+j) h`, j ≥ 0, vanish. B3a + B3c. Easy.

**B3e `pair_bridge`** (only if T5 is phrased with `dot 12 b (A^j v)`; otherwise owned by the T5 part).
`Cat n p s a b → j + k ≤ p − 2 → dot s b ((mulA a)^[j] (rcomb a y k)) = Lmom (n+j) (rpoly y k)`.
Proof: per word, `IsG` at `A^j w` (length j + |w| ≤ p−2), `lam (A^j w) * catMom n (|w|+j+1) = lam w * catMom (n+j) (|w|+1)`
by induction on j with `catMom_succ_div`. Medium.

**B4 `thmB` / `statementB`** (Step 4 and assembly). `theorem statementB : StatementB K`.
Proof: intro n a b h; `by_contra hc` (hc : nodes a 11 ≠ 1).
B0d (Irred a 12), B0e (b 11 ≠ 0, a 11 10 ≠ 0), B1 (u, q, Bsupp), B2e (y with v vanishing on 0..6,
h ≠ 0), B2c with the weaker vanishing (indices ≤ 5 ⊂ ≤ 6), B2f (d and (α,β)), B3d,
T-T5: case `H 4 ≠ 0` gives `H 1 = H 2 = 0`, case `H 4 = 0` gives `H 3 = 0`; each contradicts B3d.
Easy given the nodes. Then `stage_bound` needs no hypothesis B once `StatementA` is done:
`stage_bound B85.butcher1985_holds hA statementB`.

### Case splits (all of them)

1. `Irred a 12` or not (B0d; the "not" branch closes with T-red + B0c).
2. `b 11 * a 11 10 = 0` or not (B0e; the zero branch closes with B0a, B0b, `not_cat_8_10`).
3. Bsupp case (i) / (ii) (from T-wts; fixes d = 3 / d = 2).
4. `H 4 = 0` or not (T5 (a)/(b)).
No other branching. T5(c) (`a_{s,s−1} = 0`) is never reached.

### Nonvanishing obligations (all without an order on K)

| quantity | why nonzero | where |
|---|---|---|
| `1 − nodes a 11` | hypothesis (by_contra) | T-left, T-T5, B0f |
| `b 11`, `a 11 10` | B0e (Butcher 1985 at n+1) | T-left, T-T5 |
| `(n:K) + 1` | char 0 | B0f |
| `m 2` (case i), `m 1`, `m 5` (case ii) | T-wts (prop:weights(b); Gram, cor:hankel(a)) | B2f |
| `catMom (n+i) d` | `catMom_ne_zero` (char 0) | B3c |
| `(n+d+i+2 : K)`, `(d:K)+1`, `(j:K) − k` (j ≠ k) | char 0 casts of positive naturals | B3c |

The Gram nonvanishing behind T-wts at this instance (weight t^a(1−t)^n, 4 consecutive moments, a = 1, 2)
is a nonzero rational constant over a product of factors (n+ℓ), ℓ ≥ 2 (script §2):
det for m_2..m_5 is 414720/((n+2)(n+3)^2(n+4)^3(n+5)^3(n+6)^3(n+7)^2(n+8)·n!^3·(n+9)!), for m_1..m_4 it is
3456/((n+2)(n+3)^2(n+4)^3(n+5)^3(n+6)^2(n+7)·n!^3·(n+8)!). This is the owner's business (`hankQ_det_ne_zero`
in `Gen/Hankel.lean` already gives it for all such sizes).

## 4. Exact checks (`lean/scripts/p2c_thmB_checks.py`, log `p2c_thmB_checks.log`)

1. All tool-instance inequalities of §2 (integers).
2. eq:Bsupp: the Gram determinants above; the one-parameter families: m_3 = m_4 = m_5 = 0 gives
   m_2 = −12 q_3/((n+4)⋯(n+9) n!) ≠ 0; m_2 = m_3 = m_4 = 0 gives m_1 = −6 q_3/((n+4)⋯(n+8) n!) and
   m_5 = 720 q_3/((n+4)(n+5)(n+6)^2(n+7)^2(n+8)^2(n+9) n!), both ≠ 0 for q ≠ 0. So both cases are
   consistent at the level of moments and the inequalities in eq:Bsupp follow from the equalities.
3. Step 2: with symbolic m_1..m_5, the null space of {∫rh, ∫rth, ∫rJh} (and of {∫rh, ∫rth} alone) is
   span{t^3, t^4} in case (i) and span{t^2, t^3} in case (ii); the reductions used in B2f hold literally.
4. Step 3: L_n(J^j t^i) = catMom(n+j, i) against literal integrals (n ≤ 3, i ≤ 5, j ≤ 4); the H_j formula
   of proof.tex (d = 2, 3; j = 0..4); B3b (d ≤ 5); the G_j certificate; the 2×2 determinants for
   (j,k) ∈ {(1,2),(3,4),(1,3),(2,3)}, d = 2, 3: each is −c/((n+a)!(n+b)!) with c ∈ {12, 24, 144, 288}.
5. Bridge eq:pair: lam(A^j w) catMom(n, |w|+j+1) = lam(w) catMom(n+j, |w|+1) for |w| ≤ 5, j ≤ 5.
6. Step 0: (A^T b)_12 = 0, (A^T b)_11 = b_12 a_{12,11}, δ_12 = −(1−c_12) b_12/(n+1), symbolic 12-stage tableau.
7. Sanity test of the lem:rightcut instances (r = 6, 7) on two concrete irreducible 12-stage rational
   tableaux (one random; one whose first 6 stages are a 6-stage order-5 method, the member gamma = 1/4, sigma = 1/32 of Lawson's 1966
   family as given by Ruuth and Spiteri 2004, eq. (2.4), so
   P Wt_5(A_{1:r}) ≠ 0): 4 − dim E ≤ dim P Wt_5 ≤ r − 4 holds (random: dim E = 4, PWt = 0; RK5 block:
   dim E = 3, PWt = 1, for both r). This only tests the tool at the instance, not thm:B (which has no
   points to test on).

## 5. Errors, gaps, remarks on proof.tex (Section 6)

No errors found. Remarks (none affects correctness):

1. Step 0: the `b_12 = 0` case can be merged into the `a_{12,11} = 0` case (both give `(A^T b)_11 = 0`).
2. Step 2: "the vectors v, Cv, Av are supported on stages 7..12" is true (Av even on 8..12), but `Av`
   and the condition `∫ r Jh = 0` are not needed; the two other conditions determine both spans.
3. Step 2/3: `E = span{t^d,t^{d+1}}` is correct (dim E_6 ≥ 2 and E_6 ⊆ that span), but a Lean proof is
   simpler with lem:rightcut at r = 7 (dim E_7 ≥ 1, E_7 ⊆ E_6), which yields Step 3's vector directly.
4. Step 3: the determinant is `d!^2 (d+1) / ((n+d+j+1)! (n+d+k+1)!) · (1/(n+d+k+2) − 1/(n+d+j+2))`, i.e.
   "proportional to" in the text with a nonzero factor; confirmed.
5. Step 1: r = (1−t)^n q vs r = q ω_n normalization differ by n!; harmless (§1).

## 6. Size estimate and file split

| file | nodes | difficulty | depends on |
|---|---|---|---|
| `RKBound/ThmB/Step0.lean` | B0a–B0f (6) | all easy | `Peel`, `B85.Main`, `Irred` + lem:red (other part) |
| `RKBound/ThmB/Main.lean` | B1, B2a–B2f, B3a–B3e, B4 (13; B3e only if needed) | B2b medium (sums of words / polynomial coefficients), B2e easy–medium, B3e medium, rest easy | Step0, `Irred`, `wordsLe`/`rcomb`/`rpoly`/`Lmom`/`momR`, cor:leftcut, prop:weights(b), lem:rightcut, lem:T5 |

About 17–19 lemmas, ~300–400 lines. B0a–B0c, B0e, B0f, B3b, B3c can be written now (they use only
existing Lean). The rest waits on the interfaces in §1.

## 7. Open questions (for the manager / other parts)

1. Fix the shared definitions of §1 (`Irred`, word combinations, polynomial h_y, `Lmom`, `momR`),
   in particular whether polynomials are Mathlib `K[X]` or coefficient vectors `Fin (k+1) → K`.
2. State cor:leftcut with hypothesis `b s ≠ 0 ∧ nodes a (s-1) ≠ 1` (simpler for callers) or δ_s ≠ 0.
3. State lem:T5's H_j in polynomial form (`Lmom (n+j) h`) with the eq:pair bridge inside T5, or in dot
   form (then B3e is needed here). Polynomial form is more convenient for thm:B.
4. State lem:rightcut so that the r = 7 instance gives an element directly (or provide a corollary
   "codim ≤ r−k'−1 < dim T_{k'} ⇒ ∃ y with v_y vanishing on 2..r and h_y ≠ 0").
