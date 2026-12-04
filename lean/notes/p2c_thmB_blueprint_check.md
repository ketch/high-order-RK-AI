# Independent check of `lean/notes/p2c_thmB_blueprint.md` (thm:B, proof.tex Section 6)

Checker, 2026-12-04. Sources read: `writeup/proof/proof.tex` (Sections 2, 4, 5, 6), `RKBound/Defs.lean`,
`RKBound/Peel.lean`, `RKBound/Main.lean`, `RKBound/B85/Main.lean` (statement of `not_cat_8_10`),
`RKBound/Gen/Hankel.lean` and `Gen/Basic.lean` (statements only). The blueprint's script
`p2c_thmB_checks.py` was not used or read. My own script: `lean/scripts/check_p2c_thmB.py`, output
`lean/scripts/check_p2c_thmB.log` (15/15 PASS, a few seconds on the laptop).

## Verdict: **pass** (no errors; three minor remarks, none blocking)

## 1. Node statements: truth and faithfulness

Index translation (0-based Lean, 1-based proof.tex) checked for every node: c_12 = `nodes a 11`,
b_12 = `b 11`, a_{12,11} = `a 11 10`, (A^T b)_11 = `peelB a 12 b 10`, stages 1..7 = indices 0..6,
stages 2..6 = indices 1..5, `F K n 9 12` ⇔ `nodes a 11 = 1`.

| node | verdict | notes |
|---|---|---|
| B0a `IsG.dropLast` | true | `dot s = dot (s-1) + b(s-1) v(s-1)`; s = 0 trivial since `0 - 1 = 0`. (A `dropLast` exists for `GOrd` in `Gen/Degen.lean`/`Gen/Pivot.lean`, not for `IsG`.) |
| B0b `peelB a 12 b 10 = b 11 * a 11 10` | true | filter `(10 < ·)` on `range 12` is `{11}` (script §5, also symbolic A^T b). |
| B0c `¬ Cat n 9 11` | true | `peel : Cat n p s → Cat (n+1) (p-1) (s-1) a (peelB a s b)` gives `Cat (n+1) 8 10`; `B85.not_cat_8_10`. |
| B0d `Irred a 12` | true | lem:red at p = 9, s = 12 gives a point of G(ω_n; 9, 11) = `Cat n 9 11`; B0c. |
| B0e `b 11 * a 11 10 ≠ 0` | true | `peel h : Cat (n+1) 8 11 a (peelB a 12 b)`, coordinate 10 is the product (B0b), B0a with s = 11 gives `Cat (n+1) 8 10`. |
| B0f δ_11 | true | `peelB a 12 b 11` is an empty sum; matches eq:delta and the sentence after it. |
| B1 | true | composition of T-left and T-wts; see §4 below for the instances. |
| B2a | true | `nodes a 0`, `mulA a v 0` are empty sums; `mulC a v 0 = nodes a 0 * v 0`. |
| B2b | true | budgets: words of `rcomb` have length ≤ k, need `k + 2 ≤ p`; with `C` prefix `k + 3 ≤ p`; `lam (C :: w) = lam w` is `rfl` from `Defs.lean`. Instance p = 6, k = 3 fits (5 ≤ 6, 6 ≤ 6). |
| B2c | true | `dot 6` reads indices 0..5 only, and v, Cv vanish there; so no support hypothesis on u is needed (correct and simpler than proof.tex's "u supported on 1..6"). |
| B2d | true | `rpoly` has monomials `X^(|w|+1)`, 1 ≤ |w|+1 ≤ k+1. |
| B2e | true | lem:rightcut at k' = 3, r = 7 (see §2(2)). |
| B2f | true | script §2 (sympy solve with symbolic moments). |
| B3a, B3b | true | B3b checked with independently computed moments (binomial expansion), N < 10, d < 7. |
| B3c | true | `H_i (n+d+i+2) = catMom(n+i) d · G_i`, `G_j − G_k = α(j−k)`; all nonvanishing from char 0 and `catMom_ne_zero` (exists in `Gen/Basic.lean`). |
| B3d, B4 | true | assembly; T5(a) uses (j,k) = (1,2), T5(b) uses (3,4). |
| B3e bridge | true | `lam(A^j w) = lam w (|w|+1)!/(|w|+j+1)!`, so `lam(A^j w)·catMom n (|w|+j+1) = lam w·catMom (n+j) (|w|+1)`; checked by literal integrals L_n(A^j w·t) = L_{n+j}(w·t), |w| ≤ 3, j ≤ 4, n ≤ 3 (script §4). |

Formulas from proof.tex used by the blueprint, checked independently:
- H_j = d!/(n+d+j+1)! · (α + (d+1)β/(n+d+j+2)), computed by literal antidifferentiation J^j h and
  integration against (1−t)^n/n! (n = 0..6, d = 2, 3, j = 0..4): agrees.
- Every 2×2 determinant (j < k ≤ 4) is nonzero and equals the blueprint's remark-4 form
  d!²(d+1)/((n+d+j+1)!(n+d+k+1)!)·(1/(n+d+k+2) − 1/(n+d+j+2)); for the four listed pairs it has the
  form −c/((n+a)!(n+b)!) with c ∈ {12, 24, 144, 288} (n = 0..6).
- eq:Bsupp: for n = 0..12 the moment map P_3 → (m_3, m_4, m_5) and P_3 → (m_2, m_3, m_4) each have a
  one-dimensional kernel, on which m_2 ≠ 0 (first case) and m_1 m_5 ≠ 0 (second case); the blueprint's
  formulas for m_1, m_2, m_5 in terms of q_3 agree (with r = q·ω_n). The blueprint's closed forms of the
  4×4 Gram determinants for m_2..m_5 and m_1..m_4 agree exactly for n = 0..12. (Checked only for these n;
  for general n the nonvanishing is `hankQ_det_ne_zero`, which exists in `Gen/Hankel.lean`.)

## 2. The three proposed simplifications

1. **Merging b_12 = 0 and a_{12,11} = 0** into b_12 a_{12,11} = 0 → `Cat (n+1) 8 10`: **valid.** Both make
   (A^T b)_11 = b_12 a_{12,11} = 0, and (A^T b)_12 = 0 always (symbolic 12×12 check), so the peeled
   point of `Cat (n+1) 8 11` drops its last stage. This is exactly proof.tex's argument for a_{12,11} = 0;
   it does not need irreducibility, b_12 ≠ 0, or lem:red. lem:red is still needed for B0d.
2. **lem:rightcut at r = 7: valid.** Hypotheses 2 ≤ 7 ≤ 12, k' + 2 = 5 ≤ 7. Bound: dim T_3 − dim E_7 ≤
   dim P Wt_5(A_{1:7}) ≤ 7 − 5 + 1 = 3 (cor:Wdim with q = k'+2 = 5, r = 7, A_{1:7} irreducible by
   lem:irr(b)), so dim E_7 ≥ 1. E_7 ⊆ E_6 (vanishing on 2..7 implies on 2..6), and Step 2's
   argument shows every h ∈ E_6 lies in span{t^d, t^{d+1}}; so a nonzero h ∈ E_7 has the form
   t^d(α + βt), (α, β) ≠ 0, which is what Step 3 needs. Compatibility with lem:T5: v_y vanishes on
   stages 2..7 and at stage 1 (every right vector does, B2a), so it is supported on stages 8..12 =
   s−4..s; it has right length ≤ 3 = k' ≤ p − 6 and polynomial h. All hypotheses of lem:T5 (setting
   b_s ≠ 0, c_s ≠ 1; (b) needs a_{s,s−1} ≠ 0) are supplied by B0e and the by_contra hypothesis.
   Script §6 also computes E_r and P Wt_5(A_{1:r}) directly for r = 6, 7 on two random 12-stage tableaux
   and one with a structured 6-stage leading block, and confirms that E_7 vectors vanish on indices 0..6.
   (These tests are weak: dim E_r ∈ {3, 4} there, far above the bound. The bound is proved in proof.tex.)
3. **∫ r Jh = 0 unnecessary: valid.** Case (i) (m_3 = m_4 = m_5 = 0, m_2 ≠ 0): the second condition is
   α_1 m_2 = 0, then the first is α_2 m_2 = 0. Case (ii) (m_2 = m_3 = m_4 = 0, m_1 m_5 ≠ 0): the first is
   α_1 m_1 = 0, the second α_4 m_5 = 0. Checked with sympy (script §2). The third condition holds
   identically on the resulting spans, so dropping it loses nothing.

## 3. Case splits and nonvanishing

Case splits (Irred or not; b_12 a_{12,11} = 0 or not; eq:Bsupp case (i)/(ii); H_4 = 0 or not) are
exhaustive; the eq:Bsupp disjunction comes from prop:weights(b), and T5(c) is never reached because
a_{12,11} ≠ 0. Every nonvanishing claim in the blueprint's table has a valid order-free reason:
hypothesis (1 − c_12), Butcher 1985 at n+1 via B0e (b_12, a_{12,11}), char 0 casts ((n:K)+1, (d:K)+1,
(n+d+i+2 : K), (j:K) − k for j ≠ k), `catMom_ne_zero`, and the Gram determinants (rational, nonzero via
`hankQ_det_ne_zero`, proved over ℝ and transferred). No ordering on K is used.

## 4. Tool instances vs proof.tex statements

- **cor:leftcut**: statement requires a point of Sp_n(p,s), A irreducible, δ_s ≠ 0, 1 ≤ k ≤ p−2,
  0 ≤ j < s, j ≤ 2k, s−j ≤ p−k. Instance p = 9, s = 12, k = 3, j = 6: 1 ≤ 3 ≤ 7, 6 < 12, 6 ≤ 6, 6 ≤ 6.
  Output: x ∈ 𝒦 with r_x ≠ 0, r_x ∈ (1−t)^n P_3, (A_{1:6}, (u_x)_{1:6}) a point of G(r_x; 6, 6) with A_{1:6}
  irreducible. The blueprint's T-left (`q.natDegree ≤ 3 ∧ q ≠ 0 ∧ Irred a 6 ∧ IsG (momR n q) 6 6 a u`)
  matches, with q = n!·q' (r_x = (1−t)^n q' = q·ω_n); `dot 6` reads exactly stages 1..6, and the
  translation from `dot 12 u_x` to `dot 6 u_x` uses that u_x vanishes on indices 6..11 (x ∈ 𝒦). Matches.
- **lem:rightcut**: statement (A irreducible s-stage, 2 ≤ r ≤ s, k'+2 ≤ r; E ⊆ T_{k'};
  dim T_{k'} − dim E ≤ dim P Wt_{k'+2}(A_{1:r}) ≤ r−k'−1). Instance k' = 3: r = 6 gives dim E ≥ 2 (proof.tex),
  r = 7 gives dim E ≥ 1 (blueprint). Matches.
- **lem:T5**: setting point of Sp_n(p,s), b_s ≠ 0, c_s ≠ 1, v of right length ≤ k' with polynomial h,
  H_j = L(J^j h); k' ≤ p−6; v supported on s−4..s; (a) H_4 ≠ 0 ⇒ H_1 = H_2 = H_3 = 0; (b) H_4 = 0 and
  a_{s,s−1} ≠ 0 ⇒ H_3 = 0. Instance p = 9, s = 12, k' = 3. The blueprint's T-T5 matches (H in polynomial form
  `Lmom (n+j) (rpoly y 3)`, which equals L_n(J^j h) by lem:calc(iv)).
- **prop:weights(b)** (r_0 = 6, deg q ≤ 3): "S ⊆ {1,2} with m_2 ≠ 0, or S = {1,5}" is the blueprint's
  `Bsupp` verbatim (S ⊆ {1..5}).

## 5. Issues (all minor)

1. **Vectors beyond stage s in Lean.** `Vec K = ℕ → K` and `Tab K = ℕ → ℕ → K`, so `rcomb a y 3 i` is in
   general nonzero for i ≥ 12. The blueprint correctly phrases support as "vanishes at indices ≤ 6"; the
   T5 owner must do the same (e.g. lem:T5(a)'s "triangular basis of the vectors supported on s−4..s"
   must be stated for the restriction to indices < 12, and only `dot 12` may be used). Not an error in
   the blueprint; worth stating in the T5 interface.
2. **Script §7 of the blueprint (rightcut sanity test) is weak**, as are mine: on the test tableaux
   dim E_r is 3 or 4, so the inequality is never close to tight. This does not affect correctness
   (lem:rightcut is proved in proof.tex), but it should not be cited as evidence for the bound.
3. **Normalization.** The blueprint's `momR n q` uses r = q·ω_n (with 1/n!) and its formula
   m_2 = −12 q_3/((n+4)⋯(n+9) n!) is in that normalization; I confirmed it in that normalization. If the
   owner of prop:weights uses r = (1−t)^n q instead, the constants differ by n!; no vanishing statement
   changes.

No errors in proof.tex Section 6 found by this check, in agreement with the blueprint.
