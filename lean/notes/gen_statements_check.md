# Independent check of the statements of the Butcher (1975) stub files (WP0)

Date: 2026-12-04. Checked: the **statements** (not proofs) in the baseline copy of
`RKBound/Gen/{Defs,Basic,Reduce,Bridge,Degen,Pairing,Pivot,Thm43,Butcher1975}.lean`
(copy taken at the start of the WP1-WP9 work), against `notes/butcher1975_blueprint.md`,
`notes/gen_interfaces.md`, the committed `RKBound/{Defs,Peel}.lean`, and
`writeup/linear_spine/linear_spine.tex` (cor:bounds).

## Verdict

(Postscript: by the end of this check the supervisor reported all 77 lemmas proved, the
integrated build passing, and `#print axioms butcher1975` = [propext, Classical.choice,
Quot.sound]. As of the end of the check, every baseline statement was unchanged in the
working files (a script compared the statement texts); the workers only added declarations.)

**No false statement found.** All 77 sorried statements were tested; 75 directly, and the two
of WP9 (`case_i`, `case_ii`) through their computational core plus a hand check of the remaining
logic. No statement was found to be vacuous or to rely on truncated ℕ subtraction in a way
that makes it false or trivial. The final theorem has the right form and the right `u`.

| file | sorried | verdict |
|---|---|---|
| `Defs.lean` | 0 | definitions agree with blueprint §1, §2.3, §2.4, §2.6, §4.1; no off-by-one found |
| `Basic.lean` (WP1) | 26 | all 26 tested true |
| `Reduce.lean` (WP2) | 11 | all 11 tested true |
| `Bridge.lean` (WP3) | 3 | all 3 tested true |
| `Degen.lean` (WP4) | 0 | proved from WP2 statements; read, logic correct |
| `Pairing.lean` (WP7) | 24 | all 24 tested true |
| `Pivot.lean` (WP8) | 11 | all 11 tested true |
| `Thm43.lean` (WP9) | 2 | core implications tested true; rest checked by hand (below) |
| `Butcher1975.lean` (WP10) | 0 | statement of `butcher1975` matches cor:bounds (first assertion) |

## 1. The final theorem

```lean
theorem butcher1975 [Field K] [CharZero K] {n p s : ℕ} {a : Tab K} {b : Vec K}
    (h : Cat 0 p s a b) (hp : u n ≤ p) : p + n < s
```

- cor:bounds: explicit s-stage method, c = Ae, order p on the test systems, u_0 = 5,
  u_{n+1} = ⌊(4u_n + 2n + 3)/3⌋; then p ≥ u_n ⇒ s > p + n. The Lean `u` is
  `u 0 = 5`, `u (n+1) = (4 * u n + 2 * n + 3) / 3` (ℕ division = floor): the same sequence
  (5, 7, 11, 17, 25, 37, 53, 75, 105, 146, as in [R]). `p + n < s` is `s > p + n`.
- The hypothesis `Cat 0 p s a b` is the word-only caterpillar system with `c = nodes a = A1`,
  over the first `s` stages: `b^T w c = lam w * catMom 0 (|w|+1) = lam w / (|w|+2)` for
  `|w| ≤ p - 2`. Spot check: `w = []` gives `b^T c = 1/2`, `[A]` gives `b^T A c = 1/6`,
  `[C]` gives `b^T c² = 1/3`. These are the classical conditions for the caterpillars of order
  2..p, so `Cat 0 p s` is weaker than order p (and than the test-system conditions, which the
  manuscript's proof says supply every caterpillar condition). The Lean theorem is therefore at
  least as strong as the first assertion of cor:bounds, given the bridge from the test systems to
  caterpillar conditions (`CaterpillarOrder.cat`, committed library, not checked here).
- The hypothesis is satisfiable (any explicit method of order p with enough stages), so the
  theorem is not vacuous. Corollaries `butcher1975_cat`, `_hasOrder`, `_matrix`,
  `_matrix_hasOrder` only change the hypothesis through committed bridges. The examples
  (p = 5, 6, 7 ⇒ s ≥ 6, 7, 9) agree with u_0 = 5, u_1 = 7.

## 2. Definitions (`Defs.lean`) against the blueprint

Read line by line against blueprint §1.1, §1.3, §1.5, §2.3, §2.4, §2.6, §4.1. All agree:
`mulCv`, `actG` (letter C acts by the free `c`; the last letter of a word acts first),
`lactG` (first letter first; `A` acts by `peelB a N`), `lamG`, `GOrd` (`|w| + 2 ≤ p`,
`lamG m w * catMom n (|w| + m)`), `GenOrder` (∃ m n ∈ ℕ), `Degen N c := c 0 = 0 ∧ c (N-1) = 1`
(Butcher's c_2 ↔ index 0, c_s ↔ index s−2 = N−1 with N = s−1), `AllDegen`, `NoGen`, `shV`,
`shT`, `weightB`, `scaleD`, `bPow` (`peelB a (N - l)` at step l), `genC`, `deltaV`, `epsV`,
`betaRow`, `gammaRow`, the families `U1q … V3r` (as in the table of blueprint §2.4, with the
corrected V_3 of §2.6: `C δ d` for t = 0 and `A^{t+1} δ d` for t ≥ 1), `piv3`,
`q43 = (p-1)/2`, `r43 = (N+1-q)/2` (s = N+1, so r = ⌊(s−q)/2⌋, as in [R] line 436),
`e43 = (2r+3) - p`, and `u`.

Independent confirmation that the families are the right ones: the block lemmas of WP7, which
encode U_kV_k = diag(scalar·Hankel, 0) with the Hankel scalars of blueprint §2.4, test true
(Section 3 below); a mutated scalar (`catMom n` instead of `catMom (n+1)` in pair 1) and the
printed V_3 column `A^t δ` are rejected by the same test.

Index conventions checked: 0-based effective stages, N = s − 1; Butcher's stage i ↔ index i − 2.
The truncated subtractions in `Degen` (`N - 1`), `bPow` (`N - l`), `r43` (`N + 1 - q`), `e43`
are the intended ones; `N = 0` gives `Degen 0 c ↔ c 0 = 0 ∧ c 0 = 1` (false), which `thm42`
handles explicitly.

## 3. Numerical tests of the sorried statements

Scripts in `lean/scripts/` (independent Python model transcribed from the Lean definitions:
`checkgen_engine.py`; ℕ subtraction truncated as in Lean; arithmetic in GF(P), P = 2^31 − 1, and
exact rationals for the `lamG`/`catMom` identities):

| script | log | what |
|---|---|---|
| `checkgen_structural.py` | `checkgen_structural.log` | 47 structural statements (no GOrd hypothesis), random data, all parameter values in range |
| `checkgen_gord.py` | `checkgen_gord.log` (p ≤ 6, laptop) | GOrd-hypothesis statements, span test (N ≤ 9) and direct test (large N) |
| `checkgen_mutants.py`, `checkgen_gord_mutants.py` | `.log` next to them | the tests reject deliberately wrong variants (harness sanity check) |

Structural statements are tested over GF(P), which is itself a field, so for the statements
without `[CharZero K]` these are genuine tests in a field of the kind the statements quantify
over.

**Span test** (statements with hypothesis `GOrd m n p N c d a b`, all N ≤ 9 including N = 0, 1,
2, all m, n ∈ {0,1,2}, all p ≤ 6): the residuals
R_w = `dot N b (actG a c w d) - lamG m w * catMom n (|w|+m)` (|w|+2 ≤ p) and each conclusion
residual are evaluated on more random data points than there are conditions (data satisfying the
lemma's other hypotheses, e.g. `d 0 = 0`); the test passes if the conclusion residual is a
constant linear combination of the R_w. Passing proves (with high probability, mod P) that the
implication holds for every data point at those parameters, including small N where GOrd is not
satisfiable by a generic linear solve. **Direct test**: points of GOrd built by solving the
(linear in b) conditions for random c, d, a at N = #conditions + 1, + 3 (p ≤ 6), conclusion checked exactly.

### Results per statement (all tested-true)

WP1 `Basic.lean` (26/26 tested true): `act_eq_actG`, `actG_add`, `actG_smul`, `actG_sub`,
`actG_sum`, `actG_append`, `actG_wA`, `lactG_append`, `lactG_sub`, `lactG_smul` (words of length
≤ 4 (+2 for append), L ≤ 11 indices, all N ≤ L); `actG_congr` (all i < L, data changed outside
the stated ranges); `actG_vanish`, `mulA_iter_vanish`, `mulA_iter_lead` (all k ≤ L, t ≤ 5);
`mulA_iter_diag_eq_zero_of_le` (hypothesis produced by d 0 = 0 or a zero subdiagonal entry; all
t ≤ t' < L); `lactG_A_vanish` (all k with N ≤ k+1, also k ≥ N); `lactG_vanish` (all M, N, k);
`bPow_vanish` (all l ≥ 1 up to L+2 > N, so the truncation `N - l = 0` occurs); `bPow_lead`
(including l = 0, M = 0); `bPow_lead_eq_zero_mono` (hypothesis produced by b (N−1) = 0 or a zero
factor); `lamG_one` (|w| ≤ 8), `lamG_append_A`, `lamG_append_C`, `lamG_ne_zero` (m ≤ 6,
|w| ≤ 7), `lamG_wC`, `catMom_ne_zero` (exact rationals). Note: `lamG_append_A`, `lamG_one`,
`lamG_wC` have no `[CharZero K]`; they are nevertheless true in every field (Lean's `x / 0 = 0`
convention: `(1/m!)/(m+1) = 1/(m+1)!` holds also when `m+1 = 0` in K, since both sides are 0;
the induction step only uses `Nat.cast_add`). `lamG_append_C` correctly assumes `CharZero`.

WP2 `Reduce.lean` (11/11): `GOrd.peel`, `shiftD`, `shift`, `weight`, `scale`, `dropFirst`
(data with d 0 = 0), `dropLast` (data with b (N−1) = 0, truncated, so N = 0 means b 0 = 0),
`pad` (c' random at indices ≥ N), `peel_iter` and `shift_iter` (l = 0..4, so l > N occurs) —
span test and direct test; `noGen_2_4`: the system GOrd m n 4 2 is inconsistent (the constant 1
is in the span of the residuals; m, n ≤ 3).

WP3 `Bridge.lean` (3/3): `actG_toGen`, `dot_succ_of_zero` (structural, all s), `Cat.toGen`
(span test from the residuals of `Cat n p s`, s ≤ 9 incl. s = 0, 1, n ≤ 2, p ≤ 6).

WP7 `Pairing.lean` (24/24): `dot_lactG`, `sum_eq_dot_of_vanish` (random S ⊆ range N), the six
omitted-stage lemmas `U1q_last`, `U1r_last` (incl. N = 0, where `N - 1 = 0`), `V2q_zero`,
`V2r_zero`, `V3q_one`, `V3r_one`; `delta_zero`, `eps_zero`, `beta_zero`, `gamma_zero` (every w
allowed by the length hypothesis); the 12 block lemmas `pair{1,2,3}_{UL,UR,LL,LR}` for every
index pair allowed by their hypotheses (pair 3 with c 1 = 0), on the stage sets
`range (N-1)`, `(range N).erase 0`, `(range N).erase 1`.

WP8 `Pivot.lean` (11/11): `U1r_vanish`, `U1r_pivot`, `V1r_vanish`, `V1r_pivot`, `U2r_vanish`,
`U2r_pivot`, `V2r_vanish`, `V2r_pivot`, `V3r_vanish`, `V3r_pivot_zero`, `V3r_pivot_succ`: all N ≤
L ≤ 12, all t (including t ≥ N), all k in the stated ranges, n, m ≤ 2.

WP9 `Thm43.lean` (2/2, partly by hand):
- `case_i`: core implication tested (span + direct): with c 0 = c 1 = 0,
  GOrd m n p N c d a b ⇒ GOrd (m+1) n (p−1) (N−2) (shV 2 c) (shV 2 (scaleD c m d)) (shT 2 a)
  (shV 2 b). Remaining logic (hand): r43 ≥ 2 ⇒ contradiction with `hH2`; r43 = 1 ⇒
  (N−2, p−1) = (N−1−r, p−r), `hH` gives `Degen (N-2) (shV 2 c)`, whose second part is
  `c (N-3+2) = c (N-1) = 1` because N ≥ r+2 ≥ 3 (`r43_le`). Correct.
- `case_ii`: core implication tested: with c (N−2) = c (N−1) = 1, GOrd ⇒ GOrd m (n+1) (p−1)
  (N−2) c d a (weightB c n b). Remaining logic as above; r = 1 gives `c 0 = 0` from `hH`.
  Correct.

### Harness sanity checks (must fail, and do)

`U1r_pivot` with `c (M+t+1)` or with `bPow t`; `U2r_vanish` without `k < N`; `U1r_vanish` one
stage earlier; `V2r_pivot` at index t; the printed V_3 column `A^t δ d` vanishing at stage 1;
`GOrd.peel` with `n` instead of `n+1`; `dropFirst` without `d 0 = 0`; `pair1_UL` with
`catMom n`; pair-3 lower-right block with the printed V_3 columns; `pair1_LR` with the weaker
bound `t + t' + 4 ≤ p` (this confirms the blueprint's correction (b): those entries are not
determined by the order conditions).

## 4. Vacuity and truncation

- Every GOrd-hypothesis lemma of WP2 and WP7 was tested on constructed points of GOrd (direct
  test), so its hypotheses are satisfiable for large N; pair 3 also with c 1 = 0.
- The truncations `N - 1`, `N - l`, `p - 1`, `p - l` at their edge values (N = 0, l > N, p ≤ 1)
  were included in the tests; none makes a statement false. At those edges the statements become
  trivially true (e.g. `GOrd … (p-1) …` with p ≤ 2 has no conditions), which is harmless: no
  assembly relies on such an edge to obtain something non-trivial.
- `U2r_vanish` needs `k < N` (because `gammaRow` contains `b` itself, which is not truncated) and
  has it; dropping it gives a false statement (sanity check above).
- `bPow_vanish` needs `1 ≤ l` (bPow 0 = b is not truncated) and has it.

## 5. What was not tested

- Proofs, and whether the files compile (not part of this check).
- The span test is a test over GF(P) with random points; a pass is strong evidence, not a proof.
  It covers N ≤ 9, m, n ≤ 2, p ≤ 6. The direct test covers only large N (N > number of
  conditions), p ≤ 6. A p = 7 run on the workstation was stopped at the supervisor's request
  (all 77 lemmas had been proved by then) before it printed its summary; it gives no result.
  At p ≤ 6 the lower-right block lemmas are exercised only for t + t' ≤ 1.
- The parts of `case_i`/`case_ii` that use the hypotheses `hH`, `hH2` (statements about all
  schemes) cannot be tested numerically; they were checked by hand (above).
- The bridge from test-system order to `Cat 0 p s` (`CaterpillarOrder.cat`, `mCaterpillarOrder_iff`)
  is committed library code and was not re-checked.
- Faithfulness of U_k, V_k to Butcher's printed matrices was not re-checked against the scan
  (the blueprint did that); what was checked is that the Lean families give the products the
  argument needs.
