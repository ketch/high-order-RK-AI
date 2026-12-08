# Butcher (1975) formalization: interfaces of `RKBound/Gen/` (WP0, 2026-12-04)

**Status (2026-12-04): all lemmas below are proved** (commit 15d84f0); `#print axioms butcher1975` gives only propext, Classical.choice, Quot.sound. The "sorried" column records the state when the statements were fixed (WP0).

Blueprint: `notes/butcher1975_blueprint.md` (§ numbers below refer to it). All files are in
namespace `RK`, over `{K : Type*} [Field K]`, with `[CharZero K]` where stated. The stub files are
**not** imported by `RKBound.lean` (they contain `sorry`). Build target that builds all of them:
`lake build RKBound.Gen.Butcher1975`.

Status at the end of WP0: every file elaborates; `Defs`, `Degen`, `Butcher1975` have no `sorry`
of their own; the only warnings in the other new files are `declaration uses 'sorry'`.
Rule for implementers: fill the `sorry`s; auxiliary lemmas may be added; do not change a stated
signature without telling the supervisor (the assemblies below depend on them).

## Dependency graph (imports)

```
Peel ─ Defs ─ Basic ─┬─ Reduce ─ Degen ─────────────┐
                     ├─ Bridge (+ Caterpillar)      │
                     └─ Pairing (+ Hankel) ─ Pivot (+ Reduce, Rank) ─ Thm43 (+ Degen)
                                                                       └─ Butcher1975 (+ Bridge, Matrix)
```

## Files

| file | WP | declarations (meaning) | sorried | difficulty |
|---|---|---|---|---|
| `Gen/Defs.lean` | 0 | `mulCv` (c∘v); `actG a c w v` (word on column vector, `C` acts by free `c`); `lactG a c N w x` (row vector `x^T w` over N stages, `A` ↦ `peelB a N`); `lamG m w`; **`GOrd m n p N c d a b`** (Butcher Def. 3.1, (m,n)-order p, N effective stages); `GenOrder` (∃ m n); `Degen N c` (`c 0 = 0 ∧ c (N-1) = 1`); `AllDegen K N p`; `NoGen K N p`; `shV k v`, `shT k a` (delete first k stages); `weightB c n b` (b(1−c)/(n+1), L3.7); `scaleD c m d` (cd/(m+1), L3.8); `bPow a N b l` (b a^l); `genC a` (= nodes a ∘ succ, Thm 3.3); `wA t`, `wC j`; `deltaV`, `epsV`, `betaRow`, `gammaRow`; the families `U1q U1r V1q V1r U2q U2r V2q V2r V3q V3r`, `piv3`; `q43 p`, `r43 N p`, `e43 N p`; `u`. Lemmas (proved): simp lemmas, `u_zero..u_three`, `u_succ`, `GOrd.mono`, `allDegen_of_noGen`, index facts `r43_pos`, `q43_bound`, `q43_pos`, `qr43_bound`, `r43_le`, `e43_le`, `count43`, `lowerRight43` (omega) | none | done |
| `Gen/Basic.lean` | 1 | `act_eq_actG`; `actG_add/smul/sub/sum`; `actG_append`; `actG_wA` (= iterate of `mulA`); `lactG_append/sub/smul`; `actG_congr` (locality); `actG_vanish`; `mulA_iter_vanish`; `mulA_iter_lead` ((A^t v)_{k+t}); `mulA_iter_diag_eq_zero_of_le`; `lactG_A_vanish` (row starting with A is 0 at ≥ N−1); `lactG_vanish`; `bPow_vanish` (l ≥ 1); `bPow_lead` (with `N = M+l+1`); `bPow_lead_eq_zero_mono`; `lamG_one`; `lamG_append_A`; `lamG_append_C` (CharZero); `lamG_wC`; `lamG_ne_zero`; `catMom_ne_zero` | all 26 | easy (inductions), ~200 lines |
| `Gen/Reduce.lean` | 2 | `GOrd.peel` (L3.4), `GOrd.shiftD`, `GOrd.shift` (L3.5), `GOrd.weight` (L3.7), `GOrd.scale` (L3.8), `GOrd.dropFirst` (d 0 = 0), `GOrd.dropLast` (b (N−1) = 0), `GOrd.pad`, `GOrd.peel_iter`, `GOrd.shift_iter`, `noGen_shift` (Thm 3.6), `noGen_2_4`, `noGen_succ_succ` | 11 (all but `noGen_shift`, `noGen_succ_succ`) | easy–medium; `shift_iter` needs reindexing |
| `Gen/Bridge.lean` | 3 | `actG_toGen`, `dot_succ_of_zero`, `Cat.toGen` (Thm 3.3: `Cat n p s a b → GOrd 1 n p (s-1) (genC a) (genC a) (shT 1 a) (shV 1 b)`) | all 3 | easy |
| `Gen/Pairing.lean` | 7 | `dot_lactG` (pairing), `sum_eq_dot_of_vanish` (any `S ⊆ range N`); annihilation `delta_zero`, `eps_zero`, `beta_zero`, `gamma_zero`; omitted stages `U1q_last`, `U1r_last`, `V2q_zero`, `V2r_zero`, `V3q_one`, `V3r_one`; blocks `pair{1,2,3}_{UL,UR,LL,LR}`; proved: `det_smul_hank_ne_zero`, `factorial_inv_ne_zero` | 24 | medium (moment identities + bookkeeping), ~250 lines |
| `Gen/Pivot.lean` | 8 | pivot lemmas `U1r_vanish`, `U1r_pivot`, `V1r_vanish`, `V1r_pivot`, `U2r_vanish`, `U2r_pivot`, `V2r_vanish`, `V2r_pivot`, `V3r_vanish`, `V3r_pivot_zero`, `V3r_pivot_succ`; proved: `c_last_of_diag_zero`, **`pair1`, `pair2`, `pair3`** | the 11 pivot lemmas | medium (index care); assemblies done |
| `Gen/Degen.lean` | 4 | `noGen_of_allDegen_succ` (L4.1), `thm42` (Thm 4.2), `thm42_iter` | none (proved from WP2 statements) | done |
| `Gen/Thm43.lean` | 9 | `case_i`, `case_ii` (§2.5); proved: **`thm43`** | `case_i`, `case_ii` | easy–medium |
| `Gen/Butcher1975.lean` | 10 | `u_ge`, `lemma51`, `lemma52`, `D_zero`, `D_succ`, `D_all`, **`butcher1975`**, `butcher1975_cat`, `butcher1975_hasOrder`, `butcher1975_matrix`, `butcher1975_matrix_hasOrder`, examples over ℝ, ℂ | none (proved from WP2/3/4/9 statements) | done |

So the remaining work is WP1 (26), WP2 (11), WP3 (3), WP7 (24), WP8 (11 pivot lemmas),
WP9 (2). WP1 first; then WP2, WP3, WP7, WP8 in parallel (they need only WP1's statements);
WP9's `case_i`, `case_ii` need only WP2's statements and can start at once.

## Top-level statement

```lean
theorem butcher1975 [Field K] [CharZero K] {n p s : ℕ} {a : Tab K} {b : Vec K}
    (h : Cat 0 p s a b) (hp : u n ≤ p) : p + n < s
```

## Choices made in WP0 (where the blueprint left room)

1. **m ∈ ℕ** in `GOrd`/`GenOrder` (blueprint §1.3 remark (i)); `5 ≤ p` in `thm43` (§2.3).
2. **Rows as `lactG`** (explicit left action, `x^T A = peelB a N x`) instead of the
   `Pi.single` definition sketched in §8 WP7.1. The pairing lemma is then
   `dot N (lactG a c N w x) v = dot N x (actG a c w v)` (induction on w, `dot_mulA`), and
   `sum_eq_dot_of_vanish` passes to any stage set `S ⊆ range N`.
3. **Families named and fixed in Defs.** `U1q i = b^T A C^i`, `U1r t = b^T β A^t`,
   `V1q j = C^j d`, `V1r t = A^t δ d`; `U2q i = b^T C^i`, `U2r t = b^T γ A^t`,
   `V2q j = C^j A d`, `V2r t = A^t ε d`; pair 3 uses `U2q`, `U2r`, `V3q j = C^{j+1} d`,
   `V3r 0 = C δ d`, `V3r t = A^{t+1} δ d` (t ≥ 1) (the corrected V_3 of §2.6), pivots `piv3`.
4. **Stage sets**: `range (N-1)`, `(range N).erase 0`, `(range N).erase 1`.
5. **Block hypotheses** stated per entry with the minimal word-length bound
   (`i+j+3 ≤ p`, `i+t+4 ≤ p`, `t+j+4 ≤ p`, `t+t'+5 ≤ p`) rather than through q, r. Pair 3's
   `C δ` column is covered by `t+t'+5 ≤ p` (t' = 0) and is a separate case inside `pair3_LR`.
6. **Hankel interface**: upper-left values are stated as `(m!)⁻¹ * catMom (n+1) (i+j+m)`,
   `((m+1)!)⁻¹ * catMom n (i+j+(m+1))`, `(m!)⁻¹ * catMom n (i+j+(m+1))`, which are the entries
   of `x • gram K (fun i : Fin q => (i : ℕ)) a b`; `det_smul_hank_ne_zero` (proved) gives `hdet`.
7. **Truncation conventions**: `bPow 0 = b` is not truncated, so `bPow_vanish` needs `1 ≤ l`;
   `gammaRow` contains `b` itself, so `U2r_vanish` (and, uniformly, `U1r_vanish`) assume `k < N`.
   Leading-value lemmas take `N = M + l + 1`-style hypotheses instead of `N - 1 - l`.
8. **`dot_succ_of_zero`** is stated as `dot (s+1) b v = dot s (shV 1 b) (shV 1 v)` (no `s - 1`).
9. **Omitted**: the optional `RTree.InTPrime` (§8 WP3 item 4); not on the critical path.
10. **Pair hypotheses**: `pair1..3`, `case_i`, `case_ii` take the hypotheses of `thm43` plus
    (H1) `NoGen K (N - r) (p - r + 1)` resp. (H2) `2 ≤ r → NoGen K (N-2) (p-1)`; `thm43`
    derives both from `hH` with `thm42_iter`.
