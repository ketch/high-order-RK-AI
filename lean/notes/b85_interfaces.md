# Butcher (1985) formalization: interfaces of `RKBound/B85/` (WP0, 2026-12-04)

Target: `RK.B85.not_cat_8_10 : ¬ Cat n 8 10 a b` for every `n`, tableau `a`, weights `b` over a field
`K` of characteristic 0, and `RK.B85.butcher1985_holds : Butcher1985 K` (the hypothesis of
`RKBound/Main.lean`). Blueprint: `notes/butcher1985_blueprint.md` (§ numbers below refer to it),
check: `notes/butcher1985_blueprint_check.md`. Infrastructure (checked, committed 8c03784):
`B85/Ops.lean` (operators `Op`, `cat_eval`, moment calculus, `ifac`), `B85/CaseData.lean` (B-, D-cases,
`B̄`, `B̃`, `D̄`, zero patterns, `uu`/`ubar`/`util`).

All files are in namespace `RK.B85`. The stub files are **not** imported by `RKBound.lean`.
Build target that builds all of them: `lake build RKBound.B85.Main`.

Status at the end of WP0: every file elaborates; the only warnings are `declaration uses 'sorry'`
(no other warnings). `Table.lean` and `Main.lean` have no `sorry`. Full build of the new files on
the workstation: about 2 minutes (`AuxVec.lean` 89 s, mostly `case10_eps_cert`, proved by `ring`).

Rule for implementers: fill the `sorry`s; add auxiliary lemmas freely; do not change a stated
signature without telling the supervisor (the proved assemblies depend on them).

## Dependency graph (imports)

```
Ops ─ CaseData ─ Table ─┬─ Rows1 ─┐
                        ├─ Rows2 ─┼─ Case0, Case1to5 (Rows1, Rows2)
                        ├─ Rows3 ─┤
                        └─ AuxVec ┴─ Case6to11, Case12to16 (Rows1-3, AuxVec)
                                       └─ Main (all Case files + RKBound.Main)
```

So all of Rows1-3 and AuxVec can be done in parallel at once, and so can all Case files (they use
only the *statements* of the rows and of AuxVec).

## Files

| file | declarations | sorried | difficulty |
|---|---|---|---|
| `Table.lean` | middle operators `mid1`…`mid28`; Y-column `Y1`…`Y28`; X-column `X1`…`X8`, `X20`…`X28`; `Mbil` and `Y_bil1`…`Y_bil3` (proved: (3.1)-(3.3) for any sequence `U`); structure `Pt K` (point + B-case + D-case) with abbreviations `x.B, x.D, x.P, x.Q, x.R, x.S, x.u k, x.Bv, x.Dv, x.c4…x.c10, x.dl` and defs `x.NP` (N), `x.KR` (K), `x.V`, `x.W2`; case hypotheses `Pt.Hyp0`…`Pt.Hyp16`; `Pt.kB_eq_F` (proved) | none | done |
| `Rows1.lean` | `rowM_moment`, `rowM_index`, `rowM` for M = 1…9 | 14 (`row3`…`row9` `_moment`, `_index`); rows 1, 2 proved (from Proto) | easy; the pattern of rows 1-2 should go through (moment: `cat_eval`, `hB.2`, `simp only`, `b85_mu_eval`, `ring`; index: `simp only [... sum_range_succ ...]`, `ring`) |
| `Rows2.lean` | same, M = 10…19 | 20 | easy (index lemmas also substitute the hypotheses `c5 = c4` etc.; rows 15/16 take a disjunction of two hypothesis sets) |
| `Rows3.lean` | same, M = 20…28 (`B̃`: `GoodTil`, `util`; `B̄`: `GoodBar`, `ubar`, `BZero7`; `D̄`: `GoodBar`, `DZero4`) | 18 | easy |
| `AuxVec.lean` | case 10: `Bst10`, `Bstar10`, `case10_Bst_moment`, `case10_Bst_index`, `hH0`…`hH3`, `opF1`…`opF4`, `fF1`…`fF4`, `case10_H_moment`, `case10_F_moment`, `case10_F_index`, `lamA`, `lamB`, `case10_eps_cert` (proved); case 12: `Dst12`, `Dstar12`, `case12_Dst_moment`, `case12_Dst_index`; case 16: `Bst16`, `case16_Bst_zero`, `opG1`…`opG4`, `gG1`…`gG4`, `case16_G_moment`, `case16_G_index`, `case16_G_prod` (proved) | 10 | medium: the moment lemmas need glue between vectors (`peelB`, `Bv j * (c7 - c_j)`, `δ A D - g (C - c4) D`) and operators (`dot_peelB`, `dot_leftVec`, linearity); `case10_Bst_moment`, `case12_Dst_moment` then follow from the *row* moment lemmas with shifted parameters (see below) |
| `Case0.lean` | certificates moved from Proto with proofs (`cubP`, `quintQ`, `betaQ`, `certU`…, `case0_cert_lc`, `case0_beta_lc`, `case0_cert_ring`, `g_ne_zero_int`, `g_ne_zero`, `case0_contra`, `case0_beta_ne`); steps `case0_step12`, `case0_vieta`, `case0_QP`, `case0_quintic`; `case0_cubic` (proved), **`case0`** (proved from the steps) | 4 | hard (largest algebra: rank argument on M, the 3×3 minor, elimination mod `p(ξ)`, quintic) |
| `Case1to5.lean` | `case1_u_ne`, `case1`…`case5` | 6 | medium (identities in the blueprint/`butcher1985_cases.log`, `linear_combination`) |
| `Case6to11.lean` | `case6`, `case7`, `case8`, `case9`, `case10_PQstar`, `case10_c7`, `case10_eps`, **`case10`** (proved), `case11` | 8 | medium–hard (`case10_eps` and `case11` hardest; two sub-cases P = 0 / Q = 0 everywhere) |
| `Case12to16.lean` | `case12_split`, `case12_Dstar`, **`case12`** (proved), `case13`, `case14`, `case15`, `case16_split`, `case16_c45`, `case16_c67`, `case16_Bstar`, `case16_final`, **`case16`** (proved) | 10 | medium–hard (`case12_Dstar`, `case15`, `case16_final`: two or four sub-cases (P/Q × R/S)) |
| `Main.lean` | `Pt.false`, **`not_cat_8_10`**, **`butcher1985_holds`** | none | done (proved from the case lemmas) |

Total: 90 sorried lemmas (52 row lemmas, 10 aux, 28 case lemmas). Rough effort (not measured):
rows ≈ 15-30 lines each, mostly mechanical; aux ≈ 300 lines; cases ≈ 1500-2500 lines.

## The case tree (`Main.lean`, `Pt.false`)

Split on `PQ = 0` and `RS = 0`:
- `PQ ≠ 0, RS ≠ 0`: `u0R + u1S ≠ 0` → `case0` (False); `= 0` → `case1` → `Hyp2` (→ `case2` → `Hyp3`
  → `case3`) or `Hyp4` (→ `case4` → `Hyp5` → `case5`).
- `PQ = 0, RS ≠ 0`: `case6` → `Hyp7` (→ `case7` → `Hyp8`), `Hyp8` (→ `case8`), `Hyp9` (→ `case9` →
  `Hyp10` or `Hyp11`), `Hyp10` (→ `case10` → `Hyp11`); `Hyp11` → `case11`.
- `PQ ≠ 0, RS = 0`: `case12` → `Hyp13` (→ `case13` → `Hyp14`), `Hyp14` (→ `case14`), `Hyp15`
  (→ `case15`).
- `PQ = 0, RS = 0`: `case16`.

Case hypotheses (`Table.lean`; 1-based names, `c_k = nodes a (k-1)`):

| | hypotheses |
|---|---|
| Hyp0 | P, Q, R, S ≠ 0, u0R + u1S ≠ 0 |
| Hyp1 | P, Q, R, S ≠ 0, u0R + u1S = 0 |
| Hyp2 | Hyp1, a54 D4 = 0 |
| Hyp3 | Hyp1, D4 = 0, c6 = c7, c6·dl = u0u1, dl ≠ 0 (dl = Butcher's D = u1² − u0u2) |
| Hyp4 | Hyp1, B7 a76 = 0 |
| Hyp5 | Hyp1, B7 = 0, c4 = c5, c4·dl = u0u1, dl ≠ 0 |
| Hyp6 | PQ = 0, R ≠ 0, S ≠ 0 |
| Hyp7 | Hyp6, c6 = c7 = 1 |
| Hyp8 | Hyp6, c4 = c5, c6 = c7 |
| Hyp9 | Hyp6, c7 = 1, c6 ≠ 1, (5.1) RS + c4V = 0 |
| Hyp10 | Hyp6, c4 = c5, c6 ≠ c7, (5.1) |
| Hyp11 | Hyp9, c8 = 1 ∨ c9 = 1 ∨ c10 = 1 |
| Hyp12 | P ≠ 0, Q ≠ 0, RS = 0 |
| Hyp13 | Hyp12, c4 = c5 = 0 |
| Hyp14 | Hyp12, c4 = c5, c6 = c7 |
| Hyp15 | Hyp12, c4 = 0, c5 ≠ 0, (6.1) (1 − c7)W2 + PQ = 0 |
| Hyp16 | PQ = 0, RS = 0 |

## Hints for implementers

- **Rows → cases.** In a case proof, `rowM x.cat (BCase.good ..) (DCase.good ..) (BCase.zero .. x.hkB)
  (DCase.zero .. x.hkD) ...` gives `XM a (Bvec ..) (Dvec ..) = YM (uu n P Q) R S ...`; then the
  X-column is a polynomial in the tableau entries (`unfold X1 …`), and index identities such as
  `X1 X2 = X3 X4` are `ring`. `Pt.B`, `Pt.P`, `Pt.u`, `Pt.c4`, … are `abbrev`s, so `ring` and
  `linear_combination` treat `x.P` and `x.B.P` as the same atom.
- **`B̄`, `B̃`, `D̄`** are chosen inside the case proofs: `exists_theta` (needs some `c_i = 1`),
  `exists_phi`; `Bbar_good`, `Bbar_zero`, `Bbar_zero7`, `Btil_good`, `Btil_zero`, `Dbar_good`,
  `Dbar_zero`, `Dbar_zero4`, `Bbar_Q_ne`, `Dbar_S_ne`, `Btil_PQ` (all in `CaseData`).
- **B-case F** when `PQ = 0` and no `c8, c9, c10` is `1`: `Pt.kB_eq_F`; then `x.hkB` gives the F
  hypothesis (`hB a b = (n+1) tB a b`, needed for `Btil_zero`, `case16_Bst_zero`).
- **`N`, `K` in `K`.** `x.NP = if x.P = 0 then (n:K) - 1 else n`, `x.KR = if x.R = 0 then (n:K) - 1
  else n`; split with `by_cases`/`if_pos`. Never use `uu (n-1)` (ℕ subtraction; N = −1 is a real
  case: P = 0 in cases E, F at n = 0); the P = 0 form is `uu n 0 Q k = Q · ifac n (7-k)`.
- **Aux moment lemmas from rows.** `B*^T (C-c4)A²c = β(c7-c6)·Y17(c4) + γ·Y11(c4, c7)` etc.: the
  right sides are row moment values with shifted parameters (checked with sympy for all B- and
  D-cases, and against Butcher's `(P+Q)e_j` form with `P* = β(c7-c6) - (N+3)γ`, `Q* = γ(1-c7)` for
  both P = 0 and Q = 0). Likewise `D*`: `J1 = -δ·Y13(c7) + g·Y9(c4, c7)`, `J2 = -δ·Y16(c7) +
  g·Y10(c4, c7)`, `J3 = -δ·Y8(c7) + g·Y2(c4, c7)`. So these lemmas reduce to `dot_peelB`,
  linearity and `rowM_moment`.
- `case16_G_moment`: at the moment level `B*^T M c = (1 - c10) b^T M c` (by `mu_C`).

## Choices made (where the blueprint left room)

1. **Case lemmas over a bundled point.** `Pt K` holds `n, a, b`, the B-case, D-case, `Cat n 8 10 a b`
   and the case hypotheses; each case lemma is `x.HypK → x.HypK' ∨ …` or `→ False`. Case lemmas
   use the rows by import (sorried statements), not as hypotheses; `Main` only chains them. Derived
   facts that Butcher carries into a later case are part of that case's hypotheses (e.g. Hyp3
   contains `c6 = c7`, `c6·dl = u0u1`, `dl ≠ 0`; Hyp10/Hyp11 contain (5.1)).
2. **Exit conditions.** case 1 → Hyp2 ∨ Hyp4 (the branch a65 = 0 is closed inside case 1);
   case 2 → Hyp3 (the branch a54 = 0 closed inside); case 4 → Hyp5 (a76 = 0 closed inside);
   case 9 → Hyp10 ∨ Hyp11; case 10 → Hyp11 (with c6 ≠ 1 from c6 ≠ c7 = 1); case 12 → Hyp13 ∨ Hyp14
   ∨ Hyp15 (the D* branch closed inside); case 13 → Hyp14.
3. **"Some c_i = 1" stated as `c8 = 1 ∨ c9 = 1 ∨ c10 = 1`** everywhere (also as the conclusion of
   `case16_Bstar`, which by the blueprint gives the stronger `c8 = 1 ∨ c10 = 1`), to match
   `exists_theta` and `Pt.kB_eq_F`.
4. **Sub-lemmas.** case 0: steps 1-2, 3-4, 5, 6 (blueprint §4) with `ξ = -2S/R`; Vieta stated as
   `(n+8)e1 = 12`, `(n+7)(n+8)e2 = 36`, `(n+6)(n+7)(n+8)e3 = 24`. case 10: `PQstar`, `c7`, `eps`.
   case 12: `split`, `Dstar`. case 16: `split`, `c45`, `c67`, `Bstar`, `final`. Assemblies `case0`,
   `case10`, `case12`, `case16` are proved.
5. **Rows: three lemmas each**, `rowM_moment` generic in the case vector (only `Good`/`GoodBar`/
   `GoodTil`) and in the shift parameters; `rowM_index` on abstract vectors with zero patterns
   (`BZero`, `DZero`, and `BZero7`/`DZero4` for `B̄`/`D̄`) and the X-column hypotheses (e.g.
   `nodes a 4 = nodes a 3` for c5 = c4); `rowM` proved from the two. Rows with X = 0 conclude
   `YM … = 0`. Rows 15, 16 take the disjunction of their two hypothesis sets.
6. **Corrected readings** of rows 13 (b), 16 (B), 18 (A⁴), 20, 21 (B̃), as in the blueprint §3.
   Y20/Y21/Y22/Y23/Y26 are separate definitions with the formulas of Y1/Y8/Y1/Y3/Y8.
7. **X-column normal form.** `Σ_j a6j Dj` is written `a 5 3 * Dv 3 + a 5 4 * Dv 4` (D_1..D_3 = 0);
   `Σ_i B_i a_i5` as `Bv 5 * a 5 4 + Bv 6 * a 6 4` (B_8..B_10 = 0).
8. **Y-column with a sequence `U : ℕ → K`** (so one definition serves `uu`, `ubar`, `util`); rows with
   `b` on the left (9, 13, 18) use `ifac n j` directly.
9. **Aux objects as vectors** (`Bst10`, `Dst12`, `Bst16`), generic in their scalars (β, γ; δ, g) for
   the moment layer and specialized (`Bstar10`, `Dstar12`) for the index layer. Their moment values
   are given in row-template form (cases 10, 12) or as explicit polynomials times `ifac n 8`
   (H_j, ε-factors, (6.7) factors), generated by sympy with the blueprint's engine for the
   moment-equivalent `D ≃ R A c + S c` and checked there.
10. **Case-10 certificate** with the denominator cleared: `(n+6)(F1F2 - F3F4 + (n+1)ε6ε9ε10 H0H3) =
    lamA·H1 + lamB·H2`, polynomial in `n, R, S, c4, c6, c9, c10` (proved by `ring`, ≈ 80 s; the big
    definitions need `maxHeartbeats` raised). The certificate (from the blueprint's ansatz, free
    parameters set to 0) is not the checker's; any valid one is fine.
11. **Names.** `Aux.lean` is a reserved file name on Windows (Lake refuses it), hence `AuxVec.lean`.
    Butcher's `D = u1² − u0u2` is `Pt.dl`; `N`, `K` are `Pt.NP`, `Pt.KR`.
12. `Proto.lean` is unchanged (its rows 1-2 and certificates are copied, in namespace `RK.B85`).

## Open points

- The statements of the case lemmas follow blueprint §4 and the checker's case tree (§6 of the
  check); the identities they rely on are sympy-checked, but cases 1, 2, 4-7, 11, 14 were checked
  only by the first checker's logs (blueprint status line); the Lean proofs will be the check.
- `case10_eps` needs `H0 ≠ 0`, `H3 ≠ 0` from `R ≠ 0` (3×3 determinants of the `hH` coefficient
  rows); these are not stated separately.
