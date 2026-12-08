# Independent check of `p2e_thmA_steps45_blueprint.md` (thm:A Steps 4–5, Appendix A)

**Verdict: pass with fixes.** All the mathematics checks out. Every certificate identity holds exactly.
`systemA_false` covers all 12 cases of `SystemA` (3 families × 4 rows). The R1 chain prototype builds with no
`sorry` and uses only the standard axioms. The fixes are four wording or normalization points (§6); none of
them changes a node's mathematics.

Sources checked: proof.tex at HEAD. Commit 0f5cf11 is the last change to Section 7 and Appendix A; the later
commit bb5d024 changes only the proof of the main theorem. Also checked: part d's `SystemA` interface
(`p2d_thmA_steps123_blueprint.md` §4.1), the blueprint, the JSON certificate files, and the chain prototype.

Scripts (own code; they do not import `p2e_*.py`) and logs, in `lean/scripts/`:

| script | what it checks | log | result |
|---|---|---|---|
| `check_p2e_sparse.py` | Step 4, S1–S12, `p2e_sparse_certs.json`, Appendix A cubic resultants | `check_p2e_sparse.log` | 0 failures (3 s, laptop) |
| `check_p2e_geom.py` | Step 5 G1–G10, Appendix A (R1)–(R3), R4, the `p2e_bezout_R{1..4}.json` and `p2e_geom_data.json` files, exceptional polynomials, the Lean arrays in `p2e_proto_R1_chain.lean` | `check_p2e_geom.log` | 0 failures (21 s, 85 MB, workstation CPU 16) |

Methods, chosen to differ from part e's (Sylvester adjugate, CRT, interpolation):
- Every object is re-derived from the definitions in `SystemA`. Moments use ⟨t^k⟩_p = k!/((p+1)…(p+k+1)),
  cleared by explicit products, and are expanded with sympy.
- ψ is checked by substituting it into the moment equations, plus the Hankel determinant.
- Res_y of the two y-quadratics uses the closed formula (a₂b₀−a₀b₂)² − (a₂b₁−a₁b₂)(a₁b₀−a₀b₁).
- Every Res_x is an exact integer Sylvester determinant (own fraction-free Bareiss code). It is evaluated at
  (degree bound + 1) integer values of ν and compared with the stored resultant polynomial. For (R1) that is
  235 points against the bound 234.
- Every certificate identity is checked by my own dict-based integer polynomial multiplication.
- Factorizations are checked by exact division by f, g*, P10, e and (ν+ℓ), leaving a constant.

## 1. Node statements, faithfulness, and coverage of `SystemA`

Coverage. I followed every (family, row) pair through the blueprint's nodes and against the hypotheses that
`SystemA` actually provides:

| family \ row | R1 | R2 / R3 | R4 |
|---|---|---|---|
| m4 (d=1), m1 (d=2) | S9 (P_d(x)=0), S4 (P_d(y)=0), S7 (y=k_d x), S10 ⇒ 192 f(n)=0 / 960 e(n)=0 | S7, S8 ⇒ 6(a+1)² / 144(a+1)² = 0, a = n+1, n+2 | S4: P_d(n,1) = −(n+1)(n+2)(n+3) ≠ 0 |
| geo | G5 (Q1), G6 (Gy), G1+G7 (Py), G8 (Q2), G9 ⇒ D_R1(n) = 0, G10 | G2, G2′ (U_j ≠ 0), Θ_j = 0, U_j³ψ(Y) = 0, G3 ⇒ D_2 or D_3 = 0 | G1 + ψ(1)=0 ⇒ P_{n+1}(x)=0; G3=0 ⇒ Q_R4=0; G4 ⇒ 48(n+4)(n+5)² = 0 |

Every leaf is a contradiction with a quantity proved nonzero at ν = n ∈ ℕ: harmless factors, f, g*, e, P10.
Together with part d's `thmA_reduction`, `systemA_false` therefore proves `statementA`.

Faithfulness to `SystemA` (all verified in the logs):
- `MomNorm` m4 (resp. m1) gives exactly ⟨t^{d+j}ψ⟩ = 0 for j = 0, 1, 2, with d = 1 (resp. 2), and
  `hFam` = t^d(t−x).
- The written-out q_y in `SystemA` is the divided difference of ψ. The overlap integrand is q_y·J²h = q_y·F·t^d
  with F = t²/(d+2)·(t/(d+3) − x/(d+1)).
- RowCond R1 cleared gives E^R1_i = BN_{i+2} − (c8+y)BN_{i+1} + c8·y·BN_i = IN_{i+1} − c8·IN_i.
- ⟨g⟩_{ν+j} = (1−y)U_j − U_{j+1} for the R2 and R3 indices.
- ⟨(t−1)h⟩_{ν+3} = −Q_R4/((ν+5)…(ν+8)).
- G1: Lmom = ⟨·⟩/n!, so 144·a_i = n!·psiN_i. The λ_ij = 144(n+1)(n+2)(n+3)·Hp⁻¹ lie in ℤ[n] with degree ≤ 3,
  where det Hp = 3456(ν+1)³(ν+2)²(ν+3).
- S2: the λ_ij lie in ℤ[n] with degree ≤ 4.
- `cubP n x` (B85, `RKBound/B85/Case0.lean`) equals P_{n+1}(x), as the blueprint says.

Hypotheses not used, as the blueprint says: x ≠ 0, G2·G3 ≠ 0 in R1, G3 ≠ 0 in R2, ψ ≠ 0.

Step 4 statements checked:
- P_d = lcm·π_d (Appendix A's π_d formula), orthogonal to P_2 for t^d(1−t)^ν.
- lc_d = −(ν+d+4)(ν+d+5)(ν+d+6).
- P_d(ν,0) = 24 (d=1) or 60 (d=2), and P_d(ν,1) = −(ν+1)(ν+2)(ν+3).
- The 3×3 Hankel determinants for S5 are harmless: 24/(…) for d=1, 576/(…) for d=2.
- F(y) = −y²(2x−y)/12 and −y²(5x−3y)/60, so y = 2x or (5/3)x.
- The S9 multipliers λ''_j are in ℤ[ν,r] with degree (4,2), and Σλ''_j E''_j = D_d·P_d(ν,r). The E'' in the
  JSON match my own cleared ⟨t^{d+j}(t−c)(t−r)(t−s)⟩ exactly.
- proof.tex's Σ, Π define the monic orthogonal quadratic, and a = −1 follows.

## 2. Appendix A claims

| claim | result |
|---|---|
| deg_x Q1 = 6, deg_x Q2 = 18 | ok. Q1 = N_x(det[BN_{i+j}]), with removed content 24(ν+1)²(ν+2)(ν+7)(ν+8)². Q2 = N_x(Res_y(Gy, Py)), with removed content 4(ν+7) |
| Res_x(Q1,Q2) = harmless·f⁶g*²P10 | ok: c·(ν+1)¹²(ν+2)¹⁴(ν+3)⁶(ν+5)¹²(ν+6)²⁸(ν+7)¹⁰(ν+8)¹⁰·f⁶g*²P10 |
| (R2) R_ψ(Y) = harmless·f·g* | ok: R_ψ = c(ν+2)⁸(ν+3)⁶(ν+5)⁵(ν+6)¹¹(ν+7)⁴·f·g*. R_Φ also has exactly f·g*. gcd(R_ψ, R_Φ) = harmless·f·g* |
| (R3) R = harmless·g*² | ok: R_ψ = c(ν+1)⁴(ν+3)⁸(ν+4)²(ν+6)⁷(ν+7)¹⁰(ν+8)³·g*² |
| sparse cubic resultants | ok: Res_t(π_1(t), π_1(2t)) = −(ν+5)³(ν+6)²(ν+7)f/13824 and Res_t(π_2(t), π_2(5t/3)) = −(ν+6)³(ν+7)²(ν+8)e/132860250, exactly as displayed (Sylvester determinant) |
| nonvanishing at ν ∈ ℕ | ok. f(ν) = g*(ν−1). f(9+m) = g*(8+m) = 17m³+403m²+2504m+1344. e(4+m) = 1019m³+13615m²+46977m+9621. f(0..8) and e(0..3) as listed. Sign changes f(8)/f(9), g*(7)/g*(8), e(3)/e(4) as printed. P10 has positive coefficients. Real roots: 8.40832, 7.40832, 3.78160; P10 has none |
| Hankel det [M_{1+i+j}] (blueprint §4.1) | ok: 3456/((ν+1)(ν+2)²(ν+3)³(ν+4)⁴(ν+5)⁴(ν+6)³(ν+7)²(ν+8)) |
| eq:evaluation | ⟨tψF⟩ = F(x) on P_3 holds. proof.tex now prints it correctly (fixed in 0f5cf11) |

Every content removed from an *equation* is harmless. These are the ones whose nonvanishing the proof needs:

| quantity | removed content |
|---|---|
| Θ (R1) | 24(ν+1)²(ν+2)(ν+7)(ν+8)² |
| Γ | 2(ν+1)(ν+7)(ν+8)² |
| Res_y | 4(ν+7) |
| Φ | ratio to Py is 1/((ν+1)(ν+2)(ν+3)) |
| Θ_j | 2(ν+2)(ν+7) for R2; 2(ν+3)(ν+8) for R3 |
| U_j³ψ(Y) | 8(ν+2)(ν+4)(ν+5)(ν+6)(ν+7)³ for R2; 8(ν+3)(ν+4)(ν+5)(ν+7)(ν+8)³ for R3 |
| ψ(1) | (ν+1)…(ν+5) |
| G3 (R4) | (ν+5)…(ν+8) |

## 3. The blueprint's remarks

- **(2)** In R3, N_x(Θ_2) is irreducible and divides N_x(U_2²Φ(x,Y)): the pseudo-remainder is 0, and the
  x-factor degrees of the latter are 2, 3, 4. So Res_x ≡ 0, which I confirmed at 73 points. The R_ψ(Y)
  resultant alone gives harmless·f·g* in R2 and harmless·g*² in R3. **Confirmed.**
- **(3)** Exact replacements for the real-embedding arguments:
  - P_d(ν,0) = 24 or 60, and P_d(ν,1) = −(ν+1)(ν+2)(ν+3).
  - In R4, psiN(ν,x,1) = (ν+1)…(ν+5)·P_{ν+1}(x), and U·P_{ν+1} + V·Q_R4 = 48(ν+4)(ν+5)², with U and V from
    the JSON. The full resultant is 576(ν+4)²(ν+5)²(ν+7)(ν+8).
  - proof.tex's integration-by-parts identity ⟨h⟩_{ν+4} = (ν+4)⟨Jh⟩_{ν+3} also holds.
  - U_j resultants: 144(ν+2)(ν+5) and 144(ν+3)(ν+6) are confirmed **for the primitive parts** N_x(UN_j), see
    fix F4.

  **Confirmed.**
- **(4)** U·E′_0 + V·E′_1 = 6(a+1)² (d=1) and 144(a+1)² (d=2), with the U and V printed in the blueprint.
  These are equal to the JSON ones. The JSON E′ equal ⟨g⟩_a and ⟨g⟩_{a+1} at y = k_d·x, up to (a+1)…(a+4+d+i).
  **Confirmed.**
- **(5)** The reduced R1 certificate: U′Q1 + V′Q2 = D_R1 holds exactly, and
  D_R1 = 3522410053632(ν+1)⁴(ν+2)⁴(ν+3)²(ν+8)²·g*·f⁶·P10. Sizes match the blueprint: U′ 945 terms, 213 bits,
  degree (60,17); V′ 261 terms, 165 bits; D 44 terms. **Confirmed.**

## 4. Certificate files

Each identity below was verified by my own exact multiplication, with A and B re-derived independently and
equal to the JSON and Lean data:

- R1, y-step: Uy·Gy + Vy·Py = 4(ν+7)·Q2. Uy and Vy have degree 1 in y.
- R1, x-step: the reduced identity U′Q1 + V′Q2 = D_R1, and the full identity U·Q1 + V·Q2 = R. U = gU′, V = gV′,
  R = g·D_R1.
- R2, ψ and Φ: the reduced and full identities.
- R3, ψ: the reduced and full identities. The JSON marks Φ as "identically zero resultant", which is correct.
- R4: the reduced and full identities.
- Sparse: S8 (d = 1, 2), S9 (λ''), S10 (d = 1, 2).
- Each stored R equals the Sylvester determinant at more points than its degree bound.

Removed cofactor contents g (dividing U, V and R; R = g·D):

| identity | g |
|---|---|
| R1 | 7778347050590857013787043149624901632·(ν+1)⁸(ν+2)¹⁰(ν+3)⁴(ν+5)¹²(ν+6)²⁸(ν+7)¹⁰(ν+8)⁸·**g*** |
| R2 ψ | 1451188224(ν+2)²(ν+3)⁴(ν+5)⁵(ν+6)¹¹(ν+7)³ |
| R2 Φ | 92876046336(ν+2)⁵(ν+3)(ν+5)⁵(ν+6)¹¹(ν+7)³ |
| R3 ψ | 2902376448(ν+1)³(ν+3)²(ν+4)(ν+6)⁷(ν+7)¹⁰(ν+8)²·**g*** |
| R4 | 12(ν+4)(ν+7)(ν+8) (from R/D; harmless) |

Two of these contain g*, so they are not "harmless" in the blueprint's own sense. This does not matter: the
reduced identities are checked as they stand, so a cofactor content never has to be nonzero. Only D has to be
nonzero, and D_R1, D_2 and D_3 are harmless times f, g* and P10 (see F2).

Every cleared denominator or removed equation content is harmless, as listed in §2. The sparse E_j are cleared
by (ν+1)…(ν+4+d+j), and the λ denominators are D_d = 12(ν+1)(ν+2) or 48(ν+1)(ν+2).

Lean arrays in `p2e_proto_R1_chain.lean`: Gya, Pya, Uya, Vya, Q1a, Q2a, cQ2a, Ua, Va, Da, fA, gA, P10A and the
DfacA expression equal the independently derived polynomials. So `chain` states the intended implication.

## 5. Lean prototype rebuild

How it was built:
- Copy: `~/mk_lean_copy.sh ~/rk_lean_formal ~/rk_lean_chk2e` (hard-linked packages).
- Command: `taskset -c 16-19`, `ulimit -v 134217728`, `nohup setsid`, `/usr/bin/time -v lake env lean`.
- Runner PID: 3887343.
- The md5 of both files matched the repository versions.
- The copy was deleted afterwards. Outputs are in `lean/scripts/check_p2e_lean_out/`.

| file | exit | wall | peak RSS | output |
|---|---|---|---|---|
| `p2e_proto_arr_lib.lean` | 0 | 6.2 s | 6.95 GB | none (no errors, no warnings) |
| `p2e_proto_R1_chain.lean` (self-contained; it inlines the array library) | 0 | 31.8 s | 10.16 GB | profiler: type checking 9.0 s, 24.4 s, 24.5 s; one linter warning (unused `[CharZero K]` in `eval1_cast`); `#print axioms` for `P2E.chain` and `P2E.chain_x_check`: [propext, Classical.choice, Quot.sound] |

Neither file contains `sorry`, `admit`, `native_decide` or `axiom`. The figures match the blueprint's
(35.5 s, 10.2 GB).

## 6. Issues and fixes

- **F1 (stale statement).** §0 item 2 and §6 item 1 call "⟨tpF⟩" in eq:evaluation a misprint. Commit 0f5cf11
  has already fixed it in proof.tex. Say "fixed in 0f5cf11".
- **F2 (wording).** The §4.1 table is headed "all harmless", but its row "R1 cofactor content g" contains g*, so
  by the blueprint's own definition it is not harmless. The R3 ψ cofactor content, which is not listed, also
  contains g*. Neither needs to be nonzero. Suggested rewording: separate "contents removed from equations
  (must be nonzero; all harmless)" from "contents removed from cofactors (no condition; the reduced identity is
  checked directly)".
- **F3 (S6 statement).** "q_y·F − F(y)·q_y = ψ·D_F" holds only after using ψ(y) = 0. The polynomial identity is
  q_y·F − F(y)·q_y = (ψ − ψ(y))·D_F. State the Lean lemma in that form, or with the hypothesis ψ(y) = 0, which
  `SystemA` provides.
- **F4 (G2′ normalization).** 144(n+2)(n+5) and 144(n+3)(n+6) are the resultants of the primitive parts
  N_x(UN_j) and N_x(UN_{j+1}). The removed contents are (ν+6)(ν+7) and (ν+2)(ν+7) for R2, and (ν+7)(ν+8) and
  (ν+3)(ν+8) for R3. With the cleared UN_k = (ν+j+1)…(ν+j+6)·U_{j+k} as stored in the JSON, the resultants are
  144(ν+2)³(ν+5)(ν+6)²(ν+7)⁴ and 144(ν+3)³(ν+6)(ν+7)²(ν+8)⁴. Both are harmless. The blueprint should name the
  quadratics it means.

No mathematical error was found in the blueprint or in Steps 4–5 and Appendix A of proof.tex.

## 7. Files

- `lean/scripts/check_p2e_sparse.py`, `lean/scripts/check_p2e_sparse.log`
- `lean/scripts/check_p2e_geom.py`, `lean/scripts/check_p2e_geom.log`
- `lean/scripts/check_p2e_lean_out/` (`.out` and `/usr/bin/time -v` reports of the two Lean builds)
- this file
