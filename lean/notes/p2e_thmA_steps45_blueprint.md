# Phase II, part e: blueprint of thm:A Steps 4–5, Appendix A, and the certificate format

Scope: proof.tex Section 7, `thm:A` Step 4 (sparse families: eq:ratio, node ratios, the two cubic
resultants), Step 5 (geometric family: ψ, h, Φ, Γ, Θ, Θ_j, Y, U_j ≠ 0, the R4 endpoint branch),
Appendix A (`app:computer`), and `rem:79` where it shares lemmas. Input: the interface `SystemA` of
part d (`p2d_thmA_steps123_blueprint.md` §4). Output: `systemA_false`, which part d's assembly
`statementA` consumes.

Scripts (all in `lean/scripts/`, exact integer/rational arithmetic, each log ends with 0 failures):

| script | what it does | log / data |
|---|---|---|
| `p2e_common.py` | ⟨·⟩, M_i, J, N-operator, "harmless" test, Lean printer, natural-number nonvanishing test | – |
| `p2e_polyz.py` | ℤ[ν][x] dict polynomials; Sylvester-adjugate Bézout cofactors by evaluation in ν mod 61-bit primes, interpolation, CRT; **every identity is re-verified by exact multiplication** | – |
| `p2e_sparse.py` | Step 4, d = 1, 2: π_d, ψ ∝ π_d, P_d(0), P_d(1), F, eq:ratio, R2/R3 Bézout, R1 orthogonal cubic, cubic resultants with cofactors; f, g*, e, P10 at naturals | `p2e_sparse.log`, `p2e_sparse_certs.json` |
| `p2e_geom.py` | Step 5 inputs: ψ, Φ, B_i, Θ, Γ, the N-contents, Res_y with cofactors, Q1, Q2, R2/R3/R4 inputs | `p2e_geom.log`, `p2e_geom_data.json` |
| `p2e_bezout.py` | Bézout certificates U A + V B = D for (R1) Q1/Q2, (R2), (R3), (R4); factorization of R and D | `p2e_bezout_R{1,2,3,4}.log`, `p2e_bezout_R{1,2,3,4}.json` (R1 run on the workstation, 60 s) |
| `p2e_bridge.py` | ψ-solve combination, Θ/Γ certificates, U_j ≠ 0 certificate, real roots of f, g*, e | `p2e_bridge.log` |
| `p2e_emit.py` | writes the Lean prototypes below from the JSON files | – |

Lean prototypes (`lean/scripts/p2e_proto_*.lean`; compiled with `lake env lean` in a private copy
`~/rk_lean_p2e` on the workstation, one thread, CPUs 17–21; not part of the library):
`p2e_proto_arr_lib.lean` (verified evaluator for integer coefficient arrays), `p2e_proto_sparse.lean`,
`p2e_proto_R1_arr.lean`, `p2e_proto_R1_lc.lean`, `p2e_proto_R1_grind.lean`, `p2e_proto_R1y_arr.lean`,
`p2e_proto_R1y_lc.lean`, `p2e_proto_R1_chain.lean`. Outputs and `/usr/bin/time -v` reports are in
`lean/scripts/p2e_proto_out/`.

## 0. Summary

1. **All of Appendix A was recomputed independently** (own code; check_proof.py was read but not run or
   imported). Every claim matches: deg_x Q1 = 6, deg_x Q2 = 18; Res_x(Q1, Q2) = c·∏(ν+ℓ)^k·f⁶g*²P10;
   (R2) gcd = harmless·f·g*; (R3) gcd = harmless·g*²; the two sparse cubic resultants; f(ν) = g*(ν−1);
   the sign changes and one positive real root of f, g*, e (8.40832, 7.40832, 3.78160); P10 has positive
   coefficients and no real root.
2. **Errors/gaps** (§6): one misprint (eq:evaluation, ⟨tpF⟩ for ⟨tψF⟩, also found by part d); in (R3)
   Res_x(N_x(Θ_2), N_x(Φ(x,Y))) is **identically zero** (Θ_2 divides Φ(x,Y)), so the gcd in (R3) is just
   R_{ψ(Y)} (the stated result g*² is still right, but the Φ-equation contributes nothing); in (R2) the
   Φ-equation is also unnecessary. No mathematical error found.
3. **No ordering or real embedding is needed in Steps 4–5.** The two positivity/reality uses are replaced by
   exact certificates: Step 4's "y ≠ 0, 1" by P_d(ν,0) = 24 or 60 and P_d(ν,1) = −(ν+1)(ν+2)(ν+3);
   Step 5's (R4) integral by the Bézout identity U·P_{ν+1}(x) + V·Q(x) = 48(ν+4)(ν+5)², where Q is the
   quadratic ⟨(t−1)h⟩_{ν+3}·(cleared). U_j ≠ 0 also has an exact certificate (resultant 144(ν+2)(ν+5),
   144(ν+3)(ν+6)), an alternative to the Gram argument.
4. **Certificate format (recommendation).** Bézout certificates U·A + V·B = D in ℤ[n, x] (ℤ[n, x, y] for the
   y-elimination), with D ∈ ℤ[n] reduced by its common ν-content (much smaller than the resultant), stored
   as **dense nested integer arrays** and checked by the **kernel** (`decide +kernel`) through a small
   verified evaluator (`eval*_add`, `eval*_mul`, `cert2`, `cert3`; 30 lemmas, all proved in the prototype).
   Measured on the hardest identity (R1, deg_x 6 and 18; U 945 terms, coefficients up to 213 bits):
   kernel check 15.9 s, whole file 24 s, peak RSS 10.0 GB (≈ 7 GB of it is loading Mathlib). The whole
   (R1) chain after bridging (y-step, x-step, D = product, nonvanishing of f, g*, P10 at every natural n) is
   proved in `p2e_proto_R1_chain.lean` (35.5 s, 10.2 GB, standard axioms only). The
   `linear_combination` encoding of the smaller y-step (U 375 terms, 60 bits) took 4 min 38 s and 14.9 GB,
   versus 9.2 s kernel / 14.5 s / 8.7 GB for arrays; the R1 identity itself with `linear_combination`
   took 6 min 01 s and 19.0 GB (versus 24 s / 10.0 GB for arrays); `grind` did not finish (§4.3). Small certificates (sparse family, R2–R4, bridging) stay as
   `linear_combination`, which is fastest there (0.3 s for the d = 1 resultant).
5. Size: about 75 Lean declarations in 6 files (§7); one generated data file (~150 kB of arrays).

## 1. Notation and conventions

- n ∈ ℕ is the weight exponent (Lean's `StatementA` calls it m); ν is n during elimination; in Lean ν is
  `(n : K)`. ⟨F⟩_N := ∫(1−t)^N F; M_i(ν) := ⟨t^i⟩_ν = i!/((ν+1)…(ν+i+1)). Lean's `Lmom N F` (part a) is
  L_N(F) = ⟨F⟩_N / N!, and `catMom N i = Lmom N (X^i) = M_i(N)/N!`.
- **Harmless**: a nonzero integer times a product of (ν+ℓ), ℓ ≥ 1. Nonzero at ν = n ∈ ℕ in every field of
  characteristic 0 (`harmless_ne_zero`, §2 E0.4).
- N_z(V): numerator of V with its content in z removed (as in proof.tex). Every removed content and every
  cleared denominator below is listed in §3 and was checked to be harmless.
- f = 17ν³−56ν²−619ν−942, g* = 17ν³−5ν²−680ν−1600, e = 1019ν³+1387ν²−13031ν−25663, P10 as in
  Appendix A.
- P_d(ν,t) := lcm·π_d(t) (π_d of Appendix A, π_d(0)=1): lcm = 24 for d = 1, 60 for d = 2.
  P_1 = 24 − 36(ν+5)t + 12(ν+5)(ν+6)t² − (ν+5)(ν+6)(ν+7)t³,
  P_2 = 60 − 60(ν+6)t + 15(ν+6)(ν+7)t² − (ν+6)(ν+7)(ν+8)t³.
  k_d := (d+3)/(d+1) (k_1 = 2, k_2 = 5/3); P_d'(ν,t) := (d+1)³·P_d(ν, k_d t) ∈ ℤ[ν,t].
- Geometric family: ψ_e := ψ/n! is normalized by ⟨t^{j+1}ψ_e⟩ = x^j (j = 0..3); 144·ψ_e = psiN(ν,x,t)
  (explicit, `p2e_geom.log`; every coefficient is (ν+4)(ν+5)·(…)). h = t(t−x)(2t−x), Jh = t²(t−x)²/2.

## 2. Assumed input (from part d, `SystemA`)

Exactly part d's §4.1: `systemA_false (n) : ∀ fam row x y c8 a0 a1 a2 a3, ¬ SystemA n fam row x y c8 a0 a1 a2 a3`
is what this part proves. From `SystemA` I use, for ψ = a0 + a1t + a2t² + a3t³:

- `MomNorm` (moments of ψω_n): geo: Lmom n (X^j ψ) = x^{j−1}, j = 1..4; m4: = (0,0,0,1); m1: = (1,0,0,0).
- ψ(y) = 0 (written as a0 + a1y + a2y² + a3y³ = 0).
- Overlap: Lmom n (q_y · J²h) = 0, with q_y the divided difference written out (= proof.tex Φ/n! at a
  solution, = ∫q F dμ_d / n! in Step 4).
- Row: R1 (Lmom n (X^i (X − C c8) g) = 0, i < 3; G2G3 ≠ 0 is not used), R2 (Lmom (n+1) g = Lmom (n+2) g = 0;
  G3 ≠ 0 not used), R3 (Lmom (n+2) g = Lmom (n+3) g = 0), R4 (y = 1 ∧ Lmom (n+3) g = 0), g = (X − C y)·h.
- x ≠ 0 is provided but **not needed** by any certificate below.

Not used: ψ ≠ 0 (implied by MomNorm since one moment is 1), c8 = c9, a_{11,10}.
Lemmas from part a used: `Lmom` linearity (`Lmom_add`, `Lmom_C_mul`/`Lmom_smul`), `Lmom_X_pow`,
`polyJ` on monomials, and from existing Lean: `catMom`, `catMom_ne_zero` (`Gen/Basic`),
`hank_vecMul_injective` (`Gen/Hankel`, only if the Gram route is chosen for S.2), `B85.g_ne_zero`
(`B85/Case0.lean`, for g*).

## 3. Lean nodes

Namespace `RK.ThmA.E` (suggested), `{K} [Field K] [CharZero K]`. "cleared" = multiplied by an explicit
harmless polynomial and expanded to an integer polynomial in (n, x, y, c8, a_i).

### E0 Infrastructure

- **E0.1 Arrays** (file `Cert/Arr.lean`; the prototype `p2e_proto_arr_lib.lean`, all proofs done, 30
  declarations). `P1 = List ℤ`, `P2 = List P1`, `P3 = List P2`; `add/smul/mul/neg/isZero/eval` for each level;
  `evalk_add`, `evalk_mul`, `evalk_neg`, `evalk_of_isZero`; `check2/check3`, `cert2`, `cert2_zero`,
  `cert3`, `eval3_const`, `eval1_cast` (eval at `(n : K)` is the cast of eval at `(n : ℤ)`).
  Statements as in the prototype; proofs are list inductions + `ring`.
- **E0.2 `catMom_clear`** (bridge from `Lmom` to integer polynomials). For k ≤ N:
  `((n+N+1).factorial : K) * catMom n k = (k.factorial : K) * ∏ l ∈ Finset.Ico (k+2) (N+2), ((n:K) + l)`.
  Proof: unfold `catMom`, `Nat.factorial` quotient, `Finset.prod_Ico_eq_div`-style induction on N.
  Usage pattern for every hypothesis `Lmom n F = c`: expand F's coefficients (`Lmom_X_pow`, linearity,
  `simp`), multiply by (n+N+1)! (N = deg F), rewrite with E0.2 for each k (`simp [Finset.prod_Ico_succ_top]`),
  then `linear_combination` to the stated cleared polynomial (degrees ≤ 8 in n, small).
- **E0.3 `harmless_ne_zero`**: `(n : K) + (l : K) ≠ 0` for l ≥ 1 (`Nat.cast_add_one_ne_zero` style);
  products and integer constants via `mul_ne_zero`, `Nat.cast_ne_zero`/`Int.cast_ne_zero`.
- **E0.4 Exceptional polynomials** (file `Cert/Exceptional.lean`), each first over ℤ, then cast to K:
  `f_ne (n : ℕ) : 17n³−56n²−619n−942 ≠ 0` (n < 9: `interval_cases; norm_num`; n = 9+m: equals
  17m³+403m²+2504m+1344, `positivity`); `g_ne` (reuse `B85.g_ne_zero`, or the same with 8 and the same
  shifted polynomial); `e_ne` (n < 4 by cases; n = 4+m: 1019m³+13615m²+46977m+9621); `P10_pos` (`positivity`
  directly). All four prototyped (f, g, P10) in `p2e_proto_R1_chain.lean`. Values used: f(0..8) =
  −942, −1600, −2268, −2844, −3226, −3312, −3000, −2188, −774; e(0..3) = −25663, −36288, −38025, −24760.

### E1 Step 4: sparse families (file `ThmA/Sparse.lean`), d ∈ {1, 2}

Family m4 ↔ d = 1, h = X(X − x); family m1 ↔ d = 2, h = X²(X − x). Write μ-moments
⟨t^{d+j}ψ⟩ (j = 0,1,2) from `MomNorm` (m4: j=1,2,3 of Lmom (X^j ψ) vanish; m1: j = 2,3,4).

- **S1 `sparse_orth`**: MomNorm m4/m1 ⇒ three cleared equations E_j(a0..a3, n) = 0 (j = 0,1,2), e.g. for d = 1
  E_0 = n³a0 + 12n²a0 + 2n²a1 + 47na0 + 18na1 + 6na2 + 60a0 + 40a1 + 30a2 + 24a3 (cleared by (n+1)…(n+5)).
  Proof: E0.2. (All nine E_j are in `p2e_sparse.log`.)
- **S2 `sparse_psi_line`**: for i = 0..2, `D_d · (lc_d · a_i − a3 · P_d,i(n)) = Σ_j λ_ij(n) E_j`
  with D_1 = 12(n+1)(n+2), D_2 = 48(n+1)(n+2), lc_d = coefficient of t³ in P_d, λ_ij in ℤ[n] of degree ≤ 4
  (`p2e_sparse.log`, "coeff t^i of lc*psi - p3*Pd"). Conclusion: lc_d·ψ = a3·P_d as polynomials.
  `linear_combination`. Nonvanishing: D_d harmless.
- **S3 `sparse_a3_ne`**: a3 ≠ 0. Proof: if a3 = 0, S2 gives a0 = a1 = a2 = 0 (lc_d = −(n+d+4)(n+d+5)(n+d+6) ≠ 0),
  contradicting the moment 1 in MomNorm. (No Gram lemma needed.)
- **S4 `sparse_y_root`**: P_d(n, y) = 0, y ≠ 0, y ≠ 1. Proof: ψ(y) = 0 and S2, S3; P_d(n,0) = 24/60;
  P_d(n,1) = −(n+1)(n+2)(n+3) (identity by `ring`), harmless.
- **S6 `sparse_divdiff`**: for F ∈ P_3 (coefficients F0..F3), Lmom n (X^d q_y F) = F(y)·Q0. Proof:
  polynomial identity q_y·F − F(y)·q_y = ψ·D_F with D_F = (F − F(y))/(t − y) ∈ P_2 (checked symbolically,
  `p2e_sparse.log` "q*F - F(y)*q = psi * D"), then S1 (ψ ⊥ P_2 for μ_d). `ring` + linearity.
- **S5 `sparse_qmass_ne`** (after S6): Q0 := Lmom n (X^d · q_y) ≠ 0 (q_y the divided difference, deg ≤ 2).
  Proof (proof.tex): if Q0 = 0, S6 with F = 1, t, t² gives Lmom n (X^(d+i) q_y) = 0 for i < 3, so q_y = 0 by
  `hank_vecMul_injective` (a = d, b = n, q = 3); then a3 = 0 (a3 is the t²-coefficient of q_y),
  contradicting S3. Dependencies: S3, S6, Hankel.
- **S7 `sparse_ratio`** (eq:ratio): y = k_d·x. Proof: overlap with F = J²h/t^d = t²/(d+2)·(t/(d+3) − x/(d+1))
  (identity checked), S6 ⇒ F(y)·Q0 = 0, S5 ⇒ F(y) = −y²(2x − y)/12 (d=1), −y²(5x − 3y)/60 (d=2) = 0, S4 (y ≠ 0).
- **S8 `sparse_R23`**: rows R2/R3 are impossible. With a := n + j (j = 1 for R2, 2 for R3), the row gives two
  cleared equations E'_0, E'_1 in (a, x, y); substituting y = k_d x (S7) gives polynomials in (a, x);
  Bézout: U·E'_0 + V·E'_1 = 6(a+1)² (d = 1), 144(a+1)² (d = 2), with
  d=1: U = a⁴x+15a³x−a³+79a²x−13a²+165ax−47a+100x−35, V = −a³x−12a²x+a²−47ax+13a−60x+36;
  d=2: U = 5a⁴x+90a³x−9a³+565a²x−132a²+1380ax−537a+900x−414, V = −5a³x−75a²x+9a²−370ax+129a−600x+420
  (the E' are in `p2e_sparse_certs.json`, key `R23_d*`). (a+1)² ≠ 0. `linear_combination`.
  This replaces proof.tex's Σ²/Π computation (which divides by Π and x).
- **S9 `sparse_cubic_root`** (shared with rem:79): if (t − c)(t − r)(t − s) ⊥ P_2 for μ_d, i.e. three cleared
  equations E''_j(n, c, r, s) = 0, then `D_d · P_d(n, r) = Σ_j λ''_j(n, r) E''_j` with λ'' ∈ ℤ[n, r] of
  degree (4, 2) (`p2e_sparse.log`, "lam_j"), hence P_d(n, r) = 0; by symmetry P_d(n, s) = 0.
- **S10 `sparse_res`** (Appendix A, "Two roots of a Gaussian cubic"): `U_d·P_d(n,r) + V_d·P_d'(n,r) = c_d·X_d(n)`
  with c_1 = 192, X_1 = f; c_2 = 960, X_2 = e; U_d, V_d ∈ ℤ[n, r], 15 terms each, degree (5, 2), coefficients
  ≤ 26 bits (`p2e_sparse_certs.json` `res_d*`). So P_d(n,r) = P_d(n,k_d r) = 0 ⇒ f(n) = 0 resp. e(n) = 0.
  Prototype `sp_lc` (d = 1): 0.27 s.
- **S11 `sparse_R1`**: R1 row impossible: S9 with (c, r, s) = (c8, x, y), S7 (y = k_d x), S10, E0.4.
- **S12 `sparse_R4`**: y = 1 contradicts S4.
- **S13 `sparse_false`**: `SystemA n m4 row … → False` and the same for m1; case split on row.

### E2 Step 5: geometric family (file `ThmA/Geo.lean`, certificates in `ThmA/GeoCert.lean`)

- **G1 `geo_psi`**: MomNorm geo ⇒ for i = 0..3,
  `(n+1)(n+2)(n+3)·(144·a_i − n!·psiN_i(n,x)) = Σ_j λ_ij(n)·E^ψ_j`, E^ψ_j the cleared moment equations
  (cleared by (n+1)…(n+5+j)); λ_ij ∈ ℤ[n], degree ≤ 3 (`p2e_bridge.log`). Since everything downstream is
  homogeneous of degree 1 in ψ, state G1 as `a_i = κ · psiN_i(n,x)` with κ = n!/144 ≠ 0.
- **G2 `geo_U`** (R2/R3 setup): U_i := ⟨(1−t)^i h⟩_n (cleared: `UN`, quadratics in x, `p2e_geom.log`).
  Row R2/R3 ⇒ (1−y)U_j = U_{j+1}, (1−y)U_{j+1} = U_{j+2} (j = 1, 2) (from (n+j)!·G_j = (1−y)U_j − U_{j+1},
  `catMom_sub`). **G2' `geo_Uj_ne`**: U_j ≠ 0. Proof (exact): U_j = 0 ⇒ U_{j+1} = 0, and Res_x of the two
  quadratic parts is 144(n+2)(n+5) (j = 1), 144(n+3)(n+6) (j = 2) (`p2e_bridge.log`) — one
  `linear_combination` with cofactors of degree 1 in x. (proof.tex's Gram argument works too.)
- **G3 `geo_R23`**: y = Y := 1 − U_{j+1}/U_j, Θ_j := U_jU_{j+2} − U_{j+1}² = 0 (`ring` from G2), and
  U_j³·ψ(Y) = 0 cleared: `Vpsi_j(n,x) = 0` with removed content harmless:
  R2: 8(n+2)(n+4)(n+5)(n+6)(n+7)³; R3: 8(n+3)(n+4)(n+5)(n+7)(n+8)³; Θ_j content 2(n+2)(n+7), 2(n+3)(n+8).
  Certificate U'·N_x(Θ_j) + V'·N_x(ψ(Y)) = D_j:
  R2: U' 180 terms, ≤ 69 bits, deg (23, 8); V' 66 terms; D_2 = 497664(n+2)⁶(n+3)²(n+7)·f·g*.
  R3: U' 153 terms, ≤ 61 bits; V' 54 terms; D_3 = 248832(n+1)(n+3)⁶(n+4)(n+8)·g*.
  (`p2e_bezout_R2.json`, `p2e_bezout_R3.json`, key `psi`.) **Φ is not used in R2/R3.** Encoding: arrays
  (`cert2`) or `linear_combination` (the size is between the y-step and the sparse case; measure when
  implementing).
- **G4 `geo_R4`**: y = 1: ψ(1)·144/n! = (n+1)(n+2)(n+3)(n+4)(n+5)·P_{n+1}(x), where
  P_{n+1}(x) = (n+6)(n+7)(n+8)x³ − 12(n+6)(n+7)x² + 36(n+6)x − 24 (Butcher's `cubP` of B85 with n; reuse the
  Lean def); G3 = 0 cleared: Q_R4 := (n+7)(n+8)x² − 6(n+8)x + 12 = 0 (⟨(t−1)h⟩_{n+3} = −Q_R4/((n+5)…(n+8))).
  Certificate U·P_{n+1} + V·Q_R4 = 48(n+4)(n+5)², U 9 terms, V 14 terms (`p2e_bezout_R4.json`).
  `linear_combination`. **Replaces proof.tex's real-embedding positivity argument.**
- **G5 `geo_theta`** (R1): B_i := ⟨t^i h⟩ cleared by (n+1)…(n+8) (`BN_i`, `p2e_geom.log`);
  E^R1_i := IN_{i+1} − c8·IN_i = 0 with IN_i = BN_{i+1} − y·BN_i (from RowCond R1 via E0.2).
  det[BN_{i+j}] = Σ_i E^R1_i · cof(i,2) (checked) ⇒ cQ1·Q1(n,x) = 0, cQ1 = 24(n+1)²(n+2)(n+7)(n+8)²
  ⇒ Q1 = 0. `linear_combination` (Q1: 28 terms, deg (6,6), ≤ 20 bits).
- **G6 `geo_gamma`**: GammaN = IN_0·E^R1_1 − IN_1·E^R1_0 (checked) ⇒ cGy·Gy(n,x,y) = 0, cGy = 2(n+1)(n+7)(n+8)² ⇒ Gy = 0.
- **G7 `geo_phi`**: overlap + G1 ⇒ Py(n,x,y) = 0 (PhiN, 81 terms, deg (7,5,2), denominator (n+1)(n+2)(n+3),
  content 1).
- **G8 `geo_yelim`**: `check3 Uy Gy Vy Py [cQ2·Q2]` by kernel, cQ2 = 4(n+7) ⇒ Q2 = 0. Uy 375 terms (≤ 60 bits),
  Vy 336 terms; Q2 247 terms, deg (21, 18), ≤ 67 bits. (Sylvester adjugate, degree 1 in y.)
- **G9 `geo_xelim`**: `check2 U' Q1 V' Q2 D_R1` by kernel ⇒ D_R1(n) = 0, with
  D_R1 = 3522410053632·(n+1)⁴(n+2)⁴(n+3)²(n+8)²·g*·f⁶·P10 (44 terms, deg 43, ≤ 179 bits), U' 945 terms
  (deg (60,17), ≤ 213 bits), V' 261 terms (deg (45,5), ≤ 165 bits). The full adjugate cofactors (resultant
  R = c·(n+1)¹²(n+2)¹⁴(n+3)⁶(n+5)¹²(n+6)²⁸(n+7)¹⁰(n+8)¹⁰·g*²f⁶P10, 127 terms) are 7x larger and not needed.
- **G10 `geo_DR1_ne`**: D_R1(n) ≠ 0: `check` that D_R1 equals the product array (kernel), then
  `apply_rules [mul_ne_zero, …]` with E0.3/E0.4.
- **G11 `geo_false`**: case split on row: R1 (G5–G10), R2/R3 (G2, G2', G3, E0.4), R4 (G4).

### E3 Assembly

- **`systemA_false`**: case split on family: m4/m1 → S13, geo → G11. Then part d's `statementA`.

### E4 rem:79 (outside the main dependency graph)

Shares S9 (d = 1, ν = n) and S10 (d = 1) with (c, r, s) = (c6, x/2, x): (t − c6)(t − x)(t − x/2) ⊥ P_2 for
t(1−t)^n gives P_1(n, x/2) = P_1(n, x) = 0, so 192 f(n) = 0, impossible for n ∈ ℕ. The rest of rem:79
(monomial cases, H2H3 ≠ 0 via positivity) is not in this part; its positivity can be replaced by the same kind
of certificates as part d's Step 2(e).

## 4. The certificate format (design and measurements)

### 4.1 What a certificate is

For polynomials A, B with integer coefficients in (n, x) [or (n, x, y)], a certificate is (U, V, D) with
U·A + V·B = D in ℤ[n][x], D ∈ ℤ[n]. It is computed as the Sylvester adjugate (deg_x U < deg_x B,
deg_x V < deg_x A; D = Res_x(A, B)), then the common ν-content g of (U, V, D) is divided out. A common zero
of A and B at ν = n gives D(n) = 0 for every specialization, with no condition on leading coefficients
(this is the "Sylvester determinant identity" of Appendix A, used through its cofactors). The gcd rows need no
Bézout in ℚ[ν]: a single resultant suffices (R2, R3).

Removed contents and cleared denominators (all harmless, checked by `p2e_geom.py`):

| object | factor removed / cleared |
|---|---|
| ψ (geo) | 144; Hankel det [M_{1+i+j}] = 3456/((ν+1)(ν+2)²(ν+3)³(ν+4)⁴(ν+5)⁴(ν+6)³(ν+7)²(ν+8)) |
| Φ | denominator (ν+1)(ν+2)(ν+3) (after 144ψ); N_y content 1 |
| B_i | (ν+1)…(ν+8) |
| N_x(Θ) | 24(ν+1)²(ν+2)(ν+7)(ν+8)² |
| N_y(Γ) | 2(ν+1)(ν+7)(ν+8)² |
| N_x(Res_y) | 4(ν+7) |
| R1 cofactor content g | 7778347050590857013787043149624901632·(ν+1)⁸(ν+2)¹⁰(ν+3)⁴(ν+5)¹²(ν+6)²⁸(ν+7)¹⁰(ν+8)⁸·g* |
| (R2) U_j·Uden | (ν+2)…(ν+7); N_x(Θ_1): 2(ν+2)(ν+7); N_x(ψ(Y)): 8(ν+2)(ν+4)(ν+5)(ν+6)(ν+7)³ |
| (R3) | (ν+3)…(ν+8); N_x(Θ_2): 2(ν+3)(ν+8); N_x(ψ(Y)): 8(ν+3)(ν+4)(ν+5)(ν+7)(ν+8)³ |
| (R4) | ψ(1)·144 = (ν+1)…(ν+5)·P_{ν+1}(x); G3: (ν+5)(ν+6)(ν+7)(ν+8) |
| sparse | E_j cleared by (ν+1)…(ν+4+d+j); λ denominators 12(ν+1)(ν+2), 48(ν+1)(ν+2) |

Note that dividing g out of the R1 certificate removes one factor g*: D_R1 contains g* once, f six times.

### 4.2 Sizes (`p2e_bezout_*.log`)

| identity | A, B (terms; deg ν, x) | U' (terms, max bits) | V' | D |
|---|---|---|---|---|
| sparse d=1 | 10, 10 | 15, 21 | 15, 15 | 192 f |
| sparse d=2 | 10, 10 | 15, 26 | 15, 20 | 960 e |
| R1 y-step (3 var.) | Gy 60, Py 81 | Uy 375, 60 | Vy 336, 56 | 4(ν+7)Q2 (247 terms, 67 bits) |
| R1 x-step | Q1 28 (6,6); Q2 247 (21,18) | 945, 213 | 261, 165 | 44 terms, 179 bits |
| R2 | 15 (4,4); 65 (10,9) | 180, 69 | 66, 53 | 16 terms |
| R3 | 15; 65 | 153, 61 | 54, 43 | 13 terms |
| R4 | 10; 6 | 9, 12 | 14, 14 | 48(ν+4)(ν+5)² |

Pseudo-reducing Q2 modulo Q1 first makes things worse (remainder 507 terms, 278 bits; quotient 1144 terms).

### 4.3 Lean measurements (workstation, 1 thread, `lake env lean`, wall time includes ≈ 6–8 s of `import Mathlib`; peak RSS includes ≈ 7 GB for Mathlib)

| file | encoding | result | key time | wall | peak RSS |
|---|---|---|---|---|---|
| `p2e_proto_sparse.lean` | `linear_combination` (sp_lc) | ok | ring 0.12 s + kernel 0.15 s | 9.6 s (whole file) | 7.1 GB |
| same | `grind` (sp_grind) | ok | grind 0.36 s + kernel 0.32 s | | |
| same | arrays + `decide +kernel` (sp_arr_check) | ok | kernel 1.2 s | | |
| same | bridge array ↔ expression (`simp; ring`) | ok | 0.4 s | | |
| same | S9 orthogonality certificate (`linear_combination`, 4 variables) | ok | < 0.2 s | | |
| `p2e_proto_R1y_arr.lean` | arrays P3 + `decide +kernel` | ok | kernel 9.2 s | 14.5 s | 8.7 GB |
| `p2e_proto_R1y_lc.lean` | `linear_combination` | ok | ring 13.4 s, typeclass inference 109 s, kernel 34.6 s, … | 4 min 38 s | 14.9 GB |
| `p2e_proto_R1_arr.lean` | arrays P2 + `decide +kernel` | ok | kernel 15.9 s | 23.8 s | 10.0 GB |
| `p2e_proto_R1_lc.lean` | `linear_combination` | ok | ring 22.9 s, `def` processing 49 s, share common exprs 42 s, elaboration 28.5 s, kernel 57.3 s | 6 min 01 s | 19.0 GB |
| `p2e_proto_R1_grind.lean` | `linear_combination (norm := skip)` + `grind` | **did not finish**; stopped by me after 19.5 min (RSS 7.6 GB at that point) | – | > 19.5 min | – |
| `p2e_proto_R1_chain.lean` | arrays; **full chain** `chain : eval3 Gy = 0 → eval3 Py = 0 → eval2 Q1 = 0 → False` at every n ∈ ℕ over any char-0 field, incl. cQ2 ≠ 0, D_R1 = product check, f, g*, P10 nonvanishing | ok; `#print axioms`: propext, Classical.choice, Quot.sound only | profiler: y-check 10.6 s, x-check 26.5 s, D-check 26.4 s (these profiler figures overlap; see wall) | 35.5 s | 10.2 GB |

Run on a shared machine; figures vary by about ±50% between runs (the x-check took 15.9 s in
`p2e_proto_R1_arr.lean` and 26 s inside the chain file). Raw outputs: `lean/scripts/p2e_proto_out/`.

Notes. (0) Things that failed and were fixed in the chain prototype: `decide +kernel` on a *list equality*
`Da = [DfacA]` hit "(kernel) deep recursion" (use the `isZero` form instead); proving `P10(n) ≠ 0` in K by
`push_cast; ring` on the cast of a 10-term integer polynomial also hit kernel deep recursion (prove it over ℤ by
`positivity` on the Horner form and cast with `Int.cast_ne_zero`). (1) Large polynomial *definitions* written as Lean expressions need `maxHeartbeats 0` and
`maxRecDepth` ≥ 10⁵ just to elaborate (first attempts failed on the `def`s, not the proofs); array literals
elaborate fast. (2) `decide +kernel` adds no axiom (`#print axioms` should show only the standard three; to
check in the real file). `native_decide` is not needed. (3) Mathlib's `Polynomial ℤ` is noncomputable
(Finsupp), so a `decide`-based check on `Polynomial` is not possible; not tested.

### 4.4 Recommendation

- Big identities (G8, G9, G10, and optionally G3): **arrays + `decide +kernel`**, data in a generated file
  `ThmA/GeoData.lean` (only `def … : P2 := [...]`), checks as separate theorems (`check2 … = true`).
  Data and theorem statements are produced by a script (from `p2e_emit.py`); the script also prints the
  sizes. Keep `p2e_polyz.py`'s exact re-verification as the external check.
- Small identities (S2, S9, S10, S8, G1, G2', G4–G7): `linear_combination` on explicit Lean expressions.
- Bridging between `Lmom`-hypotheses and arrays: for G6/G7 prove `eval3 n x y Gya = (cleared expression)`
  by `simp [eval3, eval2, eval1]; ring` (60–81 terms; prototype bridge for a 10-term array took 0.4 s;
  extrapolation, not measured: a few seconds). Q1 likewise (28 terms).
- Interface: everything big lives in the variables (n, x, y) only; c8 and a0..a3 are eliminated by small
  `linear_combination`s (G1, G5, G6) before the arrays enter.

## 5. Case splits and nonvanishing obligations (complete list for this part)

Case splits: family (geo | m4 | m1) × row (R1 | R2 | R3 | R4). In S-branch R1 nothing else; in G-branch
R2/R3 the U_j ≠ 0 lemma; no other splits (the Bézout identities hold for all specializations).

Nonvanishing obligations (all at ν = n ∈ ℕ in K, char 0):

| quantity | where | why nonzero |
|---|---|---|
| (n+ℓ), ℓ ≥ 1, integer constants | all clearing, contents, D's | E0.3 |
| n!, (n+N+1)! | E0.2, G1 | `Nat.factorial_ne_zero`, cast |
| lc_d = −(n+d+4)(n+d+5)(n+d+6) | S3 | harmless |
| a3 | S3–S5 | S2 + the moment equal to 1 |
| y ≠ 0, y ≠ 1 | S4, S7, S12 | P_d(n,0) = 24/60, P_d(n,1) = −(n+1)(n+2)(n+3) |
| Q0 = ∫ q dμ_d | S5 | Hankel (`hank_vecMul_injective`, 3×3) + S3 |
| (a+1)², a = n+j | S8 | harmless |
| f(n), e(n) | S10/S11 | E0.4 |
| U_j | G2', G3 | Res 144(n+2)(n+5) / 144(n+3)(n+6) |
| D_2 = c(n+2)⁶(n+3)²(n+7) f g*, D_3 = c(n+1)(n+3)⁶(n+4)(n+8) g* | G3 | E0.3, E0.4 |
| 48(n+4)(n+5)² | G4 | E0.3 |
| cQ1, cGy, cQ2 | G5, G6, G8 | harmless |
| D_R1 | G10 | E0.3, E0.4 (f, g*, P10) |
| κ = n!/144 (homogeneity) | G1 | factorial |

No ordering on K is used anywhere in this part; no real embedding is needed.

## 6. Errors, gaps and remarks on proof.tex (checked by the scripts above)

1. **Misprint, eq:evaluation**: "⟨tpF⟩ = F(x)" should be ⟨tψF⟩ = F(x) (checked: with ⟨t^{j+1}ψ⟩ = x^j the
   identity holds on P_3, `p2e_geom.log` "eq:evaluation"). Also noted by part d.
2. **(R3), Appendix A**: R_{Φ(x,Y)} = Res_x(N_x(Θ_2), N_x(Φ(x,Y))) **is identically zero**: N_x(Θ_2)
   (irreducible, degree 4 in x) divides N_x(Φ(x,Y)) (which factors as degrees 2·3·4 in x;
   `p2e_bezout_R3.log`). So "R = gcd(R_ψ(Y), R_Φ(x,Y))" equals R_ψ(Y) up to a unit, and the table entry g*²
   is the factor of R_ψ(Y) alone. The statement is not wrong (gcd(a, 0) = a), but the sentence "A common zero …
   forces each corresponding resultant to vanish" is vacuous for Φ in (R3). Suggested wording: in (R2) and
   (R3) use only R_{ψ(Y)}; in (R2) R_{ψ(Y)} = harmless·f·g* already (no gcd needed).
3. **R4 positivity (Step 5)** and **"y ≠ 0, 1" (Step 4)**: correct, but they can be replaced by exact
   identities (§0 item 3, G4, S4), which removes the only real-embedding arguments from Steps 4–5.
4. **Step 4 (R2)/(R3) "This gives a = −1"**: correct; the computation Σ²/Π = (1+k)²/k divides by Π and x²;
   the Bézout identity of S8 avoids this (and needs no x ≠ 0).
5. **Appendix A, resultant normalization**: the displayed d = 1, 2 resultants (−(ν+5)³(ν+6)²(ν+7)f/13824,
   −(ν+6)³(ν+7)²(ν+8)e/132860250) are consistent with my Res_t(P_d(t), P_d'(t)) =
   −7077888(ν+5)³(ν+6)²(ν+7)f and −6912000(ν+6)³(ν+7)²(ν+8)e (= 24³·192³ resp. 60³·1620³ times the
   displayed values). The reduced Bézout certificates give just 192f and 960e (no (ν+ℓ) factors).
6. **Scope paragraph**: real roots f ≈ 8.40832, g* ≈ 7.40832, e ≈ 3.78160 confirmed; Descartes patterns
   (+,−,−,−), (+,−,−,−), (+,+,−,−) confirmed; P10 has no real root.
7. Minor: Step 5 (R1) uses Θ = 0 and Γ = 0; both follow from the three R1 equations by explicit
   identities (G5, G6), and G2G3 ≠ 0 from the R1 label is not needed in Step 5 or Step 4.

## 7. Size estimate and file split

| file | nodes | difficulty |
|---|---|---|
| `Cert/Arr.lean` | E0.1 (≈ 30, done in prototype) | easy |
| `Cert/Exceptional.lean` | E0.3, E0.4 (≈ 8) | easy |
| `ThmA/Bridge.lean` | E0.2 + `Lmom` expansion helpers (≈ 6) | medium (factorial bookkeeping) |
| `ThmA/Sparse.lean` | S1–S13 (≈ 15, two values of d: either parameterize the certificates by d with `fin_cases`, or duplicate) | S5 medium (Hankel), others mechanical |
| `ThmA/GeoData.lean` (generated) | ≈ 12 array defs | generated |
| `ThmA/Geo.lean` | G1–G11 + check theorems (≈ 20) | G1, G7 medium (bridging with large expressions); others mechanical |
| assembly | `systemA_false` (1) | easy |

Total ≈ 75 declarations (≈ 45 excluding the array library and data). Hard parts: the bridging G7 (Φ from the
overlap hypothesis, 81-term result, after substituting G1) and keeping the elaboration of big literals out of
the elaborator (use arrays). Build-time budget: < 2 min for the geometric certificates (from the prototypes).

## 8. Open questions

- Part a's `Lmom` normal form: E0.2 assumes `Lmom n (X^k) = catMom n k` and linearity; the bridging lemmas
  need an efficient way to expand `Lmom` of explicit polynomials in `K[X]` with `C`-coefficients
  (`simp` set). To be agreed with part a.
- Whether to keep proof.tex's Gram arguments (S5, G2') or the exact resultants; both are listed.
- `#print axioms` for `decide +kernel` proofs in the real library (expected: standard axioms only).

## Errata after the independent check (`p2e_thmA_steps45_blueprint_check.md`)

- F1: the eq:evaluation misprint (⟨tpF⟩) is already fixed in proof.tex (commit 0f5cf11).
- F2: the §4.1 table mixes two kinds of removed content. Contents removed from *equations* must be
  nonzero; all are harmless. Contents removed from *cofactors* need no condition (the R1 and R3 cofactor
  contents contain g*; that is fine because the reduced identities are checked as they stand).
- F3: S6's identity is q_y·F − F(y)·q_y = (ψ − ψ(y))·D_F; it equals ψ·D_F only after ψ(y) = 0, which
  `SystemA` provides.
- F4: G2′'s values 144(n+2)(n+5), 144(n+3)(n+6) are resultants of the quadratics with their ν-contents
  removed. For the cleared quadratics stored in the JSON they are 144(ν+2)³(ν+5)(ν+6)²(ν+7)⁴ and
  144(ν+3)³(ν+6)(ν+7)²(ν+8)⁴, also harmless. Lean must use one consistently.
