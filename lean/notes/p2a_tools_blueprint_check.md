# Independent check of `p2a_tools_blueprint.md` (Phase II part a)

Checked against `writeup/proof/proof.tex` (Sections 2, 4, 5.1–5.3; uses in Sections 5.4–7), the existing
Lean (`RKBound/Defs, Peel, Main, Release, Caterpillar, Gen/Defs, Gen/Basic, Gen/Pairing, Gen/Hankel,
Gen/Rank, Gen/Reduce`), and the blueprints `p2c_thmB_blueprint.md` (committed), `p2d_thmA_steps123_blueprint.md`
and, for names only, `p2b_blocks_tails_blueprint.md`. `lean/scripts/p2a_checks.py` was not used or read.

**Verdict: pass with fixes.** No mathematical error was found in the blueprint. Every node statement I
checked is true and faithful to proof.tex. All claims about existing Lean declarations are correct.
The fixes concern the interfaces between the parts: one definition must be unified (`Irred`), three
interface lemmas are missing, and one downstream statement (p2d T-left) cannot be delivered as stated.
See §5.

## 1. Scripts and results (all new, written for this check)

| script | method | result |
|---|---|---|
| `lean/scripts/check_p2a_calc.py` (`.log`) | sympy's polynomial integration over ℚ on random rational polynomials, not the moment formulas | lem:calc (i) for 124 (ω,f,word) triples, (ii) for j ≤ 4, (iii) for n ≤ 6, (iv), (v); eq:lambda vs. the Lean `lam` recursion for all 255 words with \|w\| ≤ 7; D1 adjoints on moment sequences; `x_δ ∈ ker ρ`; `polyMom_X_mul`, `polyMom_one_sub`, `catMom_eq_polyMom`, `pair_polyMom`; lem:Rk (rank k+1 and R_k ⊆ (1-t)^n P_k, from the actual polynomials, n ≤ 3, k ≤ 4). 0 failures, 17 s. |
| `lean/scripts/check_p2a_pnu.py` (`.log`) | symbolic ν | P_ν orthogonality; P_ν equals (ν+5)(ν+6)(ν+7) times the monic orthogonal cubic obtained by solving the Hankel system; sign certificate; roots for ν ≤ 60; the thm:A positivity quantities; J^* of the weight. 0 failures. |
| `lean/scripts/check_p2a_red.py` (`.log`), helper `check_p2a_linalg.py` | exact fractions | lem:red with the blueprint's 0-based formulas on 18 random reducible tableaux of 6 kinds (s = 5..7). 0 failures. |
| `lean/scripts/check_p2a_cuts.py` (`.log`) | exact fractions; points of Cat_n(p,s) built by solving the order conditions, which are linear in b, for random A with s = 2^(p-1) | node 41; lem:W; cor:Wdim; lem:rightcut, including the exact identity dim T − dim E = dim φ(S); eq:deltazero; lem:orbit(b); U_k(δ) ⊆ D_k; lem:Rk on ρ; lem:rank(b) for all admissible (k, j); §3 side conditions. Ran on the workstation (CPU 0). Results in §1.1. |
| `lean/scripts/check_p2a_rk4.py` (`.log`) | exact | a case where the bounds are attained: classical RK4 as the leading block of a random 7-stage tableau, dim P W_4(A_{1:4}) = 1 = r−q+1, k' = 2, r = 4: dim E = 2, dim φ(S) = 1. 0 failures. |
| `lean/scripts/check_p2a_lean.lean` (`.log`) | Lean, pinned Mathlib, workstation copy `~/rk_lean_chk2a` (deleted afterwards) | (i) `p2a_proto.lean` recompiled: no errors, warnings or `sorry` (5.9 s, 6.9 GB RSS); (ii) `Irred`'s index `i + 1` (`i : Fin (s-1)`) elaborates to `(i : ℕ) + 1`, with no wrap-around in `Fin` (an `Iff.rfl` check); (iii) a complete Lean proof of `root_transfer` (node 36), 15 lines: `IsAlgebraic.isIntegral`, `minpoly.dvd`, `Splits.of_dvd`, `Polynomial.map_dvd`, `minpoly.degree_pos`, `Splits.exists_eval_eq_zero`, `eval₂_eq_eval_map`. Compiles with no errors (3.6 s). |

Also confirmed present in the pinned Mathlib: `LinearMap.exists_extend` (`LinearAlgebra/Basis/VectorSpace.lean`),
`Subspace.finrank_add_finrank_dualAnnihilator_eq`, `Polynomial.lhom_ext'`, `Polynomial.lsum`.

### 1.1 `check_p2a_cuts.py` results

The output is in `check_p2a_cuts.log` (0 failures; workstation CPU 0, about 1.5 min). Summary:

- **lem:irr(a).** On 30 tableaux with s ≤ 8 (random, equal-node, and c_3 = 0), the dimensions of V_k
  increase strictly until they stabilize, and then stay constant. Node 41's inequality holds for all
  k₀ ≤ k. The dimensions computed by the recursion agree with direct enumeration of words.
- **thm:A Step 2(c).** In all 8 irreducible 7-stage tableaux with dim V_1 = 3, V_4 = K^6.
- **lem:W and cor:Wdim.** All 27 irreducible tableaux with r ≤ 7 pass. Among the reducible tableaux,
  10 have P W_{r+1} ≠ 0, which shows that the hypothesis is needed.
- **lem:rightcut.** Checked for (s, k', r) = (12,3,6), (12,2,5), (12,3,7), (11,2,5), (9,2,5), (8,1,4),
  (8,2,4) and (8,4,7). The identity holds in every case, together with dim φ(S) ≤ dim PW ≤ r−k'−1.
  Random tableaux give PW = 0, except in the (8,1,4) cases, which have PW = 2 = r − k' − 1. The bound
  is also attained in `check_p2a_rk4.py`.
- **Points of Cat_0(5,16), Cat_2(5,16) and Cat_1(6,32).** All checks listed in the table pass.

## 2. Node statements and claims about existing Lean (item 1)

**Existing Lean (§1 table).** I opened the files and confirmed that every name exists with the stated
meaning. In particular:

- `catMom n k = k!/(n+k+1)!` is the moment ∫ t^k (1−t)^n/n!.
- `IsG` is `dot s b (wvec a w) = lam w * m (|w|+1)` for |w|+2 ≤ p.
- `peelB a s b j = ∑_{j<i<s} b_i a_ij`.
- `lactG a c N (Z::w) x = lactG … w (Zᵀx)`, so `lactG a (nodes a) s w b = wᵀb` with Z₁ᵀ applied first.
- `dot_lactG` and `lactG_append` (w ++ w' gives lactG w' ∘ lactG w).
- `act_eq_actG`, `actG_append`, `act_zero`, and `nodes_zero` (simp, Caterpillar.lean).
- `cat_peel_iter` has no side condition. `cat_stage_bound_85_weighted` gives `p+3 ≤ s`.
- `two_ends` and `oneSubCB` exist only for `Cat1` with s = 12, as the blueprint says.
- `gram_quad_pos`, `gram_map`, `hankQ_det_ne_zero` and `hank_mulVec_injective` exist. The latter has
  entries `catMom b (i+j+a)`, which matches the expansion in node 31.
- `peelB_sub'`, `peelB_smul'`, `mulA_add'` (Gen/Basic), `lamG_one`, `lamG_ne_zero`, `catMom_ne_zero`.

`Gen/Reduce` deletes only leading stages, plus `GOrd.dropLast`, so it is correctly marked as not
reusable for lem:red. `Gen/Rank` contains block-matrix rank lemmas for Theorem 4.3 and is not needed.

**Nodes 1–69.** I re-derived each statement and proof step against proof.tex. Points worth recording:

- **Nodes 3–8, 12, 14, 18, 19.** Confirmed by exact computation (`check_p2a_calc`). The adjoint order is
  right: `adjW (w ++ v) m = adjW v (adjW w m)` (node 6) is consistent with the prototype's `adjW`
  (Z₁* first).
- **Node 22 (`peel_gamma`).** True with |w|+3 ≤ p. With γ = 1 and `catMom` it gives
  (n+1) lam w catMom(n+1)(|w|+1).
- **Node 24.** The scalar identity is `catMom_succ_div` together with `catMom_sub`.
- **Node 25.** True: u_x = δ and r_x = 0.
- **Node 31.** The expansion matches the index pattern of `hank_mulVec_injective` (b := ν).
- **Node 41 (strong form).** True; see item 4.1.
- **Node 45.** True. `irr_c'` for r = 1 is fine.
- **Node 47 (lem:red).** The formulas are correct (`check_p2a_red`, 18/18). This includes the deleted
  index being the last stage, κ involving three stages, Pc = 0, and two independent relations. The
  identity holds for every b, so IsG transfers for every weight. In Lean, the vector x orthogonal to all
  words comes directly from `¬ Irred` (dual form); V_{s−2} is not needed.
- **Nodes 54–55 (lem:rank).** True. The proof steps (i)–(iii) are exactly rank–nullity on `LComb k`.
  `ker tau` is the paper's Kc. The case r = s−j = 1 is handled.
- **Node 56 (orbit (a)).** True. Ĉ is diagonal, so Ĉᵀ = Ĉ.
- **Node 57.** Correct, because `lactG (w ++ [Z]) d = lactG [Z] (lactG w d)` and P(Zᵀx) = Ẑᵀ Px. This
  matches the paper's U_{k+1} = U_1 + ÂᵀU_k + ĈU_k.
- **Node 58.** The ranges match the paper: k ≤ p−1−k₀, and the step needs k+2+k₀ ≤ p.
- **Node 59.** The bound `|w|+1 ≤ k` is the right one, because wᵀδ = (A::w)ᵀb − wᵀb/(n+1) + (C::w)ᵀb/(n+1)
  and the weight of this combination is `adjW w 0 = 0`.
- **Node 60.** All case splits are correct. The index of `projP s δ` that holds δ_s is s−2 (0-based).
- **Nodes 62–66 (InW, lem:W, cor:Wdim).** All steps verified.
  - In the base case r = 2, the vanishing of `dot 2 u (mulA a c)` comes from (Ac)_1 = a_{10}c_0 = 0, and
    InW gives ½ u_1 c_1². The blueprint's one-line wording runs the two together but is correct.
  - In the step, the word A·C^{k−2} has length k−1 ≤ r−1, which fits q = r+1.
  - φ_u does not depend on u_0 (c_0 = 0), so `u ↦ φ_u` is well defined on PW.
- **Node 68 (rightcut).** Correct. The equality form (annihilator = φ(S)) was also confirmed numerically.

## 3. Design decisions (item 2)

The decisions D1–D7 are coherent with each other and with the existing Lean:

- **D1.** The moment-sequence weight matches `IsG`. `lem:calc` (iii) is literally `catMom_succ_div` and
  `catMom_sub`.
- **D3.** `Jp` via `lsum` compiles.
- **D5.** The dual-form `Irred` compiles and indexes correctly.
- **D6.** Truncation through `dot r` is right.
- **D7.** `HasLeft`/`HasRight` close under the letters by the `lactG_append`/`wvec` reindexing.

They clash with names and definitions in the other blueprints:

| concept | p2a | p2c (committed) | p2d | p2b | proposal |
|---|---|---|---|---|---|
| irreducible | `Irred` (dual form: x ⟂ all P(wc) ⇒ x = 0) | `Irred` (span = ⊤) | `Irred` (span; chain lemma ends in `V r k = ⊤`) | `Irred`, `Irred.mono` | **one** `Irred`. Keep the dual form as the definition (every proof uses it) and make `irred_iff_span` (node 43) **mandatory**: p2c and p2d state span-form consequences. Name the restriction lemma `Irred.mono` (p2b) rather than `irred_mono`. |
| J | `Jp` | — | `polyJ` | — | `polyJ` |
| ∫ω f from moments | `pair m` | `pairM m` (B2b) | — | — | `pair` |
| L_n | `Lmom n := pair (catMom n)` (linear map) | `Lmom N f := f.sum …` (function) | same as p2c | — | `Lmom n : K[X] →ₗ[K] K := pair (catMom n)`. It has the same values as p2c's, and `Lmom n f` still parses. |
| moments of q·ω_n | `polyMom ν q k = pair (catMom ν) (X^k * q)` | `momR n q k = Lmom n (q * X^k)` | `momR` | — | `momR` (committed name). Keep p2a's lemmas under `momR_*`; the two differ only by `mul_comm`. |
| right combination | `rvec a y`, `rpoly y` with `y : LComb k`, `rpoly = ∑ y w • wpoly w X` | `rcomb a y k`, `rpoly y k` with `y : Word → K` summed over `wordsLe k`, `rpoly = ∑ C (y w * lam w) X^(\|w\|+1)` | `rcomb`, `rpoly` | `rpoly` | `rcomb`/`rpoly` with `y : Word → K` (simpler reindexing: `y' (A::w) := y w`). Add the lemma `wpoly_X` linking the two forms of `rpoly`. Use `LComb k := wordsLe k → K` only inside the finite-dimensional proofs (`rank_b`, `rightcut`), through `y ↦ (y ∘ Subtype.val)`. |
| has right length / polynomial | `HasRight a k v h` | — | `IsRight a k v h` (`∃ y : Word → K, v = rcomb … ∧ h = rpoly …`) | — | `IsRight` (p2d form) |
| left combination | `lvec`, `lmom`, `HasLeft` | `u`, `momR` | `lv`, `ucomb`, `qcomb` | — | `lvec`, `lmom`, `IsLeft` (renamed from `HasLeft` for symmetry). p2d's `ucomb`/`qcomb` are instances. |
| weight space | `InW a r q u` (`= lam w * dot r u (wvec (wC \|w\|))`) | — | — | `Wt a r q u := IsG (mom a r u) q r a u` | `Wt` (p2b). Prove `Wt_iff` with p2a's form (via `wvec a (wC j) i = c_i^(j+1)`). p2a's nodes 62–66 then read more directly as IsG statements. |
| J* of a polynomial weight | none (only `Rspace` level) | — | `peelPoly`, `momR_peel` (A0m) | — | `peelPoly` from p2d; see missing lemma (b) in §5 |

## 4. The §3 instantiation table (item 3)

All parameters and side conditions agree with proof.tex. They were checked mechanically in
`check_p2a_cuts.py`, in the Lean natural-number form.

- **cor:leftcut.**
  - thm:B Step 1: (p,s,k,j) = (9,12,3,6), block 6, order 6.
  - thm:A Step 1: (8,11,3,6), block 5, order 5.
  - rem:79: (7,9,2,4), block 5, order 5.

  In each, `j ≤ 2k` and `s−j+k ≤ p` hold. The hypotheses `Irred a s` and δ_s ≠ 0 have the stated
  sources: `lem_red` with `noCat9_le11` for thm:B, and `lem_red` with `B85.not_cat_8_10` for thm:A.
- **lem:rank used directly.**
  - thm:A 2(b): (8,11,2,5), block 6, order 6. Orbit with k₀ = 1, k = 2 needs 2+1+1 ≤ 8.
  - lem:66(b): (6,7,1,2), block 5, order 5, and the count 2+0−2 = 0. P δ ∈ D_1 comes from node 59 with
    k = 1.
- **lem:rightcut.**
  - thm:B: (12,3,6), dim E ≥ 2.
  - thm:A: (11,2,5), dim E ≥ 1.
  - rem:79: (9,2,5).
- **Other uses.**
  - Vk with k₀ = 1 at r = 7.
  - lemW with q = 6.
  - Wdim with q = r (prop:cut(a)).
  - `peel` then `peel_gamma` then `dot_trunc` (thm:A Step 1, R4): Cat(n+1) 7 10, truncate to 9,
    γ = 1 with |w| ≤ 4, truncate to 6.
  - Step 0 truncation in thm:B.

Additions to the table (none changes a statement):

1. **p2c uses r = 7, not 6, in Step 2.** The committed p2c blueprint uses lem:rightcut with (s,k',r) =
   (12,3,7) (dim T_3 − dim E ≤ 3, so dim E ≥ 1). The p2a table lists only proof.tex's r = 6. Both are
   valid (checked numerically). Add the r = 7 row, or have p2c switch to r = 6.
2. **Budget (left 2, right ≤ 4) at p = 8.** The budget list omits `leftid_right` with (k, k') = (2, ≤4)
   at p = 8, used in thm:A Step 2(d) (u^T(CA−AC−A²)v) and in Step 3 (u^TA²v = L(qJ²h)). It satisfies
   2+4+2 ≤ 8, so the general `leftid_right` covers it.
3. **thm:A Step 2(b), dim S_2 ≥ 5.** This also needs `leftid` and `hankel_b` (well-definedness of
   S_2 → R_2), not only `range rho` and `orbit_b`. p2d's A2b4/A2b6 do this; p2a's row could say so.

## 5. The reported imprecisions (item 4) and new issues

### 5.1 Status of imprecisions 1–4

**Imprecision 1: lem:irr(a) strong form. Confirmed.**

- thm:A Step 2(c) needs "dim V_1 = 3 ⇒ V_4 = K^6" on the 7-stage block. The bound in the statement,
  dim V_k ≥ min(k+1, dim M), gives only dim V_4 ≥ 5.
- Lem:irr(c) cannot substitute here. At r = 7 it needs u^Twc = 0 for |w| ≤ 5, but q = 0 gives this
  only for |w| ≤ p−2−k = 4.
- The paper's proof of (a) does prove strict increase until stabilization, so only the statement needs
  rewording.
- Node 41 is true (checked on 30 tableaux, all k₀ ≤ k) and is the form p2d uses ("finrank (V 7 k) ≥
  min (2+k) 6").

**Imprecision 2: lem:rank(b) at r = s−j = 1. Confirmed** and harmless. The statement allows j = s−1;
then u_x is supported on stage 1 and Pu_x = 0 trivially. No instantiation has r = 1.

**Imprecision 3: P_ν certificate and its use. Confirmed and recomputed.**

- P_ν is (ν+5)(ν+6)(ν+7) times the monic orthogonal cubic of t(1−t)^ν. This is symbolic in ν, and I
  solved the Hankel system independently. As a control, P_ν is *not* orthogonal for the weight (1−t)^ν
  (∫ P_ν (1−t)^ν/ν! = −6/(ν+4)).
- The certificate values are as stated:
  - (ν+5)²P(0) = −24(ν+5)²
  - (ν+5)²P(2/(ν+5)) = 8(ν+3)(ν+4)
  - (ν+5)²P(4/(ν+5)) = −8(ν+1)(ν+9)
  - P(1) = (ν+1)(ν+2)(ν+3)

  The signs are −,+,−,+ for real ν > −1, and 4/(ν+5) < 1 ⇔ ν > −1. For ν = 0..60 there are three
  distinct roots in (0,1).
- thm:A uses P_{n+1} in both places, so ν = n+1:
  - Step 2(e): J^*((1−t)^n q) ∈ (1−t)^{n+1}P_2, checked.
  - Step 5, case R4: evaluation at x is represented by −q for t(1−t)^{n+1}, so (t−x)q ⊥ P_2 for
    t(1−t)^{n+1}.
- **Stronger than the blueprint's remark:** the quantities whose nonvanishing is needed have **no
  real root at all**, as polynomials in x with rational coefficients. They are H'_2, H'_3, Γ
  (Step 2(e), with Jh = t²(t−x)²/4 verified) and ∫(1−t)^{n+4}h (Step 5, Jh = t²(t−x)²/2 verified).
  This was checked by sympy `real_roots` for n ≤ 6, and it holds in general (strict positivity of
  integrals of t^a(1−t)^b(t−x)² and of a Gram determinant). So `root_transfer` can take the simpler
  hypothesis `∀ ξ : ℝ, aeval ξ G ≠ 0`, whose proof (real positivity) is uniform.
- A side fact useful to the thm:A part: P_n(0) = −24 ≠ 0 and P_n(1) ≠ 0. The orthogonal cubic of
  Step 4 with d = 1 is P_n, so this gives y ≠ 0, 1 there without the Gaussian-node argument.
- The blueprint does not mention one Lean task: **`Pcub_three_roots` → `Splits`**. Going from three
  distinct IVT roots in disjoint intervals to `Splits ((Pcub ν).map (algebraMap ℚ ℝ))` takes a short
  argument (pairwise coprime linear factors divide; compare degrees; or `splits_iff_card_roots`).
  Estimate 1–2 more lemmas.

**`root_transfer` via `minpoly`: valid.**

- It needs no ordering on K and no embedding of ℚ(x): minpoly ℚ x divides π and G, it splits over ℝ
  because π does, so it has a real root ξ, and then π(ξ) = G(ξ) = 0.
- I wrote the Lean proof (`check_p2a_lean.lean`) and it compiles against the pinned Mathlib. The node
  can be marked **done**.

**Imprecision 4: |w|+1 ≤ k in U_k(δ) ⊆ D_k. Confirmed.**

### 5.2 New issues (fixes needed)

**(a) p2d's T-left cannot be delivered as stated.**

- p2d (§2, T-left and A1a) asks for `∀ i, 5 ≤ i → u i = 0` with no upper bound. Node 60 gives vanishing
  only on `s−j ≤ i < s`.
- Beyond index s−1, `lvec` need not vanish. `b : Vec K` is global, and the letter C acts by
  `mulCv (nodes a)`, so (Cᵀb)_i = c_i b_i ≠ 0 is possible for i ≥ s.
- Fix: either p2d states the bounded form (`i < 11`), or node 60's consumer replaces u by `cut (s−j) u`
  (the existing `cut`/`dot_cut`). I recommend that node 60, or a wrapper `leftcut_block`, output
  `IsG (momR n q) (p−k) (s−j) a u` with `u := cut (s−j) (lvec …)`, and also the pairing identity for
  the uncut vector.
- p2c's T-left (block form `IsG … 6 6 a u`) is unaffected.

**(b) Missing interface lemma `adjA_momR` / `momR_peel`.**

- thm:A Step 2(e) needs: the weight of Aᵀu is J^*((1−t)^n q) = (1−t)^{n+1} q' with deg q' ≤ deg q and
  q' ≠ 0 when q ≠ 0 (checked, n ≤ 4).
- p2a provides only the `Rspace`-level inclusion (node 16). p2d expects it as A0m (`peelPoly`). It
  belongs in p2a's Calc file, next to node 14, because it is the polynomial form of `adjA_catMom`.
  Proposed statement: `adjA (momR n q) = momR (n+1) (peelPoly n q)`, plus the degree bound and
  injectivity.
- `adjC (momR n q) = momR n (X * q)` is already node 14 (`polyMom_X_mul`).

**(c) `irred_iff_span` (node 43) is required, not optional** (see §3). Open question 2 of the blueprint
should be answered "needed".

**(d) Name unification** as in the §3 table.

### 5.3 Minor points

- **§1 table "prop:final".** `not_cat1_9_12` and `stage_bound` are conditional on `Butcher1985`,
  `StatementA` and `StatementB`, as stated. `butcher1985_holds` already discharges the first.
- **Node 21 duplicates existing code.** `dotG_peelB` in `Gen/Pairing.lean` already gives the pairing
  through `peelB` used inside `dot_lactG`. Check it before reproving `dot_peelB`.
- **Size estimate.** About 110 lemmas is plausible. Add about 2 lemmas for `Splits` of `Pcub`, about 3
  for `adjA_momR`, and remove `root_transfer` (done).

## 6. Answers to the brief's items

1. Node statements are true and faithful, and the claims about existing Lean are confirmed (§2).
2. D1–D7 are coherent with each other and with the existing Lean. There are naming and definition
   conflicts with p2b, p2c and p2d; the unified set is proposed in §3.
3. The §3 table is correct. Add the p2c r = 7 row and the (2, ≤4) budget (§4).
4. Imprecisions 1–4 are confirmed. P_ν and its certificate were recomputed, and P_{n+1} is the cubic
   thm:A uses. `root_transfer` via `minpoly` is valid and was proved in Lean (§5.1).
5. lem:red: the blueprint's formulas pass on 18 random reducible tableaux of 6 kinds (§1, §2).
