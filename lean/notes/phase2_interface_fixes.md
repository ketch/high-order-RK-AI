# Phase II: interface fixes for the stub agent (collected from the blueprint checks)

Source: `p2a_tools_blueprint_check.md`, `p2d_thmA_steps123_blueprint_check.md`, `p2c_thmB_blueprint_check.md`.
The stub agent must resolve all of these when it fixes definitions and statements.

1. **Names (one set for all parts).** `polyJ` (not `Jp`), `pair`, `Lmom` (linear map), `momR` (not
   `polyMom`), `rcomb`/`rpoly` with `y : Word → K`, `IsRight` (not `HasRight`), `IsLeft`/`lvec`/`lmom`,
   `Wt` with a `Wt_iff` lemma to p2a's `InW`, `Irred.mono`. Polynomials are Mathlib `K[X]`; weights stay
   moment sequences `ℕ → K` as in `IsG`.
2. **`Irred`:** dual form in p2a, span form in p2c/p2d; `irred_iff_span` is required.
3. **Support statements are bounded.** Vectors are defined on all of ℕ; never state `∀ i, j ≤ i → u i = 0`
   without an upper bound s−1 (p2d's T-left/A1a as written cannot be delivered), or use `cut`.
   Same for right combinations (`rcomb a y k i` may be nonzero for i ≥ s) and lem:T5's support.
4. **Missing lemma** `momR_peel` (= p2d's `peelPoly`, A0m): J^*((1−t)^n q) = (1−t)^{n+1} q' with
   deg q' ≤ deg q, q' ≠ 0 if q ≠ 0. Put it in the Calc file.
5. **Instantiation table additions:** lem:rightcut at r = 7 (thm:B, p2c's simplification); the budget
   left length 2 + right length ≤ 4 at p = 8 (thm:A Steps 2(d), 3).
6. **lem:irr(a)** must export the strict-increase (strong) form; lem:peel the general γ identity.
7. **Tail lemmas T4/T5** in polynomial form H_j = `Lmom (n+j) h`, with the eq:pair bridge inside;
   T4(b) returns orthogonality for i < 3.
8. **prop:supp + lem:hforms at r = 5** as one disjunction keeping the moment information (p2d's H1–H5),
   or both lemmas plus that corollary.
9. **cor:leftcut hypothesis:** b_s ≠ 0 and c_s ≠ 1 (derive δ_s ≠ 0 inside).
10. **Real-root transfer:** `root_transfer` via `minpoly` (proof in `scripts/check_p2a_lean.lean`);
    add ~2 lemmas from three IVT roots to `Splits` of P_ν over ℝ. p2d's resultant certificates for
    Step 2(e) avoid it there; decide per use.
11. Normalization: r = q·(1−t)^n/n! (p2c) vs (1−t)^n q (proof.tex) differ by n!; pick one.
12. **Witness (part f):** the production certificate generator must tie each table density to `gamma`:
    define the density of each `atvD k` entry as `k * fvg_{k−1,j}` (or check it in T1); in the prototype
    the densities in T2/T4 are Python literals, which the coverage proof cannot connect to `gamma`.
    Also run the missing T0 and T2 (n ≤ 6) checks.

## From the part b check (`p2b_blocks_tails_blueprint_check.md`, §1.3 and §3.3), 2026-12-05

13. **T4/T5 wrappers in the callers' form** (`T4_poly`, `T5_poly`): hypotheses `Cat n p s a b`,
    `b (s-1) ≠ 0`, `nodes a (s-1) ≠ 1`, `IsRight a k' v h`, `∀ i < e, v i = 0`; `H j := Lmom (n+j) h`;
    δ_s ≠ 0 derived inside (part a's `defect` last entry); bridge `Lmom n (polyJ^[j] h) = Lmom (n+j) h`.
    Replace p2b's `y : Word →₀ K`, `rvec`, `rpoly y` by `IsRight`/`rcomb`/`rpoly` (item 1).
14. **T4(b) orthogonality** (owner: part b files): `∀ i < 3, Lmom n (X^i * (X - C c_e) * h) = 0`, from
    `(1-c)H_j - (n+j+1)H_{j+1} = Lmom (n+j) ((X - C c) * h)` and
    `Lmom n ((1-X)^j * g) = (n+j)!/n! · Lmom (n+j) g`.
15. **Weights as polynomials:** state W4–W7 with `momR ν q`, `q : K[X]`, `natDegree ≤ d`, `q ≠ 0`
    (or add the bridge to `momP ν d q.coeff`). W4's conclusion becomes `q = 0`.
16. **Merged prop:supp + lem:hforms at r = 5** (item 8): one corollary returning H1–H5 (case split in the
    check, §1.3 item 16).
17. **W7 geometric case** in the form `m j = m 1 * x^(j-1)` (1 ≤ j ≤ 4), returning x.
18. **Names:** p2b `Wt`/`mom` = `InW` (via `Wt_iff`); I3 = `Wdim_inj` (covers r = 2, settles E1);
    `deltaVec` = `defect`; `Jop`/`Lpoly`/`polyAct` = `polyJ`/`Lmom`/`wpoly`; `rvec` = `rcomb`.
19. **E5 adopted for Lean (supervisor's decision, 2026-12-05).** The hypotheses of lem:T4(e)
    (H3 = 0, a_{s,s-1} = 0, H2 ≠ 0) and lem:T5(c) are contradictory (check §3.3: c = 1 on the tail and
    a_{s,s-1} = 0 give b^TACv = b^TAv, and eq:pairC gives (n+2)H2 = 0; similarly (n+3)H3 = 0 for T5).
    So state **T4(d′): H3 = 0 → H2 = 0** and **T5(b′): H4 = 0 → H3 = 0**, with no condition on
    a_{s,s-1}. Consequences: Thm A Step 1 has two cases (H4 ≠ 0: contradiction; H4 = 0: H3 = 0), no
    third bullet (drop part d's A1e); Step 3 (R4) disappears and (R3) becomes "G3 = 0 ⇒ G2 = G3 = 0".
    lem:66 is then unused by Thm A: **do not create `P2/Six.lean`**, nor `rank_66b`/S1/S2. Thm B Step 4
    uses T5(b′) (its a_{12,11} ≠ 0 hypothesis is no longer needed). proof.tex is unchanged for now (the
    user decides whether to adopt E5 there).

## Statement corrections found by proof agents (2026-12-05)

20. Part a `lemW`, `Wdim_inj`, `Wdim_inj_self`, `Wdim` (and `rightcut_dim/_exists/_A/_B`) need
    `[CharZero K]`: false in characteristic 2 (`scripts/paW_charp_counterexample.lean`). Fixed in 62b3f07.
21. Part d `D2.overlap` lacked `(hu6 : u 6 = 1)`: false with u = 0, q = 0
    (`D2.d2_overlap_counterexample`, over ℚ). Fixed in Step2.lean; `D2e.c5_eq_c6` gains the same
    hypothesis, and `thmA_reduction` passes `hu6` (from `step2b`) to both.
