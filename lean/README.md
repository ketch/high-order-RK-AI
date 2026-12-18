# Lean 4 proofs of stage bounds for explicit Runge–Kutta methods

Three libraries in one Lake project (`lakefile.toml`):

- **`RKShort`** (2026-12-16/17; FINDINGS 269–271): the lower bounds of `writeup/proof/short_proofs.tex`, and the
  exact minima at orders 5 to 10 (see the section on RKShort below).
- **`RKGen`** (2026-12-17; FINDINGS 272-274): the general construction of `realization/nonlinear/PROOF.md`.
  `general_exact : ∀ p ≥ 3, Ngen p ∈ RatStages p` (an explicit rational method of order p, all rooted trees, with
  exactly N(p) stages) and `general_bound_floor` (at most ⌊(2/3)p^{3/2} + 3p⌋ stages), also over every field of
  characteristic 0 (`general_bound_field`); `small_p_ratStages` checks the stored methods for p = 3..12 by certificates.
  `gL_linear_joined` (FINDINGS 274): joining two pipeline systems gives caterpillar order e+e'+2 (the order conditions
  for linear problems) with (1 + Δ(0,e) + τ(0,e)) + (1 + Δ(0,e') + e') stages, about (2/3)p^{3/2}. Notes and checks:
  `notes/gen/`.
- **`RKBound`** (2026-12-04/05): order p >= 9 needs at least p+4 stages, Butcher's 1975 and 1985 bounds, and the real
  13-stage order-9 method of Moenius (described in the rest of this file).

Every theorem uses only the axioms `propext`, `Classical.choice` and `Quot.sound`; there are no `sorry`s.

## RKShort

Plans, blueprints, briefs and independent checks: `notes/short/` (`PLAN.md`, `ATTAIN_PLAN.md`, `STATE.md`,
`CHECK-round1.md` to `CHECK-round5.md`, `CHECK-attain-*.md`). Examples showing that the definitions are not vacuous:
`RKShort_Examples/`.

- **Lower bounds** (for generalized tableaux and for explicit methods that satisfy the caterpillar conditions, hence
  for every explicit method of order p; over any field of characteristic 0 unless stated):
  - `classical_stages_567`: orders 5, 6, 7 need 6, 7, 9 stages; `classical_count_even`, `classical_count_odd`:
    3p <= 2s + 4 (p even), 3(p-1) <= 2s (p odd), p >= 4;
  - `classical_eight`, `classical_nine`: orders 8 and 9 need 11 and 13 stages; `classical_ten`: order 10 needs 15 over
    the reals (14 over any field of characteristic 0);
  - `classical_general`: at least ceil(3p/2) stages for p >= 11; `classical_higher_even`, `classical_higher_odd`:
    at least 5q-11 for p = 2q >= 12 and 5q-8 for p = 2q+1 >= 11.
- **Exact minima at orders 5 to 10** (`RKShort/Attain/`): `least5` ... `least10` prove
  `IsLeast (RealStages p) n` for (p, n) = (5,6), (6,7), (7,9), (8,11), (9,13), (10,15), where `RealStages p` is the set
  of stage numbers of real explicit methods satisfying every rooted-tree order condition through order p. The methods
  are a member of Lawson's 1966 family (order 5), Butcher 1964 (order 6), F4 of rk79-structure (order 7),
  Cooper–Verner (order 8), Moenius (order 9) and Stepanov (order 10); their order is checked by a span-closure
  certificate in the kernel (`decide +kernel`) with one soundness theorem, `check_sound`.
- **Superlinear growth** (`RKShort/Superlinear/`, FINDINGS 278): `sl_classical_stages`: an explicit method of order p
  (all rooted trees) has at least (2/3)(q-3)^{3/2} - q/2 stages, q = floor(p/2) >= 3, over every field of characteristic
  0; `sl_classical_superlinear`: for every C, every method of large enough order has more than C p stages. Notes and
  checks: `notes/superlinear/`.
- **DIRK methods** (`RKShort/Dirk/`, FINDINGS 279; not imported by `RKShort.lean` yet): `dirk_low_odd`, `dirk_low_even`,
  `dirk_low_small` (thm:low of `writeup/proof/dirk_bounds.tex`) are proved; `dirk_main_even/odd` (5q-15 / 5q-12) still
  rest on four open lemmas (`notes/dirk/blueprint.md`, Status). Build: `lake build RKShort.Dirk.Example`.
- **Work in progress:** `RKShort/Growth/` (6q-21 / 6q-18+(q mod 2) from growth10 Theorem 1; 8 open lemmas;
  `notes/growth/blueprint.md`, Section 12).
- **Exact minimum at order 11** (library `RKZhang11`, FINDINGS 277): `RKShort.Attain.least11 : IsLeast (RealStages 11) 17`.
  The 17-stage method is D. K. Zhang's (`erk_order_eleven_attained`, github.com/dzhang314/RKResearch, commit d325941d,
  `ai-generated/palomar/erk11`, Apache-2.0), required in `lakefile.toml` pinned to that commit; `RKZhang11/Bridge.lean`
  carries his order conditions to `RK.MHasOrder`. Build: `lake build RKZhang11` (about 8 minutes on 8 cores the first
  time). Check: `notes/short/CHECK-att11.md`.
- **Build:** `lake build RKShort` (includes orders 5 to 8 and 10). The order-9 part depends on `RKBound.Witness`, which
  takes about 55 CPU-minutes to build, and is built separately: `lake build RKShort.Attain.Main9`.

The rest of this file describes `RKBound`.

## Build

Lean `v4.36.0`, Mathlib tag `v4.36.0` (commit `fc4f59e577feb1a4956671bc04ac18aaaf8cd842`, pinned in
`lake-manifest.json`). The `.lake/packages` directory was created as an APFS clone of
`~/Research/Projects/2026_lean_learning/.lake/packages` (same Mathlib commit, compiled). On another
machine: `lake exe cache get && lake build`.

    ./build.sh          # laptop: LEAN_NUM_THREADS=2, prints only errors/warnings

## Files

All scalar-dependent definitions are over a field `K` (`variable {K : Type*} [Field K]`, with
`[CharZero K]` on the results that divide by integers). Words and trees do not depend on `K`.
Renamed on 2026-12-04: `Sp` → `Cat`, `Sp1` → `Cat1`, `spMom` → `catMom` (and `spMom_succ_div`,
`spMom_sub`, `spMom_zero` → `catMom_…`), `HasOrder.sp1` → `HasOrder.cat1`,
`not_sp1_9_12` → `not_cat1_9_12`. `F`, `F1`, `Butcher1985`, `StatementA`, `StatementB` (and primed
forms) now take the field as an explicit argument, e.g. `F K n p s`, `Butcher1985 K`.

| file | content |
|---|---|
| `RKBound/Defs.lean` | tableaux `Tab K = ℕ → ℕ → K` (only `a i j` with `j < i` used, so explicit by construction), `Vec K`, words, `w c`, `lam w` (w·t = lam w · t^(\|w\|+1)), `IsG m p s a b` (weighted caterpillar system G(ω;p,s) in moment form), `catMom n k = k!/(n+k+1)!`, `Cat` (= Cat_n(p,s), word conditions only), `F K`; variants `IsG1`, `Cat1`, `F1 K` with the order-1 (mass) condition `b^T 1 = m 0` |
| `RKBound/Peel.lean` | `dot_mulA` (b^T A v = (A^T b)^T v on s-1 stages), `peel` (Cat_n(p,s) ⇒ Cat_{n+1}(p-1,s-1)), `peel1`, `peel1_iter`, padding `IsG.pad`, moment identities `catMom_succ_div`, `catMom_sub` |
| `RKBound/Order.lean` | rooted trees (`RTree.node : List RTree → RTree`), order, density γ, elementary weights Φ, `HasOrder a b s p` (b^T Φ(t) = 1/γ(t) for all trees with \|t\| ≤ p); word trees `spine w`; `word_cond_iff`, `mass_iff`; bridge `HasOrder.cat1`: order p ⇒ Cat1 0 p s |
| `RKBound/Main.lean` | hypotheses `Butcher1985 K`, `StatementA K`, `StatementB K` (and weaker primed forms); `two_ends` (Butcher's Lemma 6 in caterpillar form); `not_cat1_9_12`; **`stage_bound`**, `stage_bound1`, `no_order9_12stages` |

Caterpillar order, the finite-matrix interface and the ℝ/ℂ examples:

| file | content |
|---|---|
| `RKBound/Caterpillar.lean` | `wvec_zero` (every word vector vanishes at stage 0); `addRoot`, `twoVertex`; `RTree.IsCat` (rooted caterpillar, linear_spine.tex Def. `def:spine`); `RTree.IsCat.exists_word` (every rooted caterpillar ≠ τ has the order, density and weights of some `spine w`); `CaterpillarOrder`; `HasOrder.caterpillarOrder`, `CaterpillarOrder.cat`, `CaterpillarOrder.cat1`, `Cat1.caterpillarOrder`, `caterpillarOrder_iff_cat1` |
| `RKBound/Matrix.lean` | `Matrix (Fin s) (Fin s) K` presentation: `StrictLower`, `toTab`/`toVec`, `ofTab`/`ofVec`, `mNodes` (row sums), `mWvec`, `mEw`, `MCat`, `MCat1`, `MHasOrder`, `MCaterpillarOrder`; agreement lemmas `mWvec_eq`, `mEw_eq'`, `dotProduct_eq_dot`, `dot_eq_dotProduct`, `mWvec_ofTab`; transfer `mCat_iff`, `mCat1_iff`, `mCat_ofTab_iff`, `mCat1_ofTab_iff`, `mHasOrder_iff`, `mCaterpillarOrder_iff`; `stage_bound_matrix` |
| `RKBound/Examples.lean` | `example`s instantiating the principal results at `ℝ` and `ℂ` |
| `RKBound/Gen/Hankel.lean` | (Butcher 1975 WP5) `integral_beta` (∫₀¹ x^k (1-x)^b/b! = catMom b k); Gram matrices `gram K e a b` of beta moments for injective exponents e: positive definite over ℝ, nonzero determinant over ℚ and any char-0 K, trivial kernels (`gram_vecMul_eq_zero`, `gram_mulVec_eq_zero`); Hankel case `hankQ`, `hank_vecMul_injective`, `hank_mulVec_injective` |
| `RKBound/Gen/Rank.lean` | (Butcher 1975 WP6, any field) `rank_dichotomy` and variants (`_rows`, `_lastRows`, `_finset`, `_finset_lastRows`); `staircase` and variants (`_of_sum_eq_zero`, `_linearIndependent`, `_mono`, `_anti`) |
| `RKBound/B85/Ops.lean` | (Butcher 1985) word-combination evaluator: `Op K`, product `⋆`, index layer `vec`, moment layer `mu`/`mom`/`momW`, `Short`, `cat_eval` (Cat n 8 10 gives b^T L c = mom n L for words of length ≤ 6), `leftVec`, `dot_leftVec`, moment identities |
| `RKBound/B85/CaseData.lean` | (Butcher 1985) B-cases A–F, D-cases a–c (`BCase`, `DCase`: `Hyp`, `data`, `exhaustive`, `good`, `zero`), B̄, B̃ (corrected (2.5)), D̄ with `Good`/`GoodBar`/`GoodTil` interfaces and zero patterns; u, ū, ũ (`uu`, `ubar`, `util`) |
| `RKBound/B85/{Table,Rows1,Rows2,Rows3,AuxVec,Case0,Case1to5,Case6to11,Case12to16,Main}.lean` | **Butcher (1985), fully proved:** `B85.not_cat_8_10 : ¬ Cat n 8 10 a b` for every n over any field of characteristic 0, and `butcher1985_holds : Butcher1985 K`. Table 2.1 rows 1–28 (Rows*), auxiliary vectors of cases 10, 12, 16 (AuxVec), cases 0–16 (Case*), case tree (Main). See `notes/butcher1985_blueprint.md`, `notes/b85_interfaces.md` |
| `RKBound/Release.lean` | **First release (cor:bounds of linear_spine.tex):** `caterpillar_stage_barriers : CaterpillarOrder a b s p → (∀ n, u n ≤ p → p + n < s) ∧ (8 ≤ p → p + 3 ≤ s)`, with `hasOrder_stage_barriers`, matrix versions, the weighted 1985 bound `cat_stage_bound_85_weighted`, and examples (orders 5–8 need ≥ 6, 7, 9, 11 stages) |
| `RKBound/Witness.lean`, `RKBound/Witness/*` | **Real 13-stage order-9 witness** (Moenius 2026 coefficients): `RK.Witness.moenius13_order9 : ∃ a b, HasOrder a b 13 9` over ℝ, matrix version, and `smin_nine : StatementA ℝ → StatementB ℝ → IsLeast {s | ∃ a b, HasOrder a b s 9} 13`. Hand-written soundness layer (Defs, Arith, Tableau, Cover, RealPoint, Main) plus 1186 generated `decide +kernel` certificate checks (`Check/`, `CertOK.lean`). Not imported by `RKBound.lean`: build with `lake build RKBound.Witness`, which also gives `smin_nine_unconditional` (`Witness/Final.lean`) (about 54 CPU-minutes, 2–3 GB per process). The data files `Witness/Data/` (14 MB) are not committed; regenerate them byte-identically with `python3 lean/scripts/wit_gen.py lean/RKBound/Witness` from the repository root. |
| `RKBound/Gen/Defs.lean` … `Gen/Butcher1975.lean` | **Butcher (1975), fully proved:** `butcher1975 : Cat 0 p s a b → u n ≤ p → p + n < s` over any field of characteristic 0 (u 0 = 5, u (n+1) = (4 u n + 2n + 3)/3), with `butcher1975_cat` (CaterpillarOrder), `butcher1975_hasOrder`, `butcher1975_matrix`, `butcher1975_matrix_hasOrder`. Generalized schemes `GOrd` (Defs), word calculus (Basic), Butcher's reductions (Reduce), bridge from tableaux (Bridge), Thm 4.2 (Degen), U/V block identities (Pairing), pivots (Pivot), Thm 4.3 (Thm43). See `notes/butcher1975_blueprint.md` and `notes/gen_interfaces.md` |

## Main theorem (proved, no hypotheses)

```lean
theorem RK.stage_bound_unconditional {K : Type*} [Field K] [CharZero K]
    (a : Tab K) (b : Vec K) (s p : ℕ) (hp : 9 ≤ p) (hord : HasOrder a b s p) : p + 4 ≤ s

theorem RK.Witness.smin_nine_unconditional :
    IsLeast {s | ∃ (a : Tab ℝ) (b : Vec ℝ), HasOrder a b s 9} 13
```

The proof uses only the caterpillar (word) conditions, so `RKBound/Final.lean` also exports the
stronger forms that proof.tex proves:

```lean
theorem RK.not_cat_9_12_unconditional (n : ℕ) (a : Tab K) (b : Vec K) : ¬ Cat n 9 12 a b
theorem RK.stage_bound_cat_unconditional {n p s : ℕ} {a : Tab K} {b : Vec K}
    (h : Cat n p s a b) (hp : 9 ≤ p) : p + 4 ≤ s
theorem RK.stage_bound_caterpillar_unconditional (a : Tab K) (b : Vec K) (s p : ℕ) (hp : 9 ≤ p)
    (hord : CaterpillarOrder a b s p) : p + 4 ≤ s
```

`Cat n p s` contains the word conditions only (no condition on `∑ b_i`); `CaterpillarOrder` asks
for the order conditions of rooted caterpillars only. Matrix forms:
`stage_bound_matrix_caterpillar_unconditional` (`MCaterpillarOrder`) and
`stage_bound_matrix_cat_unconditional` (`MCat`).

`RKBound/Final.lean` (also `stage_bound_matrix_unconditional`, `no_order9_12stages_unconditional`)
and `RKBound/Witness/Final.lean`. They apply `RK.stage_bound` (`RKBound/Main.lean`, which takes the
three statements below as hypotheses) to the three theorems that prove them:

* `Butcher1985 K : Prop := ∀ n (a : Tab K) b, ¬ Cat n 8 10 a b`: `RK.B85.butcher1985_holds`
  (`RKBound/B85/`).
* `StatementA K : Prop := ∀ m, F K m 8 11`: `RK.ThmA.statementA_holds` (Theorem A of
  `writeup/proof/proof.tex`; `RKBound/P2/ThmA/`, with the System A certificates).
* `StatementB K : Prop := ∀ n, F K n 9 12`: `RK.statementB_holds` (Theorem B; `RKBound/P2/ThmB/`).

Phase II (`RKBound/P2/`) follows proof.tex with one simplification (E5 in
`notes/p2b_blocks_tails_blueprint_check.md` §3.3: the hypotheses of lem:T4(e) and lem:T5(c) are
contradictory, so lem:66 is not needed). Blueprints and checks: `notes/p2{a..f}_*`; statement
corrections found during the proofs: `notes/phase2_interface_fixes.md` items 20–21.

`#print axioms` of all five theorems above: `[propext, Classical.choice, Quot.sound]`. There are
**no `sorry`s** in the project. Full build (`lake build RKBound RKBound.Witness`) checked on the
workstation 2026-12-05; `RKBound.Witness` alone takes about 54 CPU-minutes.

## Not yet done (manager's checklist)

* Non-vacuity checks (RK4 ∈ Cat1 0 4 4; a point of Cat1 1 3 3 with c ≠ 1, showing `F1 K 1 3 3` is false;
  a rational order-6 tableau checked with `HasOrder`).
* Blueprint (`lean/blueprint/`) and the simplification list: not written (paused).
