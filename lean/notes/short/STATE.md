# Supervisor state: formalization of short_proofs.tex (RKShort)

Read this first after a context reset, then `PLAN.md` and `COMMON.md` in this folder.

## Setup (2026-12-16)

* Library `RKShort` added to `lean/lakefile.toml`; root `lean/RKShort.lean`; shared frozen definitions
  `lean/RKShort/Poly.lean`.
* Workstation: base copy `~/rk_short_base` (from the built `~/rk_lean_final`, synced to the current
  `lean/` tree, `lake build RKShort` OK). Per-agent copies made with `~/mk_lean_copy.sh`:
  `~/rk_short_alg`, `~/rk_short_base2`, `~/rk_short_chk`. Delete them when round 1 is finished.
* A fresh Lean process on the workstation may need several minutes to read Mathlib from disk when
  the page cache is cold (seen: 583 s for a one-line file); later processes are fast.
* Commit rule: the project CLAUDE.md names the realization supervisor as the committing session.
  This session does not commit; it reports verified files to the session that started it.

## Round 1

* Part alg (items 1-3 of PLAN.md): brief `brief_alg.md`.
* Part base (items 4-7 + bridge): brief `brief_base.md`.
* Supervisor check of the closing algebra (sympy, scratch): the polynomial systems of
  order 8 (both cubics orthogonal), order 9 case a76 = 0 and case c6 = c7 each have Gröbner basis [1]
  over Q, so the three Lean statements of part alg are true over every field of characteristic 0 [X];
  π3 ⟂ ℙ2 and π4 ⟂ ℙ3 for t(1-t), and res(π3, π4) = 1/29042496 ≠ 0 [X].

## Status

(updated as the round proceeds)

* 2026-12-16: both skeletons compiled and their statements were accepted by the supervisor
  (alg: `DifferentiationStatement`, `Order8ClosingStatement`, `QuarticFactStatement`,
  `Order9CaseA76Statement`, `Order9CaseC67Statement`, Orth toolkit, `ang_eq_integral`;
  base: `Defs.lean` frozen; Normalize, Residual, Cut, Bridge). Proof phase running for both;
  independent checker (brief `brief_check1.md`) running in parallel on the frozen statements.
* 2026-12-16: **round 1 complete and verified by the supervisor.** Fresh copy `~/rk_short_main`
  (md5 of every `RKShort` file equal to the local tree): `lake build RKShort` EXIT=0; no `sorry`,
  `axiom`, `native_decide`, `implemented_by`, `unsafe`, `set_option`; `#print axioms` of all 97
  theorems of the library gives a subset of [propext, Classical.choice, Quot.sound];
  `RKShort_Examples/Round1.lean` (checker's non-vacuity example) builds, standard axioms.
  Independent check `CHECK-round1.md`: no statement problems. About 1,500 Lean lines.
  Not committed (see the commit rule above). Workstation copies `~/rk_short_alg`, `~/rk_short_base2`,
  `~/rk_short_chk` deleted; `~/rk_short_base` (base) and `~/rk_short_main` (built round 1) kept for
  round 2.
* Next (proposed round 2): items 8–11 of PLAN.md (eq:pair and lem:sep; lem:min,
  cor:common-eigenvectors, eq:second-stage; lem:growth, lem:end; order-5 bound and thm:count),
  ending in the first stage bounds of the new framework, stated for `RK.MCaterpillarOrder` via
  `hasOrder_classicalTab_iff`. Item 12 (triangular-C remark) and 13 (lem:reflection) can run in
  parallel.

## Round 2 (items 8–11)

* Briefs `brief_pair.md`, `brief_min.md`, `brief_cnt.md`; blueprints `{pair,min,cnt}_blueprint.md`.
  Skeleton statements of all three parts reviewed against the TeX and accepted by the supervisor.
* 2026-12-16: the workstation was unreachable for several hours; agents drafted offline.
* 2026-12-16: parts pair (Pair, Sep) and min (Delete, Minimal) finished. Supervisor check in
  `~/rk_short_main` with these modules added to the root: md5 equal to the local tree,
  `lake build RKShort` EXIT=0, no forbidden constructs, `#print axioms` (via `collectAxioms` over every
  theorem of the `RKShort` modules, 380 including helpers) standard only; `Round1.lean` builds.
  Part cnt (Growth, End, Count) in its proof phase; independent checker (`brief_check2.md`) running.
* 2026-12-16: part cnt finished. Supervisor check in `~/rk_short_main` with all seven round-2 modules
  in the root: md5 equal to the local tree, `lake build RKShort` EXIT=0, no forbidden constructs,
  `collectAxioms` over every theorem of the `RKShort` modules (467) standard only. Public statements of
  cnt equal to the accepted skeleton. Round 2 adds about 2,400 Lean lines. Workstation copies of
  pair, min, cnt deleted; `~/rk_short_base`, `~/rk_short_main`, `~/rk_short_chk2` kept.
  TeX remarks from the agents (no errors): TeX 454–456 needs neither characteristic 0 nor the order
  conditions; 407–411 also uses c₂η₂ = 0 and c₁ = 0; n ≥ 2 is not shown in the TeX (`two_le`);
  483 follows from the definition directly; 497 needs z_i = b_i(1 − c_i) to get 1 − c_i ≠ 0.
* 2026-12-16: **round 2 complete.** Independent check `CHECK-round2.md`: no statement problems
  (remarks: the `q` argument of `count_*` is redundant; `order5` is proved through `count_odd`, not
  the TeX's route; `cnt_F_mono`/`cnt_Fhat_mono` duplicate `pair_F_mono`/`pair_Fhat_mono`).
  Non-vacuity example `RKShort_Examples/Round2.lean` (Butcher's 6-stage order-5 method over ℚ: order 5,
  not 6, minimal, D(1), bounds attained) rebuilt by the supervisor, standard axioms. Checker copy
  deleted; `~/rk_short_base` and `~/rk_short_main` (built through round 2) kept.
* Round 2 committed as 9d8d7492.

## Round 3 (items 12–15, started 2026-12-16)

* Cleanups from `CHECK-round2.md`: R4 done (Growth uses `pair_F_mono`/`pair_Fhat_mono`; the
  duplicates are removed); R3 done (docstring of `IsMinimal.order5` names its proof route); R2 kept
  (the `q` in `count_*` names `p/2` as the TeX's `q` does; removing it would change frozen statements
  for no gain).
* Shared definitions `RKShort/Support.lean` (supervisor, frozen): `SupportedOn v a b` (TeX stages
  from 1), `restrH` (a row acting on `H`), `Annihilates`. Library builds with it and the cleanups.
* Parts: refl (items 12–13; `brief_refl.md`), pre (item 14; `brief_pre.md`), open (item 15;
  `brief_open.md`, builds on pre's statements). Skeleton phase running.
* 2026-12-16: all skeleton statements reviewed against the TeX and accepted (pre: bounds on `r`
  dropped where not needed, `prefix_next` split; open: the corollaries take `ξ = c₄`, which is the ξ
  of lem:opening; `five_stage_orth` drops `v ∈ Ê_k`, implied by its other hypotheses).
* 2026-12-16: all three parts proved. Supervisor: `cor_g`'s unused TeX hypothesis `x ∈ E₃` renamed
  `_hx` (kept as a literal transcription; docstring says why). Check in `~/rk_short_main` with the
  five round-3 modules in the root: md5 equal to the local tree, `lake build RKShort` EXIT=0 with no
  warnings, no forbidden constructs, `collectAxioms` over every theorem of the `RKShort` modules (739)
  standard only; `Round1.lean`, `Round2.lean` build with standard axioms. Round 3 adds about 2,350
  Lean lines. Workstation copies of refl, pre, open deleted. Independent checker
  (`brief_check3.md`) running.
* 2026-12-16: **round 3 complete.** Independent check `CHECK-round3.md`: no statement problems, no
  TeX gaps (remarks: under minimality `dim F_4 = 3` alone implies `hdim` of lem:opening;
  `open_step1` needs only `6 ≤ p`). Its non-vacuity example `RKShort_Examples/Round3.lean` (reflection
  of RK4; prefix; triangular remark; ξ of `opening` passed to `five_stage_orth`) rebuilt by the
  supervisor against the final library, standard axioms. The checker also checked numerically that
  the conclusions of lem:opening hold at the reflected ends of the Khashin (9,13) and Stepanov
  (10,15) methods, where its hypotheses hold [N]. Checker copy deleted.
* Round 3 committed as 5b9c5859.

## Round 4 (items 16–18, started 2026-12-16)

* Parts: eight (thm:eight and `EndOpening.lean`, lem:opening/cor:g at the last stages via reflection;
  `brief_eight.md`), six (lem:six, cor:surplus, eq:fourteen; `brief_six.md`), ninea (thm:nine Steps
  1–3 to the case split; `brief_ninea.md`), nineb (the two cases, thm:nine and corollaries;
  `brief_nineb.md`). ninea and nineb build on the statements of eight and six (stand-ins until those
  skeletons are accepted). Skeleton phase running.
* 2026-12-16: all skeleton statements reviewed against the TeX and accepted (six: added
  `fourteen_count`, eq:fourteen in the TeX's form; eight: `end_row_poly` drops `v ∈ Ê₃`, implied;
  ninea: `structure NineSetup` with the data of Steps 2–3; nineb: half lemmas take `v` directly,
  `nine_orth_*` take the case explicitly since the reflection must be in the same case). Root imports
  the six round-4 modules. Part six proved. Independent checker (`brief_check4.md`) running.
* 2026-12-16: all four parts proved (thm:eight; lem:six, cor:surplus, eq:fourteen; thm:nine over any
  field of characteristic 0, with eq:square). Supervisor check in `~/rk_short_main`: md5 equal to the
  local tree, `lake build RKShort` EXIT=0 with no warnings, no forbidden constructs (grep hits only the
  word "admit(s)" in prose), `collectAxioms` over every theorem of the `RKShort` modules (904)
  standard only; `Round1–3.lean` build with standard axioms. Workstation copies of the four parts
  deleted.
* 2026-12-16: **round 4 complete.** About 1,430 Lean lines. Independent check `CHECK-round4.md`: no
  statement problems, no TeX gaps (remarks: `finrank_refl_F` needs `CharZero`, `finrank_refl_E` does
  not; `NineSetup` writes the support ranges for `n = 12`; `nine_square` is not used by `nine`). Its
  example `RKShort_Examples/Round4.lean` (derives `False` for minimal 10-stage order-8 and 12-stage
  order-9 tableaux from the half lemmas; applies `classical_eight` over ℚ and `classical_nine` over ℂ)
  rebuilt by the supervisor, standard axioms. The checker also checked the indices and formulas of
  `NineSetup` on the 12-stage order-9 tableau over F_{139²} [X] (Lean statements assume
  characteristic 0) and the `end_*` conclusions on Khashin's 13-stage order-9 method [N]. Checker copy
  deleted.
* Round 4 committed as a572c385. Correction pointer added to `CHECK-round4.md` (exact 11-stage
  order-8 and 13-stage order-9 methods are in the repository).

## Round 5 (items 19–20 first, then 21–22; started 2026-12-16)

* Shared definitions `RKShort/Situation.lean` (supervisor, frozen): `structure Sit K n` (the data
  `A d z F p s0` of the three situations of TeX 1151–1168 and the facts (a)–(d), growth, eq:resid as
  fields), `restrFrom`, `relAnn`. Builds.
* Parts: sit (situations (i), (iii) as existence theorems; `brief_sit.md`), sit2 (situation (ii),
  with the change of coordinates; `brief_sit2.md`), two (lem:onestep, lem:two over any `Sit`;
  `brief_two.md`), tz (lem:typezero, thm:general, thm:higher; `brief_tz.md`, builds on the others'
  statements). Skeleton phase running.
* 2026-12-16: all statements reviewed and accepted. Changes: sit2 owns `SitTr.lean` (facts common to
  situations (ii), (iii) for the transposed and reversed data `trA`, `trD`, `trZ`, `trF`, `trRow`;
  avoids duplicate proofs); `exists_sit_noEig` exposes `S.A = T.trA` etc. (part tz needs δ₀ ≠ 0 for
  lem:typezero, part (a) with r = 1); two: `RestrictsIso`, `onestep` without `F_k ≠ 0` and with
  `k ≤ p − 1`. Unused hypotheses kept as transcriptions of the TeX (`hb` in `exists_sit_noEig`,
  `exists_sit_eig`; `hj` in `resid_mem_trF`). Root imports the round-5 modules. Part sit done
  (SitMin, SitNoEig); SitTr proved. Independent checker (`brief_check5.md`) running.
* 2026-12-16: items 21–22 (thm:ten) started in parallel. Shared, frozen `RKShort/TenDefs.lean`
  (supervisor): `tenSigma`, `tenTheta`, `tenN`, `tenE`, `tenM`, `TenGenericStatement` (Step 5),
  `TenExceptionalStatement` (Step 6). Supervisor check (sympy) before freezing: `pi4` is `⊥ ℙ₃`; over
  the 24 orderings of the Lobatto nodes `|(β − α) N − 2E| ≥ 1.6·10⁻⁵` [N]; in the exceptional case the
  orthogonality equations reduce to `m³ (126 m⁶ − 138 m⁴ + 51 m² − 5)` [X], and at the real solutions
  `(β − α)²` (0.647 at m = ±0.389; 1/3 at m = 0) differs from `(2E/N)²` (0.332; 0.49) [N]. Parts: tenA
  (Steps 1–4 over any char-0 field with `E ≠ 0`, thm:ten over ℝ; `brief_tenA.md`), tenG (Step 5;
  `brief_tenG.md`), tenX (Step 6, `N, E > 0`; `brief_tenX.md`).
* 2026-12-16: parts sit, sit2, two, tz, tenX, tenG finished. tenG replaced the Galois argument of
  Step 5 (TeX 1040–1050) by a polynomial certificate (`tenG_cert`, `linear_combination`; generator and
  check `notes/short/tenG_certificate.py`), so Step 5 holds over every field of characteristic 0;
  tenX proved `N, E > 0` by sums of squares instead of the integrand argument (TeX 964–967).
  Supervisor check in `~/rk_short_main` with every round-5 module except `TenSetup`/`Ten` (tenA, in
  progress): md5 sync, `lake build RKShort` EXIT=0 with no warnings, no forbidden constructs,
  `collectAxioms` over every theorem of the `RKShort` modules (1385) standard only. So thm:general and
  thm:higher are proved. `_hb` renamed in `exists_sit_noEig` (unused TeX hypothesis, docstring says so).
* 2026-12-16: part tenA finished (Steps 1–4 over any char-0 field with E ≠ 0; thm:ten over ℝ).
  Supervisor check with all round-5 modules in the root: md5 equal to the local tree, `lake build
  RKShort` EXIT=0 with no warnings, no forbidden constructs, `collectAxioms` over every theorem (1486)
  standard only. All agent workstation copies of round 5 deleted. Independent checker extended to the
  thm:ten files.
* 2026-12-16: **round 5 complete; all 22 items of PLAN.md are formalized.** Independent check
  `CHECK-round5.md` (extended to the thm:ten files): no statement problems, no TeX gaps (remarks: the
  `restrFrom` in `Sit.row_eig` is redundant; `hb` unused in `SitNoEig`, `SitEig`, `TypeZero`, implied by
  `hker` for minimal tableaux via lem:end(a); `A e_n = 0` automatic in `SitEig`; `onestep`, the count in
  `Higher` (`5 ≤ k ≤ p − 4`) and `TenGeneric` (any char-0 field) are stronger than the TeX). Its example
  `RKShort_Examples/Round5.lean` (Euler, Fehlberg's 6-stage order-5 method, Heun; `Sit`s for situations
  (i), (iii)) rebuilt by the supervisor with `Round1–4.lean`, standard axioms. About 5,000 Lean lines
  in round 5. Workstation: only `~/rk_short_base`, `~/rk_short_main` remain.
* Next (proposed): a cleanup round (unused hypotheses and declarations, as in the skill's step 8,
  with a table of which TeX hypotheses could be dropped), a final fresh check of the whole library,
  and, optionally, examples attaining the bounds (Cooper–Verner 11-stage order 8 over Q(√21), Moenius's
  13-stage order 9).
