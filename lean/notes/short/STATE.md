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
