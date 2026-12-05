# Lean formalization: supervisor state (2026-12-04)

Read this first after a context reset. The supervisor session runs `FORMALIZATION_PLAN.md` with
subagents. The manager session is suspended (user, 2026-12-04): the supervisor reports only to the
user, may use all workstation cores, and commits work after it has been checked.

## Done (all committed, no `sorry`, `#print axioms` = propext, Classical.choice, Quot.sound)

| result | file | commit |
|---|---|---|
| Foundations over any field of characteristic 0; `Sp`→`Cat`; `CaterpillarOrder`; matrix interface | `RKBound/{Defs,Peel,Order,Main,Caterpillar,Matrix,Examples}.lean` | 334641a |
| Beta-moment Gram matrices nonsingular (also for Phase II); rank dichotomy, staircase | `RKBound/Gen/{Hankel,Rank}.lean` | e585e24 |
| **Butcher (1975), Theorem 1.1**: `butcher1975 : Cat 0 p s a b → u n ≤ p → p + n < s` | `RKBound/Gen/*.lean` | ff4a222, 19a049e |
| **Butcher (1985)**: `B85.not_cat_8_10 : ¬ Cat n 8 10 a b`; `butcher1985_holds : Butcher1985 K` | `RKBound/B85/*.lean` (not `Proto.lean`) | 4293576 |
| **First release (I.2, I.4)**: `caterpillar_stage_barriers` (cor:bounds of linear_spine.tex), `HasOrder` and matrix versions, examples 6, 7, 9, 11 stages at orders 5–8 | `RKBound/Release.lean` | 4293576 |

Blueprints (checked independently): `notes/butcher1975_blueprint.md` (repairs two errors in the
paper), `notes/butcher1985_blueprint.md` (corrects misprinted rows 13, 16, 18, 20 and (6.10));
interface notes `notes/gen_interfaces.md`, `notes/b85_interfaces.md`. A LaTeX restatement of the
1975 paper is in `notes/butcher1975_restated.tex` (local only, gitignored; do not commit).

## Next: Phase II (`writeup/proof/proof.tex`, `thm:main`)

Started 2026-12-04 (after compaction). Plan text updated to the revised proof.tex. Six blueprint
agents launched (shared brief `notes/phase2_brief.md`): parts a (tools §2–5.3), b (blocks/tails
§5.4–5.6), c (thm:B), d (thm:A Steps 1–3), e (thm:A Steps 4–5 + Appendix, certificate prototype,
workstation CPUs 16-31), f (real witness, CPUs 32-39); outputs `notes/p2{a..f}_*_blueprint.md`.
Status (2026-12-04 evening): parts a, c, d, f checked and committed (f738071, faf6715, 4844894, 905f976);
proof.tex fixes 5d80fc1, 905f976. Part e and b checks running. Witness stub agent (part f) launched,
workstation copy ~/rk_lean_wstub, CPUs 32-47. Interface fixes for the main stub agent:
`notes/phase2_interface_fixes.md`.
Part e committed (c7549ca). **Witness done** (31b09ce): `RK.Witness.moenius13_order9`, `smin_nine`
(still assumes StatementA/B), axioms standard; built copy ~/rk_lean_wstub on the workstation.
Part b committed (be0aa32); interface items 13-19 added; **E5 adopted for Lean** (T4(e), T5(c) vacuous; no lem:66 / Six.lean; (R4) removed from SystemA); proof.tex E1, E2 fixed (9aa8631), E5 left to the user. 2026-12-05: stub stage 1 launched (brief `notes/phase2_stub_brief.md`): S-a (part a, CPUs 0-7, ~/rk_lean_stub_a) and S-e (part e + SystemA, CPUs 8-15, ~/rk_lean_stub_e). Then S-b; then S-c, S-d; then assembly; proof agents can start on part a files once S-a is done. Remaining in the plan: emptiness of Cat_n(9,12), i.e. discharge `StatementA` and
`StatementB` in `RKBound/Main.lean` (then `stage_bound` is unconditional), and the real 13-stage
order-9 witness. The manager noted (2026-12-04) that Phase II must follow the **revised**
proof.tex (commits d12fa77, 6dcd1f5): Gaussian quadrature for the two sparse families, univariate
resultants and a gcd for the geometric family (Appendix A; check script
`writeup/proof/check_proof.py`); the weight exponent in Thm A is n (was m); Step 2(e) and (R4) use
positivity in a real embedding of Q(x). The plan's Phase II text predates this and should be
updated before work starts. Suggested first step: a blueprint agent for proof.tex + an independent
checker, as for 1975/1985.

## How the work was organized (worked well)

1. Blueprint agent (reads paper/manuscript, writes `notes/*_blueprint.md` + sympy scripts), then
   an independent checker agent with its own computations.
2. One "stub" agent writes all definitions and exact theorem statements with `sorry`, split into
   files of 5–25 lemmas, and proves the top-level assembly from the stubs (tests interfaces).
   Snapshot the stubs as a baseline.
3. Parallel proof agents, one per file, each editing only its file, helper names with a per-file
   prefix (same-named private helpers in different files break the integrated build), never
   changing statements; they report false statements instead.
4. Integrated check by the supervisor: compare all statements against the baseline (script in the
   transcript: regex over `theorem|lemma|def` headers), full build, `#print axioms` of the top
   results, then commit.

## Workstation (`ssh -o BatchMode=yes <user>@<workstation>`)

- Built base copy: `~/rk_lean_formal`. Make per-agent copies with
  `~/mk_lean_copy.sh ~/rk_lean_formal ~/rk_lean_<task>` (hard-links Mathlib; never rebuild
  packages there). Delete copies when done.
- Lean needs `ulimit -v 134217728` (32 GB fails with "failed to create thread").
- Launch with `nohup setsid ... &`, record PIDs, stop only by PID; `taskset` to CPUs 0-63, 4 cores
  per agent; `~/rk_lean_ext` belongs to another session.
- Laptop: at most one light Lean process; heavy builds on the workstation.

### Status 2026-12-05 (morning)
- Stubs committed: part e (bbdf2cf), part a (996e7c3, 13 files, 70 sorry). Part e certificates proved (0320ca3).
- Running: S-b stub (CPUs 8-15, ~/rk_lean_stub_b from ~/rk_lean_stub_a); part e proof agents peG (Bridge+Geo, 16-23), peS (Sparse, 24-31);
  part a proof agents paM (CalcJ/Moments/Hankel, 0-3), paR (Rk/Reductions, 4-7), paL (Right/Left, 32-35), paI (Irred, 36-39),
  paX (Red/RightCut, 40-43), paW (Weight, 44-47), paC (LeftCut, 48-51). Proof brief: `notes/phase2_proof_brief.md`.
- After S-b: S-c and S-d stubs, then the assembly of StatementA/B; part b proof agents.
- Integrated check per file: statement diff against the baseline script of that part (run from repo root), no sorry, build, axioms.
- 2026-12-05: **Part a complete** (no sorry; `[CharZero K]` added to lemW/Wdim family, 4cd5f2b). **Part e complete**: integrated build from HEAD a932f0b, `RK.ThmA.systemA_false` axioms standard (3:25 wall, 11.4 GB). Part b stubs 4a01068; TailSetup proved (4487d94). Running: S-c (CPUs 0-3), S-d (4-7), pbD Diag (8-11), pbT Tail4/5 (28-31).
- 2026-12-05: **Part b complete** (dd83a1d, incl. the E5 branches proved in Lean). **Thm B done**: `RK.statementB_holds : StatementB K` for every `[Field K] [CharZero K]`, axioms standard (integrated build from HEAD). Part c committed f921d76. Remaining: part d (S-d stub running, CPUs 4-7), then `statementA_holds`, then make `stage_bound` and `smin_nine` unconditional and import P2 in RKBound.lean.
- 2026-12-05: **Phase II complete.** Part d proved (3d5a28b; `overlap`/`c5_eq_c6` gained `u 6 = 1`, item 21).
  `RKBound/Final.lean`: `stage_bound_unconditional`, matrix and 12-stage versions; `RKBound/Witness/Final.lean`:
  `smin_nine_unconditional`. Full build `lake build RKBound RKBound.Witness` from HEAD + these files on the
  workstation (~/rk_lean_final): success; all axioms [propext, Classical.choice, Quot.sound]; no sorry.
  Open for the user: whether to adopt E5 in proof.tex; proof.tex items 20-21 are Lean-only (stub errors, not proof.tex errors).
