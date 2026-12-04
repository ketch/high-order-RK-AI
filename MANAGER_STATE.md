# Manager state snapshot (2026-12-04 evening, before compacting)

Read first after compaction, together with `CLAUDE.md` (project), `~/.claude/CLAUDE.md` (global), `FINDINGS.md`
(items 1-30), `FUTURE_TASKS.md`, `stage_bounds.md`. History: `git log`. Notation (p,s) = (order, stages).

## Roles and rules
- Manager: session "Runge-Kutta stage bounds" (`local_7eab18f6-4d42-4760-b812-839841b3ef1b`). Only the manager
  commits; stage files explicitly (never `git commit -a`). Workstation jobs: nohup setsid, memory caps, stop only by
  exact PID. Store every method of order >= 9. Weekly usage limit reset 2026-12-04 04:00; the user prefers token economy.
- Subagents talk via SendMessage to their agent id and report to the manager; their milestone reports usually arrive
  as hand-backs (they can't SendMessage to this session).
- zsh has noclobber: use the Write tool (after Read) to overwrite files, not `cat >`.

## Headline results (2026-12-04)
- **Lower bound proved (computer-assisted, agent-checked, not peer reviewed): no 12-stage order-9 method, s_min(9) = 13;
  s >= p+4 for every p >= 9.** (A') FINDINGS 27, (B) FINDINGS 28, (A) FINDINGS 29 (all m via the symbolic elimination
  `analysis/proof/pa2/symA.py`, rerun by the manager; per m <= 12 independently rebuilt by the checker). Proof notes
  `analysis/proof/NOTES.md` (Secs. 10-13), checks `analysis/proof/CHECK_*.md`, sketches `cgpt/right-cut-proof*.md`.
  Explainer `explainers/lowerbound.pdf` rewritten (4 pages).
- **Exact (11,18) method certified** (FINDINGS 30): `analysis/certify18/` (exact tableau over the Lobatto-7 field;
  `verify18.py` and the manager's independent `manager_check/verify_mgr.py`; all 3047 conditions exact).
  `search/solutions/s18_p11_exact_lob18_k156A.txt`. Order-11 bounds: 15 <= s_min(11) <= 18.
- Numerical: 7 (11,18) methods (FINDINGS 25), 12 (11,19) (FINDINGS 20). 17 stages: nothing from any route (FINDINGS 26).

## Agents (ids for SendMessage)
| agent | id | state |
|---|---|---|
| Lean formalizer | `a03f877eee9b66761` | 2026-12-04: user approved cloning dzhang314/RKResearch; agent building/checking erk11 + order-9 theorems on workstation (~/rk_lean_ext, CPUs 30-39). Before: lean/ compiles, stage_bound proved from hypotheses Butcher1985, A, B (standard axioms only; manager rebuilt and checked); non-vacuity checks, items 2-7, simplifications, blueprint not done; reuse notes lean/PLANNING_NOTES.md |
| Proof checker | `a25b39fea4558fbb3` | finished 2026-12-04: symbolic Step 4 of (A) reimplemented independently (CHECK_A.md Addendum); FINDINGS 29, stage_bounds, explainer updated |
| Order-11 searcher | `a282625bf6abe06fa` | idle; 18-stage long run o18_long2 STOPPED by the manager at the user's request (2026-12-04; launchers 3075121, 3233931 and all workers; 4 new methods stored); waits for Owren & Zennaro (1992, doi:10.1137/0913084), which the user will put in `literature/`; then tell it to try the 8-stage continuous order-5 opening for 17 stages |
| (10,14) planner | `ac89a7aef1181a810` | RETIRED by the user 2026-12-04 (do not resume); (FINDINGS 31; notes analysis/plan10_14/NOTES_PAUSED.md); was: PLAN ONLY for order 10 / 14 stages (user wrote "(14,10)" = stages, order); files analysis/plan10_14/; CPUs 0-7 for short timing tests; review plan, report to user |
| Proof analyzer 2 | `ae30bf392913947ef` | idle; owns `analysis/proof/NOTES.md` |
| Hand analyzer | `a5b4b1cc5de49c875` | finished (`analysis/proof/HAND.md`) |
| Certifier18 | `a2f351a57c76517d3` | finished |
| Constructor (19) | `a0c1b26b8f8871008` | RETIRED by the user 2026-12-04, stopped (do not resume) |
| Retired, do not resume | proof analyzer 1 `a02cb6748a410d839`, certifier19 `ae9e167f2806e8ee5`, performance `a6e51a8cb3864b88a`, c_s analyzer `a2ac15e9af92ab310`, earlier ones | |

## Workstation (CPUs 0-63 physical; check ps before assigning)
- In use: Lean formalizer (30-39); CPUs 8-29 now free; (10,14) planner 0-7 (short tests).
- Free: about 20-27 and 50-63. Tools: msolve `~/rk_msolve/inst/bin/msolve`; Singular `~/rk_proofcheck/sing`;
  Julia `~/.juliaup/bin/julia`, env `~/rk_julia/jlenv_ns`; venvs `~/rk_search/venv` (no sympy), `~/rk_cert19/venv`
  (sympy, python-flint, mpmath). Fast structured driver: `search/perf/ns_perf_driver.jl` (kernel fast, SNS_LINSOLVE=cqr).

## Pending / next
- 2026-12-04: leanchecker replay of Zhang erk11 DIED (no output) when the last ketch session closed: Linger=no stops the
  systemd user manager and kills `systemd-run --user --scope` jobs. Not rerun. Use ulimit -v, or ask the user about linger.
- 2026-12-04: stale local polling loops of finished agents stopped (and one remote loop, workstation PID 3500676).
- Zhang Lean check done (FINDINGS 31): leanchecker rerun on workstation PID 3718991 (CPUs 30-39; ~/rk_lean_ext/run_leanchecker2.log gets
  a done line); Palomar comparator run without sandbox (user approved): accepted.
- Proof document writeup/proof/proof.pdf (FINDINGS 35); manuscript writeup/linear_spine (FINDINGS 34).
- proof writer `a82e6476f4c2b5759` started 2026-12-04 (user): one self-contained LaTeX proof in writeup/proof/ (char-0, spine-only,
  linear non-autonomous corollary); forward char-0 checker corrections to it. CPUs 0-7 if needed.
- literature/owren1992.pdf is now present (Owren & Zennaro); 17-stage order-11 search is moot (Zhang has 17).
- char-0 checker `a236181e798b7f4ce` started 2026-12-04 (user): independent check of FINDINGS 32 / analysis/char0/CHAR0.md;
  output CHECK_CHAR0.md, check_char0_indep.py; CPUs 20-27 if needed. Then update FINDINGS 32.
- **DONE (FINDINGS 32, 33): Zhang comparison `ac65f1db93a3f91ba` (analysis/compare_zhang/) and
  char-0 `a8f209f08447bf4c9` (analysis/char0/, workstation CPUs 20-27 if needed). Their tasks:** (1) compare Zhang's
  order-9 (and related) proofs with ours: spine-only conditions, one argument for all p, proof length/structure,
  anything of ours not in his work; (2) does our s_min(9)=13 hold over every char-0 field: do Butcher 1985 and 1965
  (literature/Butcher-1985-nonexistence.pdf, Butcher-1965-nonexistence.pdf) and our (A), (B), final step use
  ordering/positivity? If nothing of ours is new, the user considers winding the project down.
0. **FINDINGS 31 (external Zhang/RKResearch claims) supersede much of the program; Lean agent and (10,14) planner
   paused; user to decide: clone/build their Lean (needs OK), continue our Lean?, stop 18-stage run?, (10,14)?, 17-stage?**
1. Lean: coding paused (user, 2026-12-04); agent doing planning: reuse search (Mathlib, Reservoir, Palomar), simplifications, natural-language blueprint `lean/BLUEPRINT.md`; then a revised plan to review with the user.
2. (done) checker's symbolic reimplementation recorded.
3. Owren & Zennaro paper -> searcher (17 stages via an 8-stage continuous opening).
4. Possible later: GPU FP32 screening (FUTURE_TASKS 10c), generating-function kernel (10b), order-12 constructions
   (Lobatto designs with split-pair signs +,-,+; FUTURE_TASKS 11b), (10,14) searches.
