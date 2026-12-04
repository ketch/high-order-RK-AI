# Manager state snapshot (2026-12-04 late evening, before compacting)

Read first after compaction, together with `CLAUDE.md` (project), `~/.claude/CLAUDE.md` (global), `FINDINGS.md`
(items 1-35), `FUTURE_TASKS.md`, `stage_bounds.md`. History: `git log`. Notation (p,s) = (order, stages).

## Roles and rules
- Manager: session "Runge-Kutta stage bounds" (`local_7eab18f6-4d42-4760-b812-839841b3ef1b`). Only the manager
  commits; stage files explicitly (never `git commit -a`). Workstation jobs: memory caps, stop only by exact PID.
  Store every method of order >= 9. The user prefers token economy.
- **Workstation pitfall (found 2026-12-04):** ketch has Linger=no, so `systemd-run --user --scope` jobs die when the
  last ketch ssh session closes. Cap memory with `ulimit -v` for long jobs, or ask the user about enabling linger.
- zsh has noclobber: use the Write tool (after Read) to overwrite files, not `cat >`.
- Write manuscripts with the user's skill `write-manuscript-section` (outline first, verify, test-compile).

## Where the project stands (2026-12-04)
- **External: D. K. Zhang's `dzhang314/RKResearch` (AI-generated, not peer reviewed) supersedes most bounds**
  (FINDINGS 31): s_min(11) = 17 in Lean (Palomar entry 000027; we built it, axioms standard, Palomar comparator
  accepted, run without sandbox with the user's approval); s_min(9) >= 13 in Lean over ordered fields; written:
  order 10 >= 15, 12 >= 19, ceil(3p/2) for p >= 11. His 17-stage method: `search/solutions/s17_p11_zhang_rkresearch.txt`.
- **Proof document** `writeup/proof/proof.pdf` (27 pages, FINDINGS 35). Still to check: general-form restatements of
  cut/tail lemmas, its condensed Thm 3.1, Butcher 1985 Table 2.1 and cases 9, 12, 13, 16, a human read. The user was
  asked whether a fresh agent should check the restated lemmas (no answer yet).
- **Manuscript** `writeup/linear_spine/linear_spine.pdf` (6 pages, FINDINGS 14, 34): RK with c = Ae has order p on
  all y' = M(t)y iff the spine-tree conditions hold (2^{p-1}); proof by vanishing elementary differentials + HNW II.2
  Exercise 4 test problem (user's suggestion); Figure 1 (spine/non-spine trees, `fig_trees.tex`); example
  (`example.py`), exact checks (`check_spine.py`). Butcher 1975 (T') and 1985 (eq. 1.3) use only spine conditions,
  so minimal stages for linear time-dependent problems equal the classical ones for p <= 8 (p = 9 with ours).
  Literature searched (HNW, Butcher 2016, Zingg-Chisholm, Iserles-Norsett 1999, Kraaijevanger 1991, Dekker-Verwer
  1984): no prior statement there, BUT Kennedy-Carpenter 2016 (NASA/TM-2016-219173, Sec. 2.1) and Verner 1996 state it
  (FINDINGS 34 correction). Author line "David I. Ketcheson" and the "work in preparation" mentions are choices
  the user may revisit.
- Our earlier results: exact (11,18) method (FINDINGS 30, superseded as a bound), 11 numerical (11,18) methods,
  12 (11,19); Lean skeleton `lean/` proves s >= p+4 from hypotheses (Butcher 1985, (A), (B)), paused.

## Agents
Session "Lean formalization plan supervision" (`local_c8ee3bcd-d144-41aa-be86-652447be62be`, 2026-12-04 late) carries out
`lean/FORMALIZATION_PLAN.md` with three subagents (char-0 generalization + Sp->Cat rename in lean/RKBound; blueprints
lean/notes/butcher1985_blueprint.md and butcher1975_blueprint.md). It does not commit; it reports files to the manager.
Asked it to check explicitly whether Butcher 1985 uses only eq. (1.3).
Workstation CPUs 0-15 assigned to it (2026-12-04 20:24): 0-7 Lean (≤16G), 8-11 and 12-15 sympy (≤8G each).
Otherwise no agent of the manager is running. All agents finished, paused or retired; the user retired the (10,14) planner and the 19-stage
constructor. Lean formalizer `a03f877eee9b66761` (paused, could resume), proof writer `a82e6476f4c2b5759` (finished),
proof analyzer 2 `ae30bf392913947ef` (owns `analysis/proof/NOTES.md`; NOTES Sec. 8 still lacks the r = 5
classification and Secs. 10/13 the char-0 wording; both are in proof.pdf).

## Workstation
Nothing of ours running (leanchecker replay died; the user said skip it). Tools: msolve `~/rk_msolve/inst/bin/msolve`;
Singular `~/rk_proofcheck/sing`; Julia `~/.juliaup/bin/julia` (env `~/rk_julia/jlenv_ns`); venvs `~/rk_search/venv`
(no sympy), `~/rk_cert19/venv` (sympy, flint, mpmath); Lean/elan `~/.elan`, Zhang clone `~/rk_lean_ext/RKResearch`.

## Loose ends
- `search/solutions/s18_p11_nsgeo_lob18_k.txt`: stray header-only file the manager created by mistake; the user was
  asked to delete it (rm blocked by a safety check). `lean/RKBound/Basic.lean`: untracked, unused.
- Possible later: independent check of proof.pdf's restated lemmas; Butcher 1985 cases; submit/finish linear_spine.
