# Manager state snapshot (2026-12-03, about 08:00 workstation time)

Written before compacting the manager session's context. It is a snapshot, not kept up to date
afterward (the user's instruction). Durable rules are in `CLAUDE.md` (project) and
`~/.claude/CLAUDE.md` (user, global); results in `FINDINGS.md`; plans in `FUTURE_TASKS.md`;
history in `git log`. Notation: (p, s) = (order, stages); Sp(p, s) = the spine-tree subsystem.

## Roles

- **Manager:** session "Runge-Kutta stage bounds", `local_7eab18f6-4d42-4760-b812-839841b3ef1b`.
  Only the manager commits. Other sessions and subagents report to it with SendMessage. The manager
  assigns workstation cores, reviews and independently spot-checks results before committing, and
  keeps `FINDINGS.md` and `FUTURE_TASKS.md` updated.
- The user reviews and decides priorities. Decisions between methods are made on the balance of
  evidence, not significance thresholds (memory: decisions-vs-claims). Speed always matters (memory:
  speed-always-matters).

## Other sessions (all in this project folder)

| session | id | current task |
|---|---|---|
| Khashin's approach | `local_8750de5f-df77-44ef-a2e2-83bee5e33339` | (9,12) reduced search with the geodesic NonlinearSolve solver: 24000 starts (seed 401), 0 successes in the first ~4900, best residual 2.2e-6, most best near-misses at the coefficient bound 50. Follow-up on CPUs 48–49: restart the ~50 best near-misses with bounds 200 and 1000, maxiters 20000, to see whether coefficients settle or keep growing. |
| Moenius approach | `local_1f53f1d4-eb27-4edd-b728-8f8239ae7bb6` | High-precision projected search (`search/hp_projected.py`): delete one stage of Khashin's/Moenius's (9,13) methods. 56/66 runs done, no 12-stage method; 9 end points with 8-dimensional solution sets (b2=b3=b4=0, c9=c10). Final report pending. |
| Stepanov approach | `local_c15895fe-8e0c-4b6a-8f2b-277b20aa1129` | Julia port of `structured2.py` (validated) in `search/structured_ns/`; calibration on Stepanov's (15,10) design: geodesic NS on 2400 starts (CPUs 32, 33) and a 200-start scipy timing arm (CPU 44). Early: geodesic 7/377. Report pending. |
| Initial (12,9) search | `local_80e59ff6-ff87-4d97-a9bf-16d6bcd46d4b` | Structured search (`search/quadstruct.py`, `qs_search.py`) found three new (9,13) methods, two with local dimension 8. Owes the full report and file list. Then: Julia port of `quadstruct.py` in `search/quadstruct_ns/` (validated per its message) and a geodesic-vs-MINPACK calibration on design moenius13_fix34_bfreeTrue on CPUs 17, 18, 20, 21, 23, 25, 26, 27. |
| Zhang code techniques | `local_a3a4801c-7f20-4a53-8215-9983044e3907` | Idle. Nothing running. |

## Subagents of the manager (resume with SendMessage to the agent id)

| agent | id | task |
|---|---|---|
| Sp(9,12) | `afc22917252362023` | Does the spine subsystem Sp(9,12) have solutions? Report to `analysis/sp912/REPORT.md`. Resumed after the laptop crash. Its msolve on full Sp(7,8) was killed at 51 GB; `sp_8_10.ms` and `sp_7_8_c1.ms` runs capped at 32 GB. CPUs 34, 35, 54–63, 0, 2, 3. |
| Optimization libraries | `a3e6baf88d8e7af67` | (13,9) reduced-parametrization comparison, geodesic NS vs MINPACK (reduced_search_fast), 3000 shared starts (seed 913), CPUs 19, 22, 24, 28–31, under `~/rk_optlib/` on the workstation. Resumed after the crash. Results to `analysis/optlib_code/followup/` and `analysis/OPTIMIZATION_LIBRARIES.md`. |

## Workstation (`ssh <user>@<workstation>`; 64 physical cores, CPU n and n+64 are siblings)

Core assignments (logical CPU numbers):
- 4–15: reserved, not to be assigned (siblings of Khashin's 68–79).
- 68–79: Khashin, (9,12) main run. 48–49: Khashin follow-up (about 1 h).
- 14–31 and 36–53: Moenius queue (10 runs left); cores free up as runs finish.
- 17, 18, 20, 21, 23, 25, 26, 27: Initial (12,9) search (quadstruct calibration); 41, 50, 51, 53
  returned to the pool after 07:50.
- 19, 22, 24, 28–31: optimization-library agent.
- 32, 33, 44: Stepanov calibration.
- 34, 35, 54–63, 0, 2, 3: Sp(9,12) agent. CPU 1 was the killed msolve.

Memory rules: every job capped (ulimit -v / prlimit --as / systemd-run MemoryMax); algebra jobs at
most 32 GB unless the manager allows more. Tools: msolve `~/rk_msolve/inst/bin/msolve`; Julia
`~/.juliaup/bin/julia` with env `~/rk_julia/jlenv_ns` (NonlinearSolve 4.32.0); Python venv with
numba/jax/flint `~/rk_reduced/venv`.

## Laptop

The laptop ran out of memory and was hard powered off at about 07:34 on 2026-12-03. Rule (user,
global): agents as a group use at most 50% of the laptop; in practice only quick checks
(under about 1 minute and 1 GB). The 50% rule applies only to the laptop.

## Pending commits (review, spot-check, then commit)

- Moenius: `search/inspect_pts.py` (untested locally), final `search/PROJECTED.md` table, the
  8-dimensional end points (`x_*.npy`, to be fetched), and the parts of `search/projected_out/`,
  `search/hp_out/` worth keeping (many are pre-bug-fix laptop runs; ask which).
- Initial (12,9) search: `search/QUADSTRUCT.md`, `search/check_quadstruct.py`, `qs_search.py`,
  `qs_summary.py`, `quadstruct.py`, `search/solutions/s13_p9_quadstruct_*.txt` (two of the three
  checked by the manager at 60 digits), and `search/quadstruct_ns/` after its calibration.
- Stepanov: `search/structured_ns/` with README and calibration results.
- Khashin: results of the bound follow-up and of the 24000-start (9,12) run.
- Optimization-library agent: `analysis/optlib_code/followup/reduced_ws/`,
  `analysis/optlib_code/followup/data/r*_s13_p9.txt`, the (13,9) results section.
- Sp(9,12) agent: `analysis/sp912/` with REPORT.md.

## Open items with the user

- Paper requested from Butcher by the user: Butcher (2009), CAMQ 17(3) 433–445. Papers in
  `literature/` include Butcher 1965, 1975, 1985, 1995, his 2016 book, HNW I, Cassity 1969,
  Zingg–Chisholm 1999, Khashin 2009/2012/2014, Stepanov 2025.
- After the comparisons finish: report whether geodesic acceleration holds up at (13,9) reduced and
  on the structured parametrizations, and update `CLAUDE.md` if the default-solver choice changes.
- After the Sp(9,12) report: decide on the case-analysis next steps (`FUTURE_TASKS.md` items 1–2).
