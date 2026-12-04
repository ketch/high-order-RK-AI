# Manager state snapshot (2026-12-03, about 16:00 workstation time)

Written before compacting the manager session's context; a snapshot, not kept up to date afterward.
Durable rules: `CLAUDE.md` (project) and `~/.claude/CLAUDE.md` (global). Results: `FINDINGS.md`
(items 1-17). Plans, the high-memory rerun list and paused work: `FUTURE_TASKS.md`. History: `git log`.
User-facing explainers: `explainers/{eval,search,lowerbound}.pdf`. Notation (p, s) = (order, stages).

## Roles and constraints
- Manager: session "Runge-Kutta stage bounds" (`local_7eab18f6-4d42-4760-b812-839841b3ef1b`). Only the
  manager commits; stage files explicitly (never `git commit -a`: it once swept in another session's WIP).
- **Usage:** the user's weekly Claude limit was at 91% on 2026-12-03 afternoon; it resets 2026-12-04
  about 04:00 (+03). The user paused agent work until then ("Wait for reset"). Keep check-ins sparse;
  sessions report only at milestones.
- Store every method of order >= 9 found (family checks are low priority). Workstation jobs: nohup setsid,
  resident-memory caps (systemd-run MemoryMax), stop only by exact PID. Higher-memory runs are deferred
  to a list in FUTURE_TASKS (user: possible later).

## Sessions (all idle unless noted)
| session | id | state |
|---|---|---|
| Khashin's approach | `local_8750de5f-df77-44ef-a2e2-83bee5e33339` | done: (9,12) reduced geodesic search, 0/24000 (FINDINGS 16) |
| Moenius approach | `local_1f53f1d4-eb27-4edd-b728-8f8239ae7bb6` | done: projected search final (FINDINGS 12) |
| Stepanov approach | `local_c15895fe-8e0c-4b6a-8f2b-277b20aa1129` | order-11 work paused; state in `search/hi/STATE.md`, write-up `search/hi/README.md`. Its context was ~56%; the user may /compact it |
| Initial (12,9) search | `local_80e59ff6-ff87-4d97-a9bf-16d6bcd46d4b` | done: 12-stage designs, 0/90,000 (FINDINGS 19) |
| Zhang code techniques | `local_a3a4801c-7f20-4a53-8215-9983044e3907` | done: eval benchmarks (`analysis/eval_scaling/`) |

## Subagents
**2026-12-04: the user retired all earlier subagents (too much stale context); do not resume them.**
Lean formalizer (started 2026-12-04 evening, user's request): Lean 4/Mathlib formalization of s >= p+4 (p >= 9); project in `lean/`; plan first; laptop <= 2 cores/8 GB, workstation CPUs 30-39.
Proof analyzer 2 (`ae30bf392913947ef`, started 2026-12-04 afternoon): (A_n), (B_n) toward Sp_n(9,12) = ∅; owns `analysis/proof/NOTES.md`; CPUs 0-7, 40-47.
Hand analyzer (`a5b4b1cc5de49c875`, started 2026-12-04 ~15:00, user's request): advances the nonexistence proof by hand only; writes `analysis/proof/HAND.md`; may message the proof analyzer and the proof checker.
Certifier18 (started 2026-12-04 afternoon; user: 18 may be the true minimum): certify an (11,18) method, reusing certify19/construct19; CPUs 30-39; `analysis/certify18/`, `~/rk_cert18/`.
Proof checker 2 (started 2026-12-04 ~10:20): independent check of Lemmas Red and Rank, Butcher 1985 for all n, and the symbolic-ν weights; CPUs 40-43; report `analysis/proof/CHECK_RED_RANK.md`.
User: will download Owren & Zennaro (1992, doi:10.1137/0913084) for the searcher's continuous-opening question.
Proof analyzer 1 (`a02cb6748a410d839`) RETIRED 2026-12-04 afternoon (context too large; replaced by proof analyzer 2). Was: first report 09:00 (FINDINGS 24); β2-split msolve jobs on CPUs 4-6 (launchers 3053201/3/5); for the (9,12) / p+4 proof, started 2026-12-04 morning; CPUs 0-7, 40-47; workstation dir `~/rk_proof/`; notes `analysis/proof/NOTES.md`.
Order-11 searcher (`a282625bf6abe06fa`): 18-stage methods found (FINDINGS 25); o18_long2 continues on CPUs 8-25, 28-31; 17-stage screen (6 designs x 1000 starts) launched by the manager 10:12, launcher PID 3133550, CPUs 26, 27, 32-39, 59-63, `~/rk_search/p11/o17_screen/`. Earlier: pilots on CPUs 58-63; when the manager approves its strategy and code, stop the current 18-stage run (process group 2828865) and launch its run on the freed cores.
Certifier (`ae9e167f2806e8ee5`) for a 19-stage method: plan approved by the user 2026-12-04 (route A: exact construction over the Lobatto field, verified by exact evaluation of all 3047 conditions; candidate lob19_k7050); CPUs 48, 49, 54-56; may refine extra candidates in parallel; equal priority with the (11,18) search; work in `analysis/certify19/`, `~/rk_cert19/`.
Constructor (`a0c1b26b8f8871008`): reported ~10:30, no exact tableau; core = 2 equations in 2 unknowns (FINDINGS 20). **Paused by the user (2026-12-04): focus on fewer stages; certify a 17-stage method if found, else an 18-stage one, reusing the 19-stage work (`analysis/certify19/`, `analysis/construct19/`).** Started 2026-12-04 after the certifier (retired, `ae9e167f2806e8ee5`): exact (11,19) construction à la Stepanov Sec. 5 on lob19, verify with `analysis/certify19/verify_exact.py`; CPUs 48, 49, 54-56; work in `analysis/construct19/`, `~/rk_construct19/`.
Performance agent (`a6e51a8cb3864b88a`), DONE 2026-12-04 (fast driver `search/perf/ns_perf_driver.jl`, 1.3-1.5x; CLAUDE.md); was: profile the structured callback, implicit differentiation of pivot solves, optional K(x,y) kernel; CPUs 50-53; works in `search/perf/`, `~/rk_perf/`; manager rolls out changes.
Old certifier retired (old one: `a8f17d2f437b78196`, retired).

### Retired (for reference)
| agent | id | state |
|---|---|---|
| lower bound analyzer | `ae7bdadec92cdb316` | paused, nothing running. (9,12) reduced to (A)+(B) (`analysis/lower_bound/NOTES.md`). (A') direct runs out of memory at 32 GB. **User's decision (2026-12-03):** after the reset, route 1 = homotopy-continuation weight list for G((1-t)*quadratic; 5,5), then split the generic (A') branch by it (lean, fresh agent preferred; heavy compute on the workstation) |
| independent proof checker | `a4f65057ef8a03d08` | finished: no errors (`analysis/proof_check/REPORT.md`). Singular: (5,5) systems exact; (6,6) charts time out at 3 h. Chart c3 (monic cubic) mod p killed at 32 GB after 4.6 h |
| order-11 certifier | `a8f17d2f437b78196` | paused: 130-digit refinement done (`analysis/certify_p11/`); rigorous certificate needs the D-side cluster-sum argument. **On resume:** give it the user's 2024 Zhang notes and Albrecht 1987/1996 (pointers in FUTURE_TASKS) |
| c_s analyzer | `a2ac15e9af92ab310` | done (FINDINGS 18, `analysis/cs_conjecture/REPORT.md`). Its walk jobs (second-order check) still running on CPUs 32-47: launcher PIDs 2791947, 2792298; results in `~/rk_cs/out/*_walk.log` (WALK lines) when `jobs2.txt.done`, `jobs3.txt.done` appear; add to REPORT |
| Sp(9,12), optimization libraries | `afc22917252362023`, `a3e6baf88d8e7af67` | done, committed |

## Headline results (details in FINDINGS)
- Order 11 with **20 stages** (3 methods, one well scaled, max coefficient 6.1) and 21 stages (5): numerical,
  independently rechecked, not certified. `stage_bounds.md` order-11 row: 25 (20†).
- (9,12): no method in any search (reduced 31k starts, structured ~66k, spine 10.7k, projected 66 runs).
- Lower-bound route: (B) needs G(cubic; 6,6) empty (3 of 4 charts empty mod 3 primes; c3 out of memory);
  (A) open.

## Workstation
Free except the Initial (12,9) search's workers. No other jobs of ours should be running; check with
`ps` before assigning. Tools: msolve `~/rk_msolve/inst/bin/msolve`; Singular `~/rk_proofcheck/sing`;
Julia `~/.juliaup/bin/julia` env `~/rk_julia/jlenv_ns`; venvs `~/rk_search/venv`, `~/rk_reduced/venv`.

## Overnight runs (user approved; user away until after the 04:00 reset)
- **18-stage order-11 run: stopped 2026-12-04 morning at 73,818 starts, 0 successes (FINDINGS 23); CPUs 8-39 reserved for the order-11 searcher's run once approved.** Was: `search/hi/run_o18.sh` (workstation `~/rk_search/search/hi_run_o18.sh`), six designs
  `designs_hi.py` section (f), starts 0-14999 each, 40 workers on CPUs 8-39, 48-55, launcher/process group 2828865,
  output `~/rk_search/p11/o18/` (ALL_DONE at the end, about 13 h). Successes: store_p11, tree check, 50-digit check.
- 19-stage run stopped at about 33,000 starts with 12 successes (FINDINGS 20). 60-digit rank-truncated pass on 4 of
  them running (`~/rk_search/p11/o19/mpc_*.log`, CPUs 56-59).

## Night of 2026-12-03/04 (manager)
- (5,5) weights classified, generic (A') branch closed mod p (FINDINGS 21); (B) reduced to two systems
  `B66g_234`, `B66g_345` running (10 h, 32 GB, CPUs 56-57, `~/rk_moments/`) (FINDINGS 22).
- 19-stage methods confirmed at 70 digits (FINDINGS 20). 18-stage run: 0 of 30,046 starts at 02:09, best
  residual 1.1e-4 (19-stage near-misses were 5e-8): these six designs look unpromising; next try the
  λ-quadrature family (FUTURE_TASKS 6) or other layouts.
- c3 (128 GB) still running at 10 h, 40 GiB.

## (Stopped) 19-stage run (started 2026-12-03 18:18, user approved)
19-stage order-11 search: `search/hi/run_o19.sh` (on the workstation `~/rk_search/search/hi_run_o19.sh`), starts
1000-20999 of `rad19_p11_o12333444_q5_seq345112345_u012` and `lob19_p11_o1233344_q5_seq3451122345_u012`
(separate copy `structured_ns_o19`), 40 workers on CPUs 8-39, 48-55, launcher PID 2801605, worker PIDs in
`~/rk_search/p11/o19/pids.txt`, output `~/rk_search/p11/o19/` (ALL_DONE when finished). About 8-14 h.
Successes: copy, refine (`search/hi/store_p11.py`), store as `s19_p11_*`, recheck independently.

## Next steps after the reset (with the user)
1. Initial (12,9) search final report: review, commit, FINDINGS.
2. Start route 1 for (A') (decided), **expanded by the user (2026-12-03 evening) into the table / dynamic-programming version** (FUTURE_TASKS, Lemma (A') entry). Resume the certifier (`a8f17d2f437b78196`) with the Zhang notes and Albrecht (user approved, 2026-12-03).
   Check the 128 GB chart-c3 run in `~/rk_bigmem/summary.txt` (started ~16:15, 24 h limit, PID 2780476).
3. Candidates: chart c3 split ($c_2=0$ vs $\ne0$); FUTURE_TASKS 7d (search on the reduced orthogonal system);
   order 12 with 7-node Radau/Lobatto designs; 19-stage order 11.
