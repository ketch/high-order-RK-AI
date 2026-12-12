# Notes for agents working in this project

## Organization and committing (user's instruction, 2026-12-03)

One session is the **manager**: "Runge-Kutta stage bounds", session id
`local_7eab18f6-4d42-4760-b812-839841b3ef1b`. The user said: "let's make you the manager. From now on,
other agents should report to you, and you will decide what should be committed. Only you will commit
changes." This replaces the earlier rule that every session could commit its own work.

- **Only the manager commits.** Other sessions and subagents must not run `git commit`, `git add`, or
  any other command that changes the repository's history or index.
- **Report to the manager.** When you finish a piece of work, send the manager a short report with
  `SendMessage` (to the id above). Include what you did, the results, the files you created or changed
  (paths), and whether you think they should be committed. The manager reviews the work and commits it.
- Several sessions share this working tree. Do not modify, move or delete files that another session
  wrote unless the manager asks you to.
- Pushing, rewriting history, and deleting other sessions' work need the user's approval.
- **Don't commit binary files that can be regenerated quickly** (user's instruction, 2026-12-05). This
  typically includes PDFs generated from `.tex` files: commit the `.tex` source (and any inputs it needs),
  not the PDF or the LaTeX build files. `.gitignore` ignores `explainers/*.pdf` and `writeup/**/*.pdf`.

## Before deciding how to tackle a new task (user's instruction, 2026-12-11)

Read `realization/strategy_review/REVIEW.md` (which techniques have worked in this project, which have stalled and
why, and Section 5: suggestions for each open goal) and `realization/strategy_review/NEW_APPROACHES.md` (approaches
not yet tried). They are one agent's review of the record as of 2026-12-11, not checked results: use them to choose
an approach, and check the cited FINDINGS items and files before relying on a statement.

## Compute

- **Laptop limit:** Agents and sessions, as a group, must not use more than 50% of the laptop's resources (7 of 14 cores, 18 of 36 GB of memory) without special permission from the user (user's instruction, 2026-12-03, after the laptop ran out of memory and had to be powered off). Sessions cannot see each other's usage, so each session or agent
  keeps local work to quick checks (under about 1 minute and 1 GB) and runs anything substantial on
  the workstation (`ssh <user>@<workstation>`), single-threaded per process, pinned with `taskset`.
  The manager tracks laptop use; ask the manager before running anything larger locally.
- **Memory limits on the workstation.** Start every job with a memory cap, e.g. `ulimit -v <KB>` in
  the launching shell or `systemd-run --user --scope -p MemoryMax=<size>`; msolve and other algebra
  jobs at most 32 GB each unless the manager allows more. The machine is shared (251 GB, other users).
  Report peak memory with results. If a job fails or is stopped at its memory cap, tell the manager:
  it goes on the list of jobs to rerun with a higher cap (`FUTURE_TASKS.md`).
- **Jobs must survive the laptop** (user's instruction, 2026-12-03). Launch every workstation job so it
  keeps running if the laptop sleeps, shuts down or loses the ssh connection:
  `nohup setsid <job> > out.log 2>&1 < /dev/null &` (or `systemd-run --user`, tmux, screen), output to
  files on the workstation. Never run a job of more than a few seconds in the foreground of ssh.
- The workstation is an AMD Threadripper 7980X with **64 physical cores** and 2 hardware threads per
  core (128 logical CPUs). Logical CPUs n and n+64 share one physical core, so two busy processes on
  n and n+64 each run at roughly half speed. Count capacity as 64, and allocate physical cores: pin to
  CPUs 0-63 and leave n+64 idle, unless the manager assigns both threads of a core. **Ask the manager which cores to
  use before launching** (checking current CPU use misses idle or unpinned jobs), and tell the manager
  when your jobs finish so the cores can be reassigned.
- **Keep the total number of running processes at or below about 64** (user's instruction, 2026-12-10: "the
  most that can productively be run at once is about 128 (2 per core) but it might really be 64. A higher
  load than that just makes everything slower"). Run at most one busy process per assigned core, and
  check `/proc/loadavg` before launching a batch. After a tool crashes, look for orphaned children
  (`ps -eo pid,ppid,args` with ppid 1 in your directory). On 2026-12-10 a segfaulted Singular
  `verifyGB` left 189 orphaned processes, which pushed the load to 230 until they were stopped.

## Shell on the laptop: zsh with `noclobber` (user's instruction, 2026-12-08)

The laptop's shell does not let `>` overwrite a file. Tested 2026-12-08:

- `cmd > f` fails with "file exists" if `f` exists. **`cmd` is not run and `f` keeps its old content**, so
  `python3 check.py > out.log; cat out.log` shows the results of an earlier run. The same holds for
  `cat > f <<'EOF'`: the old script stays in place and is then run.
- `cmd >> f` fails with "no such file or directory" if `f` does not exist. Run `touch f` first.
- To overwrite a file of your own, use `cmd >| f`. First make sure that it is not another agent's or the
  user's file. A new file name for each run is safer.
- Join dependent steps with `&&`, not `;`, so that a failed redirection stops the sequence. If "file exists"
  appears in the output, discard what was read from that file and rerun.
- `diff` and `grep` are shell functions here; use `/usr/bin/diff` and `/usr/bin/grep` for the standard programs.

## Fast evaluation (user's instruction, 2026-12-03)

The user: "any improvement in speed allows us to run more search attempts in the same time, so speed is
always a bottleneck. Faster evaluation provides a speedup that is multiplicative with any search
strategy improvement. All agents should make sure they are using the faster evaluation based on
Zhang's approach, unless they have a good reason not to do so."

- Float64 residuals and Jacobians: use `search/rkjit.py` (`TriJac`, `residual_fn`; numba, Zhang's
  instruction table plus triangular sparsity; about 7x faster than JAX for r+J at (13,9)).
- **Order >= 10 (more than about 1000 conditions):** use per-tree reverse mode for the Jacobian,
  `analysis/eval_scaling/rkjit2.py` `TriJacRev` (same (r, J) as TriJac) in Python and `kernel_rev2!` in
  `analysis/eval_scaling/trijac_slots.jl` in Julia (it returns J transposed, JT; use JT directly, e.g.
  `mul!(Jo, transpose(RK.JT), Dzx)`, since converting back to J cancels the gain); and `rkjit2.Grad` when only J^T r is needed. At
  (21,11) it is about 5x faster than TriJac and about 6x faster than the current Julia kernel, and it
  doesn't depend on memory bandwidth. The structured Julia driver (`search/structured_ns/ns_structured_driver.jl`)
  uses `RevKernel2` for ARGS[7] = "rev" since 2026-12-04 ("rev1" = the older RevKernel); measured 7-9% less
  time per start at (19,11) on matched starts.
  **Faster still (2026-12-04, performance agent, `search/perf/`): use `search/perf/ns_perf_driver.jl` with kernel
  `fast` (exact dx/dz by implicit differentiation of the pivot solves, `fastdz.jl`) and `SNS_LINSOLVE=cqr`
  (`CachedQRLS`: one QR per Jacobian, MINPACK's reduction for the damped solves, `cachedqr.jl`): 1.3-1.5x less
  time per LM step at orders 10-11; same success rate (stepanov15: 37/2400 vs 36/2400), about 1.9x less CPU per
  success than the old forward-kernel runs. `SNS_FASTCOPY=1` (`fastcopy.jl`) overrides a Base method (type
  piracy) for a few percent more; optional. At order 12 avoid dense QR of the full J (it costs more than
  the Jacobian); use normal equations or reduce to the parameters z first.
  `analysis/eval_scaling/README.md` (2026-12-03).
- High precision (mpmath objects): use `search/rkfast.py` (`Evaluator(..., dtype=object)`), which gives
  exact Jacobians.
- For reduced or constrained parametrizations x(z), use J(x(z)) * dx/dz with the fast J.
- scipy's MINPACK LM spends 50-67% of its time in its own linear algebra. `search/lm.py` (Cholesky LM)
  is 3-12x faster per start with rkjit, but its success rates differ from MINPACK; calibrate it on a
  known case before relying on it.
- If you have a good reason not to use the fast evaluator, say why in your report to the manager.
- **Default least-squares solver (manager's decision, 2026-12-03): NonlinearSolve.jl
  `LevenbergMarquardt()` with geodesic acceleration (its default), fed the fast triangular Jacobian.**
  On shared starts it beat MINPACK and `lm.py` at (9,7) (13/150 vs 1-2/150) and (11,8) (7/300 vs
  0/300), and matched MINPACK's success rate at about 3x lower CPU per success in the reduced (Khashin)
  parametrization. At (13,9) in the reduced parametrization, on 3000 shared starts: 5 successes vs 2
  for MINPACK, about 3.9x less CPU per success (posterior probability 0.86 that geodesic is better;
  the two found disjoint sets of methods). On structured designs: Stepanov's (15,10) design, 36 vs 16
  successes on 2400 shared starts (exact McNemar p = 0.0066), about 2.8x less CPU per success
  (`search/structured_ns/README.md`); Moenius-type (13,9) design, 3 vs 1 on 1199 starts, 2.7x cheaper
  per start (`search/quadstruct_ns/README.md`). The choice of solver is a decision, not a claim, so we switch on the balance of
  evidence. Drivers: `analysis/optlib_code/followup/ns_driver.jl` (full) and `ns_reduced_driver.jl`
  (reduced). Julia: `~/.juliaup/bin/julia` with environment `~/rk_julia/jlenv_ns` on the workstation.
  Keep MINPACK as a cross-check, and occasionally as a second arm, since different solvers find
  different solutions.
- **Exact order checks (user's approval, 2026-12-12): `realization/checks/tools/spancheck/spancheck.py`** (span closure, after
  D. K. Zhang; proof, review and two independent checks in its `NOTES.md`; FINDINGS 220). Use it to check all rooted-tree
  order conditions through order P of a tableau with exact entries: rationals (`a i j value` / `b i value` lines or the
  rkjit layout), Q[x]/(m) with a `root lo hi` line that isolates the real root meant, or a tower of algebraic numbers
  (`var` lines). Run `python3 spancheck.py FILE P`; it reports "all hold" or the first failing order with a failing tree,
  labeled [X]. Examples: 92 stages, order 20 over Q in about a minute; ChatGPT's 58-stage order-21 tableau over a degree-8
  field in under 3 minutes. With a third argument PRIME (or `auto`) it works modulo a prime, in seconds: such results are
  [M] (evidence, not proof). The conditions checked are those of the autonomous form (c = A1; c is never read). Exit
  status: 0 = every condition through order P holds, 1 = a condition fails (and nothing else), 2 = any error. Read the
  printed result line as well as the exit status. Not for floating-point tableaux: the method rests on exact rank
  decisions, so decimal input is checked as the rational numbers written, which says nothing about the exact method they
  approximate; for those use residuals over all trees (`search/rkjit.py`, or high-precision evaluation).

## Storing new methods (user's instruction, 2026-12-03)

Store **every** method of order 9 or higher that a search finds (user's revised instruction, 2026-12-03:
"for now, just save all methods found of order >= 9"). Do not spend effort on checking whether methods
lie on the same family: that is low priority; the focus is on tightening the bounds. Put them in
`search/solutions/`, named `s{stages}_p{order}_{search}_{seed/start}.txt`, either in the layout of the
existing files there (lines `a i j value` and `b i value`) or one number per line in the rkjit layout
(strict lower part of A row by row, then b), with a `#` header giving the source and the residual.
Give the manager the list with your report, and keep the raw solution files on the workstation until
the manager has copied them.

## msolve caveats (found 2026-12-03)

- msolve 0.11 in "characteristic 0" (`-g 2`) reports an empty system ([1]) after a Gröbner basis
  modulo a single random prime, with no rational check. Report such results as "empty modulo a
  prime", not as exact, unless certified over Q (e.g. Singular/Macaulay2, or a checked certificate).
- msolve misreads parentheses in its input (`x*(y-1)-1` gave [1] on a system with solutions). Write
  fully expanded polynomials, and assert that no parenthesis is written.
- msolve runs that "segfault" at 14-26 GB under `ulimit -v` are most likely failed allocations
  against the virtual-memory cap (virtual size runs well above resident). Cap msolve with
  `systemd-run --user --scope -p MemoryMax=32G -p MemorySwapMax=0` (resident memory) instead.
- **msolve 0.11.0 silently misreads coefficients of absolute value >= 2^31 in input over a prime field**
  (found 2026-12-09 by the order-14 branch agent; supervisor's test: `2147483647*b-2147483647, b^2-4*b+3` modulo
  65521 gives b-1, but `2147483648*b-2147483648, ...` gives [1]). Fixed upstream in msolve PR #406 (merged
  2026-11-24), not in any release yet. **Use the builds from current source** (commit f5216f9, 2026-12-08):
  workstation `~/rk_msolve/inst/bin/msolve` (now a link to `inst_master`; the old 0.11.0 is `inst_v0.11.0`),
  laptop Homebrew `msolve HEAD-f5216f9`. Both tested on coefficients 2^31-1, 2^31, 2^32+1, 2^64+3. With any
  other msolve, reduce coefficients modulo the prime before writing the input file. Earlier [M] results from
  msolve over prime fields with unreduced coefficients >= 2^31 are suspect. Audit of all `.ms` inputs in the repository and on the workstation
  (2026-12-09, `realization/checks/msolve_audit/AUDIT.md`): no committed result is affected; of 85 affected inputs rerun,
  3 changed, and the only changed statement was in an uncommitted note (`one_more/order14_proof4`, A1 for Ia-F2), now corrected.

## Literature

- Papers and books are in `literature/` (not committed). If another paper would substantially help,
  ask the user to download it and give its DOI or full citation.
