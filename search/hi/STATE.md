# Order-11/12 constructions: current state (Stepanov-design session, 2026-12-03)

**Status at the pause (2026-12-03, user paused agent work until the weekly usage reset).** No jobs are
running, and all workstation CPUs I used (8-13, 32-43, 46, 47, 50-53) are released. Results and how
they were obtained: `search/hi/README.md`. Best result: order 11 with 20 stages (numerical, 3 methods in
`search/solutions/s20_p11_*`), committed by the manager. 19 stages: 0 successes in about 2600 starts.
Certification has moved to another agent. To resume: read `README.md` "Possible next steps", then ask the
manager for CPUs. The sections below are the history of the day.

## Task

FUTURE_TASKS item 6, assigned by the manager (session `local_7eab18f6-4d42-4760-b812-839841b3ef1b`):
build explicit RK methods of order 11 or 12 with fewer than 25 stages. The current upper bound comes
from Feagin's 25-stage order-12 method; our estimates of $s_{\min}$ are 17 for order 11 and 19 for
order 12.
- Message the manager at once if an order-11 method with fewer than 25 stages is found.
- Store every method of order $\ge 9$ in `search/solutions/`: plain numbers, one per line, with a `#`
  header giving the source and residual. Verify each with rkjit at its claimed order, and check that it
  fails the next order.
- Do not commit; report to the manager.

## Compute

- **Workstation:** `ssh <user>@<workstation>`, CPUs 32–43 and 50–53 (16 physical cores).
- **Every job:** detached with `setsid nohup`, memory cap with `ulimit -v 16000000`, single-threaded,
  pinned with `taskset`, at `nice 10`.
- **Laptop:** quick checks only (under about 1 minute and 1 GB).
- **Usage:** the user's weekly Claude usage was at 86% on 2026-12-03, so check in rarely.
- **Pitfall:** never use `pkill -f` or `pgrep -f` patterns that also match the ssh command line.
  Copy scripts over with rsync instead of writing them inline.

## Code

- **`search/designs_hi.py`:** order-11/12 designs.
  - `make(rule, p, open_orders, seq, q, unweighted, qlast)` builds a design. `rule` is `lob` (7-point
    Lobatto) or `rad` (6-point right Radau); `seq` lists the interior node labels 1..5; `q` is an int
    or one value per position.
  - Every design sets `cp_method="seq"` and `cp_tries=60`.
- **`search/structured2.py`:**
  - `sequential_guess` builds a starting tableau row by row: least squares plus a random null-space
    component.
  - `consistent_point` uses it only when `design["cp_method"] == "seq"`, so the older designs are
    unaffected.
- **`search/structured_ns/`:** Julia port and driver.
  - `export_design.py DESIGN N nref --nojax --module=designs_hi` writes `data/design_*.json`,
    `table_*.json`, `starts_*.txt` and `ref_*.json`.
  - `ns_structured_driver.jl DESIGN k0 k1 maxiters outdir geo rev` runs the search; `rev` selects the
    reverse kernel.
  - `make_fj(D, K; RK=RevKernel(K))` uses `kernel_rev!` from `analysis/eval_scaling/trijac_slots.jl`.
- **`validate_rev.jl`:** the reverse kernel agrees with the forward kernel to $\le3\cdot10^{-14}$. A full
  `j!` takes 6.4 ms at lob17 and 7.1 ms at lob18; `f!` takes 0.2 ms.
- **Kernel still to adopt:** `kernel_rev2!` (returns $J^T$; use `mul!(Jo, transpose(RK.JT), Dzx)`) is
  about 20% faster on the kernel part, but not yet used. Adopt it for the next runs after validating it.
- **`search/hi/`:** `probe.py`, `run_probe_par.sh`, `run_export.sh`, `run_validate.sh`, `run_pilot.sh`,
  `run_batch.sh`.

## Results so far

**Probes** (`structured2.System` built for 12 order-11 designs, first builder; logs in
`~/rk_search/p11/probe_seq_old/`). Only 2 built:
- `lob17_p11_o12333_q4_seq3451122345_u012`: 17 stages, stage order 4 everywhere, 63 parameters.
- `lob18_p11_o123334_q4445555555_seq3451122345_u012`: 18 stages. The opening has stage orders
  1,2,3,3,3,4, then an unweighted stage-order-4 layer at nodes 3,4,5, then stage order 5. 51 parameters.

The other 10 reported "no point satisfying the structural constraints", which is a numerical failure,
not a proof. They are all the designs with stage order 5 directly after an order-3 opening, the Radau
versions, and the generous 21–24-stage designs.

**Pilot** (`~/rk_search/p11/pilot/`; geodesic NS, reverse kernel, maxiters 3000, starts 0–199 of
each design):
- 0 of 400 succeeded.
- About 14 CPU-s per start.
- Best max residuals $3.5\cdot10^{-4}$ (lob17) and $4.6\cdot10^{-4}$ (lob18), mostly with large
  coefficients.

## Update, about 11:15 (workstation time) on 2026-12-03

- **Batch relaunched.** `run_batch.sh` stopped itself (`batch/FAILED`): the re-export with
  `cp_method="seq"` picked different pivot entries in some rows of lob17/lob18 (same constraints).
  `run_batch2.sh` runs the new exports on starts 0–3999 per design on CPUs 32–43 and 50–53, about 17
  CPU-s per start, so it ends around 13:40. Output: `~/rk_search/p11/batch2/` (`ALL_DONE` at the end).
  The exports used are copied to `batch2/export/`.
- **The second builder didn't help** (the new-builder probe results match the old ones: same 2 built).
- **Third builder, `structured2.incremental_point`** (opt-in fallback, `cp_fallback="incr"`, set in
  `designs_hi.add`). It solves stages 1..K, then extends to K+1 from that solution, with the new node pinned during
  its solve. Pinning is needed because otherwise the solve drifts to c = 0. It runs only when the seq
  builder fails, so lob17/lob18 are unchanged. Result (`hi/incr_test.py`, stage-order constraints only): 8 of
  the 10 build (residual ≤ 8e-15). lob17_q5 and rad17 still fail, at the first or second q=5 stage directly after
  the order-3 opening (probably structural, not proved).
- **Batch2 launcher killed** at about 10:58 by another agent's pattern kill. The 16 workers survived,
  but there will be no `ALL_DONE`: detect the end by zero `ns_structured_driver` processes on CPUs 32–53.
- **New-design pilots running** (manager granted CPUs 8–13, 46, 47 for about 1.5 h; launched about 11:25):
  `hi/run_new.sh 8 9 10 11 12 13 46 47`, output `~/rk_search/p11/new/`, PIDs in `new/pids.txt`
  (process group 2725264). Tell the manager when they're free.
- **Reference check relaxed** (`ns_structured_driver.jl`). The pilots of lob21_u012, lob23 and lob24 stopped at the
  check against Python: relative mismatch 1e-11 to 5e-10, tracking max|J| (up to 2e14) at the random
  reference point. The forward and reverse Julia kernels agree to 1e-14 (`new/valrev_*.log`). The driver now requires
  1e-12 at the best of the 3 reference points. Those 3 pilots were relaunched by `hi/run_new_retry.sh` on CPUs 11, 13 and 46.
  Exported sizes: lob17 layered 39 and 43 params, lob19 68, lob21 84/87, rad21 84, lob23 111, lob24 129.
- **FOUND (about 25 min into the pilots): numerical order-11 methods with 21 and 23 stages** (reported to the manager).
  - `search/solutions/s21_p11_nsgeo_rad21_k23.txt`, `s21_p11_nsgeo_rad21_k81.txt`, `s23_p11_nsgeo_lob23_k8.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md).
  - After one Gauss-Newton step on the full tableau (`hi/refine_p11.py`), max residual over the trees of order <= 11 is
    5.6e-13, 7.1e-13 and 3.9e-14 (rkjit, `hi/verify_p11.py`). Order 12 fails clearly.
  - J is rank-deficient (192/231 and 215/276) at consistent points, so the solution sets probably have positive dimension.
  - Not certified. Next steps proposed to the manager: certify (Krawczyk on a square subsystem, or mpmath Newton
    first), and push to 19-20 stages with Radau designs.
- **Certification moved** to a dedicated certifier agent (`analysis/certify_p11/`). My 220-digit refinement files
  are in `~/rk_search/p11/cert/`. They show a rank undercount in `hi/hp_newton.py`, which I handed over and won't fix myself.
- **20 STAGES:** `solutions/s20_p11_nsgeo_rad20_k10.txt` (removed 2026-12-12; see realization/cleanup/METHODS.md) (design rad20_p11_o12333444_q5_seq3451122345_u012,
  section (e) of `designs_hi`). Residual 1.4e-12, max|A| 39.5, one node 1.31. More 21-stage methods: lob21_k92 and k125,
  rad21_k140. 19-20-stage runs: `hi/run_small.sh`, output `~/rk_search/p11/small/`, PIDs in `small/pids.txt`.
- (superseded) **Waiting on the manager:** a request for 8 more cores to run `hi/run_new.sh CPU1..CPU8`, which exports each new design (1000
  starts) and pilots starts 0–199, one CPU per design, output `~/rk_search/p11/new/`. Otherwise run it
  after the batch, on my own CPUs. Rsync `structured2.py`, `designs_hi.py`, and `hi/` to the workstation first.

## Running now

1. **Probes with the new builder** (`cp_method=seq`). Launched about 09:55 on 2026-12-03 (workstation
   time), on 12 CPUs. Logs: `~/rk_search/p11/probe_*.log`; `~/rk_search/p11/PROBE_DONE` marks the end.
2. **Batch** (`search/hi/run_batch.sh`, approved by the manager). It waits for `PROBE_DONE`, re-exports
   lob17 and lob18 with 4200 starts, and checks that the design JSON and the first 2000 starts are
   unchanged; if not, it writes `batch/FAILED` and stops. Then it runs starts 200–4199 of each design,
   8 CPUs per design, about 2 hours. Output goes to `~/rk_search/p11/batch/` (`log_nsgeo_*`, `sol_nsgeo_*`
   on success, `ALL_DONE` at the end).

## Open steps

- **(a) Builder.** Check the new probe results. For designs that now build, export them and run short
  pilots.
- **(b) Batch.** Check it once near the end, store any order-11 solution, and report.
- **(c) Positive control.** One generous order-10 design (16–18 stages), short run, once the builder
  works.
- **Then order 12,** with the same patterns using `p=12`, which `designs_hi` already defines.
