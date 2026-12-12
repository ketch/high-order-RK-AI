# Notes of check A, explicit order 34 / 131 stages (2026-12-12)

Results, labels and corrections: `CHECK.md`. This file explains how to reproduce them.

## Programs (`code/`)

| file | what |
|---|---|
| `structure.py`, `tiny_and_nodes.py` | structure checks in exact decimal arithmetic: explicitness, listed entries, unused or unneeded stages, equal rows, nodes, tiny entries, comparison of the two files |
| `lvl_trees.jl` | own tree test (MPFR BigFloat; trees as canonical level sequences; exhaustive Beyer-Hedetniemi generation; own RANRUT). Options in the environment: `PERTREL` (random relative perturbation of all entries, seed `PERTSEED`), `ZEROBELOW` (set tiny entries to zero), `DUMP` (write every random tree's defect), `ABSW` (absolute weight; see below) |
| `cmp_dumps.py`, `implied_eps.py`, `ratio_dump.py` | comparison of dumps with the same tree seed; implied relative coefficient error eps(t); ratios for `ABSW` |
| `series_test_dps_sys.py` | `realization/checks/tools/series_test_own.py` with `DPS` and `SYSTEMS` read from the environment (nothing else changed; `diff` in the first line) |
| `make_variants.py` | negative controls: `a(I,J) += 1e-60` |
| `launch.sh`, `runqueue.sh` | workstation launcher: one queue per core, 16 GB `MemoryMax`, `taskset`, `nohup setsid`, PIDs in `pids.txt` |

The following were run unchanged from the repository, as copies in the workstation folder:
`realization/checks/cgpt_orders33_37_b/own_trees.jl` (Arb, checker B) and `realization/checks/tools/forest_random.py`.

## Runs

The queues are in `queues/` (q26, q26b, q26c; q28, q28b, q28c; q29, q29b; one queue group per core). The
workstation folder is `rk_chk_e34a` with subfolders `tab/`, `code/`, `logs/`, `dumps/`. `tab/` held copies of:

- the two method files;
- `ctrl122.txt` = `search/solutions/s122_p33_exactA33t_1.txt`;
- `seed_s20_47_a.txt` = `realization/moderate/explicit20b/methods/s20_47_a.txt` (removed 2026-12-12; kept copy `search/solutions/s47_p20_cgpt.txt`; see realization/cleanup/METHODS.md);
- the perturbed files, made by `python3 code/make_variants.py tab/e34_1.txt tab/e34_1_pertB.txt 76 55`, by the same
  command for `e34_59` with `84 77`, and with `2 1` for the `_pert` files.

Only `tab/rk4.txt` is kept here.

All logs are copied to `logs/ws/`, with the home path replaced by `~`; `.time` files hold the peak memory. The dumps
(7.5 MB) stay on the workstation in `rk_chk_e34a/dumps/`. Peak memory: `own_trees.jl` through order 15 4.6 GB;
`lvl_trees.jl` through order 14 1.3 GB; `forest_random.py` 0.43 GB. Run times were 3-13 minutes per job.

Typical commands (in the workstation folder; `JL` = julia with the environment of `env/`, a copy of checker B's
Project/Manifest):

    JL code/own_trees.jl tab/e34_1.txt 34 15 1000 3401            # exhaustive 15, 1000 RANRUT per order 1..35
    JL code/own_trees.jl tab/e34_1.txt 34 6 200 3401 1e-109       # entries as balls x +/- 1e-109 max(1,|x|)
    DUMP=dumps/lvl_e1.txt JL code/lvl_trees.jl tab/e34_1.txt 34 14 300 5101
    PERTREL=1e-80 DUMP=dumps/lvl_e1_pert80.txt JL code/lvl_trees.jl tab/e34_1.txt 34 6 300 5101
    python3 code/implied_eps.py dumps/lvl_e1.txt dumps/lvl_e1_pert80.txt 1e-80
    python3 code/forest_random.py tab/e34_1.txt 131 34 3434 200
    DPS=250 SYSTEMS=7,8,9 python3 code/series_test_dps_sys.py tab/e34_1.txt 131 34

## Remarks on method

- `ABSW` runs: W(t) = gamma(t) |b|.Phi_|A|(t) overflows double precision beyond order 11 (W ~ 1e30 per order), and it
  overestimates the actual sensitivity by hundreds of orders of magnitude. These runs were not used for any
  conclusion. The sensitivity was measured with random perturbations instead (`PERTREL`, `implied_eps.py`).
- `implied_eps.py` uses one random perturbation direction per run. For trees on which that direction happens to have
  little effect, eps(t) is overestimated; this is why the medians are quoted together with the maxima.
- The dumps carry 7 significant digits. A change below 1e-5 of the perturbed value is reported as "unresolved"; this
  happened for all order-35 trees at 1e-80, hence the extra 1e-40 runs (`logs/ws/implied_eps40_*.txt`).

## Open

- No error bound links the decimals to an exact method, so existence stays unproved.
- A version of the method with more digits needs a more accurate seed, as the author's NOTES say. With such a
  version, the d(t) defects should drop to about the 1e-50 seen at order 33.

## Workstation state

All jobs have finished; the recorded PIDs (`pids.txt` in the workstation folder) are no longer running.
