# Check B of `realization/erk_dirk_map/NOTES.md`: notes

Date: 2026-12-12. Independent checker B (one AI agent). The verdicts, numbers and corrections are in `CHECK.md`;
this file says how to reproduce them.

## How to reproduce (from this folder; mpmath and numpy only)

| step | command | where, time | log |
|---|---|---|---|
| profiles, combined orders | `python3 t1_profiles.py` then `python3 t1_mismatch.py logs/t1_profiles.log` | workstation, 4 min | `logs/t1_profiles.log`, `logs/t1_mismatch.log` |
| Zhang (10,11), all trees | `python3 t2_zhang.py 300` | laptop, 3 s | `logs/t2_zhang_dps300.log` |
| Riemann-Liouville rows | `python3 t3_rl.py`; `python3 t3b_last.py` | laptop, 1 min | `logs/t3_rl.log`, `logs/t3b_last.log` |
| tangent dimension, second order | `python3 t4_tangent.py NAME P [keepO] [fixzeros] [nosecond]` | laptop for `zhang 10` and `rk4 4` (30 s); workstation for `e12s 12` (11 min) and `d14f 14` (up to 1 h) | `logs/t4_*.log` |
| al along Zhang's family | `python3 t4_tangent.py zhang 10 keepO fixzeros savekernel`; `python3 t6_alphavar.py` | laptop, 30 s | `logs/t6_alphavar.log` |
| A - diag(A) | `python3 t5_diag.py` | laptop, 72 s | `logs/t5_diag.log` |

The workstation copy is `rk_erk_dirk_map_b/repo/` (the needed method files at their repository paths plus these
scripts); PIDs in `rk_erk_dirk_map_b/pids.txt` there.

## Positive and negative controls

RK4: F_2 by hand; tangent dimension 2 and no second-order condition. Zhang (10,11): four perturbed entries break the
order conditions at the size of the perturbation. Explicit partners reach full order in the A - diag(A) test and have
al = 0, c_4 = c_5. Second derivatives checked against finite differences in every `t4` run.

## Methods stored

`methods/zhang_dirk_s11_p10_exact120.txt`: Zhang's DIRK (10,11) printed to 120 digits from his exact export (not a
new method).
