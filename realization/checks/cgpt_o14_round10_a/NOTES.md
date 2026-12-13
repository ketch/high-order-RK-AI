# Notes for check A of ChatGPT's round 10 (order 14, 24 stages, ordinary II-beta / II-beta)

Results and verdicts: `CHECK.md`. This file says how to reproduce.

## Results (summary, labels as in CHECK.md)

- Replay of all four targets identical to ChatGPT's `checks.log` [R, X].
- Round-9 local rules and identities [P, X]; divisor sums sum b = -4883, sum p = 108 recomputed [X]; the
  delta-zero argument [P, X]; permutation bounds for the scale-zero table and the origin [P, X].
- Local intersection numbers at the recurrence centres q and j and the pure centres, and the total number of
  delta zeros, agree with the listed data [M].
- All 78 Newton branches have an exact delta order [X, patched rerun].
- deg c <= 72 for I-beta and II-alpha [P, X].
- Verdict: deg tau <= 14,757 holds given the quoted inputs; three minor remarks.

## Replay (workstation, Linux)

FLINT 3.6.0 (the install used by the round-8 checks, read-only), GMP, GCC 13.3, Python 3.12.3 with SymPy 1.14.0,
NumPy 2.3.4 (the round-8 check venv). Copy `cgpt/order14-24/` to SRC; curveq and iib from the round-8 build in R8.

```sh
code/run_target.sh W small arcs newton total     # wraps: cd SRC/bb/round10; sh run_all.sh W R8 <target>
python3 code/compare_logs.py logs/rerun_all_targets_workstation.log cgpt/order14-24/bb/round10/checks.log
```
`logs/rerun_all_targets_workstation.log` (with /usr/bin/time output), `logs/branch_outputs/` (the out-* and arc-*
files of the work directory). 8.2 CPU-minutes, peak 456 MB.

## Own checks (scripts in `code/`)

1. `python3 code/own_count.py logs/branch_outputs` (laptop, 1 s): divisor sums from the branch outputs and the
   README statements. `logs/own_count.log`.
2. `python3 code/own_round9_identities.py` (laptop, 10 s): symbolic identities of round 9 and the C congruence.
   `logs/own_round9_identities.log`.
3. `python3 code/own_delta.py iib` (laptop, 20 s): the delta-zero argument. `logs/own_delta.log`.
4. `python3 code/own_perm_bounds.py` (laptop, 1 s): permutation lower bounds for v(h). `logs/own_perm_bounds.log`.
5. `python3 code/own_intersection.py curveq iib centres.json P` (workstation, numpy; a few minutes, under 1 GB):
   I_P(C, E3) at q and j modulo P = 1,000,003 (j only, q does not split), 1,000,159, 1,000,037.
   `logs/own_intersection_P.log`.
6. `python3 code/own_delta_degree.py curveq P` (workstation, under a minute): deg_k Res_X(delta, C) and
   I_P(C, delta) at the pure centres, P = 1,000,003 and 1,000,159. `logs/own_delta_degree.log`.
7. delta exactness on the Newton branches: copy the generated headers of the work directory to W2, apply
   `code/patch_delta_known.py W2/visit10.hpp`, then `code/run_dknown.sh` (recompiles all.cpp against W2 and
   reruns the 34 cases, 6 minutes). `logs/newton_delta_known.log` (78 lines with "dknown 1").
8. The contents removed by `prim` in degree72.py were printed by an instrumented copy (not kept): a^4 for I-beta,
   a(a-1) and a^4 for II-alpha, 1 for the scale polynomials.

## Open

- Not rechecked here: the first-pivot proof, the later-pivot elimination and the round-4 coverage argument
  (quoted, as in FINDINGS 232); the round-7 statement that tau is regular on the scale-zero branches (FINDINGS 232).
- The intersection-number checks are modulo primes; the hand counts they confirm (recurrence.md) are [P].
