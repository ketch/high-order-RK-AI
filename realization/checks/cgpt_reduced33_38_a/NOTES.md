# Notes of check A: cgpt/order38 (209 stages) and cgpt/reduced33-38 (126-166 stages)

Date: 2026-12-12. Verdicts and numbered corrections: `CHECK.md`.

## Results (labels as in CHECK.md)

- [I] `cgpt/order38/run.sh` and `cgpt/reduced33-38/run.sh` (each order 33-38 separately) regenerate the stored tableaux
  byte for byte in scratch copies on the workstation; so does the README's `reduce.py` command for all nine
  intermediate archives. `order38/run.sh` only after raising the 58 s limit of `limited.py` (its constructor took
  710.8 s; correction 1). Logs agree with the authors' logs apart from timings (two reduced logs lack the audit line;
  correction 2).
- [P] The README arguments hold: the row identity b^T A = b^T (I-C) of the order-18 seed from 39 word columns and
  the order-18 conditions, c_39 = 1, the reflected generalized system and its pairing, psi_i, the chain, the
  variable-node pencil (adjugate argument), the fixed preparations, the dense-order-18 predictor, the valuation
  argument, the order-38 predictor's Q and interpolation remainder, Theorem E's parameters and every stage count.
- [X] Own rational computations (`code/arguments.py`): dimension counts of all six adjoints and of the dense-18
  predictor, the rank-18 claim on P_17, the regeneration table counts, the order-38 Q (nonsingular moment system,
  squarefree, 13 real roots in (0,1), not at other nodes), remainder bookkeeping, marks and totals.
- [N] Reflection identities of the order-18 seed (to 5e-173; control fails at |w|+j = 18); the four order-38
  integration rows exact on P_21 at 400 digits; the authors' series tests; own tree tests of the stored tableaux.

## Files

- `CHECK.md`: verdicts, corrections, details.
- `code/arguments.py`: exact checks of the counting and polynomial arguments (laptop, 4 s). Log `logs/arguments_laptop.log`.
- `code/reflection18.py SEED18.txt`: numerical test of the reflected order-18 seed (workstation, 18 s). Log
  `logs/workstation/b2_reflection18.log`.
- `code/tableau_check.py FILE STAGES ORDER NRANDOM SEED`: own tree test (copied unchanged from
  `../cgpt_orders33_37_a/code/`). Logs `logs/workstation/trees_*.log`.
- `code/sympy_timing.py`: timing of the SymPy steps of `method37.py`/`method38.py`. Log `logs/workstation/sympy_timing.log`.
- `code/prepare.sh` (scratch copies, limit 58 -> 1800 s), `code/launch.sh` (run.sh runs), `code/batch2.sh` (seeds,
  reflection test, the nine `reduce.py` regenerations with `cmp`), `code/trees.sh`: workstation launchers; they assume
  a folder `~/rk_cgpt_red38_a/` with scratch copies `repo60`, `repo61` of `cgpt/`, `realization/`, `search/`.
- `logs/workstation/`: all workstation logs (run.sh runs with `/usr/bin/time -v`, `b2_*`, `status_*`).

## How to reproduce

In a scratch copy of the repository (never in `cgpt/` itself): `sh cgpt/order38/run.sh` after changing
`limited.py 58` to `limited.py 1800` in it (with SymPy 1.12 on the workstation); `sh cgpt/reduced33-38/run.sh 33` ...
`38`; `python3 -B cgpt/reduced33-38/reduce.py ORDER SEEDS DEGREE OUT [direct]` for the nine rows of the README table
(SEEDS: folder with `seed14.txt`, `seed18.txt` from `realization/checks/order14_nonlinear/certify.py ... 195` and
`cgpt/order33/seed18.py`). Then `python3 -I code/arguments.py`, `python3 -I code/reflection18.py SEEDS/seed18.txt`,
`python3 -I code/tableau_check.py search/solutions/s166_p38_reduced_1.txt 166 38 40 166` (likewise for the others).

## Open

- The scaling algebra of `parts.join` and the generalized-system code of `cgpt/order27/construct.py` were read in the
  parts used, not rederived line by line (as in the previous check); the tree and series tests test them.
- The seed certificates and Theorem E are quoted from earlier checks.
- `cgpt/exact33-34/` (122 and 131 stages, mentioned in the reduced README) is not part of this check.
