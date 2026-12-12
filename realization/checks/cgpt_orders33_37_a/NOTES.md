# Notes of check A: cgpt orders 33-37

Date: 2026-12-12. Verdicts and corrections: `CHECK.md`.

## Results (labels as in CHECK.md)

- [I] All six `run.sh` regenerate the stored tableaux byte for byte (orders 36 and 37 only after raising the 58 s
  wall-time limit of `limited.py` in a scratch copy; correction 1). Logs agree with the authors' logs apart from
  timings, except one print line of order 36 (correction 2).
- [P] The README arguments hold: the order-33 midpoint argument, the preparation counts, the adjoint chain, the
  order-34 basis, the interpolation-remainder argument of orders 35-37, the stage counts and Theorem E's parameters.
- [X] Own rational computations: midpoint functional and its control, int_0^1 w at order 34, the moment polynomials Q
  (nonsingular systems, squarefree, all roots real in (0,1), separated from the other nodes), the dimension counts.
- [N] Integration rows of orders 35-37 exact on P_{n-1} (400 digits); reflection identities of the order-14 seed;
  order conditions of the stored tableaux on all trees through order 8 and 45 trees per order up to p+1.

## Files

- `code/arguments.py`: exact checks of the polynomial arguments (laptop, about 20 s). Log `logs/arguments_laptop.log`.
- `code/reflection.py`: reflection identities of the order-14 seed (laptop, 3 s). Log `logs/reflection_laptop.log`.
- `code/tableau_check.py FILE STAGES ORDER NRANDOM SEED`: own tree test of a stored tableau (workstation, minutes).
  Logs `logs/workstation/trees_*.log`.
- `code/launch.sh`, `code/go.sh`, `code/trees.sh`: the workstation launchers (`ulimit -v` 16 GB,
  `nohup setsid`). They assume a folder `~/rk_cgpt33_37_a/` with scratch copies `repo60` ... `repo63` of the
  repository (`cgpt/`, `realization/`, `search/`).
- `logs/workstation/run_*.log`: the six reproduction runs (with `/usr/bin/time -v`).

## How to reproduce

From the repository root, in a scratch copy (the scripts write only into a `mktemp -d` folder, but `cgpt/` must not be
touched): `sh cgpt/order33/run.sh`, `sh cgpt/order33/run.sh 128`, `sh cgpt/order34/run.sh`, ... `sh cgpt/order37/run.sh`.
With SymPy 1.12, change `limited.py 58` to `limited.py 600` in `cgpt/order36/run.sh` and `cgpt/order37/run.sh` of the copy.
Then `python3 -I realization/checks/cgpt_orders33_37_a/code/arguments.py` and
`python3 -I .../code/reflection.py search/solutions/s25_p14_realization_small.txt`, and
`python3 -I .../code/tableau_check.py search/solutions/s127_p33_dense17_1.txt (removed 2026-12-12; see realization/cleanup/METHODS.md) 127 33 40 127` (likewise for the others;
seed = number of stages).

## Open

- The scaling algebra of `parts.join` was read but not rederived line by line (tested only through the tree and series
  tests). The seed certificates are quoted from their checks, not rerun beyond what run.sh does.

The workstation scratch copies were deleted after the runs; the workstation folder keeps only the scripts and logs.
