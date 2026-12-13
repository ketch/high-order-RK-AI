# Notes: check A of branch 2 (order 14, 24 stages, A1 with neither central endpoint)

The verdict, the step-by-step check and the reproduction are in `CHECK.md`. This file lists the files.

## Results (labels as in CHECK.md)

- Branch 2 of `cgpt/order14-24/README.md` is excluded over characteristic zero, given README Sections 1-7 and the
  one-end exclusions of `interior/end_checks/` [P, X, Q]; no error found.
- Own computations from the README definitions (FLINT, own code): H(k) modulo 65537 with all squarefree layers equal to
  `checks.log` (simple layer 1,728) [M]; all 1,728 simple triples fail the opposite prefix, tested in every residue
  field of the simple layer [M]; hyperplane degree 123, content 588 and all 26 flag degrees d_I at 65537 and 1000003
  [M]; weights e_I; flag charge 2,066 [M]; symbolic identities (K, inverse pairing, u_1 formula, two-node moments,
  rank-loss second differences, cofactor orders) [X]; README Section 7 rank-five exceptions in A1 [X].

## Files

- `code/run_branch2.sh`: branch-2 subset of `interior/run_all.sh` and `last_pair/run_checks.sh` (same commands, B-B,
  A2-only and round-three steps omitted, continues after a failing step and records it); `code/launch_ws.sh`
  (workstation launcher, memory-capped, one core); `code/compare_log.py` (compares the rerun log with `checks.log`).
- `code/export_modp.py`: writes C(k, x) and v_1..v_5 from `end_checks/remaining.json` modulo a prime.
- `code/indep.c`: modes H (projection H and its layers), D (moving degrees d_I), E (weights e_I), S (rational simple
  roots), T (planted controls of the opposite-prefix equations). `code/indep_fq.c`: the simple-layer test over every
  residue field, with planted (T) and layer-10 negative controls. `code/flag_count.py`: m_I and the flag charge.
- `code/formulas.py`, `code/rank5.py`: symbolic checks (sympy).
- `logs/`: outputs of all of the above; `logs/ws/`: the workstation rerun (if present).
- `src_manifest.sha256`: SHA-256 of the checked copy of `cgpt/order14-24/`.

## Reproduce

Laptop (FLINT 3 via pkg-config): `python3 code/export_modp.py <remaining.json> 65537 regular_65537.txt`;
`cc -O2 $(pkg-config --cflags flint) code/indep.c $(pkg-config --libs flint) -o indep` (same for `indep_fq.c`);
`./indep H regular_65537.txt H_65537.poly` (about 90 s); `./indep_fq regular_65537.txt H_65537.poly` (about 35 s,
0.9 GB); `./indep D regular_65537.txt 12`; `./indep E 65537 9`; `python3 code/flag_count.py D.log E.log`;
`./indep T 1000003 3`; `./indep_fq T 65537`; `python3 code/formulas.py`; `python3 code/rank5.py`.
Workstation: copy `cgpt/order14-24/` (plus `realization/one_more/order12/` and the three
`search/solutions/s25_p14_realization_*.txt` for the controls) into a folder with the repository layout and run
`code/launch_ws.sh <cpu>`.

## Reproduction state

Workstation rerun of the branch-2 programs complete (58 min, 413 MB peak): 108 of 109 steps pass; `curves.py` fails
under SymPy 1.12 (library version) and passes on the laptop (SymPy 1.14) with output identical to `checks.log`.
Own H and simple-layer test at 786433 done on the workstation (4 min, 58 MB). No jobs running.

## Open

Not re-derived here: README Section 6 (nonzero central masses via the stage exchange) and the classification of
rank-five quintics in Section 7 (hand arguments, read), and the individual one-end exclusions of `end_checks/`
(rerun only).
