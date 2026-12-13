# Notes: check A of the A2 one-end chart exclusions (order 14, 24 stages)

The report is `CHECK.md`. This file lists the files and how to reproduce.

## Result

[P, X, R, M, Q] The A2 one-end reduction of `cgpt/order14-24/README.md` Section 10.3 holds given the quoted inputs:
19 of the 20 one-end charts (ten openings x flags F4/F2) are excluded at one end over characteristic zero, and in
the remaining chart (ordinary II-beta F2) the isolated pencil bases and slices are excluded, so both ends of any A2
pair with independent central columns lie on the regular (48,29) curve or the common-quartic (3,3) cubic, the two
components used in round 4. Documentation corrections in CHECK.md Section 9 (a link to `bb/round7/a2.md` reported as broken; the file exists, added after the check copied the folder).

## Files

- `CHECK.md`: the check.
- `src_manifest.sha256`: SHA-256 of the checked copy of `cgpt/order14-24/`.
- `code/run_endcharts.sh`: one-end subset of `interior/run_all.sh` (rerun on a copy; records failing steps, time and
  peak memory per step).
- `code/identities.py`: independent exact identities (SymPy).
- `code/verify_table.py`: own-code check of the compact-curve residue table.
- `code/fp_sweep.py`, `code/summarize_sweep.py`: finite-field sweep of all 20 one-end systems (own code).
- `code/hensel.py`, `code/lift_passes.py`: p-adic lifting of F_p one-end points that pass the division test.
- `code/circuit_consistency.py`: control that sweep solutions satisfy ChatGPT's exported circuits.
- `logs/`: outputs (`logs/ws/` from the workstation).

## Reproduce

Laptop (quick): `python3 code/identities.py`, `python3 code/verify_table.py`, `cd code && python3 fp_sweep.py control`,
`python3 fp_sweep.py 23 all -v`, `python3 hensel.py 23 IIa F2 3 18 21 3 15 6`.
Workstation: `sh code/run_endcharts.sh COPY/order14-24` with `PY` = a Python with SymPy >= 1.13, FLINT 3 on
`PKG_CONFIG_PATH`/`LD_LIBRARY_PATH`, `LIMIT_SCALE=3`; `python3 fp_sweep.py P all -v` for each prime P, then
`python3 lift_passes.py logs/sweepv_*.log` and `python3 summarize_sweep.py logs/sweepv_*.log`.

## Open

Nothing in the A2 one-end step. The hand-off to round 4 uses the necessity of the cuts I and Q, which is quoted,
not checked, here and in both round-4 checks.
