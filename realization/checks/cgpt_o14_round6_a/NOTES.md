# Notes: checker A of ChatGPT's round six (order 14, 24 stages, five B-B pairs)

Task: check `cgpt/order14-24/bb/round6/` (arguments and reproduction). Results and verdict: `CHECK.md`.

## Status (2026-12-12, 21:00 +03): complete

- Arguments: 9 p0 bound [P] (accepted), formal parts of the 12,600 bound [P, X], C_D != 0 [P], header elimination
  [P]. Own exact checks: header factorization and irreducibility of F_2335, F_2301 [X]; opening cubics [X];
  bidegrees from the export [X]; factored discriminant at random points modulo a 62-bit prime [M].
- Reruns on the workstation (check.sh build, critical, main; controls.py; collect.py --headers, full, --counts):
  output identical to checks.log; at most 3.5 min and 720 MiB per job.
- Counts after the round-5 queue ended: Ib 3,876 and IIa 3,806 accepted fibres (thresholds 3,031 / 2,963 with the
  bound I accept; 2,823 / 2,755 with 12,600; 3,864 / 3,796 with the round-5 bound): all pass.
- Conclusion: the five pairs with an I-beta or II-alpha source are excluded over characteristic 0, given the quoted
  inputs in CHECK.md Section 7.
- Workstation folder `~/rk_o14_round6_a/` (source copy, build and scratch in `w/`, about 160 MB; logs). No job is
  running. It can be deleted after the supervisor has looked at it.

## How to reproduce

Copy `cgpt/order14-24/` (check against `src_manifest.sha256`) to `~/rk_o14_round6_a/src/order14-24/` and `code/` to
`~/rk_o14_round6_a/code/`; then `CPUS="..." code/ws_run.sh build`, `checks`, `own` (after `checks`), `counts`
(after the round-5 queue has ended).

## Files

- `CHECK.md`: verdict per step, corrections, reproduction status.
- `code/`: `hfactor.c`, `simple_root.py`, `cubics.py`, `porteous.py`, `identities2x2.py`, `ibp.py`,
  `count_fibres.py`, `discpoints.c`, `bidegrees.py`, `ws_run.sh` (all mine).
- `logs/`: laptop outputs; `logs/ws/`: workstation outputs (with /usr/bin/time -v resources).
- `src_manifest.sha256`: SHA-256 of the checked copy of `cgpt/order14-24/`.
