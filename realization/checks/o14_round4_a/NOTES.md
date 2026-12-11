# Notes: check A of ChatGPT's round four (order 14, 24 stages, A2)

Verdicts and details are in `CHECK.md`. This file says how to reproduce and what is open.

## Results (labels as in CHECK.md)

- [X] The eleven generators of the double-common-quartic outer chart (`a2_solver_input.py both 0 outer`) are, one by
  one, nonzero rational multiples of the polynomials regenerated here from their definitions.
- [P, R, M] quartic-certificate.md proves emptiness over Q-bar (hence 1 ∈ I over Q) given the quoted inputs; it is a
  proof, not a cofactor certificate. All its computational pieces were rerun on the copy (round-four checks and the
  round-three boundary, contact and endpoint scripts plus the msolve unit basis at 65,537) and agree with the document.
  `round3.log` is stale for two monomial-contact lines (it shows charges 5 and 6 at j = 4, 5; the current code and
  round3.md / quartic-certificate.md give 6 and 8, total 22); no log in ChatGPT's folder records
  `a2_quartic_endpoints.py`; my rerun is in `logs/rerun_quartic_round3.log` and matches the text of quartic-certificate.md.
- [R] `round4/checks.sh` rerun: output identical to round4.log apart from timing lines.
- [X] Own checks of the exact cover (identities with regenerated central forms; P primitive over Q[w]).
- [X] Own Newton–Puiseux tree and own computation of all 19 order rows: identical to round4.log; totals 240 and 833.
- [P, X] Reflection invariance of the central system and of the tails (exact); reflection identity for Psi^reg.
- [P] Logic of the exclusion, the pivot argument, the weights d/e, the "no height assumption" claim: correct.

- Not obtained: an explicit cofactor identity for the eleven generators (Singular std and slimgb over Q stopped after
  about 1.5 h and 1.1 h without finishing).
- Doubled precision (`logs/own_orders_N2.log`): every row minimum is attained by an exact order; totals 240 and 833 exact.

## Reproduce

Workstation folder `~/rk_chk_o14r4_a` (copy of this folder): `bash ws/run_round4_keep.sh WORK` (about 10 min, one
core), `bash ws/run_quartic_round3.sh WORK2` (about 3 min); then, with the venv python that has python-flint,
`python code/own_cover_checks.py WORK/integer-system` (about 2 min), `ROUND4_LOG=src/round4.log python
code/own_orders.py WORK/integer-system 150` (about 4 min). Laptop (seconds): `python3 code/regen_eleven.py
logs/eleven_generators_chatgpt.txt`, `python3 code/forms_check.py src/interior`.

## Open

- The seven B–B pairs (not part of this check; round4.md agrees they are open).
- README Sections 6–10 and the A2 notes that the exclusion quotes (CHECK.md Section 3) have not had an independent check.

`src/` is an unmodified copy of `cgpt/order14-24/` and should not be committed.
