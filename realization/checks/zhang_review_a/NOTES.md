# Check A of `realization/zhang_review/` (quotations and arguments): notes

Date: 2026-12-11. The results, verdicts and corrections are in `CHECK.md`; this file lists how to reproduce them.

- Verdicts: GENERAL.md holds with corrections (the single-prime characteristic-transfer test of its Section 1.3 is
  false as stated [X, counterexample]); ERK.md holds; DIRK.md holds with corrections (the e_7 = 15 argument holds
  over the reals with the cap taken from `dirk14-width-twenty-terminal-one-cubic-normalization`).
- Scripts (laptop, each under 1 minute; Python 3 with numpy, scipy, sympy, mpmath):
  `python3 singleclock.py ../../one_more/order12_nonlinear/methods/s19_p12_small.txt 19`;
  `python3 leapfrog_small.py 4 4 20`, `... 5 6 20`, `... 5 7 10`;
  `python3 origin_row.py`; `python3 transfer_counterexample.py`.
  `logs/leapfrog_small.log` is from a first version of `leapfrog_small.py` (paths restricted to length at most p-1,
  60 starts, stopped by the 2-minute timeout); the other leapfrog logs are from the present version.
- Dates of Zhang's files: GitHub commit metadata (`logs/github_dates.log`), not push dates.
- Open: Zhang's leapfrog census proof and the 667 `erk12-nineteen-*` notes that state no spread hypothesis were not
  read line by line.
