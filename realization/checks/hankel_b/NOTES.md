# Notes of checker B for `effective_order/hankel/NOTES.md` (2026-12-11)

Results, labels, verdict and how to reproduce: see `CHECK.md` in this folder. Short form:

- Verdict: **holds with corrections**.
- Generic profiles, the strata S_2..S_5, their dimensions, and W for generic beta, for beta in H, on the strata and
  at beta = 0 (p = 5..10) are reproduced [M, two primes].
- Stored methods [N, 80 digits, gap 7e-78 vs 2e-10]: profile classes, W <= s at all 150 methods, and W = s at the
  30 (7,7) methods are reproduced. The (8,9) split is 13/13/10, not 13/14/10.
- Lemma W as stated needs a <= j and a' <= k (the author's code has this condition).
- The classical-profile curve at p = 5, 6 is reproduced and found in closed form [X]. It does not extend to p = 7
  for generic th [X]. At p = 5 the classical locus also has a 2-dimensional part inside H [N].
- No methods were found (none were searched for). No workstation jobs are running. Workstation folder:
  `rk_chk_hankel_b` in the home folder (inputs and outputs of `stored_num.py`; the logs are copied to `logs/`).
