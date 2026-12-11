# Check A of realization/rkn/order8/NOTES.md (Section 2): notes

Results, method and files: see `CHECK.md` (verdict: holds; no corrections to Section 2).
- [P] Lemma 6', Lemma 7, structure equations, inequations, the 41 systems (SE_12 excluded by merging) and the N splits
  re-derived; exhaustive over C (hence R).
- [X] own enumerator `enum_dims.py` agrees with `equality_cases.py`; tests on 15 known methods (`tests_methods.py`) pass,
  negative controls fail as they should.
- [M bookkeeping] `coverage.py`: 41 of 41 systems settled modulo both primes with the splits as run; one missing
  output (`sN47k2bb`, 65521) rerun here: [1] (`ws/`).
Reproduce: `python3 enum_dims.py 8 7; python3 ablation.py; python3 tests_methods.py; python3 coverage.py` (laptop, < 30 s each).
Open: FF, ROWS, ROWSE could not be tested on known methods (no known method meets their hypotheses).
