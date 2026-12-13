# Notes for check B of README Section 8 (order 14, 24 stages)

Results, labels, corrections and limits are in `CHECK.md`. This file records how to reproduce them.

## Reproduce

Python 3 with sympy 1.14 and python-flint 0.9 (a venv); msolve from current source for step 4. Run from
this folder, single-threaded, each step well under 1 GB except where noted.

1. `python s1_curve.py` -> `Pm.pkl` (P_1, P_2), log `logs/s1_curve.log`.
2. `python s2_shapes.py all`, then `python s2_shapes.py betaI`, `alphaII`, `quartic` (each under a minute)
   -> `shapes_*.pkl`, logs `logs/s2_*.log`.
3. `python s3_collect.py` -> `cands.txt` (adds the integers -5..2); `python s3_orbits.py cands.txt 1009`
   and `python s3_orbits.py cands.txt 3001` (a few minutes each; the degree-42 factor dominates);
   `python s3_orbits.py cands_deg14.txt 1009` (the README's degree-14 factor, m = 2);
   `python s3_controls.py`.
4. `python s4_v2chart.py 32003` writes `v2chart_32003.sing` (the system in Singular syntax);
   `python s4_v2chart_ms.py P` writes `v2chart_P.ms` from it (coefficients reduced mod P, no parentheses);
   `msolve -e 10 -t 1 -f v2chart_P.ms -o v2chart_P.out` (about 12 s per prime). The variant without the
   stage-seven equation on f drops the 13th polynomial of the file.
5. `python s5_v2lemmas.py`, `python s6_opposite_IaF4.py`.
6. `python s7_finite.py PATH/b1_polys.txt 1000003` (comparison with the branch-1 polynomials; modular
   finiteness check).

## Open

* An exact (characteristic-zero) elimination for valuation two, II-beta F4 with a_{11,10} = 0 (`CHECK.md`,
  Sec. 4). A Singular standard basis over Q of the same system (elimination order, saturation variable T)
  was stopped after 45 minutes without a result, at about 1.5 GB resident.
* The degree 5418 and the multiplicity bounds of README Sec. 8's last subsection (not used by branch 1).
