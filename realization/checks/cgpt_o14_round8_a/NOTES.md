# Notes for check A of ChatGPT's round 8 (order 14, 24 stages, ordinary II-beta / II-beta)

Results and verdicts: `CHECK.md`. This file says how to reproduce.

## Reruns of ChatGPT's targets (workstation, Linux, a copy of `cgpt/order14-24/`)

FLINT 3.6.0, GMP with gmpxx, GCC 13.3, Python 3.12.3 in a venv with SymPy 1.14.0, NumPy 2.3.4, python-flint 0.9.0,
mpmath 1.3.0 (gmpy2 backend). ChatGPT tested on macOS with Python 3.13.9; the output is identical apart from times.

```sh
SRC=<copy of cgpt/order14-24>; W=<empty directory>
cd $SRC/bb/round8
sh run_all.sh $W build        # logs/rerun_build_workstation.log
sh run_all.sh $W curve        # } logs/rerun_curve_check_workstation.log
sh run_all.sh $W check        # }
sh run_all.sh $W pencil       # logs/rerun_pencil_workstation.log
sh run_all.sh $W prime 1000033   # logs/rerun_prime1000033_workstation.log
```
If FLINT is not in a system location: `PKG_CONFIG_PATH`, `C_INCLUDE_PATH`, `CPLUS_INCLUDE_PATH`, `LIBRARY_PATH`,
`LD_LIBRARY_PATH` pointing to the FLINT prefix (pkgconf then drops the `-I`/`-L` flags, which is harmless).
The `content` and `height` targets (discovery only, [M]/[H]) were not rerun.

## Own checks (scripts in `code/`)

1. `python3 code/curve_point.py $W/iib $W/curveq` (30 s): exact evaluation of the raw norm
   Res_D(E, Res_c(P, Q)) at three rational points with own row formulas and own inverse moment matrix; ratio to
   (forced product) * C is the same constant [X]. `logs/curve_point.log`.
2. `python3 code/line_irred.py $W/curveq` (5 s): C on the line k = 2X + 3 has degree 612 and is irreducible over
   Q; with total degree 612 this proves C irreducible [X]. `logs/line_irred.log` (also the degrees and content).
3. `python3 code/origin_derive.py $W/iib` (about 1 minute): symbolic rederivation of the section "The remaining 32
   branches at zero" [X]. `logs/origin_derive.log`.
4. Numerical sheet following [N]: compile `code/cpolyroots.c` next to `code/sheets.py`
   (`cc -O2 cpolyroots.c -o cpolyroots -lflint -lgmp -lmpfr`), then for each fibre
   `python3 code/sheets.py $W/curveq code/iib_eqs.json FIBRE EPS_EXP DPS STEP OUT.json` and
   `python3 code/analyze_sheets.py OUT.json`. Runs used: FIBRE 2 with (40, 500, 100) (an earlier version of the script, see CHECK.md 3.3);
   FIBRE 1, 0, inf, q+, q- with (20, 1500, 100). Single-threaded, up to 1.5 hours and under 1 GB each (fibre 0 the longest).
   `origeq.py` and `iib_eqs.json` are copies of the round-7 check A files (`realization/checks/cgpt_o14_round7_a/code/`).
   Logs: `logs/sheets_FIBRE.log` (roots and checks), `.analysis` (grouped sums and per-sheet histograms), `.json`
   (all per-sheet data). `code/fibre_sqf.py` gives the exact special fibres (`logs/fibre_sqf.log`).

## Open

- Numerical confirmation of the 84 at k = 0, X -> 0 and of the 28 at k = infinity, X/k -> 3/2: needs a smaller offset
  (e.g. 2^-40) and about 3,000 digits; the root finding and tau evaluation then take several hours per fibre.
- The completeness test of the far simple sheets at the q fibres and at infinity (CHECK.md 3.3, caveats).
- The upper bound d <= 14,757 (not part of this round's claims).
