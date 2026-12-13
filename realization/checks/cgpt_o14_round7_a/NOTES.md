# Notes for check A of ChatGPT's round 7 (order 14, 24 stages, ordinary II-beta / II-beta)

Results and verdicts: `CHECK.md`. This file says how to reproduce.

## Reruns of ChatGPT's targets (laptop, a copy of `cgpt/order14-24/`)

```sh
SRC=<copy of cgpt/order14-24>; BUILD=<empty directory>
(cd $SRC && sh bb/round5/build.sh $BUILD)          # FLINT 3.6.0
cd $SRC/bb/round7
sh run_all.sh quick                                # Node.js and Python 3 (SymPy, NumPy)
sh run_all.sh compare /tmp/rk7                     # pilot data; check /tmp/rk7/SHA256SUMS first
sh run_all.sh replay $BUILD /tmp/rk7 1000003
sh run_all.sh replay $BUILD /tmp/rk7 1000033
```
Output: `logs/rerun_laptop.log` (identical to `cgpt/order14-24/bb/round7/checks.log` for these targets).

## Own checks (scripts in `code/`)

1. Export the original equations: `sh code/run_export.sh $SRC $BUILD OUT.json` (gives `code/iib_eqs.json`).
2. Validate the own implementation against lift.py modulo 1009: `sh code/validate_modp.sh $SRC $BUILD code/iib_eqs.json`
   (`logs/validate_modp.log`).
3. Symbolic checks: `python3 code/scaled_rows.py`; `python3 -c "import origin_quartic"` (run in `code/`).
4. Numerical orders [N] (run in `code/`; FOLLOW_DPS sets the working precision):
   - `python3 cubic_numeric.py .` (120 digits; `logs/cubic_numeric.txt`);
   - infinite-scale arcs: `python3 make_dump.py $SRC/bb/round7/boundary.js DIR/boundary_dump.js`, copy
     `boundary.json` to DIR, `node DIR/boundary_dump.js > arcs.json`, then
     `FOLLOW_DPS=300 python3 arcs_numeric.py . arcs.json` (`logs/arcs_numeric.txt`, about 1 minute);
   - X = 0 groups: `FOLLOW_DPS=200 python3 origin_numeric.py .` (`logs/origin_numeric.log`, about 2 minutes);
   - random search for scale-zero centers: `FOLLOW_DPS=80 python3 zero_search.py . A|B SEED NSTARTS OUT.jsonl`,
     then `python3 summarize_zero.py OUT*.jsonl` (`logs/zero_search_summary.txt`) and
     `FOLLOW_DPS=100 python3 tx_centers.py . B*.jsonl` (`logs/tx_centers.txt`). Run on the workstation
     (5 single-threaded jobs, about 25-40 minutes, under 100 MB each).
5. Recheck of the pilot's characteristic samples against the fitted array [M]:
   `python3 code/recheck_charfit.py 1000003 char-1000003.npy char-1000003-*.txt` with the pilot's raw sample files
   (workstation folder of the round-6 pilot); `logs/recheck_charfit_1000003.log`.

## Open

- The upper bound d <= 14,757 (no certificate yet) and the 373 unassigned zero contributions (36 over k = infinity,
  140 at k = 0, 104 at k = 1, 9 at k = 2, 42 at each root of 6k^2 - 15k + 10, if d = 14,757).
- Our random search is evidence only; the counts 110, 80, 12, 24 rest on boundary.js's residue certificates.
