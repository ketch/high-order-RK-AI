#!/bin/bash
# Reproduction of check o14_a2_endorders_b (run from this code/ folder; python with python-flint 0.9 and sympy).
# Times are single-core times on the workstation.  Memory caps as used.
set -e
PY=${PY:-../venv/bin/python}
mkdir -p ../data ../logs ../ctl
python3 forms.py ../../o14_a2_quartic_b2/central.json            # forms equal to an independent regeneration; constant sections
$PY buildM.py ../data/M.json                                      # 70x70 hyperplane matrix M(w,u), row w-degrees sum to 175
# exact grid values and Y-interpolation (about 2 s per w0; three ranges in parallel)
(ulimit -v 8000000; $PY grid.py ../data/M.json ../data/grid 2 62) &
(ulimit -v 8000000; $PY grid.py ../data/M.json ../data/grid 62 122) &
(ulimit -v 8000000; $PY grid.py ../data/M.json ../data/grid 122 180) &
wait
(ulimit -v 16000000; $PY interp_w.py ../data/grid ../data/polys.pkl)  # exact w-interpolation, 2 check nodes
(ulimit -v 16000000; $PY puiseux.py ../data/polys.pkl ../data/tree.pkl 20) > ../logs/puiseux_tree.log
# per-sheet orders (branch indices as in the tree log); precision 100, and 260 for the two e = 4 branches
for x in 0 1; do
  (ulimit -v 16000000; $PY sheets.py ../data/polys.pkl $x 100 all ../data/sheets_w${x}_N100.json) > ../logs/sheets_w${x}_N100.log
  (ulimit -v 24000000; $PY sheets.py ../data/polys.pkl $x 260 18 ../data/sheets_w${x}_N260_b18.json) > ../logs/sheets_w${x}_N260_b18.log
  $PY summarize.py $x ../logs/sheets_w${x}_N100.log ../logs/sheets_w${x}_N260_b18.log
done
# controls
$PY test_I.py 1; $PY test_I_design.py; $PY test_Q.py; $PY test_puiseux.py
for k in 1 2 3 10 20 40; do PERTURB=$k $PY sheets.py ../data/polys.pkl 0 60 2 > ../ctl/perturb_b2_k$k.log; done
