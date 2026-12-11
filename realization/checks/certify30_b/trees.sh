#!/bin/sh
# tree test by spans on the joined tableau enclosure of own30.py, then negative controls (one entry changed)
export PYTHONPATH=$HOME/rk_certify28/pylib
python3 -B own_trees30.py own_theirs.json 1200 30
for p in 100,99,1e-100 60,30,1e-150 30,10,1e-200 0,50,1e-150 0,1,1e-200; do
  echo "=== perturb $p"; python3 -B own_trees30.py own_theirs.json 1200 30 perturb=$p 2>&1 | grep -E "NEGATIVE|RESULT|Error" | tail -2
done
