#!/bin/sh
# tree test by spans, rank threshold 2^-650 (working precision 1200 bits), then controls with b_i changed and one a_ij
export PYTHONPATH=$HOME/rk_certify28/pylib
python3 -B own_trees30.py own_theirs.json 1200 30 650
for p in 50,0,1e-150 1,0,1e-200 30,10,1e-200 100,99,1e-100; do
  echo "=== perturb $p"; python3 -B own_trees30.py own_theirs.json 1200 30 perturb=$p 650 2>&1 | grep -E "NEGATIVE|RESULT|Error" | tail -2
done
