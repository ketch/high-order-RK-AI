#!/bin/sh
for p in 20,10,1e-200 47,30,1e-200 60,59,1e-200; do
  echo "=== perturb $p"
  python3 -B own_trees.py tableau28_fixed.json 1500 8 28 perturb=$p 2>&1 | grep -E "NEGATIVE|Error|order" | tail -4
done
