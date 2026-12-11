#!/bin/sh
# negative controls of own_trees.py: one tableau entry changed; each run must stop with "does not contain 0"
for p in 70,50,1e-100 20,10,1e-200 89,88,1e-200 0,60,1e-150 0,5,1e-200; do
  echo "=== perturb $p"
  python3 -B own_trees.py tableau28_fixed.json 1500 10 12 perturb=$p 2>&1 | grep -E "NEGATIVE|Error|order" | tail -3
done
