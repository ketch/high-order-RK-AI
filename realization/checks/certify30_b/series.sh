#!/bin/sh
# series test on the exported tableau (150 digits), three systems; then controls with one entry changed
T=../repo/realization/certify30/data/out30/tableau.txt
python3 -B series30.py $T 150 30 3
for p in 100,99,1e-120 47,20,1e-120 0,100,1e-120; do
  echo "=== perturb $p"; python3 -B series30.py $T 150 30 1 perturb=$p 2>&1 | grep -E "NEGATIVE|orders 1" | tail -2
done
