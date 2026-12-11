#!/bin/sh
# controls of the series test: one entry of the exported tableau changed by 1e-40 (j = 0: b_i); each must fail below order 31
T=../repo/realization/certify30/data/out30/tableau.txt
for p in 100,99,1e-40 47,20,1e-40 60,59,1e-40 100,0,1e-40 5,0,1e-40; do
  echo "=== perturb $p"; python3 -B series30.py $T 150 30 1 perturb=$p 2>&1
done
