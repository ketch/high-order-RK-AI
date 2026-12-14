#!/bin/sh
# Run from the folder o14_simpl_misc_a: sh code/run_all.sh   (Python 3, sympy 1.14; laptop, about 30 s)
set -e
for c in c1_newton c1_disjoint c1_divisor c2_pairing c3_endpoint; do
  python3 code/$c.py >| logs/$c.log 2>&1
  tail -1 logs/$c.log
done
