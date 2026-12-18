#!/bin/bash
# aa_all.sh: msolve inputs for all unordered pairs of the five type A families of aa.py; prime P (default 1073741827), file prefix PRE
F=(IaF4 IbF4 IIaF4 IaF2 IbF4h)
for i in 0 1 2 3 4; do for j in $(seq $i 4); do python3 aa.py ${F[$i]} ${F[$j]} ${P:-1073741827} ms/${PRE}${F[$i]}_${F[$j]}.ms; done; done
