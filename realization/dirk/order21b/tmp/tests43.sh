#!/bin/bash
# tests43.sh FILE TAG (from the repository root) : both all-trees tests, structure, perturbation of a_30,20 by 1e-40 (after ../order21/tmp/tests43.sh)
D=realization/dirk/order21b; T=realization/checks/tools
{ for s in 1 5; do python3 $T/forest_random.py $1 43 21 $s 130; done; python3 $T/series_test_own.py $1 43 21; } > $D/logs/tests_$2.log
python3 realization/dirk/order21/structure.py $1 10 43 > $D/logs/structure_$2.log
python3 - $1 $D/tmp/perturbed_$2.txt <<'PY'
import sys
from mpmath import mp, mpf
mp.dps=150; o=open(sys.argv[2],'w'); n=0
for l in open(sys.argv[1]):
    w=l.split()
    if w[:3]==['a','30','20']: l='a 30 20 '+mp.nstr(mpf(w[3])+mpf(10)**-40,125)+'\n'; n+=1
    o.write(l)
assert n==1
PY
python3 $T/forest_random.py $D/tmp/perturbed_$2.txt 43 21 1 130 > $D/logs/perturbed_$2.log
