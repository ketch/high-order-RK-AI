#!/bin/bash
# tests43.sh FILE STAGES TAG (from the repository root) : both all-trees tests, structure, perturbation of a_30,20 by 1e-40
D=realization/dirk/order21; T=realization/checks/tools
{ for s in 1 5; do python3 $T/forest_random.py $1 $2 21 $s 130; done; python3 $T/series_test_own.py $1 $2 21; } > $D/logs/tests_$3.log
python3 $D/structure.py $1 10 $2 > $D/logs/structure_$3.log
python3 - $1 $D/tmp/perturbed_$3.txt <<'PY'
import sys
from mpmath import mp, mpf
mp.dps=150; o=open(sys.argv[2],'w')
for l in open(sys.argv[1]):
    w=l.split()
    if w[:3]==['a','30','20']: l='a 30 20 '+mp.nstr(mpf(w[3])+mpf(10)**-40,125)+'\n'
    o.write(l)
PY
python3 $T/forest_random.py $D/tmp/perturbed_$3.txt $2 21 1 130 > $D/logs/perturbed_$3.log
tail -n 20 $D/logs/tests_$3.log $D/logs/structure_$3.log $D/logs/perturbed_$3.log
