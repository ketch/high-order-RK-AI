#!/bin/bash
# Run in a directory holding middle_cut.py and case_I_I.py.  Needs: Singular, and python with sympy + python-flint.
#   SING=/path/to/Singular PY=/path/to/python bash run_all.sh > run_all.log 2>&1
set -eu
ulimit -v 33554432; export OMP_NUM_THREADS=1
$SING -q -c 'system("version");quit;'
$PY middle_cut.py monomial
rm -rf cases; $PY middle_cut.py write cases
for f in cases/*.sing; do timeout 1200 $SING -q "$f"; done | tee cases.out
test "$(grep -c ' UNIT$' cases.out)" = "$(ls cases/*.sing | wc -l)" && echo "ALL SINGULAR CASES UNIT: $(ls cases/*.sing | wc -l)"
SING=$SING $PY -u case_I_I.py
echo ALL DONE
