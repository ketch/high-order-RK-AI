#!/bin/sh
# sh run_all.sh 1 > results_1.log; sh run_all.sh 2 > results_2.log     One core; each part is limited to 55 s of CPU time.
set -e
ulimit -t 55
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
run() { echo "== $*"; python3 "$@"; }
if [ "$1" = 1 ]; then
run test_finite_q.py 9
run test_finite.py 12
run test_finite2.py widths
run test_finite2.py wrong
run test_finite2.py valuation
run test_finite2.py series 16 20 26 30 37 50
else
run test_sharp.py blocks
run test_sharp.py join
run test_sharp.py tableaux Q 7
run test_sharp.py tableaux P 12
run test_sharp.py noreflect
run test_sharp.py series 16 20 30 40
run test_sharp.py counts
run block_charge.py
run test_lower.py
run test_join.py
run check_numbers.py
fi
echo "ALL COMMANDS FINISHED"
