#!/bin/bash
# workstation job 3: exact rational parallel methods s*_pipe_exact.txt (orders 10-20) at P = p and p+1, new tool;
# the first implementation (zhang_review_b/code/spancheck.py, unchanged) at P = p+1 for comparison
set -u
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
ulimit -v 16777216
echo "start $(date -u)"
D=../../../parallel/high_order/methods
OLD=../../zhang_review_b/code/spancheck.py
for f in $D/s*_pipe_exact.txt; do
  p=$(basename $f | sed 's/^s[0-9]*_p\([0-9]*\)_.*/\1/')
  python3 spancheck.py $f $p --dims
  python3 spancheck.py $f $((p+1))
  python3 $OLD $f $((p+1))
done > logs/pipe_exact.log 2>&1
echo "end $(date -u)"
