#!/bin/bash
# usage: launch.sh CORE K1 [K2 ...]   runs the warm-started beam (B = 20, seed 1, macro 2-6) for each K in turn on one core
CORE=$1; shift
cd ~/rk_constants_diag/gs
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 GS_MACRO=2,3,4,5,6
PY=$HOME/rk_gamesearch2/venv/bin/python
for K in "$@"; do
  echo "start k=$K $(date +%FT%T)" >> logs/progress.txt
  systemd-run --user --scope -q -p MemoryMax=16G -p MemorySwapMax=0 taskset -c $CORE /usr/bin/time -f "k=$K %e s maxRSS %M KB" $PY warm.py opening/op20.json $K 20 1 1.0 1,2,3 -1 2 1 1 res/wm${K}.json > logs/wm${K}.log 2>&1
  echo "end k=$K $(date +%FT%T)" >> logs/progress.txt
done
