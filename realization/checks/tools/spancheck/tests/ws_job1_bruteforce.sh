#!/bin/bash
# workstation job 1: brute-force comparison on all cases, Zhang replay, small tower cases. Run from the tool folder.
set -u
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
ulimit -v 16777216
echo "start $(date -u)"
/usr/bin/time -v python3 tests/run_bruteforce.py > logs/bruteforce_all.log 2> logs/bruteforce_all.time
/usr/bin/time -v python3 tests/zhang_replay.py > logs/zhang_replay.log 2> logs/zhang_replay.time
for f in gauss3_tower_u_v gauss3_tower_planted; do
  python3 tests/run_alg_brute.py tests/inputs/$f.txt 7
done > logs/tower_small_brute.log 2>&1
echo "end $(date -u)"
