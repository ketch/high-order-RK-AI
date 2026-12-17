#!/bin/bash
# launch_tr2.sh: 16 trust-region runs (well-conditioned residual JOIN=2) on CPUs 16..31, seeds 61..76; PIDs in pids_tr2.txt
cd ~/rk_explicit20both/explicit20both || exit 1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 DPS=60 JOIN=2
: > pids_tr2.txt
i=0
for sd in $(seq 61 76); do
  IY=$((sd % 4)); cpu=$((16+i)); taskset -c $cpu python3 -u solve_tr.py $sd $IY 1000 out/zeros.jsonl > out/u${sd}_y${IY}.log 2>&1 &
  echo $! >> pids_tr2.txt; i=$((i+1))
done
wait
