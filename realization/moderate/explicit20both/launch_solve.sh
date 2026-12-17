#!/bin/bash
# launch_solve.sh: 15 LM runs of solve.py, CPUs 17..31 (workstation folder ~/rk_explicit20both/explicit20both); PIDs in pids_solve.txt
cd ~/rk_explicit20both/explicit20both || exit 1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 DPS=70
: > pids_solve.txt
i=0
for sd in 21 22 23 24; do for IY in 0 1 2 3; do
  [ $i -ge 15 ] && break
  cpu=$((17+i)); taskset -c $cpu python3 -u solve.py $sd $IY 400 out/zeros.jsonl > out/r${sd}_y${IY}.log 2>&1 &
  echo $! >> pids_solve.txt; i=$((i+1))
done; done
wait
