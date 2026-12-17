#!/bin/bash
# launch_solve2.sh: 16 LM runs of solve.py (split one-sided Jacobian), CPUs 16..31; PIDs in pids_solve2.txt
cd ~/rk_explicit20both/explicit20both || exit 1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 DPS=70
: > pids_solve2.txt
i=0
for sd in 31 32 33 34; do for IY in 0 1 2 3; do
  cpu=$((16+i)); taskset -c $cpu python3 -u solve.py $sd $IY 1000 out/zeros.jsonl > out/q${sd}_y${IY}.log 2>&1 &
  echo $! >> pids_solve2.txt; i=$((i+1))
done; done
wait
