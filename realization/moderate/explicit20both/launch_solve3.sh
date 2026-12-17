#!/bin/bash
# launch_solve3.sh: LM runs of solve.py on the CPUs given as arguments (seeds 41..), PIDs appended to pids_solve3.txt
cd ~/rk_explicit20both/explicit20both || exit 1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 DPS=70
sd=41
for cpu in "$@"; do
  IY=$((sd % 4)); taskset -c $cpu python3 -u solve.py $sd $IY 1000 out/zeros.jsonl > out/w${sd}_y${IY}.log 2>&1 &
  echo $! >> pids_solve3.txt; sd=$((sd+1))
done
wait
