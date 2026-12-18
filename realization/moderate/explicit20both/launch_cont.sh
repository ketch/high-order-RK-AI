#!/bin/bash
# launch_cont.sh: continuation and restarts from the best checkpoints (snap/), CPUs 16..31; PIDs in pids_cont.txt
cd ~/rk_explicit20both/explicit20both || exit 1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 DPS=60 JOIN=2
: > pids_cont.txt
cpu=16
for c in "72 0" "164 0" "64 0" "70 2"; do set -- $c; ck=snap/ckpt_$1_$2_2.txt
  for H in 0.05 0.01; do
    START=$ck H0=$H taskset -c $cpu python3 -u cont.py $((1000+$1)) $2 out/zeros.jsonl > out/h$1_y$2_H$H.log 2>&1 & echo $! >> pids_cont.txt; cpu=$((cpu+1))
  done
  START=$ck taskset -c $cpu python3 -u solve_tr.py $((2000+$1)) $2 1000 out/zeros.jsonl > out/k$1_y$2_tr.log 2>&1 & echo $! >> pids_cont.txt; cpu=$((cpu+1))
  START=$ck taskset -c $cpu python3 -u solve.py $((3000+$1)) $2 1000 out/zeros.jsonl > out/k$1_y$2_lm.log 2>&1 & echo $! >> pids_cont.txt; cpu=$((cpu+1))
done
wait
