#!/bin/bash
# launch_cont2.sh: the continuation runs of launch_cont.sh (after a syntax fix), CPUs 16,17,20,21,24,25,28,29; PIDs appended to pids_cont.txt
cd ~/rk_explicit20both/explicit20both || exit 1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 DPS=60 JOIN=2
set -- 16 17 20 21 24 25 28 29; i=1
for c in "72 0" "164 0" "64 0" "70 2"; do set -- $c; ck=snap/ckpt_$1_$2_2.txt
  for H in 0.05 0.01; do
    cpu=$(echo 16 17 20 21 24 25 28 29 | cut -d" " -f$i); i=$((i+1))
    START=$ck H0=$H taskset -c $cpu python3 -u cont.py $((1000+$1)) $2 out/zeros.jsonl > out/h$1_y$2_H$H.log 2>&1 & echo $! >> pids_cont.txt
  done
done
wait
