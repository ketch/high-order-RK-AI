#!/bin/bash
# workstation: second sweep (lam = 0 for x' = 2; x' = 1 family), one process per core, 16 GB cap
cd ~/h1_t1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
launch() { core=$1; tag=$2; shift 2
  nohup setsid bash -c "ulimit -v 16000000; taskset -c $core python3 -B sweep_c.py $* > logs/sweep_$tag.log 2>&1" < /dev/null > /dev/null 2>&1 &
  echo "$! $core sweep_$tag" >> pids.txt; }
launch 63 x2l0 2,3,4,5 8,9,10,11,12 0 1,2,3 cand_c.py
launch 7  x1r2 2 7,8,9,10,11,12 3,-1,2,5,1/2,0 1,2,3 cand_x1.py
launch 33 x1r3 3,4 7,8,9,10,11,12 3,-1,2,5,1/2,0 1,2,3 cand_x1.py
launch 34 x1r5 5,6 8,9,10,11,12 3,-1,2,5,1/2,0 1,2,3 cand_x1.py
