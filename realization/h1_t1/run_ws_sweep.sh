#!/bin/bash
# workstation: killability sweep of the local counterexamples (sweep_c.py), one process per core, 16 GB cap
cd ~/h1_t1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
launch() { core=$1; tag=$2; shift 2
  nohup setsid bash -c "ulimit -v 16000000; taskset -c $core python3 -B sweep_c.py $* > logs/sweep_$tag.log 2>&1" < /dev/null > /dev/null 2>&1 &
  echo "$! $core sweep_$tag" >> pids.txt; }
launch 63 r2 2 8,9,10,11,12 3,-1,2,5,1/2,-3 1,2,3
launch 7  r3 3 8,9,10,11,12 3,-1,2,5,1/2,-3 1,2,3
launch 33 r4 4 8,9,10,11,12 3,-1,2,5,1/2,-3 1,2,3
launch 34 r5 5,6 9,10,11,12 3,-1,2,5,1/2,-3 1,2,3
