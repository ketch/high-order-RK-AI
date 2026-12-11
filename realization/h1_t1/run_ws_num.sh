#!/bin/bash
# workstation launch: numerical searches (numsearch2.py), one single-threaded process per core, 16 GB cap
cd ~/h1_t1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
launch() { core=$1; shift; tag=$1; shift
  nohup setsid bash -c "ulimit -v 16000000; taskset -c $core python3 -B numsearch2.py $* > logs/num_$tag.log 2>&1" < /dev/null > /dev/null 2>&1 &
  echo "$! $core $tag" >> pids.txt; }
mkdir -p logs
launch 63 x1d7n3 7 1 3 300 11
launch 7  x1d8n3 8 1 3 200 12
launch 33 x2d8n3 8 2 3 200 13
launch 34 x2d8n2 8 2 2 200 14
