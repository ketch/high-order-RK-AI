#!/bin/bash
# workstation launch of partial.py; cores 63, 7, 33, 34; 16 GB cap each
cd ~/h1_next
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
for spec in "63 chain 5 12 3000 201" "7 pointmix 5 12 3000 202" "33 sparse 5 11 3000 203" "34 chain 6 13 3000 204"; do
  set -- $spec
  nohup setsid taskset -c $1 bash -c "ulimit -v 16000000; python3 -B partial.py $2 41 $3 $4 $5 $6 4 3" > p_$2_$6.log 2> p_$2_$6.err < /dev/null &
  echo $! >> pids2.txt
done
