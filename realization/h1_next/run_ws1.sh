#!/bin/bash
# workstation launch (copy core.py families.py kills.py downs.py to ~/h1_next); cores 63, 7, 33, 34; 16 GB cap each
cd ~/h1_next
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
for spec in "63 chain 4 12 1500 101" "7 pointmix 4 12 1500 102" "33 sparse 4 11 1500 103" "34 gapfam 4 13 400 104"; do
  set -- $spec
  nohup setsid taskset -c $1 bash -c "ulimit -v 16000000; python3 -B downs.py $2 41 $3 $4 $5 $6 8 3" > d_$2.log 2> d_$2.err < /dev/null &
  echo $! >> pids.txt
done
