#!/bin/bash
# run1.sh: one single-threaded job per core, 16 GB virtual-memory cap, PIDs recorded
cd ~/rk_h1
export RGB=~/rk_h1/rgb OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
launch() { core=$1; shift; name=$1; shift
  ( ulimit -v 16000000; nohup setsid taskset -c $core python3 -B h1_relax.py "$@" logs/$name.log > logs/$name.out 2>&1 < /dev/null & echo $! >> pids.txt ) }
launch 42 r_k6_q13 6 13 300 20000 20000 11
launch 54 r_k7_q31 7 31 200 20000 20000 12
launch 56 r_k8_q31 8 31 100 20000 20000 13
launch 57 r_k8_q41 8 41 100 20000 20000 14
