#!/bin/bash
# run3.sh: tests of Lemma I (h1_lemI.py); one single-threaded process per core, 16 GB cap, 4 h time limit, PIDs recorded
cd ~/rk_h1/h1
export RGB=~/rk_h1/rgb OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
launch() { core=$1; shift; name=$1; shift
  ( ulimit -v 16000000; nohup setsid taskset -c $core timeout 14400 python3 -B h1_lemI.py "$@" > ../logs/$name.log 2>&1 < /dev/null & echo $! >> ../pids.txt ) }
launch 42 lemI_chains_31_k6_10_n3 chains 31 6 10 3
launch 54 lemI_play_k9_q37 play 9 37 600 21
launch 56 lemI_play_k10_q41 play 10 41 300 22
launch 57 lemI_chains_37_k8_11_n2 chains 37 8 11 2
