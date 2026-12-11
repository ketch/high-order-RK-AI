#!/bin/bash
# Checker B: two single-threaded queues (cores 59 and 61) of weighted_search_b.py; output to qN.log
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
ulimit -v 8000000
cd "$(dirname "$0")"
L() { if [ $(( $1 % 2 )) -eq 0 ]; then echo $(( 3*$1/2 - 2 )); else echo $(( 3*($1-1)/2 )); fi; }
q59() { for q in 4 5 6 7; do for a in 0 1; do n=$(L $q); python3 weighted_search_b.py $q $a $((n-1)) 40 $((100*q+a)); python3 weighted_search_b.py $q $a $n 10 $((100*q+a+50)); done; done; }
q61() { for q in 4 5 6 7; do for a in 2 3; do n=$(L $q); python3 weighted_search_b.py $q $a $((n-1)) 40 $((100*q+a)); python3 weighted_search_b.py $q $a $n 10 $((100*q+a+50)); done; done; }
taskset -c 59 bash -c "$(declare -f L q59); q59" > q59.log 2>&1 &
echo $! > pids.txt
taskset -c 61 bash -c "$(declare -f L q61); q61" > q61.log 2>&1 &
echo $! >> pids.txt
wait
