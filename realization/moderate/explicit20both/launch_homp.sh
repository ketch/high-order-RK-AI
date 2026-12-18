#!/bin/bash
# launch_homp.sh: homotopies from planted zeros (homp.py) on CPUs 16,17,20,21,24,25,28,29; PIDs in pids_homp.txt
cd ~/rk_explicit20both/explicit20both || exit 1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 DPS=50 JOIN=2
: > pids_homp.txt; sd=81
for cpu in 16 17 20 21 24 25 28 29; do IY=$((sd % 2)); taskset -c $cpu python3 -u homp.py $sd $IY > out/p${sd}_y${IY}.log 2>&1 & echo $! >> pids_homp.txt; sd=$((sd+1)); done
wait
