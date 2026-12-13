#!/bin/bash
# usage (on the workstation): code/launch.sh CPU MEM LOG script.jl [args...]
# Runs one single-threaded Julia job pinned to CPU, memory-capped (resident) by systemd-run, detached; records the PID.
W=$HOME/rk_o14_qi_B1_b
cpu=$1; mem=$2; log=$3; shift 3
nohup setsid bash -c "cd $W && export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 JULIA_NUM_THREADS=1 && exec systemd-run --user --scope -q -p MemoryMax=$mem -p MemorySwapMax=0 taskset -c $cpu /usr/bin/time -v $HOME/.juliaup/bin/julia --project=$W/env $*" > $W/logs/$log 2>&1 < /dev/null &
echo "$! $log $(date +%F_%T)" >> $W/pids.txt
