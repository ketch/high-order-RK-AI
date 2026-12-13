#!/bin/bash
# usage: launch.sh CPU LOGNAME "ENV=.. ENV=.." script.jl args...
# Runs one single-threaded Julia job pinned to CPU, memory-capped (32 GB virtual), detached; PID appended to pids.txt.
cd ~/rk_o14_qi_B2 || exit 1
cpu=$1; log=$2; envs=$3; shift 3
nohup setsid bash -c "cd ~/rk_o14_qi_B2 && ulimit -v 33554432 && export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=1 $envs && exec taskset -c $cpu ~/.juliaup/bin/julia --project=env $*" > ~/rk_o14_qi_B2/logs/$log 2>&1 < /dev/null &
echo "$! $cpu $log $(date +%F_%T)" >> ~/rk_o14_qi_B2/pids.txt
echo "launched $! on $cpu -> logs/$log"
