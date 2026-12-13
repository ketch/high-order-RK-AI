#!/bin/bash
# usage: run.sh CPU LOGNAME "ENV=.. ENV=.." args...  (runs code/branch10.jl in the work folder; PID recorded in pids.txt)
W=$(cd "$(dirname "$0")/.." && pwd)
cpu=$1; log=$2; envs=$3; shift 3
nohup setsid bash -c "cd $W && ulimit -v 33554432 && export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 $envs && exec taskset -c $cpu $HOME/.juliaup/bin/julia --project=env code/branch10.jl $*" > "$W/logs/$log" 2>&1 < /dev/null &
echo "$! $log" >> "$W/pids.txt"
