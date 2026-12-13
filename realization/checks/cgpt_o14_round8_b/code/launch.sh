#!/bin/bash
# usage: launch.sh CPU LOGNAME MEM_KB script.jl args...   (run inside the work folder; records the PID in pids.txt)
W=$(cd "$(dirname "$0")/.." && pwd)
cpu=$1; log=$2; mem=$3; shift 3
nohup setsid bash -c "cd $W && ulimit -v $mem && export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 && exec taskset -c $cpu $HOME/.juliaup/bin/julia --project=env $*" > "$W/logs/$log" 2>&1 < /dev/null &
echo "$! $log" >> "$W/pids.txt"
