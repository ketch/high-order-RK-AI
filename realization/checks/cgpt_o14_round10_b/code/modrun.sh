#!/bin/bash
# usage: modrun.sh CPU LOGNAME P POINTFILE [ENV assignments]
W=$(cd "$(dirname "$0")/.." && pwd)
cpu=$1; log=$2; p=$3; pts=$4; envs=${5:-}
nohup setsid bash -c "cd $W && ulimit -v 33554432 && export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 $envs && exec taskset -c $cpu $HOME/.juliaup/bin/julia --project=env code/modbranch.jl $p $pts" > "$W/logs/$log" 2>&1 < /dev/null &
echo "$! $log" >> "$W/pids.txt"
