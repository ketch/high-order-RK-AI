#!/bin/bash
# usage (on the workstation, inside ~/rk_o14_qi_Q19_b): ./launch.sh CPU NAME MEMGB cmd args...
# Runs cmd pinned to CPU, single-threaded, memory-capped, detached; PID appended to pids.txt.
cpu=$1; name=$2; mem=$3; shift 3
dir=$HOME/rk_o14_qi_Q19_b
mkdir -p $dir/logs
nohup setsid bash -c "cd $dir && ulimit -v $((mem*1024*1024)) && export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 JULIA_NUM_THREADS=1 && exec /usr/bin/time -v taskset -c $cpu $*" > $dir/logs/$name.log 2>&1 < /dev/null &
echo "$! $name cpu$cpu $(date +%F_%T)" >> $dir/pids.txt
echo "launched $name pid $!"
