#!/bin/bash
# usage: ./run.sh CORE LOG CMD...   (in ~/rk_recipes; detached, 16G cap, one core; PID appended to pids.txt)
core=$1; log=$2; shift 2
cd ~/rk_recipes
nohup setsid systemd-run --user --scope -p MemoryMax=16G -p MemorySwapMax=0 taskset -c $core env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 "$@" > $log 2>&1 < /dev/null &
echo "$! core=$core log=$log cmd=$* start=$(date +%FT%T)" >> pids.txt
echo $!
