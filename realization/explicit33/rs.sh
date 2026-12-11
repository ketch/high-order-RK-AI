#!/bin/bash
# rs.sh CORE LIMIT LOG cmd args...: detached shell job in ~/rk_explicit33/w on one core, 16G resident cap, PID in ~/rk_explicit33/pids.txt
core=$1; lim=$2; log=$3; shift 3
cd ~/rk_explicit33/w
[ -e "$log" ] && { echo "$log exists"; exit 1; }
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 JULIA_NUM_THREADS=1 MKL_NUM_THREADS=1
nohup setsid systemd-run --user --scope -p MemoryMax=16G -p MemorySwapMax=0 timeout $lim taskset -c $core "$@" > $log 2>&1 < /dev/null &
echo "$! core=$core log=w/$log cmd=$* start=$(date +%FT%T)" >> ~/rk_explicit33/pids.txt
echo $!
