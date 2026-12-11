#!/bin/bash
# launch.sh CORE LOG cmd args...: detached job in ~/rk_chk33_b on one core, 16 GB resident cap, single-threaded; PID appended to pids.txt
core=$1; log=$2; shift 2
cd ~/rk_chk33_b
[ -e "$log" ] && { echo "$log exists"; exit 1; }
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 JULIA_NUM_THREADS=1
nohup setsid systemd-run --user --scope -p MemoryMax=16G -p MemorySwapMax=0 taskset -c $core "$@" > $log 2>&1 < /dev/null &
echo "$! core=$core log=$log cmd=$* start=$(date +%FT%T)" >> ~/rk_chk33_b/pids.txt
echo $!
