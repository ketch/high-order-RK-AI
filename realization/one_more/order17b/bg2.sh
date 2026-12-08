#!/bin/bash
# bg2.sh CORE LIMIT LOG command args...: detached job on one core, 2.2 GB of resident memory at most, time limit in seconds, PID recorded
core=$1; lim=$2; log=$3; shift 3
[ -e "$log" ] && { echo "$log exists"; exit 1; }
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 JULIA_NUM_THREADS=1
nohup setsid systemd-run --user --scope -q -p MemoryMax=2200M -p MemorySwapMax=0 timeout $lim taskset -c $core "$@" > $log 2>&1 < /dev/null &
echo "$! core $core $log $*" | tee -a pids.txt
