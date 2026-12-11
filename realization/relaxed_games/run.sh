#!/bin/bash
# usage (on the workstation, in rk_relaxed/): ./run.sh CORE LOG command args...
# one single-threaded process on CORE, memory cap 16G, survives logout; PID appended to pids.txt
core=$1; log=$2; shift 2
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
nohup setsid systemd-run --user --scope -p MemoryMax=16G -p MemorySwapMax=0 taskset -c $core "$@" > $log 2>&1 < /dev/null &
echo "$! core=$core log=$log cmd=$* started=$(date +%F_%T)" >> pids.txt
echo "pid $!"
