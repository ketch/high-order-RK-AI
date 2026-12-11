#!/bin/bash
# Workstation launcher: run.sh NAME CORE MEM CMD...  (one pinned, memory-capped, single-threaded, detached job;
# log in logs/NAME.out, PID appended to pids.txt). Run from the workstation folder.
name=$1; core=$2; mem=$3; shift 3
mkdir -p logs
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
nohup setsid systemd-run --user --scope -p MemoryMax=$mem -p MemorySwapMax=0 taskset -c $core "$@" > logs/$name.out 2>&1 < /dev/null &
echo "$name $! $core $(date -Iseconds) $*" >> pids.txt
