#!/bin/bash
# usage: run.sh core name args...   (one pinned, memory-capped, detached job)
core=$1; name=$2; shift 2
mkdir -p logs
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
nohup setsid systemd-run --user --scope -p MemoryMax=${MEM:-8G} -p MemorySwapMax=0 taskset -c $core "$@" > logs/$name.out 2>&1 < /dev/null &
echo "$! $core $name $(date +%F_%T)" >> pids.txt
