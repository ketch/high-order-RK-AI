#!/bin/bash
# usage: run.sh NAME CORE MEM cmd...   (detached, pinned, memory-capped, single-threaded)
name=$1; core=$2; mem=$3; shift 3
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
nohup setsid systemd-run --user --scope -p MemoryMax=$mem -p MemorySwapMax=0 taskset -c $core "$@" > logs/$name.out 2>&1 < /dev/null &
echo "$name $! core $core $(date -Iseconds) $*" >> pids.txt
