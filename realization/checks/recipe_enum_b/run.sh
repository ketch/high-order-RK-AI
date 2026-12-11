#!/bin/bash
# run.sh LOG cmd...: detached, core 45, 8 GB resident cap, single-threaded
log=$1; shift
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
nohup setsid systemd-run --user --scope -p MemoryMax=8G -p MemorySwapMax=0 taskset -c 45 "$@" > "$log" 2>&1 < /dev/null &
echo "launched $! $log $*" >> pids.txt
