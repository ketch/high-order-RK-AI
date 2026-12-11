#!/bin/bash
# usage: run.sh NAME CORE MEM CMD...   (detached, pinned, memory-capped; PID recorded in pids.txt)
cd ~/rk_extrap
NAME=$1; CORE=$2; MEM=$3; shift 3
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
nohup setsid systemd-run --user --scope -p MemoryMax=$MEM -p MemorySwapMax=0 taskset -c $CORE "$@" > logs/$NAME.log 2>&1 < /dev/null &
echo "$NAME $! core$CORE $(date +%F_%T)" >> pids.txt
