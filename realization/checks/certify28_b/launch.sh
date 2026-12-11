#!/bin/sh
# usage: sh launch.sh CORE MEMORY LOGNAME command...   (single-threaded job, pinned, memory capped, detached; PID recorded)
core=$1; mem=$2; log=$3; shift 3
export BALLC=$HOME/rk_check28b/work/ballc.so OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
nohup setsid systemd-run --user --scope -q -p MemoryMax=$mem -p MemorySwapMax=0 taskset -c $core /usr/bin/time -v "$@" > logs/$log.log 2>&1 < /dev/null &
echo "$(date) pid $! core $core log $log: $*" >> pids.txt
