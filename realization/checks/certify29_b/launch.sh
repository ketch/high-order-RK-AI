#!/bin/sh
# usage: sh launch.sh CORE MEMORY LOGNAME command...   (single-threaded job, pinned, memory capped, detached; PID recorded in pids.txt)
# run in the work folder (it has logs/); PY = python with python-flint 0.9.0 and mpmath
core=$1; mem=$2; log=$3; shift 3
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
nohup setsid systemd-run --user --scope -q -p MemoryMax=$mem -p MemorySwapMax=0 taskset -c $core /usr/bin/time -v "$@" > logs/$log.log 2>&1 < /dev/null &
echo "$(date '+%F %T') pid $! core $core log $log: $*" >> pids.txt
