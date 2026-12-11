#!/bin/sh
# usage (in the work folder on the workstation): sh launch.sh CORE MEMORY LOGNAME command...
# single-threaded job, pinned to CORE, resident memory capped, detached from the ssh session; PID recorded in pids.txt
core=$1; mem=$2; log=$3; shift 3
export PYTHONPATH=$PWD/pylib BALLC=$PWD/ballc.so OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
mkdir -p logs
nohup setsid systemd-run --user --scope -q -p MemoryMax=$mem -p MemorySwapMax=0 taskset -c $core /usr/bin/time -v "$@" > logs/$log.log 2>&1 < /dev/null &
echo "$(date '+%F %T') pid $! core $core log $log: $*" >> pids.txt
