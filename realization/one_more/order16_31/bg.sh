#!/bin/bash
# bg.sh CORE LIMIT LOG command args...: detached job on one core, 16 GB cap, time limit in seconds, PID recorded
core=$1; lim=$2; log=$3; shift 3
[ -e "$log" ] && { echo "$log exists"; exit 1; }
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 JULIA_NUM_THREADS=1
ulimit -v 16000000
nohup setsid timeout $lim taskset -c $core "$@" > $log 2>&1 < /dev/null &
echo "$! core $core $log $*" | tee -a pids.txt
