#!/bin/bash
# py.sh CORE LIMIT LOG script args...: detached Python job on one core, 30 GB cap, PID recorded.  PYTHON: interpreter with mpmath and gmpy2
core=$1; lim=$2; log=$3; shift 3
[ -e "$log" ] && { echo "$log exists"; exit 1; }
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
ulimit -v 30000000
nohup setsid timeout $lim taskset -c $core $PYTHON "$@" > $log 2>&1 < /dev/null &
echo "$! core $core $log $*" | tee -a pids.txt
