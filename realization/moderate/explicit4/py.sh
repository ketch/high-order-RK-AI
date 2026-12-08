#!/bin/bash
# py.sh CORE SECONDS LOG script args...: detached Python job on one core, 8 GB cap, PID recorded. PYTHON: interpreter with mpmath, numba, scipy
core=$1; lim=$2; log=$3; shift 3
[ -e "$log" ] && { echo "$log exists"; exit 1; }
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
ulimit -v 8000000
nohup setsid timeout $lim taskset -c $core "$PYTHON" -u "$@" > $log 2>&1 < /dev/null &
echo "$! core $core $log $*" | tee -a pids.txt
