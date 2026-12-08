#!/bin/bash
# launch.sh CORE SECONDS OUT command...   detached, one core, memory cap 8 GB, time limit; the PID is appended to pids.txt
core=$1; lim=$2; out=$3; shift 3
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
ulimit -v 8000000
nohup setsid taskset -c $core timeout $lim "$@" > $out 2>&1 < /dev/null &
echo "$! core $core $out" >> pids.txt
