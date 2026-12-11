#!/bin/sh
# usage: sh job.sh CORE LOGNAME command...   (one single-threaded process, pinned, 6 GB virtual memory cap)
core=$1; name=$2; shift 2
cd ~/rk_check28a
export BALLC=$HOME/rk_check28a/ballc.so PYTHONPATH=$HOME/rk_check28a/pylib OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 LD_LIBRARY_PATH=$HOME/rk_msolve/env/lib
ulimit -v 6000000
echo "== $(date) core $core: $*" > logs/$name.log
nohup setsid taskset -c $core /usr/bin/time -v "$@" >> logs/$name.log 2>&1 < /dev/null &
echo "$! $name core $core $(date)" >> pids.txt
