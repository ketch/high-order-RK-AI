#!/bin/sh
# usage (workstation, in the work folder): sh launch.sh CORE NAME command...   -- one detached single-threaded job, pinned, memory-capped
CORE=$1; NAME=$2; shift 2
export PYTHONPATH=$HOME/rk_certify28/pylib OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
mkdir -p logs
nohup setsid sh -c "ulimit -v 33554432; exec taskset -c $CORE /usr/bin/time -v \"\$@\"" sh "$@" > logs/$NAME.log 2>&1 < /dev/null &
echo "$! core$CORE $NAME $(date +%F_%T)" >> pids.txt
