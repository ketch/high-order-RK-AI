#!/bin/bash
# usage: launch2.sh CORE LOG cmd args...   (run in $GSDIR, default ~/rk_gamesearch2; records the PID in pids.txt)
# a command ending in .py is run with the venv python of $GSDIR; environment variables (GS_*) are passed on
core=$1; log=$2; shift 2
GSDIR=${GSDIR:-$HOME/rk_gamesearch2}
cd $GSDIR
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
case "$1" in *.py) set -- $GSDIR/venv/bin/python "$@";; esac
nohup setsid systemd-run --user --scope -p MemoryMax=16G -p MemorySwapMax=0 taskset -c $core "$@" > $log 2>&1 < /dev/null &
echo "$! core=$core log=$log cmd=$* started=$(date +%FT%T)" >> pids.txt
