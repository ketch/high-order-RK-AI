#!/bin/bash
# usage: launch.sh CORE LOG cmd args...   (run in ~/rk_gamesearch; records the PID in pids.txt)
# a command ending in .py is run with ~/rk_gamesearch/venv/bin/python
core=$1; log=$2; shift 2
cd ~/rk_gamesearch
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
case "$1" in *.py) set -- ~/rk_gamesearch/venv/bin/python "$@";; esac
nohup setsid systemd-run --user --scope -p MemoryMax=16G -p MemorySwapMax=0 taskset -c $core "$@" > $log 2>&1 < /dev/null &
echo "$! core=$core log=$log cmd=$* started=$(date +%FT%T)" >> pids.txt
