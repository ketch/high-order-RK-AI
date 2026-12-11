#!/bin/sh
# usage: launch.sh CORE NAME cmd args...   (run from the workstation working folder)
core=$1; name=$2; shift 2
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 JULIA_NUM_THREADS=1
nohup setsid systemd-run --user --scope -p MemoryMax=32G -p MemorySwapMax=0 taskset -c "$core" "$@" > "logs/$name.log" 2>&1 < /dev/null &
echo "$! $core $name $(date +%FT%T)" >> pids.txt
echo "launched $name pid $!"
