#!/bin/bash
# usage: launch.sh CORE LOG cmd args...   (run in ~/rk_rkn on the workstation)
core=$1; log=$2; shift 2
cd ~/rk_rkn
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 JULIA_NUM_THREADS=1
nohup setsid systemd-run --user --scope -p MemoryMax=16G -p MemorySwapMax=0 taskset -c $core "$@" > $log 2>&1 < /dev/null &
echo "$! core=$core log=$log $(date +%F_%T) $*" >> ~/rk_rkn/pids.txt
echo launched $!
