#!/bin/bash
# usage: launch.sh CORE LOG cmd args...   (run in ~/rk_rkn_o10 on the workstation); 16 GB cap per job
core=$1; log=$2; shift 2
cd ~/rk_rkn_o10
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 JULIA_NUM_THREADS=1
nohup setsid systemd-run --user --scope -p MemoryMax=16G -p MemorySwapMax=0 taskset -c $core "$@" > $log 2>&1 < /dev/null &
echo "$! core=$core log=$log $(date +%F_%T) $*" >> ~/rk_rkn_o10/pids.txt
echo launched $!
