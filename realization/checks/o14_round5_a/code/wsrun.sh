#!/bin/bash
# usage: wsrun.sh CORE NAME cmd...   (runs on the workstation in ~/rk_chk_o14r5_a, detached, capped at 32 GB)
core=$1; name=$2; shift 2
cd ~/rk_chk_o14r5_a
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 JULIA_NUM_THREADS=1
nohup setsid systemd-run --user --scope -p MemoryMax=32G -p MemorySwapMax=0 taskset -c $core "$@" > logs/$name.log 2>&1 < /dev/null &
echo $! >> pids.txt
echo "started $name pid $! core $core"
