#!/bin/bash
# launch.sh CORE NAME MEM cmd args...   (run on the workstation inside ~/rk_certnum)
# Detached, pinned, memory-capped job; PID appended to ~/rk_certnum/pids.txt
CORE=$1; NAME=$2; MEM=$3; shift 3
cd ~/rk_certnum
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 JULIA_NUM_THREADS=1
export JULIA_DEPOT_PATH=~/rk_certnum/depot
nohup setsid systemd-run --user --scope -p MemoryMax=$MEM -p MemorySwapMax=0 taskset -c $CORE "$@" > logs/$NAME.log 2>&1 < /dev/null &
echo "$! core=$CORE name=$NAME start=$(date +%FT%T) cmd=$*" >> pids.txt
echo "launched $! on core $CORE: $NAME"
