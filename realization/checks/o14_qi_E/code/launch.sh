#!/bin/bash
# launch.sh CORE NAME MEMCAP CMD... : run CMD in code/ on CORE with memory cap, log logs/NAME.log, pid in pids/NAME.pid
cd $HOME/rk_o14_qi_E
core=$1; name=$2; mem=$3; shift 3
mkdir -p logs pids
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 JULIA_NUM_THREADS=1
nohup setsid bash -c "cd $HOME/rk_o14_qi_E/code && exec systemd-run --user --scope -q -p MemoryMax=$mem -p MemorySwapMax=0 /usr/bin/time -v taskset -c $core $*" > $HOME/rk_o14_qi_E/logs/$name.log 2>&1 < /dev/null &
echo $! > $HOME/rk_o14_qi_E/pids/$name.pid
