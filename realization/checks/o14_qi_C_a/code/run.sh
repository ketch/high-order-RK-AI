#!/bin/sh
# usage (in ~/rk_o14_qi_C_a): sh code/run.sh CORE NAME MEMGB cmd args...
core=$1; name=$2; mem=$3; shift 3
cd ~/rk_o14_qi_C_a || exit 1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 JULIA_NUM_THREADS=1
nohup setsid systemd-run --user --scope -p MemoryMax=${mem}G -p MemorySwapMax=0 taskset -c "$core" /usr/bin/time -v "$@" > ~/rk_o14_qi_C_a/logs/$name.log 2>&1 < /dev/null &
echo "$! $core $name $(date +%FT%T)" >> ~/rk_o14_qi_C_a/pids.txt
echo "launched $name pid $!"
