#!/bin/sh
# usage (on the workstation): sh ~/rk_o14_qi_C_b/code/launch.sh CORE NAME cmd args...
# Runs cmd in ~/rk_o14_qi_C_b, single-threaded, pinned to CORE, resident memory capped at 32 GB,
# detached from the ssh session; output in logs/NAME.log, PID appended to pids.txt.
W=$HOME/rk_o14_qi_C_b
core=$1; name=$2; shift 2
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 JULIA_NUM_THREADS=1 FLINT_NUM_THREADS=1
nohup setsid bash -c "cd $W && exec systemd-run --user --scope -q -p MemoryMax=32G -p MemorySwapMax=0 taskset -c $core /usr/bin/time -v $*" > "$W/logs/$name.log" 2>&1 < /dev/null &
echo "$! $core $name $(date +%FT%T)" >> "$W/pids.txt"
echo "launched $name pid $!"
