#!/bin/bash
# Usage (on the workstation): launch.sh CPU MEMKB LOGNAME python-args...
# Starts one detached, single-threaded, memory-capped job in ~/rk_o14_s8v2f4/code, pinned to CPU,
# output in ~/rk_o14_s8v2f4/logs/LOGNAME, PID appended to ~/rk_o14_s8v2f4/pids.txt.
CPU=$1; MEM=$2; LOG=$3; shift 3
D=$HOME/rk_o14_s8v2f4
nohup setsid bash -c "cd $D/code && ulimit -v $MEM && export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 && exec taskset -c $CPU $HOME/rk_chk_o14s8_b/venv/bin/python $*" > $D/logs/$LOG 2>&1 < /dev/null &
echo "$! $CPU $LOG" >> $D/pids.txt
