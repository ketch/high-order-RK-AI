#!/bin/bash
# run.sh LOG cmd... : one single-threaded process pinned to core 37, 4 GB cap, detached; PID appended to pids.txt
LOG=$1; shift
cd ~/rk_chk_rg_b
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
nohup setsid bash -c "ulimit -v 4194304; exec taskset -c 37 \"\$@\"" _ "$@" > "$LOG" 2>&1 < /dev/null &
echo $! >> pids.txt
echo started $!
