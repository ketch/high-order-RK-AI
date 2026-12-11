#!/bin/bash
# launch.sh LOG cmd args... : detached, pinned to core 23, memory capped, PID recorded
log=$1; shift
cd ~/rk_chk_real_b
nohup setsid bash -c "ulimit -v 6000000; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1; exec taskset -c 23 $*" > logs/$log 2>&1 < /dev/null &
echo "$! $log $(date +%H:%M:%S)" >> pids.txt
echo launched $!
