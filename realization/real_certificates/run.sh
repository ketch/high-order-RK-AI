#!/bin/bash
# run.sh CORE LOG CMD...   launches CMD on the workstation core CORE (16G memory cap, single thread), output in LOG,
# PID appended to ~/rk_realcert/pids.txt.  To be run on the workstation in ~/rk_realcert.
core=$1; log=$2; shift 2
cd ~/rk_realcert
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
nohup setsid systemd-run --user --scope -p MemoryMax=16G -p MemorySwapMax=0 taskset -c $core "$@" > $log 2>&1 < /dev/null &
echo "$! core=$core $(date +%F_%T) $log $*" >> ~/rk_realcert/pids.txt
echo "launched $! on core $core"
