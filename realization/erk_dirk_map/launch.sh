#!/bin/bash
# launch.sh CORE NAME COMMAND...  (on the workstation, in this folder): one single-threaded job pinned to CORE,
# virtual memory capped at 16 GB, survives logout; log in logs/NAME.log, PID appended to pids.txt.
core=$1; name=$2; shift 2
mkdir -p logs
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
nohup setsid bash -c "ulimit -v 16777216; exec taskset -c $core $*" > logs/$name.log 2>&1 < /dev/null &
echo "$! $core $name $(date +%F_%T)" >> pids.txt
echo "started $name on core $core, pid $!"
