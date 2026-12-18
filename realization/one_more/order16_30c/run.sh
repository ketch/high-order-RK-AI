#!/bin/bash
# run.sh CORE LIMIT MEM LOG command args...: detached job on one core (allowed: 48-63), MEM = cap of resident memory (e.g. 4G), time limit in seconds, PID recorded in pids.txt
core=$1; lim=$2; mem=$3; log=$4; shift 4
if [ "$core" -lt 48 ] || [ "$core" -gt 63 ]; then echo "core $core not assigned"; exit 1; fi
[ -e "$log" ] && { echo "$log exists"; exit 1; }
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 JULIA_NUM_THREADS=1
nohup setsid systemd-run --user --scope -q -p MemoryMax=$mem -p MemorySwapMax=0 timeout $lim taskset -c $core "$@" > $log 2>&1 < /dev/null &
echo "$! core $core $log $*" | tee -a pids.txt
