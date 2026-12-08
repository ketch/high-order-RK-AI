#!/bin/bash
# launch.sh CORE SECONDS NAME COMMAND...   detached job on one core (60..63), time limit, memory cap 8 GB, log in logs_ws/NAME.log, PID appended to pids.txt
core=$1; lim=$2; name=$3; shift 3
if [ "$core" -lt 60 ] || [ "$core" -gt 63 ]; then echo "core not allowed"; exit 1; fi
cd "$(dirname "$0")/.." && mkdir -p logs_ws && touch pids.txt
if [ -e logs_ws/$name.log ]; then echo "log exists: $name"; exit 1; fi
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
nohup setsid systemd-run --user --scope -q -p MemoryMax=8G -p MemorySwapMax=0 taskset -c $core timeout -k 10 $lim bash -c 'echo "$$ '$name'" >> pids.txt; exec "$@"' _ "$@" > logs_ws/$name.log 2>&1 < /dev/null &
