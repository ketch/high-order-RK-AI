#!/bin/bash
# launch.sh CORE SECONDS NAME COMMAND...   detached job on core 40..47, 61 or 62 (one job per core), time limit, memory cap 3 GB, log in logs_ws/NAME.log, PID in pids.txt
core=$1; lim=$2; name=$3; shift 3
case $core in 40|41|42|43|44|45|46|47|61|62) ;; *) echo "core not allowed"; exit 1;; esac
cd "$(dirname "$0")/.." && mkdir -p logs_ws && touch pids.txt
if [ -e logs_ws/$name.log ]; then echo "log exists: $name"; exit 1; fi
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 JULIA_NUM_THREADS=1 JULIA_PROJECT=$HOME/rk_julia/jlenv_ns PATH=$HOME/.juliaup/bin:$PATH
nohup setsid systemd-run --user --scope -q -p MemoryMax=3G -p MemorySwapMax=0 taskset -c $core timeout -k 10 $lim bash -c 'echo "$$ '$name'" >> pids.txt; exec "$@"' _ "$@" > logs_ws/$name.log 2>&1 < /dev/null &
