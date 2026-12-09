#!/bin/bash
# launch.sh CORE SECONDS NAME COMMAND...   detached job on one core (0, 1, 2 or 6, only if idle), time limit, 4 GB of virtual memory, log in logs_ws/NAME.log, PID appended to pids.txt
core=$1; lim=$2; name=$3; shift 3
case $core in 0|1|2|6) ;; *) echo "core not allowed"; exit 1;; esac
[ "$lim" -le 18000 ] || { echo "too long"; exit 1; }
cd "$(dirname "$0")" && mkdir -p logs_ws && touch pids.txt
if [ -e "logs_ws/$name.log" ]; then echo "log exists: $name"; exit 1; fi
idle=$(mpstat -P "$core" 1 1 | awk '/Average/ && $2 != "CPU" {print int($NF)}')
[ "$idle" -ge 80 ] || { echo "core $core is busy (idle $idle)"; exit 1; }
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 JULIA_NUM_THREADS=1
ulimit -v 4194304
nohup setsid taskset -c "$core" timeout -k 10 "$lim" bash -c 'echo "$$ '"$name"'" >> pids.txt; exec "$@"' _ "$@" > "logs_ws/$name.log" 2>&1 < /dev/null &
sleep 0.3; echo "started $name on core $core"; tail -1 pids.txt
