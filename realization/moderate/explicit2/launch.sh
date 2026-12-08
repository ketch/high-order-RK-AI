#!/bin/bash
# Start one job on the workstation, in the folder of this script: ./launch.sh CORE LOGNAME script.py args...
# One core (52 or 53), single-threaded, at most 8 GB of memory (or MEMGB), detached; the PID is appended to pids.txt.
cd "$(dirname "$0")" || exit 1
core=$1; log=$2; shift 2
[ "$core" = 52 ] || [ "$core" = 53 ] || { echo "core must be 52 or 53"; exit 1; }
[ -e "$log" ] && { echo "$log exists"; exit 1; }
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
ulimit -v $(( ${MEMGB:-8} * 1048576 ))
nohup setsid taskset -c "$core" "$PYTHON" -u "$@" > "$log" 2>&1 < /dev/null &
echo "$! core $core $log $*" | tee -a pids.txt
