#!/bin/bash
# launch.sh CORE SECONDS NAME COMMAND...   detached job on one core (52 or 53), 8 GB, time limit; output NAME.log, PID appended to pids.txt
core=$1; tl=$2; name=$3; shift 3
case $core in 52|53) ;; *) echo "core $core not assigned"; exit 1;; esac
[ -e "$name.log" ] && { echo "$name.log exists"; exit 1; }
ulimit -v 8388608; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
nohup setsid taskset -c "$core" timeout "$tl" "$@" > "$name.log" 2>&1 < /dev/null &
echo "$! $core $name" >> pids.txt; echo "$! $core $name"
