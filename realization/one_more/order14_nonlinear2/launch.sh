#!/bin/bash
# launch.sh CORE MEM_KB NAME COMMAND...   detached job on one core with a memory cap; output NAME.log, PID appended to pids.txt
core=$1; mem=$2; name=$3; shift 3
case $core in 52|53|60|61) ;; *) echo "core $core not assigned"; exit 1;; esac
[ "$mem" -le 16777216 ] || { echo "memory cap above 16 GB"; exit 1; }
[ -e "$name.log" ] && { echo "$name.log exists"; exit 1; }
ulimit -v "$mem"; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
nohup setsid taskset -c "$core" "$@" > "$name.log" 2>&1 < /dev/null &
echo "$! $core $name" >> pids.txt; echo "$! $core $name"
