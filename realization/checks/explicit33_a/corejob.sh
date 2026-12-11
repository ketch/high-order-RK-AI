#!/bin/bash
# Runs the jobs of one core one after another. Usage: corejob.sh CORE JOBFILE
# Each line of JOBFILE: NAME ARGS... (arguments of chk33.py or, with NAME starting with "ser_", of series33.py).
# Every job: one core (taskset), single thread, memory cap 16 GB (systemd scope), log in logs/NAME.log.
core=$1; jobs=$2
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
while read -r name args; do
  [ -z "$name" ] && continue
  case "$name" in \#*) continue;; esac
  prog=chk33.py; case "$name" in ser_*) prog=series33.py;; esac
  systemd-run --user --scope -q -p MemoryMax=16G -p MemorySwapMax=0 \
    taskset -c "$core" ./venv/bin/python -u $prog $args > "logs/$name.log" 2>&1 < /dev/null &
  pid=$!
  echo "$pid core $core job $name started $(date -Is)" >> pids.txt
  wait $pid
  echo "$pid core $core job $name exit $? $(date -Is)" >> pids.txt
done < "$jobs"
