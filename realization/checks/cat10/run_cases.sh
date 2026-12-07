#!/bin/bash
# usage: run_cases.sh DIR CORE TIMEOUT SINGULAR   (run on the workstation; logs to DIR.log)
set -u
ulimit -v 33554432; export OMP_NUM_THREADS=1
for f in $1/*.sing; do s=$(date +%s.%N); o=$(timeout $3 taskset -c $2 $4 -q $f </dev/null 2>&1); echo "${o:-$(basename $f) TIMEOUT_OR_FAIL} $(echo "$(date +%s.%N)-$s"|bc)"; done > $1.log
echo FINISHED >> $1.log
