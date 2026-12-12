#!/bin/bash
# usage: launch.sh core cmd...  (runs inside ~/rk_cgpt_red38_a/repo<core>, sequentially)
D=$HOME/rk_cgpt_red38_a
core=$1; shift
cd $D/repo$core || exit 1
ulimit -v 16777216
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
for job in "$@"; do
  name=$(echo $job | tr " /" "__")
  /usr/bin/time -v taskset -c $core bash -c "$job" > $D/logs/run_$name.log 2>&1
  echo "exit $? : $job : $(date)" >> $D/logs/status_core$core.txt
done
