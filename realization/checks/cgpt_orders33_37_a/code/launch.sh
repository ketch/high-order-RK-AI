#!/bin/bash
# usage: launch.sh core cmd...  (run inside ~/rk_cgpt33_37_a/repo<core>)
core=$1; shift
cd ~/rk_cgpt33_37_a/repo$core || exit 1
ulimit -v 16777216
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
for job in "$@"; do
  name=$(echo $job | tr " /" "__")
  /usr/bin/time -v taskset -c $core bash -c "$job" > ~/rk_cgpt33_37_a/logs/run_$name.log 2>&1
  echo "exit $? : $job" >> ~/rk_cgpt33_37_a/logs/status_core$core.txt
done
