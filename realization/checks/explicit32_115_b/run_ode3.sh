#!/bin/bash
# usage: run_ode3.sh TAG CORE: problem P3 (linear nonautonomous) only; single-threaded, pinned, memory capped at 16 GB
TAG=$1; CORE=$2; F=erk32_115_Z32s_$TAG.txt
ulimit -v 16777216
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
md5sum $F ode_test.py
for cfg in "400 0 3" "640 0 3" "400 100 3" "400 90 3"; do
  set -- $cfg; L=ode3_${TAG}_p$1; [ "$2" != 0 ] && L=${L}_r$2
  /usr/bin/time -v taskset -c $CORE python3 ode_test.py $F 115 $cfg > $L.log 2> $L.time
done
echo done
