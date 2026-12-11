#!/bin/bash
# usage: run_ode.sh TAG CORE   (TAG = 231d or 120d); single-threaded, pinned, memory capped at 16 GB
TAG=$1; CORE=$2; F=erk32_115_Z32s_$TAG.txt
ulimit -v 16777216
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
md5sum $F ode_test.py
for cfg in "400" "640" "400 100" "400 90"; do
  set -- $cfg; L=ode_${TAG}_p$1${2:+_r$2}
  /usr/bin/time -v taskset -c $CORE python3 ode_test.py $F 115 $cfg > $L.log 2> $L.time
done
echo done
