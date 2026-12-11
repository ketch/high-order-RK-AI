#!/bin/bash
# usage: run.sh TAG CORE   (TAG = 231d or 120d): forest and series tests; ODE tests are in run_ode.sh
TAG=$1; CORE=$2; F=erk32_115_Z32s_$TAG.txt
ulimit -v 16777216
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
md5sum $F
/usr/bin/time -v taskset -c $CORE python3 forest_random.py $F 115 33 37 110 > forest_${TAG}_s37.log 2> forest_${TAG}_s37.time
/usr/bin/time -v taskset -c $CORE python3 series_789.py $F 115 33 > series_${TAG}_789.log 2> series_${TAG}_789.time
echo done
