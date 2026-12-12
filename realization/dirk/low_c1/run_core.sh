#!/bin/bash
# usage: run_core.sh CPU TAG "p s mode nstart seed tlim init" ["..."] ...
# Runs the listed searches one after another on one pinned CPU, single-threaded, 8 GB virtual-memory cap.
cpu=$1; tag=$2; shift 2
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
ulimit -v 8388608
for job in "$@"; do
  set -- $job
  name=p$1s$2_m$3_seed$5_$7$(echo $8 | tr -d "=,/")
  taskset -c $cpu ./venv/bin/python search.py $1 $2 $3 $4 $5 $6 sols/$name $7 $8 > logs/$name.log 2>&1
done
echo done > logs/$tag.done
