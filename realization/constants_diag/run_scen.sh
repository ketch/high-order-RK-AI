#!/bin/bash
# usage: run_scen.sh CORE S KMAX SCEN...   (sequentially; memory cap 16 GB; one core)
CORE=$1; S=$2; K=$3; shift 3
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
ulimit -v 16000000
cd ~/rk_constants_diag/realization/constants_diag
for sc in "$@"; do
  taskset -c $CORE /usr/bin/time -f "$sc S=$S K=$K: %e s, max RSS %M KB" python3 -B bounds_big.py $sc $S $K res/${sc}_S${S}_K${K}.json 0 ./count_big
done
