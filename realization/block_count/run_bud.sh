#!/bin/bash
# usage: run_bud.sh CORE S KMAX SCEN...   (sequentially, one core, memory cap 16 GB, single thread)
# runs bounds_big.py (copy of ../constants_diag/bounds_big.py with scenario budR) with the C++ table g + h <= S
CORE=$1; S=$2; K=$3; shift 3
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
ulimit -v 16000000
cd ~/rk_block_count/realization/block_count
for sc in "$@"; do
  taskset -c $CORE /usr/bin/time -f "$sc S=$S K=$K: %e s, max RSS %M KB" python3 -B bounds_big.py $sc $S $K res/${sc}_S${S}_K${K}.json 0 ./count_big
done
