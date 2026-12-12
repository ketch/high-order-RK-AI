#!/bin/bash
# usage: run_adv.sh CORE PLAY "k1 k2 ..." NBETA "seed1 seed2 ..." [mmax NF NE PREP]   (sequential, one core, 8 GB cap)
CORE=$1; PLAY=$2; KS=$3; NB=$4; SEEDS=$5; shift 5
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
PY=$HOME/rk_gamesearch2/venv/bin/python     # existing venv with numba (read only)
cd ~/rk_block_count/realization/block_count/adv
for k in $KS; do for sd in $SEEDS; do
  echo "=== $PLAY k=$k seed=$sd args $*"
  systemd-run --user --scope -q -p MemoryMax=8G -p MemorySwapMax=0 taskset -c $CORE timeout 3h $PY -B adv2.py ../plays/$PLAY $k $NB $sd "$@"
done; done
