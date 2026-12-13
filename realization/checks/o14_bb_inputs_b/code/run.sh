#!/bin/bash
# usage: run.sh CPU LOGNAME STATE INDICES [corrupt]   (environment variables PROFILE, DEBUGP passed through)
cpu=$1; log=$2; shift 2
cd $HOME/rk_o14_bb_inputs_b
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 JULIA_NUM_THREADS=1
exec systemd-run --user --scope -q -p MemoryMax=16G -p MemorySwapMax=0 -E PROFILE=$PROFILE taskset -c $cpu /usr/bin/time -v \
  $HOME/.juliaup/bin/julia --project=$HOME/rk_o14_bb_inputs_b/env $HOME/rk_o14_bb_inputs_b/code/verify_fibre.jl $1 $HOME/rk_o14_bb_inputs_b/data/$1 $HOME/rk_o14_bb_inputs_b/data/$1.identity $2 $3 > $HOME/rk_o14_bb_inputs_b/logs/$log 2>&1
