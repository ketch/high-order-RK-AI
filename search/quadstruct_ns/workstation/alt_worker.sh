#!/bin/bash
# One calibration worker: alternates NonlinearSolve geo LM and MINPACK LM on the same chunks of starts.
# usage: alt_worker.sh worker nworkers chunk nstarts   (design moenius13_fix34_bfreeTrue, seed 1001)
w=$1; nw=$2; ch=$3; n=$4
D=moenius13_fix34_bfreeTrue; SEED=1001; OUT=~/rk_qs/out_ns
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 JULIA_NUM_THREADS=1
export XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1"
mkdir -p $OUT
for ((k0 = w * ch; k0 < n; k0 += nw * ch)); do
  k1=$((k0 + ch))
  (cd ~/rk_qs/quadstruct_ns && ~/.juliaup/bin/julia -t 1 --project=$HOME/rk_julia/jlenv_ns qs_ns_driver.jl geo $D $SEED $k0 $k1 $OUT/geo 8000) >> $OUT/err_geo_$w.txt 2>&1
  (cd ~/rk_qs && ~/rk_search/venv/bin/python qs_search.py $D $n $SEED $OUT/minpack --range=$k0,$k1 --maxfev=8000) >> $OUT/err_minpack_$w.txt 2>&1
done
echo done $w >> $OUT/done.txt
