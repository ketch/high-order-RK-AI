#!/bin/bash
# Rerun the 12 known order-11 successes (9 lob19 + 3 rad19) with one code variant.
# Usage: run_known.sh CPU KERNEL LINSOLVE PERTURB_SEED OUTDIR   (run from ~/rk_perf/search/perf)
cpu=$1; kern=$2; ls=$3; seed=$4; out=$5
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 SNS_LINSOLVE=$ls SNS_PERTURB=$seed SNS_FASTCOPY=${FC:-0}
ulimit -v 16000000
J=$HOME/.juliaup/bin/julia; E=$HOME/rk_julia/jlenv_ns
SNS_KLIST=13786,15557,15570,2909,5369,5603,7050,7947,8941 taskset -c $cpu $J -t 1 --project=$E ns_perf_driver.jl \
  lob19_p11_o1233344_q5_seq3451122345_u012 0 0 3000 $out geo $kern
SNS_KLIST=7482,11241,4529 taskset -c $cpu $J -t 1 --project=$E ns_perf_driver.jl \
  rad19_p11_o12333444_q5_seq345112345_u012 0 0 3000 $out geo $kern
echo done
