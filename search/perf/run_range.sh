#!/bin/bash
# Usage: run_range.sh CPU DESIGN k0 k1 KERNEL LINSOLVE FASTCOPY OUTDIR   (run from ~/rk_perf/search/perf)
cpu=$1; name=$2; k0=$3; k1=$4; kern=$5; ls=$6; fc=$7; out=$8
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 SNS_LINSOLVE=$ls SNS_FASTCOPY=$fc
ulimit -v 16000000
mkdir -p $out
taskset -c $cpu $HOME/.juliaup/bin/julia -t 1 --project=$HOME/rk_julia/jlenv_ns ns_perf_driver.jl $name $k0 $k1 3000 $out geo $kern
echo done
