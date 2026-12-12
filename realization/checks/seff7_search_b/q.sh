#!/bin/bash
# usage: q.sh CORE "NAME s mode cplx delta R kind seed tmax" ...  (runs sequentially, single-threaded, 8 GB cap)
core=$1; shift
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
ulimit -v 8000000
cd ~/rk_seff7_check_b/runs
for job in "$@"; do
  echo "$(date +%T) start $job"
  taskset -c $core ~/.juliaup/bin/julia --project=$HOME/rk_julia/jlenv_ns ../search.jl $job
  echo "$(date +%T) end $job rc=$?"
done
