#!/bin/bash
# usage: refq.sh CORE s cplx(0|1) maxcands FILE.sol ...   (refine.jl sequentially; single-threaded, 8 GB cap)
core=$1; s=$2; cx=$3; mc=$4; shift 4
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
ulimit -v 8000000
cd ~/rk_seff7_check_b/runs
for f in "$@"; do
  echo "$(date +%T) refine $f"
  taskset -c $core ~/.juliaup/bin/julia --project=$HOME/rk_julia/jlenv_ns ../refine.jl $s $cx $f $mc
  echo "$(date +%T) done $f rc=$?"
done
