#!/bin/bash
# refq.sh CORE TABLES FILE...: BigFloat refinement (refine_b.jl, 256 bits, 25 steps, full system, c2 free) of
# every candidate line of each .sol file; output FILE.refout; genuine ones (< 1e-60) written as FILE.lineN.ref.
core=$1; tabs=$2; shift 2
cd ~/rk_seff7_search
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 JULIA_NUM_THREADS=1
for f in "$@"; do
  [ -s "$f" ] || continue
  [ -e "$f.refout" ] && continue
  echo "$(date +%FT%T) refine $f"
  taskset -c $core ~/.juliaup/bin/julia --project=$HOME/rk_julia/jlenv_ns refine_b.jl $tabs free $f 256 25 > $f.refout 2>&1
done
echo "$(date +%FT%T) done"
