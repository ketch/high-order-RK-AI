#!/bin/bash
# crefq.sh CORE TABLES FILE...: complex BigFloat refinement (ceref.jl from checker B, 256 bits, 25 steps) of each
# candidate line of each .sol file (real parts then imaginary parts); output FILE.crefout.
core=$1; tabs=$2; shift 2
cd ~/rk_seff7_search
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 JULIA_NUM_THREADS=1
for f in "$@"; do
  [ -s "$f" ] || continue
  [ -e "$f.crefout" ] && continue
  echo "$(date +%FT%T) crefine $f"
  taskset -c $core ~/.juliaup/bin/julia --project=$HOME/rk_julia/jlenv_ns ceref.jl $tabs $f 256 25 > $f.crefout 2>&1
done
echo "$(date +%FT%T) done"
