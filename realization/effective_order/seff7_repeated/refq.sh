#!/bin/bash
# refq.sh CORE PAIR CPLX FILE...: BigFloat refinement (refrep.jl, 256 bits, 30 steps, c_i = c_j kept exactly) of every
# candidate line of each .sol file; output FILE.rrefout; genuine points written as FILE.lineN.rref.
core=$1; pair=$2; cplx=$3; shift 3
cd "$HOME/rk_seff7_rep" || exit 1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 JULIA_NUM_THREADS=1
for f in "$@"; do
  [ -s "$f" ] || continue
  [ -e "$f.rrefout" ] && continue
  s=$(head -1 ${f%.sol}.log | sed 's/.* s=\([0-9]*\) .*/\1/')
  echo "$(date +%FT%T) refine $f pair $pair cplx $cplx s $s"
  taskset -c $core ~/.juliaup/bin/julia --project=$HOME/rk_julia/jlenv_ns refrep.jl tabs/s${s}p7.json $pair $f $cplx 256 30 > $f.rrefout 2>&1
done
echo "$(date +%FT%T) done"
