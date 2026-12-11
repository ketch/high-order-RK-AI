#!/bin/bash
# qj.sh CORE FILE: run eobj.jl once per line of FILE ("tables c2 nstarts seed name initscale maxiters"), in order
core=$1; file=$2
cd ~/rk_chk_seff7_b
ulimit -v 16000000
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 JULIA_NUM_THREADS=1
while read -r tab c2 n seed name isc maxit; do
  [ -z "$tab" ] && continue
  echo "$(date +%FT%T) start $tab $c2 $n $seed $name $isc $maxit"
  taskset -c $core ~/.juliaup/bin/julia --project=$HOME/rk_julia/jlenv_ns eobj.jl tabs/$tab.json $c2 $n $seed runs/$name $isc $maxit
  echo "$(date +%FT%T) end $name rc=$?"
done < "$file"
