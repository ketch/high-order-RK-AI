#!/bin/bash
# qj2.sh CORE FILE: as qj.sh, with an optional 8th field "pc" (EOBJ_PC=1, partial chart, c2 fixed)
core=$1; file=$2
cd ~/rk_chk_seff7_b
ulimit -v 16000000
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 JULIA_NUM_THREADS=1
while read -r tab c2 n seed name isc maxit mode; do
  [ -z "$tab" ] && continue
  pc=0; [ "$mode" = "pc" ] && pc=1
  echo "$(date +%FT%T) start $tab $c2 $n $seed $name $isc $maxit pc=$pc"
  EOBJ_PC=$pc taskset -c $core ~/.juliaup/bin/julia --project=$HOME/rk_julia/jlenv_ns eobj.jl tabs/$tab.json $c2 $n $seed runs/$name $isc $maxit
  echo "$(date +%FT%T) end $name rc=$?"
done < "$file"
