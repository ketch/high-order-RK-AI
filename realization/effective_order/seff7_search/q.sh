#!/bin/bash
# q.sh CORE FILE: run eo7.jl once per line of FILE ("name key=value ..."), in order, pinned to CORE.
core=$1; file=$2
cd ~/rk_seff7_search
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 JULIA_NUM_THREADS=1
while read -r name args; do
  [ -z "$name" ] && continue
  case "$name" in \#*) continue;; esac
  echo "$(date +%FT%T) start $name $args"
  taskset -c $core ~/.juliaup/bin/julia --project=$HOME/rk_julia/jlenv_ns eo7.jl out=runs/$name $args
  echo "$(date +%FT%T) end $name rc=$?"
done < "$file"
