#!/bin/bash
# q.sh CORE FILE: run eo7r.jl once per line of FILE ("name key=value ..."), in order, pinned to CORE
# (workstation folder rk_seff7_rep; paths relative to it).
core=$1; file=$2
cd "$HOME/rk_seff7_rep" || exit 1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 JULIA_NUM_THREADS=1
while read -r name args; do
  [ -z "$name" ] && continue
  case "$name" in \#*) continue;; esac
  if [ "$name" = "REF" ]; then      # REF FILE.sol PAIR CPLX MAXLINES: refine candidates with refrep.jl
    set -- $args; f=$1
    [ -s "$f" ] || { echo "$(date +%FT%T) no candidates in $f"; continue; }
    sz=$(head -1 ${f%.sol}.log | sed 's/.* s=\([0-9]*\) .*/\1/')
    echo "$(date +%FT%T) refine $f pair $2 cplx $3 s $sz max $4"
    taskset -c $core ~/.juliaup/bin/julia --project=$HOME/rk_julia/jlenv_ns refrep.jl tabs/s${sz}p7.json $2 $f $3 256 30 $4 > $f.rrefout 2>&1 < /dev/null
    echo "$(date +%FT%T) refined $f rc=$?"
    continue
  fi
  [ -e "runs/$name.log" ] && { echo "$(date +%FT%T) skip $name (log exists)"; continue; }
  echo "$(date +%FT%T) start $name $args"
  taskset -c $core ~/.juliaup/bin/julia --project=$HOME/rk_julia/jlenv_ns eo7r.jl out=runs/$name $args < /dev/null
  echo "$(date +%FT%T) end $name rc=$?"
done < "$file"
echo "$(date +%FT%T) queue done"
