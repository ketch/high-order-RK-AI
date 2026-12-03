#!/bin/bash
# usage: camp2.sh cpu case1 case2 ...   case = p:s:variant:k0:k1   variant in plain|cs|c2_cs|lc2_cs
# start file starts/v_<variant>_<p>_<s>.bin holds starts 0..NMAX-1 (pre-generated)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
cpu=$1; shift
for cs in "$@"; do
  IFS=: read p s v k0 k1 <<< "$cs"
  case $v in plain|sig1|sig3) o="";; cs) o="fixcs=1";; c2_cs|lc2_cs) o="c2fix=1 fixcs=1";; esac
  taskset -c $cpu ~/.juliaup/bin/julia --project=$HOME/rk_julia/jlenv_ns -t 1 spine_ns.jl $p $s starts/v_${v}_${p}_${s}.bin $k0 $k1 $o outdir=out tag=ns_${v}_${p}_${s}
done
