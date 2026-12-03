#!/bin/bash
# usage: rmcamp.sh cpu p s jlist maxfiles glob [pfinal]
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
cpu=$1; p=$2; s=$3; js=$4; nmax=$5; pat=$6; pf=${7:-$2}
n=0
for f in $pat; do
  [ $n -ge $nmax ] && break; n=$((n+1))
  taskset -c $cpu ~/rk_reduced/venv/bin/python remove_sp.py $p $s $f $js pfinal=$pf tag=$(basename $f .npy) outdir=out/rm
done
