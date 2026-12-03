#!/bin/bash
# 12-stage structured search with NonlinearSolve geo LM. Worker w of nw takes jobs j = w, w+nw, ...;
# job j runs design DES[j % 10] on starts [100*(j/10), 100*(j/10)+100) of seed 2001, maxiters 8000.
w=$1; nw=$2
DES=(moenius13_fix34_bfreeTrue_del5 moenius13_fix34_bfreeTrue_del9 moenius13_fix34_bfreeTrue_del10
     moenius13_fix34_bfreeTrue_del11 moenius13_fix34_bfreeTrue_del13
     moenius13_notie_fix34_bfreeTrue_del5 moenius13_notie_fix34_bfreeTrue_del9 moenius13_notie_fix34_bfreeTrue_del10
     moenius13_notie_fix34_bfreeTrue_del11 moenius13_notie_fix34_bfreeTrue_del13)
OUT=~/rk_qs/out_ns12
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 JULIA_NUM_THREADS=1
mkdir -p $OUT
cd ~/rk_qs/quadstruct_ns
for ((j = w; j < 1000; j += nw)); do
  d=${DES[$((j % 10))]}; k0=$((100 * (j / 10))); k1=$((k0 + 100))
  ~/.juliaup/bin/julia -t 1 --project=$HOME/rk_julia/jlenv_ns qs_ns_driver.jl geo $d 2001 $k0 $k1 $OUT/$d 8000 >> $OUT/err_$w.txt 2>&1
done
echo done $w >> $OUT/done.txt
