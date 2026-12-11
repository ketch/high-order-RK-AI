#!/bin/bash
# fam16.sh: tableaux of the (16,25) linear family from the zeros of ../dirk/order16/logs/zeros_both_all.txt
# (build_lin.jl, copy with K3, K4 from the environment), then defects.py on each.  Run in ~/rk_realcert.
cd ~/rk_realcert/o16
J="$HOME/.juliaup/bin/julia --project=$HOME/rk_julia/jlenv_ns"
run() { # line k3 k4
  out=../methods/fam16_L$1_k$2_$3.txt
  [ -f $out ] || K3=$2 K4=$3 $J build_lin.jl zeros_both_all.txt $1 $out 520 > ../logs/build_L$1_k$2_$3.log 2>&1
  [ -f $out ] && (cd .. && python3 defects.py methods/fam16_L$1_k$2_$3.txt 16 > logs/def_fam16_L$1_k$2_$3.log 2>&1)
}
for L in 1 2 3 4 5 6 7 8 9 10 11 12 13; do run $L 0.1 0.15; done
for L in 1 2 3; do run $L -0.3 0.5; run $L 0.6 -0.2; done
