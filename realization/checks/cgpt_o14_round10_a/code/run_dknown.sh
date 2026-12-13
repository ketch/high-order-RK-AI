#!/bin/bash
. $HOME/rk_cgpt_o14_r8_a/env.sh
ulimit -v 8000000
cd $HOME/rk_cgpt_o14_r10_a/src/bb/round10
c++ -std=c++17 -O3 -iquote $HOME/rk_cgpt_o14_r10_a/w2 -iquote ../round8 all.cpp $(pkg-config --cflags --libs flint) -o $HOME/rk_cgpt_o14_r10_a/w2/all || exit 1
while read -r key m i j; do
  $HOME/rk_cgpt_o14_r10_a/w2/all $HOME/rk_cgpt_o14_r10_a/r8/curveq $HOME/rk_cgpt_o14_r10_a/r8/iib $key $m $i $j | grep " vals \|^done "
done < cases
