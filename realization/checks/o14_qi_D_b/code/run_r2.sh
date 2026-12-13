#!/bin/bash
# usage: run_r2.sh "CHARTS" N  -- R2 mod the first N primes of primes61.txt, for each chart in turn
cd ~/rk_o14_qi_D_b
P=$(sed -n "1,$2p" primes61.txt | tr '\n' ' ')
for c in $1; do
  ~/.juliaup/bin/julia --project=env r2mod.jl $c $P
done
