#!/bin/bash
# Polish (BigFloat Gauss-Newton, polish.jl) the order-9 float64 solutions on 3 processors (25 stages, widths 3^8) of the
# first round (~/rk_parallel/p9w3) whose same-step rows are at least 1e-2 apart; one after another, 256 bits.
J="$HOME/.juliaup/bin/julia -t1 --project=$HOME/rk_julia/jlenv_ns"
for k in 97 162 98 83 66 104 12 10; do
  echo "== k$k $(date +%T)"
  $J polish.jl 9 3,3,3,3,3,3,3,3 ../rk_parallel/p9w3/sol_p9_w33333333_geo_nodes_b30_seed1_k$k.txt pol/s25_p9_d9_w33333333_k$k.txt 256 40
done
echo ALLDONE
