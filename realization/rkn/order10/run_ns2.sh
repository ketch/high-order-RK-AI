#!/bin/bash
# sequential rkn_ns2.jl searches on one core; each job: "p s tlim seed tag mode"
cd ~/rk_rkn_o10
for job in "$@"; do
  set -- $job
  ~/.juliaup/bin/julia --project=$HOME/rk_julia/jlenv_ns rkn_ns2.jl progs/exact_full_$1.txt $1 $2 10000000 $3 $4 $5 sols $6 > logs/$5_p$1_s$2_$4.log 2>&1
done
