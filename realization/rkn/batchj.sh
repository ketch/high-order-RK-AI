#!/bin/bash
# sequential Julia searches on one core; args: tag then jobs "p s nstarts tlim seed lin|full [mode]"
tag=$1; shift
for job in "$@"; do
  set -- $job
  ~/.juliaup/bin/julia --project=$HOME/rk_julia/jlenv_ns rkn_ns.jl progs/$6_$1.txt $1 $2 $3 $4 $5 $6 sols ${7:-none} > logs/${tag}_p$1_s$2_$6${7:-}_$5.log 2>&1
done
