#!/bin/bash
# usage: run_chain.sh CPU MODE BASE1 BASE2 ...   (runs bases in sequence on one core; logs in logs/bases/)
cd ~/rk_o14_simpl_branch2_b
cpu=$1; mode=$2; shift 2
mkdir -p logs/bases
ulimit -v 24000000
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
for b in "$@"; do
  name=$(echo "$b" | tr -c 'a-zA-Z0-9\n' '_')
  /usr/bin/time -v taskset -c $cpu ~/.juliaup/bin/julia --project=env places.jl remaining.json "$b" $mode 40 > ${LOGDIR:-logs/bases}/$name.$mode.log 2>&1
done
