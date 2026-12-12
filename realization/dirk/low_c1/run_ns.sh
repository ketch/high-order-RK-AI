#!/bin/bash
# usage: run_ns.sh CPU TAG "p s spec nstart seed tlim" ["..."] ...
# Runs ns_dirk.jl jobs one after another on one pinned CPU, single-threaded, resident memory capped at 8 GB.
cpu=$1; tag=$2; shift 2
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 JULIA_NUM_THREADS=1
for job in "$@"; do
  set -- $job
  name=ns_p$1s$2_$(echo $3 | tr -d "=,/")_seed$5
  systemd-run --user --scope -q -p MemoryMax=8G -p MemorySwapMax=0 \
    taskset -c $cpu ~/.juliaup/bin/julia -t 1 --project=$HOME/rk_julia/jlenv_ns ns_dirk.jl tables/trees_p$1.txt $2 $3 $4 $5 $6 sols/$name > logs/$name.log 2>&1
done
echo done > logs/$tag.done
