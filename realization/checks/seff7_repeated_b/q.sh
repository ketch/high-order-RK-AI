#!/bin/bash
# usage: q.sh CORE "CMD ARGS" ...  (each item: "search NAME s mode pi pj delta R seed tmax" or "refine s pi pj FILE.sol"
# or "test FILES"); sequential, single-threaded, 8 GB cap; runs in ~/rk_checks/seff7_repeated_b/runs
core=$1; shift
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
ulimit -v 8000000
cd ~/rk_checks/seff7_repeated_b/runs || exit 1
JL="taskset -c $core $HOME/.juliaup/bin/julia --project=$HOME/rk_julia/jlenv_ns"
for job in "$@"; do
  set -- $job
  kind=$1; shift
  echo "$(date +%T) start $kind $*"
  case $kind in
    search) $JL ../rsearch.jl "$@" ;;
    refine) $JL ../rrefine.jl "$@" ;;
    test)   $JL ../test_rep.jl "$@" > test_rep.log 2>&1 ;;
  esac
  echo "$(date +%T) end $kind $* rc=$?"
done
