#!/bin/bash
# (9,12) reduced search with NonlinearSolve.jl LM (geodesic acceleration), the project default solver.
# Starts: data/rstarts_s12_p9.txt (24000 starts, reduced_search.start with seed 401).
# 12 workers pinned to cores 68-79 (nice 15), worker w takes starts [2000 w, 2000 (w+1)).
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
# Memory cap per worker (address space 4 GB; each worker uses about 1 GB resident, 1.6 GB virtual).
ulimit -v 4194304
cd ~/rk_reduced/ns
for w in $(seq 0 11); do
  k0=$((2000 * w)); k1=$((2000 * (w + 1)))
  taskset -c $((68 + w)) nice -n 15 ~/.juliaup/bin/julia -t 1 --project=$HOME/rk_julia/jlenv_ns ns_reduced_driver.jl geo 12 9 $k0 $k1 out912 > out912_w$w.stdout 2>&1 &
done
wait
echo done > out912/ALL_DONE
