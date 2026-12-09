#!/bin/zsh
# Checker b: classical order 6, 7 stages, depth 6, all five profiles, 3 seeds, each process <= 50 s.
cd ${0:A:h}
for seed in 101 102 103; do for prof in 2,1,1,1,1 1,2,1,1,1 1,1,2,1,1 1,1,1,2,1 1,1,1,1,2; do
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 classical_search.py 6 $prof 100 $seed 50
done; done
