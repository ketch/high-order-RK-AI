#!/bin/bash
# sequential follow-up runs on one core (k = 1 high-precision leaf, then k = 2)
cd "$(dirname "$0")/.."
while pgrep -f "exactfib.jl 1 421" > /dev/null; do sleep 20; done
ulimit -v 24000000
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
ONLY="1/1d2m10 1/1d2m10 1/2d2m2 1/1d2m2 1/1d2m2 1/2d2m1" PRUNEDEG=8 SCAP=300 SERIES=160,240 MAXDEG=8 NUMCHECK=1 \
  taskset -c 8 $HOME/.juliaup/bin/julia --project=env code/exactfib.jl 1 421 > logs/s_1_hi.log 2>&1
PRUNEDEG=8 SCAP=100 SERIES=20,40,80 MAXDEG=8 NUMCHECK=1 \
  taskset -c 8 $HOME/.juliaup/bin/julia --project=env code/exactfib.jl 2 421 > logs/s_2.log 2>&1
