#!/bin/bash
# core 60: wait for fibres 0..700 (PID 2122688), then fibres 700..1000, random list, negative control
cd ~/rk_chk_o14r5_a
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 JULIA_NUM_THREADS=1
J="systemd-run --user --scope -p MemoryMax=32G -p MemorySwapMax=0 taskset -c 60 $HOME/.juliaup/bin/julia --project=env code/fibres.jl"
while kill -0 2122688 2>/dev/null; do sleep 30; done
echo "fib_A ended $(date)"
$J data enum 700 1000 > logs/fib_B.log 2>&1
echo "fib_B ended $(date)"
$J data list data/fr_random.txt > logs/fib_rand.log 2>&1
echo "fib_rand ended $(date)"
printf "2 1\n-2 1\n-1 2\n" > data/fr_neg.txt
PERTURB=1 $J data list data/fr_neg.txt > logs/fib_neg.log 2>&1
echo "fib_neg ended $(date)"
echo CHAIN60 DONE
