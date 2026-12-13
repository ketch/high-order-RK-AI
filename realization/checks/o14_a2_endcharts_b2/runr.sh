#!/bin/bash
# usage: runr.sh CHART FIRST LAST CPU  -- R mod p for primes FIRST..LAST (1-based lines of primes61.txt)
cd ~/rk_a2_b2
P=$(sed -n "$2,$3p" primes61.txt | tr '\n' ' ')
exec systemd-run --user --scope -q -p MemoryMax=6G -p MemorySwapMax=0 taskset -c $4 ~/.juliaup/bin/julia --project=env jl/rmod.jl specs/chart$1.json $1 0 $P
