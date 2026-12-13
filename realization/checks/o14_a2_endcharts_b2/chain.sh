#!/bin/bash
# usage: chain.sh CHART N LOGB CPU  -- CRT, factorization over Q, place tests (one core)
cd ~/rk_a2_b2
J="systemd-run --user --scope -q -p MemoryMax=12G -p MemorySwapMax=0 taskset -c $4 $HOME/.juliaup/bin/julia --project=env"
/usr/bin/time -v $J jl/crt.jl $1 $2 $3 > runs/crt$1.log 2> runs/crt$1.time || exit 1
/usr/bin/time -v $J jl/factorR.jl $1 > runs/factor$1.log 2> runs/factor$1.time || exit 1
$J jl/place.jl specs/chart$1.json $1 all 30 > runs/place$1.log 2>&1
