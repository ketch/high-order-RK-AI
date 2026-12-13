#!/bin/bash
# Workstation runner for the mod-p part of checker B (branch 2). Run inside the work folder that
# holds the jl/ scripts, env/ (Julia environment with Nemo) and bases.txt.
# Memory is capped with systemd-run (ulimit -v makes Julia abort at start-up).
# Stage 1 (exact over Q): regular curve and shape -> regular_polys.txt
# Stage 2: H(k0) mod 65537 at all k0 in three chunks (three single-threaded processes)
# Stage 3: interpolation, squarefree layers, simple-layer test, controls, fibre accounting.
set -e
JL="$HOME/.juliaup/bin/julia --project=env"
P=${P:-65537}
case "$1" in
  regular)  exec systemd-run --user --scope -q -p MemoryMax=16G -p MemorySwapMax=0 taskset -c ${CPU:-45} $JL regular.jl remaining_regular.txt ;;
  hchunk)   exec systemd-run --user --scope -q -p MemoryMax=4G -p MemorySwapMax=0 taskset -c $CPU $JL hloop.jl $P $2 $3 regular_polys.txt hvals_${P}_$2.txt ;;
  interp)   exec systemd-run --user --scope -q -p MemoryMax=16G -p MemorySwapMax=0 taskset -c ${CPU:-45} $JL interp.jl $P Hcoef_$P.txt hvals_${P}_*.txt ;;
  simple)   exec systemd-run --user --scope -q -p MemoryMax=16G -p MemorySwapMax=0 taskset -c ${CPU:-45} $JL simple.jl $P Hcoef_$P.txt regular_polys.txt ;;
  controls) exec systemd-run --user --scope -q -p MemoryMax=4G -p MemorySwapMax=0 taskset -c ${CPU:-46} $JL controls.jl $P regular_polys.txt 8 ;;
  fibres)   exec systemd-run --user --scope -q -p MemoryMax=16G -p MemorySwapMax=0 taskset -c ${CPU:-47} $JL fibres.jl $P regular_polys.txt Hcoef_$P.txt bases.txt 5 ;;
esac
