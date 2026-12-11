#!/bin/bash
# core 28: distance scan along one ray (same N(0,1) vector, seed 1000) at sigma = 1e-7, 1e-5, 1e-4
J="$HOME/.juliaup/bin/julia -t1 --project=jlenv"
for s in 1e-7 1e-5 1e-4; do MU0=1e-16 MUDEC=10 $J lm.jl ctl $s 0 1 300 out/f64pol_$s; done
for s in 1e-5 1e-4; do MU0=1e-16 MUDEC=10 $J lm.jl xlm ctl 2 out/f64pol_$s/start_ctl_k0.txt 60 out/x2_${s}_k0.txt 2400; done
for s in 1e-5 1e-4; do $J lm.jl ctl $s 0 1 2500 out/f64_$s; done
echo ALLDONE
