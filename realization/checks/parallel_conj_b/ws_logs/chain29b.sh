#!/bin/bash
J="$HOME/.juliaup/bin/julia -t1 --project=jlenv"
while kill -0 1569504 2>/dev/null; do sleep 20; done
$J lm.jl ctl 1e-3 0 1 2500 out/f64_1e-3
MU0=1e-30 MUDEC=10 $J lm.jl xlm ctl 2 out/f64_1e-3/end_ctl_k0.txt 60 out/x2_from_f64end_1e-3_k0.txt 3600
$J lm.jl calpol 0 30 out/cal
$J lm.jl ctl 1e-3 1 4 2500 out/f64_1e-3
$J lm.jl ctl 1e-6 0 1 2500 out/f64_1e-6
echo ALLDONE
