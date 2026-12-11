#!/bin/bash
# core 28: Float64x2 LM at order 12 (part 2)
J="$HOME/.juliaup/bin/julia -t1 --project=jlenv"
MU0=1e-30 MUDEC=10 $J lm.jl xlm ctl 2 out/st_1e-8/start_ctl_k0.txt 40 out/x2_1e-8_k0.txt 3600
while [ ! -f out/f64_1e-3/end_ctl_k0.txt ]; do sleep 60; done
MU0=1e-30 MUDEC=10 $J lm.jl xlm ctl 2 out/f64_1e-3/end_ctl_k0.txt 60 out/x2_from_f64end_1e-3_k0.txt 3600
$J lm.jl xlm ctl 2 out/st_1e-3/start_ctl_k0.txt 5000 out/x2_1e-3_k0.txt 14400
echo ALLDONE
