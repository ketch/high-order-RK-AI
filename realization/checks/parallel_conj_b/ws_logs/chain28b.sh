#!/bin/bash
J="$HOME/.juliaup/bin/julia -t1 --project=jlenv"
$J lm.jl xlm ctl 2 out/st_1e-3/start_ctl_k0.txt 5000 out/x2_1e-3_k0.txt 10800
echo ALLDONE
