#!/bin/bash
# core 29: calibration (part 3), then float64 LM controls at order 12 (part 2)
J="$HOME/.juliaup/bin/julia -t1 --project=jlenv"
$J lm.jl cal 0 30 3000 out/cal
$J lm.jl ctl 1e-3 0 1 2500 out/f64_1e-3
$J lm.jl ctl 1e-8 0 1 2500 out/f64_1e-8
$J lm.jl ctl 1e-6 0 1 2500 out/f64_1e-6
$J lm.jl ctl 1e-3 1 4 2500 out/f64_1e-3
$J lm.jl ctl 1e-8 1 2 2500 out/f64_1e-8
$J lm.jl ctl 1e-6 1 2 2500 out/f64_1e-6
echo ALLDONE
