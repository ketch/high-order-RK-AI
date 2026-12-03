#!/bin/bash
# Validate the reverse kernel on both order-11 designs (CPUs 32, 33), memory cap.
ulimit -v 16000000
cd ~/rk_search/search/structured_ns
J=~/.juliaup/bin/julia; ENV=~/rk_julia/jlenv_ns
taskset -c 32 nice -n 10 $J -t 1 --project=$ENV validate_rev.jl lob17_p11_o12333_q4_seq3451122345_u012 > ~/rk_search/p11/valrev_lob17.log 2>&1 &
taskset -c 33 nice -n 10 $J -t 1 --project=$ENV validate_rev.jl lob18_p11_o123334_q4445555555_seq3451122345_u012 > ~/rk_search/p11/valrev_lob18.log 2>&1 &
wait
echo done > ~/rk_search/p11/VALREV_DONE
