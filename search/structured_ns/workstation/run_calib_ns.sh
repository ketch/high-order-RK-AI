#!/bin/bash
# Geodesic NonlinearSolve LM on structured2 design stepanov15_p10, starts 0-2399 (default_rng([1,k])),
# maxiters 3000, on CPUs 32 and 33 (manager allocation), nice 10, single-threaded.
cd ~/rk_search/search/structured_ns
OUT=~/rk_search/calib_ns
mkdir -p $OUT
J=~/.juliaup/bin/julia; ENV=~/rk_julia/jlenv_ns
taskset -c 32 nice -n 10 $J -t 1 --project=$ENV ns_structured_driver.jl stepanov15_p10 0 1200 3000 $OUT geo > $OUT/stdout_0.txt 2>&1 &
taskset -c 33 nice -n 10 $J -t 1 --project=$ENV ns_structured_driver.jl stepanov15_p10 1200 2400 3000 $OUT geo > $OUT/stdout_1.txt 2>&1 &
wait
echo done > $OUT/ALL_DONE
