#!/bin/bash
# run_rank23.sh: after the ODE job (PID given): Jacobian rank of the 41 first-part equations at the refined zero of k16T1
cd ~/rk_chk33_b; while kill -0 $1 2>/dev/null; do sleep 20; done
cd jl; md5sum fp6.jl game.jl rank16.jl svd_rank.py data/*
/usr/bin/time -v $HOME/.juliaup/bin/julia -t1 --project=$HOME/rk_julia/jlenv_ns rank16.jl data/pf16_all_line1.jsonl 1 jac_k16T1.txt > logs/rank16.log 2> logs/rank16.time
/usr/bin/time -v python3 -B svd_rank.py jac_k16T1.txt > logs/svd_rank.log 2> logs/svd_rank.time
echo done
