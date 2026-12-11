#!/bin/bash
# usage: runblk.sh core point
cd ~/rk_chk_p9_b; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1; ulimit -v 16000000
J="taskset -c $1 $HOME/.juliaup/bin/julia -t 1 --project=$HOME/rk_julia/jlenv_ns chk_block.jl"
$J pts/$2.txt.polished 512 12 3 1e-6 11 > blk_$2_512_d6.log 2>&1
$J pts/$2.txt.polished 512 12 2 1e-3 12 > blk_$2_512_d3.log 2>&1
