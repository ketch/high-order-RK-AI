#!/bin/bash
# sequential Julia searches on one core: batchj8.sh CORE TAG TLIM SEED mode1 mode2 ...  ((8,7), full conditions)
core=$1; tag=$2; tl=$3; seed=$4; shift 4
cd ~/rk_rkn_o8
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 JULIA_NUM_THREADS=1
[ -f progs/full_8.txt ] || python3 rkn_prog.py 8 full progs/full_8.txt
for mode in "$@"; do
  taskset -c $core ~/.juliaup/bin/julia --project=$HOME/rk_julia/jlenv_ns rkn_ns8.jl progs/full_8.txt 8 7 1000000 $tl $seed $tag sols $mode > logs/${tag}_${mode}_$seed.log 2>&1
done
echo "BATCH DONE $(date +%T)" >> logs/${tag}_done.log
