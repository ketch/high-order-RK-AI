#!/bin/bash
# contq.sh CORE: cont87.jl with k = 8 (b_8 = t b_8^0, t from 1 to 0; no gap barrier, coefficient cap R = 1e4) from
# every (8,7) method in starts/s8_p7_*.txt and every genuine control method runs/K*.sol.line*.ref.
core=$1
cd ~/rk_seff7_search
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 JULIA_NUM_THREADS=1
mkdir -p cont
for m in starts/s8_p7_*.txt runs/K*.sol.line*.ref; do
  b=$(basename $m .txt); b=${b%.ref}
  [ -e cont/${b}_k8.path ] && continue
  P=7 python3 make_starts.py cont/z_$b.txt 8 z $m
  echo "$(date +%FT%T) $b"
  taskset -c $core ~/.juliaup/bin/julia --project=$HOME/rk_julia/jlenv_ns cont87.jl tabs/s8p7.json cont/z_$b.txt 8 cont/${b}_k8.path 0 1e4
done
echo "$(date +%FT%T) done"
