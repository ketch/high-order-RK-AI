#!/bin/bash
# run_ws.sh (check A of seff7_repeated): workstation jobs. Usage: bash run_ws.sh CORE_JULIA CORE_PY
# 1. cmp_eo7r.jl on the 10 stored methods (eo7r.jl of the search folder, read only), then cmp_rows.py on its output;
# 2. mpcheck.py on all refined control points (*.rref of the search folder, read only).
D=$HOME/rk_checks/seff7_repeated_a; S=$HOME/rk_seff7_rep
cd $D || exit 1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 JULIA_NUM_THREADS=1
(
  for f in methods/*.txt; do
    pr=$(sed -n '1s/.*c_\([0-9]*\) = c_\([0-9]*\).*/\1 \2/p' $f)
    b=$(basename $f .txt)
    taskset -c $1 ~/.juliaup/bin/julia --project=$HOME/rk_julia/jlenv_ns cmp_eo7r.jl $S $S/tabs/s8p7.json $f $pr pert/$b
  done
  taskset -c $1 python3 cmp_rows.py pert/*.txt
) > $D/cmp_eo7r.txt 2>&1 &
taskset -c $2 python3 mpcheck.py $S/runs/*.rref > $D/mpcheck_all_rref.txt 2>&1
wait
echo done >> $D/cmp_eo7r.txt
