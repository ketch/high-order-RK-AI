#!/bin/bash
# job_formula.sh CORE: stage bounds from formula tables (g + h <= 120), KMAX 2500
cd ~/rk_block_count_b/realization/checks/block_count_b || exit 1
CORE=$1
ulimit -v 16000000
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
for kind in hand lead; do
  [ -f tables/F_${kind}_120.txt ] || python3 -B gen_formula_table.py $kind 120 tables/F_${kind}_120.txt
  taskset -c $CORE python3 -B own_bounds.py tables/F_${kind}_120.txt 2500 220 results/B_F${kind}_120.json > logs/B_F${kind}_120.log 2>&1
  taskset -c $CORE python3 -B own_bounds.py tables/F_${kind}_120.txt 2500 220 results/Bstrict_F${kind}_120.json - strict > logs/Bstrict_F${kind}_120.log 2>&1
done
echo done
