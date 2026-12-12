#!/bin/bash
# job_tables.sh CORE S SCEN...   (workstation, one core, 16 GB virtual-memory cap)
# For each scenario: table tables/T_SCEN_S.txt (bud_count), peak memory in logs/T_SCEN_S.log;
# then stage bounds with own_bounds.py (KMAX 2500, GMAX 220), with outside pairs allowed and forbidden ("strict").
cd ~/rk_block_count_b/realization/checks/block_count_b || exit 1
CORE=$1; S=$2; shift 2
ulimit -v 16000000
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
for sc in "$@"; do
  /usr/bin/time -v taskset -c $CORE ./bud_count $sc $S > tables/T_${sc}_${S}.txt 2> logs/T_${sc}_${S}.log || { echo "table $sc failed"; continue; }
  taskset -c $CORE python3 -B own_bounds.py tables/T_${sc}_${S}.txt 2500 220 results/B_${sc}_${S}.json > logs/B_${sc}_${S}.log 2>&1
  taskset -c $CORE python3 -B own_bounds.py tables/T_${sc}_${S}.txt 2500 220 results/Bstrict_${sc}_${S}.json - strict > logs/Bstrict_${sc}_${S}.log 2>&1
done
echo done
