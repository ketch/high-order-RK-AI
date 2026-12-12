#!/bin/bash
# job_ctrl2.sh CORE (workstation): tables at g + h <= 40 (file names T40_*) and the block controls (fields, extra).
cd ~/rk_block_count_b/realization/checks/block_count_b || exit 1
CORE=$1
ulimit -v 16000000
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
for sc in stored blkhalf bud0 bud1 bud2 bud3 bud5 bud10 bud20; do
  taskset -c $CORE ./bud_count $sc 40 > tables/T40_${sc}.txt 2> logs/T40_${sc}.log
done
echo tables40 done
taskset -c $CORE python3 -B controls.py fields extra > logs/controls_fields_extra2.log 2>&1
echo controls done
