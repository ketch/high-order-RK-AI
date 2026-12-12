#!/bin/bash
# job_ctrl.sh CORE   (workstation): reference vs C++ count at g + h <= 14; tables at g + h <= 40; block controls.
cd ~/rk_block_count_b/realization/checks/block_count_b || exit 1
CORE=$1
ulimit -v 16000000
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
for sc in stored blkhalf bud0 bud1 bud2 bud3 bud5 bud20; do
  taskset -c $CORE python3 -B bud_ref.py $sc 14 tables/ref_${sc}_14.txt
  taskset -c $CORE ./bud_count $sc 14 > tables/cpp_${sc}_14.txt 2>/dev/null
  if cmp -s tables/ref_${sc}_14.txt tables/cpp_${sc}_14.txt; then echo "$sc S=14: reference = C++"; else echo "$sc S=14: DIFFERENT"; fi
done
for sc in stored blkhalf bud0 bud1 bud2 bud3 bud5 bud10 bud20; do
  taskset -c $CORE ./bud_count $sc 40 > tables/T_${sc}_40.txt 2> logs/T_${sc}_40.log
done
echo tables40 done
taskset -c $CORE python3 -B controls.py fields extra > logs/controls_fields_extra.log 2>&1
echo controls done
