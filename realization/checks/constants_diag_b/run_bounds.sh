#!/bin/bash
# run_bounds.sh CORE KMAX GMAX  (workstation; all scenarios; results B_SCEN.json, log logs/run_bounds.log)
cd ~/rk_cdiag_b || exit 1
CORE=$1; K=$2; G=$3
ulimit -v 16000000
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
taskset -c $CORE python3 -B own_bounds.py thm1only $K $G B_thm1only.json
taskset -c $CORE python3 -B own_bounds.py T_stored_80.txt $K $G B_stored12.json 12
for sc in stored thm11 none H1 capk cap0 capkF cap0F; do
  taskset -c $CORE python3 -B own_bounds.py T_${sc}_80.txt $K $G B_${sc}.json
done
taskset -c $CORE python3 -B own_bounds.py T_stored_80.txt $K 120 B_stored_G120.json
taskset -c $CORE python3 -B own_bounds.py T_stored_80.txt $K $G B_stored_S40.json 40
taskset -c $CORE python3 -B own_bounds.py T_stored_80.txt $K $G B_stored_S60.json 60
