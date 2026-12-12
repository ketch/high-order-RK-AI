#!/bin/bash
# run_strict.sh CORE SCEN...  (workstation): bounds with pairs outside the table g+h <= 80 forbidden (B_SCEN_strict.json)
cd ~/rk_cdiag_b || exit 1
CORE=$1; shift
ulimit -v 16000000
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
for sc in "$@"; do taskset -c $CORE python3 -B own_bounds.py T_${sc}_80.txt 2500 220 B_${sc}_strict.json - strict; done
