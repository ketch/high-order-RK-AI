#!/bin/bash
ulimit -v 8000000
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PY=~/rk_cert19/venv/bin/python3
cd ~/rk_check_endprof_a
if [ "$1" = a ]; then
$PY stageorders.py methods/s47_p20_cgpt.txt 10 > logs/so20.log 2>&1
$PY stageorders.py methods/s88_p28_exactb28w_1.txt 10 > logs/so28.log 2>&1
else
$PY stageorders.py methods/s65_p24_cgpt.txt 10 > logs/so24.log 2>&1
$PY stageorders.py methods/erk32_118_a.txt 10 > logs/so32.log 2>&1  # erk32_118_a.txt removed 2026-12-12; see realization/cleanup/METHODS.md
fi
