#!/bin/bash
ulimit -v 8000000
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PY=~/rk_cert19/venv/bin/python3
cd ~/rk_check_endprof_a
if [ "$1" = a ]; then
$PY stageorders.py methods/s20_47_a.txt 10 > logs/so20.log 2>&1
$PY stageorders.py methods/erk28_88_a.txt 10 > logs/so28.log 2>&1
else
$PY stageorders.py methods/erk24_65_a.txt 10 > logs/so24.log 2>&1
$PY stageorders.py methods/erk32_118_a.txt 10 > logs/so32.log 2>&1
fi
