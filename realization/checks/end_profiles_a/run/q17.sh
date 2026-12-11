#!/bin/bash
ulimit -v 8000000
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PY=~/rk_cert19/venv/bin/python3
cd ~/rk_check_endprof_a
$PY endsvd.py methods/s20_47_a.txt 20 10 > logs/p20.log 2>&1
$PY endsvd.py methods/erk24_65_a.txt 24 9 > logs/p24.log 2>&1
$PY endsvd.py methods/erk32_118_a.txt 32 9 > logs/p32.log 2>&1
for f in "s20_47_a 20" "erk24_65_a 24" "erk32_118_a 32"; do set -- $f; $PY endsvd.py methods/$1.txt $2 zero=1e-50 dead=1 > logs/p$2_zd.log 2>&1; done
