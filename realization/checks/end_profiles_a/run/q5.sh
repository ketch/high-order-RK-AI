#!/bin/bash
ulimit -v 8000000
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PY=~/rk_cert19/venv/bin/python3
cd ~/rk_check_endprof_a
if [ "$1" = a ]; then
$PY endsvd.py methods/erk30_100_a.txt 30 raw=1 > logs/r30.log 2>&1
$PY endsvd.py methods/erk32_118_a.txt 32 raw=1 > logs/r32.log 2>&1
$PY endsvd.py methods/s20_47_a.txt 20 raw=1 > logs/r20.log 2>&1
for f in "s22_56_a 22" "erk25_71_a 25" "erk27_83_a 27" "erk30_100_a 30"; do set -- $f; $PY endsvd.py methods/$1.txt $2 9 > logs/w$2.log 2>&1; done
else
$PY endsvd.py methods/erk31_107_a.txt 31 raw=1 > logs/r31.log 2>&1
$PY endsvd.py methods/erk28_88_a.txt 28 raw=1 > logs/r28.log 2>&1
$PY endsvd.py methods/erk24_65_a.txt 24 raw=1 > logs/r24.log 2>&1
for f in "s21_52_a 21" "erk23_60_a 23" "erk26_76_a 26" "erk29_94_a 29" "erk31_107_a 31"; do set -- $f; $PY endsvd.py methods/$1.txt $2 9 > logs/w$2.log 2>&1; done
fi
