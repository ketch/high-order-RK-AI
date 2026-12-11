#!/bin/bash
ulimit -v 8000000
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PY=~/rk_cert19/venv/bin/python3
cd ~/rk_check_endprof_a
$PY endsvd.py methods/s39_p18_first.txt 18 9 > logs/p18.log 2>&1
$PY endsvd.py methods/erk28_88_a.txt 28 9 > logs/p28.log 2>&1
for f in "s35_p17_first 17" "s43_p19_first 19" "s21_52_a 21" "s22_56_a 22" "erk23_60_a 23" "erk25_71_a 25" "erk26_76_a 26" "erk27_83_a 27" "erk29_94_a 29" "erk30_100_a 30" "erk31_107_a 31"; do set -- $f; $PY endsvd.py methods/$1.txt $2 > logs/p$2.log 2>&1; done
for f in "s39_p18_first 18" "erk28_88_a 28" "erk23_60_a 23" "erk30_100_a 30" "erk31_107_a 31"; do set -- $f; $PY endsvd.py methods/$1.txt $2 zero=1e-50 dead=1 > logs/p$2_zd.log 2>&1; done
