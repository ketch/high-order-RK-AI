#!/bin/bash
ulimit -v 8000000
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PY=~/rk_cert19/venv/bin/python3
cd ~/rk_check_endprof_a
if [ "$1" = a ]; then
$PY endsvd.py methods/s100_p30_certify30.txt 30 raw=1 > logs/r30.log 2>&1
$PY endsvd.py methods/erk32_118_a.txt 32 raw=1 > logs/r32.log 2>&1  # erk32_118_a.txt removed 2026-12-12; see realization/cleanup/METHODS.md
$PY endsvd.py methods/s47_p20_cgpt.txt 20 raw=1 > logs/r20.log 2>&1
for f in "s56_p22_realization_a 22" "s71_p25_cgpt 25" "s83_p27_cgpt 27" "s100_p30_certify30 30"; do set -- $f; $PY endsvd.py methods/$1.txt $2 9 > logs/w$2.log 2>&1; done
else
$PY endsvd.py methods/s107_p31_exactj31P_94.txt 31 raw=1 > logs/r31.log 2>&1
$PY endsvd.py methods/s88_p28_exactb28w_1.txt 28 raw=1 > logs/r28.log 2>&1
$PY endsvd.py methods/s65_p24_cgpt.txt 24 raw=1 > logs/r24.log 2>&1
for f in "s52_p21_realization_a 21" "s60_p23_cgpt 23" "s76_p26_cgpt 26" "s94_p29_certify29_c29s 29" "s107_p31_exactj31P_94 31"; do set -- $f; $PY endsvd.py methods/$1.txt $2 9 > logs/w$2.log 2>&1; done
fi
