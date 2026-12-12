#!/bin/bash
ulimit -v 8000000
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PY=~/rk_cert19/venv/bin/python3
cd ~/rk_check_endprof_a
$PY endsvd.py methods/s39_p18_realization_first.txt 18 9 > logs/p18.log 2>&1
$PY endsvd.py methods/s88_p28_exactb28w_1.txt 28 9 > logs/p28.log 2>&1
for f in "s35_p17_realization_first 17" "s43_p19_realization_first 19" "s52_p21_realization_a 21" "s56_p22_realization_a 22" "s60_p23_cgpt 23" "s71_p25_cgpt 25" "s76_p26_cgpt 26" "s83_p27_cgpt 27" "s94_p29_certify29_c29s 29" "s100_p30_certify30 30" "s107_p31_exactj31P_94 31"; do set -- $f; $PY endsvd.py methods/$1.txt $2 > logs/p$2.log 2>&1; done
for f in "s39_p18_realization_first 18" "s88_p28_exactb28w_1 28" "s60_p23_cgpt 23" "s100_p30_certify30 30" "s107_p31_exactj31P_94 31"; do set -- $f; $PY endsvd.py methods/$1.txt $2 zero=1e-50 dead=1 > logs/p$2_zd.log 2>&1; done
