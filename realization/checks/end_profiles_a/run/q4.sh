#!/bin/bash
ulimit -v 8000000
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PY=~/rk_cert19/venv/bin/python3
cd ~/rk_check_endprof_a
SHOWK=13,14,15 $PY endsvd.py methods/s100_p30_certify30.txt 30 > logs/p30_show.log 2>&1
SHOWK=13,14,15 $PY endsvd.py methods/s100_p30_certify30.txt 30 dps=250 > logs/p30_show_dps250.log 2>&1
SHOWK=14,15 $PY endsvd.py methods/s107_p31_exactj31P_94.txt 31 > logs/p31_show.log 2>&1
SHOWK=15,16 $PY endsvd.py methods/erk32_118_a.txt 32 > logs/p32_show.log 2>&1  # erk32_118_a.txt removed 2026-12-12; see realization/cleanup/METHODS.md
SHOWK=15,16 $PY endsvd.py methods/erk32_118_a.txt 32 dps=250 > logs/p32_show_dps250.log 2>&1  # erk32_118_a.txt removed 2026-12-12; see realization/cleanup/METHODS.md
