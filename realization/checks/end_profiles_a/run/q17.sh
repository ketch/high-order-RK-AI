#!/bin/bash
ulimit -v 8000000
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PY=~/rk_cert19/venv/bin/python3
cd ~/rk_check_endprof_a
$PY endsvd.py methods/s47_p20_cgpt.txt 20 10 > logs/p20.log 2>&1
$PY endsvd.py methods/s65_p24_cgpt.txt 24 9 > logs/p24.log 2>&1
$PY endsvd.py methods/erk32_118_a.txt 32 9 > logs/p32.log 2>&1  # erk32_118_a.txt removed 2026-12-12; see realization/cleanup/METHODS.md
for f in "s47_p20_cgpt 20" "s65_p24_cgpt 24" "erk32_118_a 32"; do set -- $f; $PY endsvd.py methods/$1.txt $2 zero=1e-50 dead=1 > logs/p$2_zd.log 2>&1; done  # erk32_118_a.txt removed 2026-12-12; see realization/cleanup/METHODS.md
