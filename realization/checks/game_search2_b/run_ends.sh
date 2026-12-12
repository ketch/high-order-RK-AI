#!/bin/bash
cd ~/rk_chk_gs2_b
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PY=~/rk_gamesearch2/venv/bin/python
case $1 in
 a) $PY endc.py methods/s47_p20_cgpt.txt 20 10 130 -40 orders,u:8-13,locus:11:7:0,locus:11:7:6 > logs/end20.log 2>&1
    $PY endc.py methods/s60_p23_cgpt.txt 23 11 130 -40 orders,locus:11:7:0,locus:11:7:6 > logs/end23.log 2>&1 ;;
 b) for t in -40 -30 -45; do $PY endc.py methods/erk32_118_a.txt 32 16 130 $t d > logs/end32_t$t.log 2>&1; done  # erk32_118_a.txt removed 2026-12-12; see realization/cleanup/METHODS.md
    $PY endc.py methods/s100_p30_certify30.txt 30 15 130 -40 d > logs/end30.log 2>&1
    $PY endc.py methods/erk32_118_a.txt 32 16 130 -40 orders > logs/end32_orders.log 2>&1 ;;  # erk32_118_a.txt removed 2026-12-12; see realization/cleanup/METHODS.md
esac
