#!/bin/bash
# checker A, queue C (core 46, after queue A): negative controls, sweep diagnostics, F_q replays
while [ ! -f ~/rk_chk_lift_a/doneA ]; do sleep 20; done
ulimit -v 6000000
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
PY=~/rk_gamesearch/venv/bin/python
cd ~/rk_chk_lift_a/mine
$PY verify_rows.py ../orig/play_best.json k7 nu:12 > neg2_k7_nu12.log 2>&1
$PY verify_rows.py ../orig/play_best.json k8 nu:10 > neg2_k8_nu10.log 2>&1
$PY verify_rows.py ../orig/play10_s3.json k10 nu:21 > neg2_k10_nu21.log 2>&1
$PY verify_rows.py ../orig/play10_s3.json k9 nu:19 > neg2_k9_nu19.log 2>&1
cd ~/rk_chk_lift_a/run
$PY sweep_diag.py 2000 300 sd2.json > sd2.log 2>&1
cp ../mine/diag9.py .
$PY diag9.py $(cat sd1.log sd2.log | /usr/bin/grep "stage9" | awk '{print $2}') > diag9.log 2>&1
PYN=~/rk_relaxed/venv/bin/python
for i in 0 1 2; do $PYN play_x_scan.py s7r2b_best.json $i > pxs_$i.log 2>&1; done
$PYN explore_fq.py 101 8 1 > efq_101.log 2>&1
echo DONE_C > ~/rk_chk_lift_a/doneC
