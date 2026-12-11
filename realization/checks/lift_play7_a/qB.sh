#!/bin/bash
# checker A, queue B (core 47): author's verifiers, reproductions, diagnostics
ulimit -v 6000000
cd ~/rk_chk_lift_a/run
PY=~/rk_gamesearch/venv/bin/python
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
for k in k7 k8; do $PY verify_frac.py ../orig/play_best.json $k > vf_$k.log 2>&1; done
for k in k7 k8; do $PY check_sympy.py ../orig/play_best.json $k > cs_$k.log 2>&1; done
$PY exact_build.py 1 eb1r > eb1r.log 2>&1
$PY xind.py 1 > xind1.log 2>&1
$PY sweep.py 1263 1 sweep1263.json > sweep1263.log 2>&1
$PY build10.py 3 b10_3r.json > b10_3r.log 2>&1 && $PY project9.py b10_3r.json b10_3r9.json > p9.log 2>&1
$PY sweep_diag.py 1000 300 sd1.json > sd1.log 2>&1
for k in k10 k9; do /usr/bin/time -v $PY verify_quad.py ../orig/play10_s3.json $k > vq_s3_$k.log 2>&1; done
for k in k10 k9; do /usr/bin/time -v $PY verify_quad.py ../mine/play10_s4.json $k > vq_s4_$k.log 2>&1; done
echo DONE_B > ~/rk_chk_lift_a/doneB
