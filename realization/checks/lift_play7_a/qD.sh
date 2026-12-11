#!/bin/bash
# checker A, queue D (core 47, after queue B)
while [ ! -f ~/rk_chk_lift_a/doneB ]; do sleep 20; done
ulimit -v 6000000
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PY=~/rk_gamesearch/venv/bin/python
cd ~/rk_chk_lift_a/run
cp ../mine/test_x11.py .
$PY test_x11.py eb 1 > tx11_eb1.log 2>&1
$PY test_x11.py sw 1263 > tx11_sw1263.log 2>&1
$PY test_x11.py eb 2 > tx11_eb2.log 2>&1
$PY invariants.py 1 > inv1.log 2>&1
echo DONE_D > ~/rk_chk_lift_a/doneD
