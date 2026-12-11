#!/bin/bash
cd ~/rk_chk_eff_a
ulimit -v 16000000
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
echo "=== test_gform (author) $(date)"; (cd eo/eff2 && /usr/bin/time -f "time %e s maxrss %M KB" taskset -c 8 python3 test_gform.py)
echo "=== quot (author) $(date)"; (cd eo/eff2 && PYTHONPATH=$HOME/rk_chk_eff_a/chkb /usr/bin/time -f "time %e s maxrss %M KB" taskset -c 8 python3 quot.py)
echo "=== item4 $(date)"; /usr/bin/time -f "time %e s maxrss %M KB" taskset -c 8 python3 item4.py
echo "=== gform_qq $(date)"; /usr/bin/time -f "time %e s maxrss %M KB" taskset -c 8 python3 gform_qq.py
echo "=== search75 $(date)"; /usr/bin/time -f "time %e s maxrss %M KB" taskset -c 8 python3 search75.py 1 40
echo ALLDONE
